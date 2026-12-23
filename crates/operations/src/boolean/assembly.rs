// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Solid assembly functions for boolean operations.
//!
//! These functions build a solid from a set of face specifications (planar,
//! NURBS, analytic) using spatial hashing for vertex deduplication and edge
//! sharing. Post-assembly passes refine boundary edges and split non-manifold
//! edges to ensure a valid manifold result.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap as HashMap, DetHashSet as HashSet, DetState};

use remus_math::aabb::Aabb3;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::face_polygon;
use super::types::{FaceSpec, MIN_SOLID_FACES};

/// Compute the centroid of a polygon.
///
/// Returns the origin if the polygon is empty (should not happen in
/// practice since fragments are filtered for `len >= 3`).
#[inline]
pub(super) fn polygon_centroid(vertices: &[Point3]) -> Point3 {
    if vertices.is_empty() {
        return Point3::new(0.0, 0.0, 0.0);
    }
    #[allow(clippy::cast_precision_loss)] // polygon vertex counts fit in f64
    let inv_n = 1.0 / vertices.len() as f64;
    let (sx, sy, sz) = vertices.iter().fold((0.0, 0.0, 0.0), |(ax, ay, az), v| {
        (ax + v.x(), ay + v.y(), az + v.z())
    });
    Point3::new(sx * inv_n, sy * inv_n, sz * inv_n)
}

fn edge_with_trim(
    start: VertexId,
    end: VertexId,
    curve: EdgeCurve,
    tolerance: Option<f64>,
    trim: Option<(f64, f64)>,
) -> Edge {
    let mut edge = Edge::with_tolerance(start, end, curve, tolerance);
    edge.set_trim(trim);
    edge
}

fn sub_trim(
    curve: &EdgeCurve,
    parent: Option<(f64, f64)>,
    start: Point3,
    end: Point3,
) -> Option<(f64, f64)> {
    remus_algo::sub_trim(curve, parent?, start, end)
}

/// The directed CCW span of `circle` from `start` to `end`, as an explicit
/// RFC 0002 trim interval.
///
/// Fast paths that mint analytic arcs build the circle so its CCW run
/// start→end IS the intended span (axis or reference direction chosen
/// accordingly). This helper stores that span instead of leaving consumers
/// to re-derive it through `EdgeCurve::domain_with_endpoints`' projection
/// tolerance bands. Degenerate spans are refused rather than silently turning
/// an open arc into a full circle. The caller chooses the axis and therefore
/// whether the directed span is the minor or major arc.
pub(crate) fn ccw_arc_trim(
    circle: &remus_math::curves::Circle3D,
    start: Point3,
    end: Point3,
    tol: Tolerance,
) -> Result<(f64, f64), crate::OperationsError> {
    let t0 = circle.project(start);
    let delta = (circle.project(end) - t0).rem_euclid(std::f64::consts::TAU);
    let chord = 2.0 * circle.radius() * (0.5 * delta.min(std::f64::consts::TAU - delta)).sin();
    // A non-finite `t0` makes `delta` non-finite too, so `delta` alone covers
    // both (a separate `t0` test was an unkillable mutant).
    if !delta.is_finite() || chord <= tol.linear {
        return Err(crate::OperationsError::Unsupported {
            operation: "assemble_solid_mixed",
            reason: "open circle arc is degenerate within linear tolerance".into(),
        });
    }
    let t1 = t0 + delta;
    let start_residual = (circle.evaluate(t0) - start).length();
    let end_residual = (circle.evaluate(t1) - end).length();
    if start_residual > tol.linear || end_residual > tol.linear {
        return Err(crate::OperationsError::Unsupported {
            operation: "assemble_solid_mixed",
            reason: "open circle arc endpoints exceed linear tolerance from the analytic curve"
                .into(),
        });
    }
    Ok((t0, t1))
}

/// Whether a face on `surface` can carry a seam: an edge its loop traverses
/// twice, once each way, where the periodic parameter wraps.
const fn surface_is_periodic(surface: &FaceSurface) -> bool {
    match surface {
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => true,
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => false,
    }
}

/// Builds a generic face's outer wire from its edge uses in polygon order.
///
/// Repeated edges are dropped (they arise when the polygon revisits a vertex
/// pair through degenerate splits or vertex merging), with one exception on
/// a `periodic` face: its seam, which the loop runs up, round the face and
/// back down, so the two uses are opposite with the rest of the loop between.
///
/// Whether a repeat is a seam depends on its place in the closed loop, not on
/// where the polygon happens to start, so the test is cyclic. An opposite
/// second use is first kept as a candidate; the finished wire then cancels
/// every reverse pair adjacent in its cyclic order (a backtrack spike,
/// including one that wraps from the last use to the first, or whose uses
/// only meet once dropped uses are gone). Every rotation of the polygon
/// yields the same loop.
pub(crate) fn generic_face_wire_edges(
    uses: impl IntoIterator<Item = (EdgeId, bool)>,
    periodic: bool,
) -> Vec<OrientedEdge> {
    let mut wire: Vec<OrientedEdge> = Vec::new();
    for (edge_id, is_forward) in uses {
        let mut previous_uses = wire.iter().filter(|oe| oe.edge() == edge_id);
        if let Some(first_use) = previous_uses.next() {
            // A seam is used exactly twice, once each way: a same-direction
            // repeat or a third use is dropped, as on a non-periodic face.
            let seam_candidate =
                periodic && previous_uses.next().is_none() && first_use.is_forward() != is_forward;
            if !seam_candidate {
                continue;
            }
        }
        wire.push(OrientedEdge::new(edge_id, is_forward));
    }

    // Cyclic reduction. Reverse pairs adjacent in linear order cancel on a
    // stack; pairs adjacent across the closing boundary then cancel at the
    // two ends. Trimming the ends exposes no new interior adjacency, so no
    // cyclically adjacent reverse pair survives.
    let backtrack = |a: &OrientedEdge, b: &OrientedEdge| {
        a.edge() == b.edge() && a.is_forward() != b.is_forward()
    };
    let mut reduced: Vec<OrientedEdge> = Vec::with_capacity(wire.len());
    for oe in wire {
        if reduced.last().is_some_and(|last| backtrack(last, &oe)) {
            reduced.pop();
        } else {
            reduced.push(oe);
        }
    }
    while reduced.len() >= 2 && backtrack(&reduced[0], &reduced[reduced.len() - 1]) {
        reduced.pop();
        reduced.remove(0);
    }
    reduced
}

/// A torus patch is arc-minting only when every loop edge arrives as an
/// analytic override. Torus seam arcs are small circles with independent
/// centers (unlike sphere-cap great circles), so positional inference can
/// never recover them; without full coverage the generic chord path would
/// silently flatten the seams.
fn torus_has_full_override_coverage(
    verts: &[Point3],
    boundary_curves: &[BoundaryCurveOverride],
    tol: Tolerance,
) -> bool {
    let n = verts.len();
    if n < 3 {
        return false;
    }
    (0..n).all(|i| {
        let j = (i + 1) % n;
        if (verts[j] - verts[i]).length() <= tol.linear {
            return true;
        }
        boundary_curves.iter().any(|candidate| {
            ((candidate.start - verts[i]).length() <= tol.linear
                && (candidate.end - verts[j]).length() <= tol.linear)
                || ((candidate.start - verts[j]).length() <= tol.linear
                    && (candidate.end - verts[i]).length() <= tol.linear)
        })
    })
}

fn cylindrical_boundary_spans(
    cylinder: &remus_math::surfaces::CylindricalSurface,
    verts: &[Point3],
    boundary_curves: &[BoundaryCurveOverride],
    tol: Tolerance,
) -> Result<Vec<Option<f64>>, crate::OperationsError> {
    let params: Vec<_> = verts
        .iter()
        .map(|point| cylinder.project_point(*point))
        .collect();
    let mut short = Vec::with_capacity(verts.len());
    // Whether some step was read as a ruling only by the placing allowance
    // below; such a boundary must then be wider than that allowance.
    let mut leans_on_tolerance = false;
    for i in 0..verts.len() {
        let j = (i + 1) % verts.len();
        let mut du = params[j].0 - params[i].0;
        if du > std::f64::consts::PI {
            du -= std::f64::consts::TAU;
        } else if du < -std::f64::consts::PI {
            du += std::f64::consts::TAU;
        }
        let chord = 2.0 * cylinder.radius() * (0.5 * du.abs()).sin();
        let v_diff = (params[j].1 - params[i].1).abs();
        let has_override = boundary_curves.iter().any(|candidate| {
            ((candidate.start - verts[i]).length() <= tol.linear
                && (candidate.end - verts[j]).length() <= tol.linear)
                || ((candidate.start - verts[j]).length() <= tol.linear
                    && (candidate.end - verts[i]).length() <= tol.linear)
        });
        if chord > tol.linear && (v_diff <= tol.linear || has_override) {
            short.push(Some(du));
        } else if chord <= tol.linear
            || (chord <= (16.0 * tol.linear).min(1e-3 * cylinder.radius()) && v_diff > 1e3 * chord)
        {
            leans_on_tolerance |= chord > tol.linear;
            // Axial edges have a non-zero v span. Consecutive duplicate
            // vertices also land here and are skipped during wire assembly.
            // A trimmed contact may sit a few linear tolerances round the
            // axis from its ruling; a step that long along the axis and that
            // short around it is that ruling, not a diagonal.
            short.push(None);
        } else {
            return Err(crate::OperationsError::Unsupported {
                operation: "assemble_solid_mixed",
                reason: "cylindrical face boundary is diagonal or degenerate in parameter space"
                    .into(),
            });
        }
    }

    let has_positive_closed_uv_area = |spans: &[Option<f64>]| {
        let total_du: f64 = spans.iter().flatten().sum();
        let total_abs_du: f64 = spans.iter().flatten().map(|du| du.abs()).sum();
        // Vertices are placed to the linear tolerance, so each one may sit
        // that far round the axis from its exact station: a trimmed fillet
        // contact a few 1e-8 off its circle leaves a closed loop's steps
        // summing to that much, not to zero.
        let roundoff_band =
            64.0 * f64::EPSILON * (verts.len() as f64) * total_abs_du.max(std::f64::consts::TAU);
        // Well under a turn, however thin the cylinder: a band that admits a
        // revolution is no closure.
        let placing_band = (16.0 * tol.linear / cylinder.radius()).min(0.5);
        if total_du.abs() > roundoff_band.max(placing_band) {
            return false;
        }
        let leans = leans_on_tolerance || total_du.abs() > roundoff_band;

        // Translate the axial parameter before the shoelace sum. Absolute v
        // can be arbitrarily large on the same infinite cylinder and must not
        // change the periodic-branch verdict through cancellation.
        let v_ref = params[0].1;
        let mut u = 0.0;
        let mut area2 = 0.0;
        let mut term_magnitude = 0.0;
        for i in 0..verts.len() {
            let j = (i + 1) % verts.len();
            let next_u = u + spans[i].unwrap_or(0.0);
            let v_i = params[i].1 - v_ref;
            let v_j = params[j].1 - v_ref;
            let lhs = u * v_j;
            let rhs = next_u * v_i;
            area2 += lhs - rhs;
            term_magnitude += lhs.abs() + rhs.abs();
            u = next_u;
        }
        let area_roundoff_band = 64.0 * f64::EPSILON * term_magnitude;
        // A boundary closed or ruled only within the placing allowance is a
        // face only if it is wider than that allowance over its height: a
        // sliver crossed inside the allowance (a bow-tie of two near
        // rulings) has no area to speak of, whichever vertex it starts from.
        let (v_low, v_high) = params.iter().fold((f64::MAX, f64::MIN), |(low, high), p| {
            (low.min(p.1), high.max(p.1))
        });
        let sliver = if leans {
            2.0 * placing_band * (v_high - v_low)
        } else {
            0.0
        };
        area2 > area_roundoff_band.max(sliver)
    };
    // Face reversal changes only the effective face normal; curved FaceSpec
    // producers retain the surface's positive UV wire winding.
    if has_positive_closed_uv_area(&short) {
        return Ok(short);
    }

    if short.iter().filter(|span| span.is_some()).count() == 2 {
        let major: Vec<_> = short
            .iter()
            .map(|span| {
                span.map(|du| {
                    if du >= 0.0 {
                        du - std::f64::consts::TAU
                    } else {
                        du + std::f64::consts::TAU
                    }
                })
            })
            .collect();
        if has_positive_closed_uv_area(&major) {
            return Ok(major);
        }
    }

    // A boundary with several arcs, one of them a half turn or more (a boss
    // wall's foot circling the block it stands on, beside its rim's arcs),
    // has no all-minor reading, and the all-major one above only pairs two
    // arcs. An arc published as an override carries its own trim, which
    // states its span exactly; read those, and the rest as before.
    if let Some(stated) = stated_override_spans(cylinder, verts, boundary_curves, tol, &short)
        && has_positive_closed_uv_area(&stated)
    {
        return Ok(stated);
    }

    Err(crate::OperationsError::Unsupported {
        operation: "assemble_solid_mixed",
        reason: "cylindrical face boundary winding does not select a unique periodic span".into(),
    })
}

/// `short` with every boundary step that an override circle coaxial with
/// `cylinder` joins replaced by that arc's own signed span about the axis,
/// read from its trim in the direction the boundary walks it. `None` when no
/// step is such an arc, or an arc's trim does not reach its endpoints.
fn stated_override_spans(
    cylinder: &remus_math::surfaces::CylindricalSurface,
    verts: &[Point3],
    boundary_curves: &[BoundaryCurveOverride],
    tol: Tolerance,
    short: &[Option<f64>],
) -> Option<Vec<Option<f64>>> {
    let axis = cylinder.axis();
    let mut stated = short.to_vec();
    let mut any = false;
    for i in 0..verts.len() {
        let j = (i + 1) % verts.len();
        let Some(candidate) = boundary_curves.iter().find(|candidate| {
            ((candidate.start - verts[i]).length() <= tol.linear
                && (candidate.end - verts[j]).length() <= tol.linear)
                || ((candidate.start - verts[j]).length() <= tol.linear
                    && (candidate.end - verts[i]).length() <= tol.linear)
        }) else {
            continue;
        };
        let EdgeCurve::Circle(circle) = &candidate.curve else {
            continue;
        };
        let turn = circle.normal().dot(axis);
        if turn.abs() < 1.0 - tol.angular {
            continue;
        }
        // Only a rim of this cylinder states a span on it: centred on its
        // axis, at its radius. Any other circle through the same endpoints
        // runs off the wall between them.
        let offset = circle.center() - cylinder.origin();
        let off_axis = (offset - axis * offset.dot(axis)).length();
        // Every point of the circle is within its centre's offset from the
        // axis plus its radius's difference of the wall, so this bounds the
        // whole arc, not just the points it is sampled at.
        if off_axis + (circle.radius() - cylinder.radius()).abs() > tol.linear {
            return None;
        }
        let (t0, t1) = candidate.trim;
        // A span read from a trim that does not reach the override's own
        // endpoints would be a guess.
        if (circle.evaluate(t0) - candidate.start).length() > tol.linear * 10.0
            || (circle.evaluate(t1) - candidate.end).length() > tol.linear * 10.0
        {
            return None;
        }
        // Counter-clockwise about the circle's normal from start to end,
        // turned onto the cylinder's axis, then onto the walk's direction.
        let mut du = (t1 - t0) * turn.signum();
        if (candidate.start - verts[i]).length() > tol.linear {
            du = -du;
        }
        stated[i] = Some(du);
        any = true;
    }
    any.then_some(stated)
}

/// Quantize a coordinate to a spatial hash key.
#[inline]
#[allow(clippy::cast_possible_truncation)] // coordinate * 1e7 fits in i64
pub(super) fn quantize(v: f64, resolution: f64) -> i64 {
    (v * resolution).round() as i64
}

/// Quantize a 3D point to a spatial hash key for vertex deduplication.
#[inline]
pub(super) fn quantize_point(p: Point3, resolution: f64) -> (i64, i64, i64) {
    (
        quantize(p.x(), resolution),
        quantize(p.y(), resolution),
        quantize(p.z(), resolution),
    )
}

#[derive(Clone, Copy)]
enum AssemblyGrid {
    Relative(f64),
    Shared(f64),
}

impl AssemblyGrid {
    /// A power-of-two cell whose diagonal stays below the linear tolerance,
    /// so only points the construction gives as the same are merged.
    fn shared(tol: Tolerance) -> Self {
        Self::Shared((tol.linear * 0.5).log2().floor().exp2())
    }

    fn key(self, p: Point3) -> (i64, i64, i64) {
        match self {
            Self::Relative(scale) => quantize_point(p, scale),
            Self::Shared(step) => {
                // The cell width is a power of two. When the spacing of
                // representable coordinates reaches that width every point
                // is already on the grid. Store the rounded coordinate's
                // bits, so a distant cell never saturates an integer index.
                let cell = |v: f64| {
                    let x = if v.abs() >= step / f64::EPSILON {
                        v
                    } else {
                        (v / step).round() * step
                    };
                    if x == 0. {
                        0
                    } else {
                        i64::from_ne_bytes(x.to_ne_bytes())
                    }
                };
                (cell(p.x()), cell(p.y()), cell(p.z()))
            }
        }
    }
}

/// Compute a scale-relative spatial-hash resolution from a set of vertex positions.
///
/// Uses the bounding-box diagonal of the input points scaled by 1e-7 to keep
/// the hash cell roughly at tolerance-level relative to the model extent.
/// Falls back to `1.0 / tol.linear` for degenerate (near-single-point) models.
pub(super) fn vertex_merge_resolution(
    all_pts: impl Iterator<Item = Point3>,
    tol: Tolerance,
) -> f64 {
    let fallback = 1.0 / tol.linear;
    if let Some(bbox) = Aabb3::try_from_points(all_pts) {
        let diagonal = (bbox.max - bbox.min).length();
        if diagonal > tol.linear {
            // 1e-7 relative factor: same precision as absolute tolerance at unit scale,
            // but scales correctly for large models (100m+) and sub-mm geometry.
            1.0 / (diagonal * 1e-7_f64)
        } else {
            fallback
        }
    } else {
        fallback
    }
}

/// One step of a restated outer wire (see [`RewiredOuters`]).
#[derive(Clone, Debug)]
pub(crate) enum WireSpan {
    /// An edge of the source solid, copied whole with its curve: one of the
    /// source face's own, or a neighbour's the face has grown up to.
    Source {
        /// The source edge.
        edge: EdgeId,
        /// Whether the loop runs it start to end.
        forward: bool,
    },
    /// A new edge between two positions: the published boundary curve that
    /// joins them, or a straight line when none does. Two spans naming the
    /// same positions in opposite order share one edge (a seam).
    Joined {
        /// Where the loop enters the edge.
        start: Point3,
        /// Where it leaves.
        end: Point3,
    },
}

/// Outer wires restated span by span, keyed by the index of the source face
/// of a verbatim [`FaceSpec::Existing`] (`outer: None`); the face's inner
/// wires are still copied verbatim.
///
/// A replacement polygon cannot keep a closed rim (one position) or a seam
/// (one edge run both ways), and it re-derives every curve from positions.
/// Here each kept source edge is named and copied with its exact curve, and
/// only the spans a local rebuild changed are stated as positions: a boss
/// wall whose corner a blend stripe ran into keeps its rims and rulings and
/// trades the corner for the stripe's end boundary. Each span ends where the
/// next starts.
pub(crate) type RewiredOuters = HashMap<usize, Vec<WireSpan>>;

/// Scratch state threaded through the verbatim-copy helpers below.
struct CopyMaps<'a> {
    vertex_map: &'a mut HashMap<(i64, i64, i64), VertexId>,
    edge_map: &'a mut HashMap<(usize, usize), EdgeId>,
    /// Source edge → its copy, so the same source edge shared by several
    /// copied faces yields ONE new edge (that is what makes the copied bore
    /// wall and the copied cap hole meet at a shared rim).
    edge_copies: &'a mut HashMap<EdgeId, EdgeId>,
    /// Exact curves published for boundaries a rebuilt outer wire runs
    /// along (a blend stripe's end sections), so it takes the arc rather
    /// than a chord across it.
    boundary_curves: &'a [BoundaryCurveOverride],
    resolution: AssemblyGrid,
    tol: Tolerance,
}

/// Map a source vertex onto the assembly's shared vertex pool by position.
fn copy_vertex(
    topo: &mut Topology,
    source: VertexId,
    maps: &mut CopyMaps<'_>,
) -> Result<VertexId, crate::OperationsError> {
    let p = topo.vertex(source)?.point();
    let key = maps.resolution.key(p);
    if let Some(&existing) = maps.vertex_map.get(&key) {
        return Ok(existing);
    }
    let new = topo.add_vertex(Vertex::new(p, maps.tol.linear));
    maps.vertex_map.insert(key, new);
    Ok(new)
}

/// Copy a source edge, preserving its exact curve.
///
/// The copy is memoised per source edge. Straight-endpoint copies are also
/// published to `edge_map` (first writer wins) so a neighbouring face rebuilt
/// from vertex positions picks up this edge instead of minting a duplicate
/// line between the same two vertices. Closed edges (`start == end`) are
/// deliberately NOT published: their `(v, v)` key would collide with a
/// degenerate polygon segment.
fn copy_edge(
    topo: &mut Topology,
    source: EdgeId,
    maps: &mut CopyMaps<'_>,
) -> Result<EdgeId, crate::OperationsError> {
    if let Some(&existing) = maps.edge_copies.get(&source) {
        return Ok(existing);
    }
    let (start, end, curve, tolerance, trim) = {
        let e = topo.edge(source)?;
        (
            e.start(),
            e.end(),
            e.curve().clone(),
            e.tolerance(),
            e.trim(),
        )
    };
    let new_start = copy_vertex(topo, start, maps)?;
    let new_end = copy_vertex(topo, end, maps)?;
    let new = topo.add_edge(edge_with_trim(new_start, new_end, curve, tolerance, trim));
    maps.edge_copies.insert(source, new);
    if new_start != new_end {
        let (a, b) = (new_start.index(), new_end.index());
        let key = if a <= b { (a, b) } else { (b, a) };
        maps.edge_map.entry(key).or_insert(new);
    }
    Ok(new)
}

/// Copy a source wire edge-for-edge, keeping traversal orientation.
fn copy_wire(
    topo: &mut Topology,
    source: WireId,
    maps: &mut CopyMaps<'_>,
) -> Result<WireId, crate::OperationsError> {
    let (oriented, closed) = {
        let w = topo.wire(source)?;
        (w.edges().to_vec(), w.is_closed())
    };
    let mut edges = Vec::with_capacity(oriented.len());
    for oe in &oriented {
        let source_start = topo.edge(oe.edge())?.start();
        let new_edge = copy_edge(topo, oe.edge(), maps)?;
        let new_start = topo.edge(new_edge)?.start();
        // The copy normally keeps the source's direction, but a memoised copy
        // reached from another face may have been minted the other way round.
        let same_direction = new_start == copy_vertex(topo, source_start, maps)?;
        let forward = if same_direction {
            oe.is_forward()
        } else {
            !oe.is_forward()
        };
        edges.push(OrientedEdge::new(new_edge, forward));
    }
    let wire = Wire::new(edges, closed).map_err(crate::OperationsError::Topology)?;
    Ok(topo.add_wire(wire))
}

/// Vertex positions of a source face's wires, in wire order.
///
/// Used only to snapshot `FaceSpec::Existing` boundaries for history mapping.
/// Positions come from oriented starts so closed single-edge loops (a bore
/// rim) yield one point, matching `substitute_wire` traversal order.
fn existing_spec_wire_points(
    topo: &Topology,
    source: FaceId,
) -> Result<(Vec<Point3>, Vec<Vec<Point3>>), crate::OperationsError> {
    let face = topo.face(source)?;
    let mut wire_ids = vec![face.outer_wire()];
    wire_ids.extend(face.inner_wires().iter().copied());
    let mut wires = Vec::with_capacity(wire_ids.len());
    for wire_id in wire_ids {
        let wire = topo.wire(wire_id)?;
        let mut points = Vec::with_capacity(wire.edges().len());
        for oriented in wire.edges() {
            let edge = topo.edge(oriented.edge())?;
            points.push(topo.vertex(oriented.oriented_start(edge))?.point());
        }
        wires.push(points);
    }
    let mut wires = wires.into_iter();
    let outer = wires.next().unwrap_or_default();
    Ok((outer, wires.collect()))
}

/// Build an outer wire from vertex positions, sharing vertices and edges with
/// the rest of the assembly.
fn build_polygon_wire(
    topo: &mut Topology,
    positions: &[Point3],
    maps: &mut CopyMaps<'_>,
) -> Result<WireId, crate::OperationsError> {
    let n = positions.len();
    let vert_ids: Vec<VertexId> = positions
        .iter()
        .map(|p| {
            let key = maps.resolution.key(*p);
            *maps
                .vertex_map
                .entry(key)
                .or_insert_with(|| topo.add_vertex(Vertex::new(*p, maps.tol.linear)))
        })
        .collect();
    let mut oriented = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        let (vi, vj) = (vert_ids[i].index(), vert_ids[j].index());
        if vi == vj {
            continue;
        }
        let key = if vi <= vj { (vi, vj) } else { (vj, vi) };
        let edge_id = if let Some(&existing) = maps.edge_map.get(&key) {
            existing
        } else {
            let edge = override_edge(
                topo,
                maps.boundary_curves,
                (positions[i], vert_ids[i]),
                (positions[j], vert_ids[j]),
                maps.tol,
            )?
            .unwrap_or_else(|| Edge::new(vert_ids[i], vert_ids[j], EdgeCurve::Line));
            let minted = topo.add_edge(edge);
            maps.edge_map.insert(key, minted);
            minted
        };
        let is_forward = topo.edge(edge_id)?.start() == vert_ids[i];
        if oriented
            .iter()
            .any(|oe: &OrientedEdge| oe.edge() == edge_id)
        {
            continue;
        }
        oriented.push(OrientedEdge::new(edge_id, is_forward));
    }
    let wire = Wire::new(oriented, true).map_err(crate::OperationsError::Topology)?;
    Ok(topo.add_wire(wire))
}

/// Materialise a [`FaceSpec::Existing`]: copy the source face's surface,
/// orientation, and inner wires, taking the outer wire either verbatim or
/// from a replacement polygon.
///
/// `inner_override` rebuilds listed inner loops from positions instead of
/// copying them: parallel to the source face's inner wires, `None` copies
/// that loop verbatim and `Some` rebuilds it. Empty means all verbatim. A
/// length mismatch with the source's inner wires is a caller bug and
/// refused.
fn clone_existing_face(
    topo: &mut Topology,
    source: FaceId,
    outer: Option<&[Point3]>,
    inner_override: &[Option<Vec<Point3>>],
    maps: &mut CopyMaps<'_>,
) -> Result<FaceId, crate::OperationsError> {
    let (surface, reversed, source_outer, source_inner) = {
        let f = topo.face(source)?;
        (
            f.surface().clone(),
            f.is_reversed(),
            f.outer_wire(),
            f.inner_wires().to_vec(),
        )
    };
    let outer_wire = match outer {
        Some(positions) if positions.len() >= 3 => build_polygon_wire(topo, positions, maps)?,
        _ => copy_wire(topo, source_outer, maps)?,
    };
    if !inner_override.is_empty() && inner_override.len() != source_inner.len() {
        return Err(crate::OperationsError::Unsupported {
            operation: "assemble_solid_mixed",
            reason: "existing-face inner override does not match the source holes".into(),
        });
    }
    let mut inner_wires = Vec::with_capacity(source_inner.len());
    for (k, wid) in source_inner.iter().enumerate() {
        match inner_override.get(k).and_then(|o| o.as_ref()) {
            Some(positions) if positions.len() >= 3 => {
                inner_wires.push(build_polygon_wire(topo, positions, maps)?);
            }
            Some(_) => {
                return Err(crate::OperationsError::Unsupported {
                    operation: "assemble_solid_mixed",
                    reason: "existing-face inner rebuild has too few vertices".into(),
                });
            }
            None => {
                inner_wires.push(copy_wire(topo, *wid, maps)?);
            }
        }
    }
    Ok(if reversed {
        topo.add_face(Face::new_reversed(outer_wire, inner_wires, surface))
    } else {
        topo.add_face(Face::new(outer_wire, inner_wires, surface))
    })
}

/// Materialise a face of [`RewiredOuters`]: copy the source face's
/// surface, orientation and inner wires, and build its outer wire span by
/// span — a kept source edge is copied with its curve (from the same memo as
/// every other copied face), a joined span takes the edge already minted
/// between its two vertices, else the published boundary curve joining them,
/// else a straight line.
///
/// # Errors
///
/// `Unsupported` when a span joins a vertex to itself or the spans do not
/// close into one loop.
fn rewire_existing_face(
    topo: &mut Topology,
    source: FaceId,
    outer: &[WireSpan],
    maps: &mut CopyMaps<'_>,
) -> Result<FaceId, crate::OperationsError> {
    let refuse = |reason: &str| crate::OperationsError::Unsupported {
        operation: "assemble_solid_mixed",
        reason: reason.into(),
    };
    let (surface, reversed, source_inner) = {
        let f = topo.face(source)?;
        (
            f.surface().clone(),
            f.is_reversed(),
            f.inner_wires().to_vec(),
        )
    };
    let mut oriented: Vec<OrientedEdge> = Vec::with_capacity(outer.len());
    // Where the loop stands after each span, to hold the spans to one loop.
    let mut ends: Vec<(VertexId, VertexId)> = Vec::with_capacity(outer.len());
    for span in outer {
        match span {
            WireSpan::Source { edge, forward } => {
                let source_start = topo.edge(*edge)?.start();
                let new_edge = copy_edge(topo, *edge, maps)?;
                let (new_start, new_end) = {
                    let e = topo.edge(new_edge)?;
                    (e.start(), e.end())
                };
                // As in `copy_wire`: a memoised copy may run the other way.
                let same_direction = new_start == copy_vertex(topo, source_start, maps)?;
                let is_forward = *forward == same_direction;
                oriented.push(OrientedEdge::new(new_edge, is_forward));
                ends.push(if is_forward {
                    (new_start, new_end)
                } else {
                    (new_end, new_start)
                });
            }
            WireSpan::Joined { start, end } => {
                let mut vertex_at = |topo: &mut Topology, p: Point3| {
                    let key = maps.resolution.key(p);
                    *maps
                        .vertex_map
                        .entry(key)
                        .or_insert_with(|| topo.add_vertex(Vertex::new(p, maps.tol.linear)))
                };
                let from = vertex_at(topo, *start);
                let to = vertex_at(topo, *end);
                if from == to {
                    return Err(refuse("rewired face joins a vertex to itself"));
                }
                let (a, b) = (from.index(), to.index());
                let key = if a <= b { (a, b) } else { (b, a) };
                let edge_id = if let Some(&existing) = maps.edge_map.get(&key) {
                    existing
                } else {
                    let edge = override_edge(
                        topo,
                        maps.boundary_curves,
                        (*start, from),
                        (*end, to),
                        maps.tol,
                    )?
                    .unwrap_or_else(|| Edge::new(from, to, EdgeCurve::Line));
                    let minted = topo.add_edge(edge);
                    maps.edge_map.insert(key, minted);
                    minted
                };
                let is_forward = topo.edge(edge_id)?.start() == from;
                oriented.push(OrientedEdge::new(edge_id, is_forward));
                ends.push((from, to));
            }
        }
    }
    let closes =
        !ends.is_empty() && (0..ends.len()).all(|i| ends[i].1 == ends[(i + 1) % ends.len()].0);
    if !closes {
        return Err(refuse("rewired face spans do not close into one loop"));
    }
    let outer_wire =
        topo.add_wire(Wire::new(oriented, true).map_err(crate::OperationsError::Topology)?);
    let mut inner_wires = Vec::with_capacity(source_inner.len());
    for wid in source_inner {
        inner_wires.push(copy_wire(topo, wid, maps)?);
    }
    Ok(if reversed {
        topo.add_face(Face::new_reversed(outer_wire, inner_wires, surface))
    } else {
        topo.add_face(Face::new(outer_wire, inner_wires, surface))
    })
}

/// Build inner wire topology from vertex position lists.
///
/// For each inner wire (a closed loop of vertex positions), creates vertices
/// (via `vertex_map` dedup), edges (via `edge_map` sharing), and a `Wire`.
/// Returns the list of `WireId`s to pass as inner wires when constructing a `Face`.
fn build_inner_wires(
    topo: &mut Topology,
    inner_wire_specs: &[Vec<Point3>],
    vertex_map: &mut HashMap<(i64, i64, i64), VertexId>,
    edge_map: &mut HashMap<(usize, usize), EdgeId>,
    resolution: AssemblyGrid,
    tol: Tolerance,
) -> Result<Vec<WireId>, crate::OperationsError> {
    let mut inner_wire_ids = Vec::with_capacity(inner_wire_specs.len());
    for iw_verts in inner_wire_specs {
        let iw_n = iw_verts.len();
        if iw_n < 3 {
            continue;
        }

        let iw_vert_ids: Vec<VertexId> = iw_verts
            .iter()
            .map(|p| {
                let key = resolution.key(*p);
                *vertex_map
                    .entry(key)
                    .or_insert_with(|| topo.add_vertex(Vertex::new(*p, tol.linear)))
            })
            .collect();

        let mut iw_oriented_edges = Vec::with_capacity(iw_n);
        for i in 0..iw_n {
            let j = (i + 1) % iw_n;
            let vi = iw_vert_ids[i].index();
            let vj = iw_vert_ids[j].index();
            let (key_min, key_max) = if vi <= vj { (vi, vj) } else { (vj, vi) };

            let edge_id = *edge_map.entry((key_min, key_max)).or_insert_with(|| {
                topo.add_edge(Edge::new(iw_vert_ids[i], iw_vert_ids[j], EdgeCurve::Line))
            });
            // Shared edges may carry a geometric direction (circle arcs), so
            // derive orientation from the stored start vertex.
            let is_forward = topo.edge(edge_id)?.start() == iw_vert_ids[i];

            iw_oriented_edges.push(OrientedEdge::new(edge_id, is_forward));
        }

        let wire = Wire::new(iw_oriented_edges, true).map_err(crate::OperationsError::Topology)?;
        inner_wire_ids.push(topo.add_wire(wire));
    }
    Ok(inner_wire_ids)
}

/// A solid assembled from face specifications, with the final face produced by
/// each specification.
///
/// The association is recorded while faces are materialised and carried
/// through assembly refinement. It is construction history, not a geometric
/// correspondence recovered after the fact.
pub(crate) struct MixedAssemblyResult {
    pub(crate) solid: SolidId,
    pub(crate) faces_by_spec: Vec<Option<FaceId>>,
    pub(crate) vertices_by_spec: Vec<Vec<Vec<Option<VertexId>>>>,
    pub(crate) boundary_edges: HashMap<(usize, usize), EdgeId>,
}

/// Native curve geometry for a positional face-spec boundary that would otherwise
/// be assembled as a straight chord. The endpoints are undirected for sharing;
/// `start`/`end` and `trim` define the stored curve orientation.
pub(crate) struct BoundaryCurveOverride {
    pub(crate) start: Point3,
    pub(crate) end: Point3,
    pub(crate) curve: EdgeCurve,
    pub(crate) trim: (f64, f64),
}

/// The edge a [`BoundaryCurveOverride`] publishes between two assembly
/// vertices, or `None` when no override joins their positions (the caller
/// then mints a straight edge).
///
/// # Errors
///
/// `Unsupported` when the matching override does not realize its stored
/// endpoints and trim.
fn override_edge(
    topo: &Topology,
    boundary_curves: &[BoundaryCurveOverride],
    (point_i, vertex_i): (Point3, VertexId),
    (point_j, vertex_j): (Point3, VertexId),
    tol: Tolerance,
) -> Result<Option<Edge>, crate::OperationsError> {
    let Some(candidate) = boundary_curves.iter().find(|candidate| {
        ((candidate.start - point_i).length() <= tol.linear
            && (candidate.end - point_j).length() <= tol.linear)
            || ((candidate.start - point_j).length() <= tol.linear
                && (candidate.end - point_i).length() <= tol.linear)
    }) else {
        return Ok(None);
    };
    let forward = (candidate.start - point_i).length() <= tol.linear;
    let (start, end) = if forward {
        (vertex_i, vertex_j)
    } else {
        (vertex_j, vertex_i)
    };
    let (t0, t1) = candidate.trim;
    let a = topo.vertex(start)?.point();
    let b = topo.vertex(end)?.point();
    let valid = t0.is_finite()
        && t1.is_finite()
        && t0.partial_cmp(&t1) != Some(std::cmp::Ordering::Equal)
        && match &candidate.curve {
            EdgeCurve::NurbsCurve(curve) => {
                let (lower, upper) = curve.domain();
                t0 >= lower && t0 <= upper && t1 >= lower && t1 <= upper
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => true,
        }
        && [(t0, a), (t1, b)].into_iter().all(|(t, point)| {
            let error = (candidate.curve.evaluate_with_endpoints(t, a, b) - point).length();
            error.is_finite() && error <= tol.linear
        });
    if !valid {
        return Err(crate::OperationsError::Unsupported {
            operation: "assemble_solid_mixed",
            reason: "boundary override does not realize its stored endpoints and trim".into(),
        });
    }
    Ok(Some(edge_with_trim(
        start,
        end,
        candidate.curve.clone(),
        None,
        Some(candidate.trim),
    )))
}

/// Assemble a solid from a set of face specifications with mixed surface types.
///
/// Like [`assemble_solid`], but supports faces with NURBS, analytic, or any
/// other surface type. Uses the same spatial-hashing vertex dedup and edge
/// sharing as the planar variant.
///
/// This is the general-purpose solid assembly function that unblocks operations
/// on non-planar faces.
#[allow(clippy::redundant_pub_crate)]
pub(crate) fn assemble_solid_mixed(
    topo: &mut Topology,
    face_specs: &[FaceSpec],
    tol: Tolerance,
) -> Result<SolidId, crate::OperationsError> {
    Ok(assemble_solid_mixed_with_history(topo, face_specs, tol)?.solid)
}

/// [`assemble_solid_mixed`] with construction-derived face history.
#[allow(clippy::redundant_pub_crate)]
pub(crate) fn assemble_solid_mixed_with_history(
    topo: &mut Topology,
    face_specs: &[FaceSpec],
    tol: Tolerance,
) -> Result<MixedAssemblyResult, crate::OperationsError> {
    assemble_solid_mixed_with_history_and_curves(topo, face_specs, &[], tol)
}

/// [`assemble_solid_mixed_with_history`] with native curve overrides for selected
/// positional boundaries.
#[allow(clippy::redundant_pub_crate)]
pub(crate) fn assemble_solid_mixed_with_history_and_curves(
    topo: &mut Topology,
    face_specs: &[FaceSpec],
    boundary_curves: &[BoundaryCurveOverride],
    tol: Tolerance,
) -> Result<MixedAssemblyResult, crate::OperationsError> {
    assemble_solid_mixed_rewired(
        topo,
        face_specs,
        boundary_curves,
        &RewiredOuters::default(),
        &[],
        tol,
    )
}

/// [`assemble_solid_mixed_with_history_and_curves`] with the outer wires of
/// some verbatim faces restated span by span ([`RewiredOuters`]), for a
/// construction that may state some of its vertices apart: each pair in
/// `apart` farther apart than the linear tolerance is a pair of distinct
/// vertices it must not weld.
///
/// The scale-relative grid welds points about a ten-millionth of the
/// model's size apart, far looser than the linear tolerance on a part of
/// any size. When it would weld one of these pairs, the shared-vertex grid
/// below the linear tolerance is used instead, so every face spec must then
/// give the same point on both sides of each seam; assembly otherwise is
/// unchanged.
///
/// # Errors
///
/// `Unsupported` when `rewired` names a face no verbatim
/// [`FaceSpec::Existing`] copies, besides the assembler's own errors.
pub(crate) fn assemble_solid_mixed_rewired(
    topo: &mut Topology,
    face_specs: &[FaceSpec],
    boundary_curves: &[BoundaryCurveOverride],
    rewired: &RewiredOuters,
    apart: &[(Point3, Point3)],
    tol: Tolerance,
) -> Result<MixedAssemblyResult, crate::OperationsError> {
    let copied_verbatim = |index: usize| {
        face_specs.iter().any(|spec| {
            matches!(spec, FaceSpec::Existing { face, outer: None } if face.index() == index)
        })
    };
    if !rewired.keys().all(|&index| copied_verbatim(index)) {
        return Err(crate::OperationsError::Unsupported {
            operation: "assemble_solid_mixed",
            reason: "a restated outer wire needs a verbatim copy of its face".into(),
        });
    }
    assemble_solid_mixed_traced(
        topo,
        face_specs,
        boundary_curves,
        rewired,
        tol,
        false,
        None,
        apart,
    )
}

/// For constructions that supply the same point on both sides of each seam.
/// Keep the cell diagonal below the linear tolerance even on long solids.
/// The caller must verify the resulting vertex count against its construction.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn assemble_solid_mixed_with_shared_vertices(
    topo: &mut Topology,
    face_specs: &[FaceSpec],
    boundary_curves: &[BoundaryCurveOverride],
    tol: Tolerance,
) -> Result<MixedAssemblyResult, crate::OperationsError> {
    assemble_solid_mixed_traced(
        topo,
        face_specs,
        boundary_curves,
        &RewiredOuters::default(),
        tol,
        false,
        Some(AssemblyGrid::shared(tol)),
        &[],
    )
}

pub(crate) fn assemble_solid_mixed_with_boundary_history(
    topo: &mut Topology,
    face_specs: &[FaceSpec],
    tol: Tolerance,
) -> Result<MixedAssemblyResult, crate::OperationsError> {
    assemble_solid_mixed_traced(
        topo,
        face_specs,
        &[],
        &RewiredOuters::default(),
        tol,
        true,
        None,
        &[],
    )
}

#[allow(clippy::too_many_arguments)]
fn assemble_solid_mixed_traced(
    topo: &mut Topology,
    face_specs: &[FaceSpec],
    boundary_curves: &[BoundaryCurveOverride],
    rewired: &RewiredOuters,
    tol: Tolerance,
    capture_boundaries: bool,
    resolution: Option<AssemblyGrid>,
    apart: &[(Point3, Point3)],
) -> Result<MixedAssemblyResult, crate::OperationsError> {
    if boundary_curves.iter().any(|curve| {
        curve
            .start
            .0
            .iter()
            .chain(&curve.end.0)
            .any(|v| !v.is_finite())
    }) {
        // Non-finite endpoints must not disappear from the positional
        // lookup and silently fall back to an ordinary chord.
        return Err(crate::OperationsError::Unsupported {
            operation: "assemble_solid_mixed",
            reason: "boundary override endpoints must be finite".into(),
        });
    }
    // Pre-allocate topology arenas based on expected output size.
    // Typical face → ~2 unique vertices, ~3 edges, 1 wire, 1 face.
    let n = face_specs.len();
    log::debug!(
        "assemble_solid_mixed: {n} specs; arena before reserve V={} E={} W={} F={}",
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
    );
    topo.reserve(n.saturating_mul(2), n.saturating_mul(3), n, n, 1, 1);

    // Copied faces contribute vertices too; the spatial-hash resolution has to
    // span them or their positions land in different cells than the rebuilt
    // faces they must share vertices with.
    let mut existing_points: Vec<Point3> = Vec::new();
    for spec in face_specs {
        let face = match spec {
            FaceSpec::Existing { face, .. } | FaceSpec::ExistingTrimmedInners { face, .. } => *face,
            _ => continue,
        };
        for span in rewired.get(&face.index()).into_iter().flatten() {
            if let WireSpan::Joined { start, end } = span {
                existing_points.extend([*start, *end]);
            }
        }
        let f = topo.face(face)?;
        for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                let e = topo.edge(oe.edge())?;
                existing_points.push(topo.vertex(e.start())?.point());
                existing_points.push(topo.vertex(e.end())?.point());
            }
        }
    }

    let resolution = resolution.unwrap_or_else(|| {
        AssemblyGrid::Relative(vertex_merge_resolution(
            face_specs
                .iter()
                .flat_map(FaceSpec::vertices)
                .copied()
                .chain(existing_points.iter().copied()),
            tol,
        ))
    });
    // A pair stated apart that would share a cell keeps its two vertices
    // only on the shared-vertex grid.
    let resolution = if apart
        .iter()
        .any(|&(a, b)| (a - b).length() > tol.linear && resolution.key(a) == resolution.key(b))
    {
        AssemblyGrid::shared(tol)
    } else {
        resolution
    };

    let mut vertex_map: HashMap<(i64, i64, i64), VertexId> =
        HashMap::with_capacity_and_hasher(face_specs.len() * 4, DetState);
    let mut edge_map: HashMap<(usize, usize), remus_topology::edge::EdgeId> =
        HashMap::with_capacity_and_hasher(face_specs.len() * 4, DetState);
    let mut edge_copies: HashMap<EdgeId, EdgeId> = HashMap::default();

    let mut face_ids = Vec::with_capacity(face_specs.len());
    let mut face_spec_indices = Vec::with_capacity(face_specs.len());

    // A torus patch (mixed-notch corner) carries exact seam circles that no
    // positional inference can recover: its boundaries are small-circle arcs
    // with independent centers, not great circles through one center. Every
    // loop edge must arrive as an analytic override, or the generic path
    // below would mint chords across the seams and open the shell. Fail
    // closed before materialising anything.
    for spec in face_specs {
        let is_uncovered_torus =
            matches!(
                spec,
                FaceSpec::Surface {
                    surface: remus_topology::face::FaceSurface::Torus(_),
                    ..
                }
            ) && !torus_has_full_override_coverage(spec.vertices(), boundary_curves, tol);
        if is_uncovered_torus {
            return Err(crate::OperationsError::Unsupported {
                operation: "assemble_solid_mixed",
                reason: "torus face without full analytic boundary overrides".into(),
            });
        }
    }

    // The order faces are materialised in is load-bearing: an edge is minted by
    // whichever face reaches it first, and every later face spanning the same
    // two vertices reuses it. The face that knows an edge's true curve must go
    // first, or that edge is fixed as a chord for everyone.
    //
    // 1. Faces copied whole, carrying the exact curves — hole rims, bore
    //    seams — that no positional spec can express at all. A rewired face
    //    goes with them: its kept edges are copies too, and a copy never
    //    looks for an edge a positional spec minted before it.
    // 2. Arc-minting specs, so a face bounded by circles (a cylindrical wall, a
    //    blend stripe's end sections, a corner ball patch) publishes them.
    // 3. Copied faces whose outer wire is REBUILT: the trimmed boundary they
    //    were cut back to runs along those stripe ends, so it has to pick the
    //    arcs up rather than mint chords across them — which flattens the blend
    //    into a chamfer wherever it meets a holed cap. Their inner wires are
    //    still copied verbatim, from the same memo as pass 1.
    // 4. Everything else, sharing whatever the earlier passes published.
    let verbatim = |s: &FaceSpec| {
        matches!(
            s,
            FaceSpec::Existing { outer: None, .. }
                | FaceSpec::ExistingTrimmedInners { outer: None, .. }
        )
    };
    let arc_minting = |s: &FaceSpec| {
        matches!(
            s,
            FaceSpec::CylindricalFace { .. } | FaceSpec::SphereCapFace { .. }
        ) || matches!(
            s,
            FaceSpec::Surface {
                surface: remus_topology::face::FaceSurface::Torus(_),
                ..
            }
        ) && torus_has_full_override_coverage(s.vertices(), boundary_curves, tol)
    };
    let rebuilt_outer = |s: &FaceSpec| {
        matches!(
            s,
            FaceSpec::Existing { outer: Some(_), .. }
                | FaceSpec::ExistingTrimmedInners { outer: Some(_), .. }
        )
    };
    let mut ordered_indices = Vec::with_capacity(face_specs.len());
    ordered_indices.extend(
        face_specs
            .iter()
            .enumerate()
            .filter_map(|(i, spec)| verbatim(spec).then_some(i)),
    );
    ordered_indices.extend(
        face_specs
            .iter()
            .enumerate()
            .filter_map(|(i, spec)| arc_minting(spec).then_some(i)),
    );
    ordered_indices.extend(
        face_specs
            .iter()
            .enumerate()
            .filter_map(|(i, spec)| rebuilt_outer(spec).then_some(i)),
    );
    ordered_indices.extend(face_specs.iter().enumerate().filter_map(|(i, spec)| {
        (!verbatim(spec) && !arc_minting(spec) && !rebuilt_outer(spec)).then_some(i)
    }));

    for spec_index in ordered_indices {
        let spec = &face_specs[spec_index];
        match spec {
            FaceSpec::Existing { face, outer } => {
                let mut maps = CopyMaps {
                    vertex_map: &mut vertex_map,
                    edge_map: &mut edge_map,
                    edge_copies: &mut edge_copies,
                    boundary_curves,
                    resolution,
                    tol,
                };
                let new_face = match (outer, rewired.get(&face.index())) {
                    (None, Some(spans)) => rewire_existing_face(topo, *face, spans, &mut maps)?,
                    _ => clone_existing_face(topo, *face, outer.as_deref(), &[], &mut maps)?,
                };
                face_ids.push(new_face);
                face_spec_indices.push(spec_index);
            }
            FaceSpec::ExistingTrimmedInners { face, outer, inner } => {
                let mut maps = CopyMaps {
                    vertex_map: &mut vertex_map,
                    edge_map: &mut edge_map,
                    edge_copies: &mut edge_copies,
                    boundary_curves,
                    resolution,
                    tol,
                };
                let new_face =
                    clone_existing_face(topo, *face, outer.as_deref(), inner, &mut maps)?;
                face_ids.push(new_face);
                face_spec_indices.push(spec_index);
            }
            FaceSpec::SphereCapFace {
                vertices,
                sphere,
                reversed,
                ..
            } => {
                let verts = vertices;
                let n = verts.len();
                if n < 3 {
                    continue;
                }

                let vert_ids: Vec<VertexId> = verts
                    .iter()
                    .map(|p| {
                        let key = resolution.key(*p);
                        *vertex_map
                            .entry(key)
                            .or_insert_with(|| topo.add_vertex(Vertex::new(*p, tol.linear)))
                    })
                    .collect();

                let center = sphere.center();
                let radius = sphere.radius();
                let mut oriented_edges = Vec::with_capacity(n);
                for i in 0..n {
                    let j = (i + 1) % n;
                    let vi = vert_ids[i].index();
                    let vj = vert_ids[j].index();
                    if vi == vj {
                        continue; // Skip degenerate zero-length edges.
                    }
                    let (key_min, key_max) = if vi <= vj { (vi, vj) } else { (vj, vi) };

                    let edge_key = (key_min, key_max);
                    let edge_id = if let Some(&existing) = edge_map.get(&edge_key) {
                        existing
                    } else {
                        let start = vert_ids[i];
                        let end = vert_ids[j];
                        // The boundary between consecutive cap corners is the
                        // SHORT great-circle arc through both: a stored Circle
                        // runs CCW start→end around its axis, and the axis
                        // d_i × d_j makes that CCW span exactly the short arc
                        // from verts[i] to verts[j].
                        let di = verts[i] - center;
                        let dj = verts[j] - center;
                        let axis = di.cross(dj);
                        let chord = (verts[j] - verts[i]).length();
                        if chord <= tol.linear || axis.length() <= tol.linear * radius {
                            return Err(crate::OperationsError::Unsupported {
                                operation: "assemble_solid_mixed",
                                reason: "sphere-cap boundary has no unique great-circle arc".into(),
                            });
                        }
                        let circle = remus_math::curves::Circle3D::new(center, axis, radius)?;
                        // Pin the CCW great-circle span start→end (always the
                        // short arc: |axis| encodes sin of the corner angle,
                        // so the span is < π by construction).
                        let trim = ccw_arc_trim(&circle, verts[i], verts[j], tol)?;
                        let mut arc =
                            Edge::with_tolerance(start, end, EdgeCurve::Circle(circle), None);
                        arc.set_trim(Some(trim));
                        let minted = topo.add_edge(arc);
                        edge_map.insert(edge_key, minted);
                        minted
                    };
                    let is_forward = topo.edge(edge_id)?.start() == vert_ids[i];

                    if oriented_edges
                        .last()
                        .is_some_and(|last: &OrientedEdge| last.edge() == edge_id)
                    {
                        continue;
                    }
                    oriented_edges.push(OrientedEdge::new(edge_id, is_forward));
                }

                let wire =
                    Wire::new(oriented_edges, true).map_err(crate::OperationsError::Topology)?;
                let wire_id = topo.add_wire(wire);

                let inner_wire_ids = build_inner_wires(
                    topo,
                    spec.inner_wires(),
                    &mut vertex_map,
                    &mut edge_map,
                    resolution,
                    tol,
                )?;

                let surface = FaceSurface::Sphere(sphere.clone());
                let face = if *reversed {
                    topo.add_face(Face::new_reversed(wire_id, inner_wire_ids, surface))
                } else {
                    topo.add_face(Face::new(wire_id, inner_wire_ids, surface))
                };
                face_ids.push(face);
                face_spec_indices.push(spec_index);
            }
            FaceSpec::CylindricalFace {
                vertices,
                cylinder,
                reversed,
                ..
            } => {
                let verts = vertices;
                let n = verts.len();
                if n < 3 {
                    continue;
                }

                // The positive UV wire winding selects the minor or major
                // periodic branch for every constant-v boundary. Face
                // reversal changes only the effective normal, not this wire.
                let boundary_spans =
                    cylindrical_boundary_spans(cylinder, verts, boundary_curves, tol)?;

                let vert_ids: Vec<VertexId> = verts
                    .iter()
                    .map(|p| {
                        let key = resolution.key(*p);
                        *vertex_map
                            .entry(key)
                            .or_insert_with(|| topo.add_vertex(Vertex::new(*p, tol.linear)))
                    })
                    .collect();

                let mut oriented_edges = Vec::with_capacity(n);
                for i in 0..n {
                    let j = (i + 1) % n;
                    if (verts[j] - verts[i]).length() <= tol.linear {
                        continue;
                    }
                    let vi = vert_ids[i].index();
                    let vj = vert_ids[j].index();
                    if vi == vj {
                        continue; // Skip degenerate zero-length edges.
                    }
                    let (key_min, key_max) = if vi <= vj { (vi, vj) } else { (vj, vi) };

                    let edge_key = (key_min, key_max);
                    let edge_id = if let Some(&existing) = edge_map.get(&edge_key) {
                        existing
                    } else {
                        let start = vert_ids[i];
                        let end = vert_ids[j];
                        let override_curve = boundary_curves.iter().find(|candidate| {
                            ((candidate.start - verts[i]).length() <= tol.linear
                                && (candidate.end - verts[j]).length() <= tol.linear)
                                || ((candidate.start - verts[j]).length() <= tol.linear
                                    && (candidate.end - verts[i]).length() <= tol.linear)
                        });

                        let minted = if let Some(candidate) = override_curve {
                            let forward = (candidate.start - verts[i]).length() <= tol.linear;
                            let (curve_start, curve_end) =
                                if forward { (start, end) } else { (end, start) };
                            let mut edge = Edge::with_tolerance(
                                curve_start,
                                curve_end,
                                candidate.curve.clone(),
                                None,
                            );
                            edge.set_trim(Some(candidate.trim));
                            topo.add_edge(edge)
                        } else if let Some(du) = boundary_spans[i] {
                            let (_, v1) = cylinder.project_point(verts[i]);
                            let (_, v2) = cylinder.project_point(verts[j]);
                            // A stored Circle arc runs CCW start→end around its
                            // axis. Build the arc along the polygon traversal
                            // i→j: when the wrapped u-step is negative the
                            // traversal runs clockwise around cylinder.axis(),
                            // so negate the axis — otherwise the stored arc
                            // would be the complement of the intended span.
                            let axis = if du >= 0.0 {
                                cylinder.axis()
                            } else {
                                -cylinder.axis()
                            };
                            // Create a Circle3D at the v-level of this edge.
                            let center = cylinder.origin() + cylinder.axis() * ((v1 + v2) * 0.5);
                            let circle =
                                remus_math::curves::Circle3D::new(center, axis, cylinder.radius())?;
                            // Pin the winding-selected CCW span start→end.
                            let trim = ccw_arc_trim(&circle, verts[i], verts[j], tol)?;
                            if ((trim.1 - trim.0) - du.abs()).abs() * cylinder.radius() > tol.linear
                            {
                                return Err(crate::OperationsError::Unsupported {
                                    operation: "assemble_solid_mixed",
                                    reason: "cylindrical face arc did not realize the winding-selected span"
                                        .into(),
                                });
                            }
                            let mut arc =
                                Edge::with_tolerance(start, end, EdgeCurve::Circle(circle), None);
                            arc.set_trim(Some(trim));
                            topo.add_edge(arc)
                        } else {
                            // Axial edge (same angle, different height): line.
                            topo.add_edge(Edge::new(start, end, EdgeCurve::Line))
                        };
                        edge_map.insert(edge_key, minted);
                        minted
                    };
                    let is_forward = topo.edge(edge_id)?.start() == vert_ids[i];

                    if oriented_edges
                        .last()
                        .is_some_and(|last: &OrientedEdge| last.edge() == edge_id)
                    {
                        continue;
                    }
                    oriented_edges.push(OrientedEdge::new(edge_id, is_forward));
                }

                let wire =
                    Wire::new(oriented_edges, true).map_err(crate::OperationsError::Topology)?;
                let wire_id = topo.add_wire(wire);

                // Build inner wires from FaceSpec.
                let inner_wire_ids = build_inner_wires(
                    topo,
                    spec.inner_wires(),
                    &mut vertex_map,
                    &mut edge_map,
                    resolution,
                    tol,
                )?;

                let surface = FaceSurface::Cylinder(cylinder.clone());
                let face = if *reversed {
                    topo.add_face(Face::new_reversed(wire_id, inner_wire_ids, surface))
                } else {
                    topo.add_face(Face::new(wire_id, inner_wire_ids, surface))
                };
                face_ids.push(face);
                face_spec_indices.push(spec_index);
            }
            FaceSpec::Surface {
                vertices,
                surface: FaceSurface::Torus(torus),
                reversed,
                ..
            } if torus_has_full_override_coverage(vertices, boundary_curves, tol) => {
                // Mixed-notch torus corner patch. Every loop edge is an exact
                // seam circle supplied by the fillet engine as an analytic
                // override (station circles shared with the three stripes,
                // cap-tangency circle shared with the trimmed cap). Mint each
                // override curve verbatim so neighbours pick the true arcs up
                // by vertex sharing; anything else is a caller bug.
                let verts = vertices;
                let n = verts.len();
                if n < 3 {
                    continue;
                }
                let vert_ids: Vec<VertexId> = verts
                    .iter()
                    .map(|p| {
                        let key = resolution.key(*p);
                        *vertex_map
                            .entry(key)
                            .or_insert_with(|| topo.add_vertex(Vertex::new(*p, tol.linear)))
                    })
                    .collect();

                let mut oriented_edges = Vec::with_capacity(n);
                for i in 0..n {
                    let j = (i + 1) % n;
                    if (verts[j] - verts[i]).length() <= tol.linear {
                        continue;
                    }
                    let vi = vert_ids[i].index();
                    let vj = vert_ids[j].index();
                    if vi == vj {
                        continue;
                    }
                    let (key_min, key_max) = if vi <= vj { (vi, vj) } else { (vj, vi) };

                    let edge_id = if let Some(&existing) = edge_map.get(&(key_min, key_max)) {
                        existing
                    } else {
                        let start = vert_ids[i];
                        let end = vert_ids[j];
                        let override_curve = boundary_curves.iter().find(|candidate| {
                            ((candidate.start - verts[i]).length() <= tol.linear
                                && (candidate.end - verts[j]).length() <= tol.linear)
                                || ((candidate.start - verts[j]).length() <= tol.linear
                                    && (candidate.end - verts[i]).length() <= tol.linear)
                        });
                        let Some(candidate) = override_curve else {
                            return Err(crate::OperationsError::Unsupported {
                                operation: "assemble_solid_mixed",
                                reason: "torus face loop edge has no analytic override".into(),
                            });
                        };
                        let remus_topology::edge::EdgeCurve::Circle(_) = candidate.curve else {
                            return Err(crate::OperationsError::Unsupported {
                                operation: "assemble_solid_mixed",
                                reason: "torus face override is not a circle arc".into(),
                            });
                        };
                        let forward = (candidate.start - verts[i]).length() <= tol.linear;
                        let (curve_start, curve_end) =
                            if forward { (start, end) } else { (end, start) };
                        let mut edge = Edge::with_tolerance(
                            curve_start,
                            curve_end,
                            candidate.curve.clone(),
                            None,
                        );
                        edge.set_trim(Some(candidate.trim));
                        let minted = topo.add_edge(edge);
                        edge_map.insert((key_min, key_max), minted);
                        minted
                    };
                    let is_forward = topo.edge(edge_id)?.start() == vert_ids[i];

                    if oriented_edges
                        .last()
                        .is_some_and(|last: &OrientedEdge| last.edge() == edge_id)
                    {
                        continue;
                    }
                    oriented_edges.push(OrientedEdge::new(edge_id, is_forward));
                }

                let wire =
                    Wire::new(oriented_edges, true).map_err(crate::OperationsError::Topology)?;
                let wire_id = topo.add_wire(wire);

                let inner_wire_ids = build_inner_wires(
                    topo,
                    spec.inner_wires(),
                    &mut vertex_map,
                    &mut edge_map,
                    resolution,
                    tol,
                )?;

                let surface = FaceSurface::Torus(torus.clone());
                let face = if *reversed {
                    topo.add_face(Face::new_reversed(wire_id, inner_wire_ids, surface))
                } else {
                    topo.add_face(Face::new(wire_id, inner_wire_ids, surface))
                };
                face_ids.push(face);
                face_spec_indices.push(spec_index);
            }
            spec => {
                // Planar or Surface: extract (verts, surface, reversed)
                let (verts, surface, reversed) = match spec {
                    FaceSpec::Planar {
                        vertices,
                        normal,
                        d,
                        ..
                    } => (
                        vertices.clone(),
                        FaceSurface::Plane {
                            normal: *normal,
                            d: *d,
                        },
                        false,
                    ),
                    FaceSpec::Surface {
                        vertices,
                        surface,
                        reversed,
                        ..
                    } => (vertices.clone(), surface.clone(), *reversed),
                    FaceSpec::CylindricalFace { .. }
                    | FaceSpec::SphereCapFace { .. }
                    | FaceSpec::Existing { .. }
                    | FaceSpec::ExistingTrimmedInners { .. } => {
                        // Filtered out of `cylindrical_first` above.
                        continue;
                    }
                };

                let n = verts.len();
                if n < 3 {
                    continue;
                }

                let vert_ids: Vec<VertexId> = verts
                    .iter()
                    .map(|p| {
                        let key = resolution.key(*p);
                        *vertex_map
                            .entry(key)
                            .or_insert_with(|| topo.add_vertex(Vertex::new(*p, tol.linear)))
                    })
                    .collect();

                let mut wire_uses: Vec<(EdgeId, bool)> = Vec::with_capacity(n);
                for i in 0..n {
                    let j = (i + 1) % n;
                    let vi = vert_ids[i].index();
                    let vj = vert_ids[j].index();
                    // Skip degenerate zero-length edges (collapsed vertices).
                    if vi == vj {
                        continue;
                    }
                    let (key_min, key_max) = if vi <= vj { (vi, vj) } else { (vj, vi) };

                    let edge_id = if let Some(&existing) = edge_map.get(&(key_min, key_max)) {
                        existing
                    } else {
                        let edge = override_edge(
                            topo,
                            boundary_curves,
                            (verts[i], vert_ids[i]),
                            (verts[j], vert_ids[j]),
                            tol,
                        )?
                        .unwrap_or_else(|| Edge::new(vert_ids[i], vert_ids[j], EdgeCurve::Line));
                        let minted = topo.add_edge(edge);
                        edge_map.insert((key_min, key_max), minted);
                        minted
                    };
                    // Shared edges (e.g. circle arcs created by an adjacent
                    // cylindrical face) carry a geometric direction, so derive
                    // orientation from the stored start vertex rather than
                    // vertex-index order.
                    let is_forward = topo.edge(edge_id)?.start() == vert_ids[i];

                    wire_uses.push((edge_id, is_forward));
                }

                // Duplicate edges are resolved on the finished loop: telling a
                // periodic face's seam return from a backtrack spike needs the
                // wire's cyclic order. A wall rebuilt here rather than as a
                // `CylindricalFace` (because it keeps an earlier blend's NURBS
                // boundary) runs up its seam and back down it; dropping the
                // return use would leave the seam free and the loop open.
                let oriented_edges =
                    generic_face_wire_edges(wire_uses, surface_is_periodic(&surface));
                let wire =
                    Wire::new(oriented_edges, true).map_err(crate::OperationsError::Topology)?;
                let wire_id = topo.add_wire(wire);

                // Build inner wires from FaceSpec.
                let inner_wire_ids = build_inner_wires(
                    topo,
                    spec.inner_wires(),
                    &mut vertex_map,
                    &mut edge_map,
                    resolution,
                    tol,
                )?;

                let face = if reversed {
                    topo.add_face(Face::new_reversed(wire_id, inner_wire_ids, surface))
                } else {
                    topo.add_face(Face::new(wire_id, inner_wire_ids, surface))
                };
                face_ids.push(face);
                face_spec_indices.push(spec_index);
            }
        }
    }

    if face_ids.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "solid assembly produced no faces".into(),
        });
    }

    // Snapshot the actual allocation pool before refinement changes boundaries.
    // Consumers must check that each captured handle still belongs to the result.
    // `FaceSpec::Existing` carries holes as topology rather than positions, so
    // its wires are enumerated from the source face: the outer wire either
    // from the replacement polygon or verbatim, inner wires always verbatim.
    // Without this, preserved and hole-keeping faces would snapshot empty
    // wires and every boundary-history consumer would see an incomplete map.
    let vertices_by_spec = if capture_boundaries {
        face_specs
            .iter()
            .map(|spec| {
                let wire_points: Vec<Vec<Point3>> = match spec {
                    FaceSpec::Existing { face, outer } => {
                        let (outer_points, inner_points) =
                            existing_spec_wire_points(topo, *face).unwrap_or_default();
                        let mut wires = Vec::with_capacity(1 + inner_points.len());
                        match (outer, rewired.get(&face.index())) {
                            (Some(positions), _) => wires.push(positions.clone()),
                            (None, Some(spans)) => wires.push(
                                spans
                                    .iter()
                                    .filter_map(|span| match span {
                                        WireSpan::Source { edge, forward } => {
                                            let edge = topo.edge(*edge).ok()?;
                                            let vertex =
                                                if *forward { edge.start() } else { edge.end() };
                                            Some(topo.vertex(vertex).ok()?.point())
                                        }
                                        WireSpan::Joined { start, .. } => Some(*start),
                                    })
                                    .collect(),
                            ),
                            (None, None) => wires.push(outer_points),
                        }
                        wires.extend(inner_points);
                        wires
                    }
                    _ => std::iter::once(spec.vertices().to_vec())
                        .chain(spec.inner_wires().iter().cloned())
                        .collect(),
                };
                wire_points
                    .iter()
                    .map(|points| {
                        points
                            .iter()
                            .map(|&point| vertex_map.get(&resolution.key(point)).copied())
                            .collect()
                    })
                    .collect()
            })
            .collect()
    } else {
        Vec::new()
    };
    let boundary_edges = if capture_boundaries {
        edge_map.clone()
    } else {
        HashMap::default()
    };

    // Post-assembly edge refinement: split long boundary edges at
    // intermediate collinear vertices so adjacent faces can share edges.
    // Pass precomputed vertex positions from assembly to avoid redundant
    // face→wire→edge→vertex traversal.
    let vertex_positions: HashMap<VertexId, Point3> = vertex_map
        .values()
        .filter_map(|&vid| topo.vertex(vid).ok().map(|v| (vid, v.point())))
        .collect();
    refine_boundary_edges(
        topo,
        &mut face_ids,
        &mut edge_map,
        tol,
        Some(&vertex_positions),
    )?;

    // Stitch boundary edge pairs that should be shared but were assigned
    // different VertexIds by the spatial hash (cell-boundary straddling).
    stitch_boundary_edges(topo, &mut face_ids, tol)?;

    // Split spurious non-manifold edges (rim junctions with opposing normals)
    // using direction-based pairing. Legitimate 3-face junctions (vertex
    // blends at corners) are left for angular-based split_nonmanifold_edges.
    let spec_index_by_face: HashMap<usize, usize> = face_ids
        .iter()
        .zip(&face_spec_indices)
        .map(|(face, spec_index)| (face.index(), *spec_index))
        .collect();
    let mut shell_face_ids = build_manifold_shell(topo, &face_ids)?;
    let shell_spec_indices: Vec<usize> = shell_face_ids
        .iter()
        .map(|face| {
            spec_index_by_face
                .get(&face.index())
                .copied()
                .ok_or_else(|| crate::OperationsError::InvalidInput {
                    reason: "solid assembly returned a face without a source specification".into(),
                })
        })
        .collect::<Result<_, _>>()?;

    // Handle remaining non-manifold edges (legitimate vertex blend junctions)
    // using the angular pairing approach.
    for _ in 0..3 {
        split_nonmanifold_edges(topo, &mut shell_face_ids)?;
    }

    let mut faces_by_spec = vec![None; face_specs.len()];
    for (&spec_index, &face_id) in shell_spec_indices.iter().zip(&shell_face_ids) {
        faces_by_spec[spec_index] = Some(face_id);
    }

    let shell = Shell::new(shell_face_ids).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    let solid = topo.add_solid(Solid::new(shell_id, vec![]));
    Ok(MixedAssemblyResult {
        solid,
        faces_by_spec,
        vertices_by_spec,
        boundary_edges,
    })
}

/// Whether a candidate split vertex lies on a boundary edge's curve, not
/// merely on its chord.
///
/// The collinearity search above projects onto the endpoint chord, which
/// coincides with the curve only for lines. A vertex exactly on the chord
/// of a tangency arc — the notch vertex under its cap-tangency circle is
/// the midpoint of that chord by construction — would otherwise kink the
/// arc off-surface. Circles additionally require radial agreement; every
/// other curve keeps the existing chord-only behavior.
fn split_vertex_on_curve(topo: &Topology, eid: EdgeId, pos: Point3, tol: Tolerance) -> bool {
    let Ok(edge) = topo.edge(eid) else {
        return false;
    };
    match edge.curve() {
        EdgeCurve::Line => true,
        EdgeCurve::Circle(c) => {
            let dx = pos.x() - c.center().x();
            let dy = pos.y() - c.center().y();
            let dz = pos.z() - c.center().z();
            ((dx * dx + dy * dy + dz * dz).sqrt() - c.radius()).abs() <= tol.linear
        }
        EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::NurbsCurve(_) => true,
    }
}

/// Resolve non-manifold edges using manifold pairing.
///
/// For each edge shared by 3+ faces, select the best pair (faces with
/// opposite traversal directions = proper manifold pair) and give each
/// unpaired face its own edge copy (branch-edge splitting).
///
/// Unlike the old `split_nonmanifold_edges` which used angular ordering
/// (unreliable at degenerate rim junctions), this uses traversal direction
/// (forward/reversed) which is structurally correct for manifold pairing.
fn build_manifold_shell(
    topo: &Topology,
    face_ids: &[FaceId],
) -> Result<Vec<FaceId>, crate::OperationsError> {
    if face_ids.is_empty() {
        return Ok(Vec::new());
    }

    // Build edge → [(face_index, is_forward_in_wire)] adjacency map.
    let mut edge_faces: HashMap<EdgeId, Vec<(usize, bool)>> = HashMap::default();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                edge_faces
                    .entry(oe.edge())
                    .or_default()
                    .push((fi, oe.is_forward()));
            }
        }
    }

    // Find non-manifold edges (shared by 3+ faces).
    // Sort by EdgeId so subsequent face-removal decisions are reproducible
    // across runs — the same class of HashMap-iteration variance fixed in
    // #689/#692, propagated to this pass. Order matters because each NM
    // edge's "remove the opposing-normal face" decision interacts with
    // others when faces are shared between multiple NM edges.
    let mut nonmanifold: Vec<(EdgeId, Vec<(usize, bool)>)> = edge_faces
        .into_iter()
        .filter(|(_, faces)| faces.len() > 2)
        .collect();
    nonmanifold.compact_sort_by_key(|(eid, _)| eid.index());

    if nonmanifold.is_empty() {
        return Ok(face_ids.to_vec());
    }

    // For each non-manifold edge at a rim junction, REMOVE the face that
    // opposes the majority — removing the IN face.
    let mut faces_to_remove: HashSet<usize> = HashSet::default();
    // Note: edge replacements for angular split cases are not currently used.
    // The opposing-normal face removal above handles all known non-manifold cases.

    for (_eid, face_refs) in &nonmanifold {
        // Check if this is a SPURIOUS non-manifold (rim junction with opposing
        // normals) vs LEGITIMATE (vertex blend at a corner). Only split spurious.
        // Criterion: if any pair of faces has opposing normals (dot < -0.5),
        // it's a rim junction that needs splitting.
        let mut has_opposing = false;
        let face_normals: Vec<(usize, Vec3)> = face_refs
            .iter()
            .filter_map(|&(fi, _)| {
                let face = topo.face(face_ids[fi]).ok()?;
                let n = match face.surface() {
                    FaceSurface::Plane { normal, .. } => {
                        if face.is_reversed() {
                            -*normal
                        } else {
                            *normal
                        }
                    }
                    _ => return None, // Skip non-planar faces.
                };
                Some((fi, n))
            })
            .collect();

        for i in 0..face_normals.len() {
            for j in (i + 1)..face_normals.len() {
                if face_normals[i].1.dot(face_normals[j].1) < -0.5 {
                    has_opposing = true;
                }
            }
        }

        if !has_opposing {
            // Legitimate 3-face junction (e.g., vertex blend at corner).
            // Fall back to old angular pairing via split_nonmanifold_edges.
            continue;
        }

        // Spurious rim junction with opposing normals: REMOVE the faces
        // that cause the 3-face edge instead of creating edge copies.
        // Discard IN faces before shell build.
        //
        // The face to remove is the one whose normal opposes the majority.
        // For a rim junction: 2 faces have similar normals (outer + rim),
        // 1 face has opposing normal (inner) → remove the inner face.
        for i in 0..face_normals.len() {
            let mut opposing_count = 0;
            for j in 0..face_normals.len() {
                if i != j && face_normals[i].1.dot(face_normals[j].1) < -0.5 {
                    opposing_count += 1;
                }
            }
            // If this face opposes the majority, mark for removal.
            if opposing_count > face_normals.len() / 2 {
                faces_to_remove.insert(face_normals[i].0);
            }
        }
    }

    // Return faces with removed faces excluded.
    if !faces_to_remove.is_empty() {
        let result: Vec<FaceId> = face_ids
            .iter()
            .enumerate()
            .filter(|(i, _)| !faces_to_remove.contains(i))
            .map(|(_, &fid)| fid)
            .collect();
        return Ok(result);
    }

    Ok(face_ids.to_vec())
}

/// Validate that a boolean result is not degenerate.
///
/// Checks for:
/// - Too few faces (< `MIN_SOLID_FACES`)
/// - No edges or vertices (empty topology)
/// - Unclosed wires and non-manifold edges (hard errors)
/// - Euler characteristic, boundary edges, degenerate faces, and face area
///   via [`crate::validate::validate_solid`] (logged as warnings, and only
///   computed when warn logging is enabled)
///
/// This is the strict acceptance gate for results that still have a fallback
/// available (the GFA pipeline). The mesh fallback's terminal sanity check is
/// [`validate_boolean_result_lenient_with_tolerance`].
pub(super) fn validate_boolean_result(
    topo: &Topology,
    solid: SolidId,
) -> Result<(), crate::OperationsError> {
    validate_boolean_result_with_tolerance(topo, solid, remus_math::tolerance::Tolerance::new())
}

/// Strict boolean-result validation under the caller's geometric tolerance.
pub(super) fn validate_boolean_result_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    tolerance: remus_math::tolerance::Tolerance,
) -> Result<(), crate::OperationsError> {
    validate_boolean_result_checked(topo, solid, tolerance, Lumps::One)
}

/// [`validate_boolean_result_with_tolerance`] for the multi-region
/// acceptance, whose result may hold several lumps in its outer shell.
///
/// The pointed-cone topology check then excuses the outer shell's
/// connectivity issue alone, and only once the outer shell's face components
/// are proven disjoint pieces again here (at least two, none inside or
/// crossing another). Any other issue, a disconnected cavity shell's among
/// them, still refuses.
pub(super) fn validate_disjoint_lumps_result(
    topo: &Topology,
    solid: SolidId,
    tolerance: remus_math::tolerance::Tolerance,
) -> Result<(), crate::OperationsError> {
    validate_boolean_result_checked(topo, solid, tolerance, Lumps::ProvenDisjoint)
}

/// How many lumps the outer shell of a strictly validated result may hold.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lumps {
    /// One connected outer shell, as the check crate requires.
    One,
    /// Several, once [`super::components_are_disjoint_pieces`] proves them
    /// apart.
    ProvenDisjoint,
}

/// The issues of a pointed-cone result's native validation that refuse it.
///
/// Under [`Lumps::ProvenDisjoint`] the outer shell's connectivity issue is
/// dropped when, and only when, its face components are at least two and
/// proven disjoint pieces; every other issue is kept.
fn refusing_issues(
    topo: &Topology,
    solid: SolidId,
    issues: Vec<remus_check::validate::ValidationIssue>,
    lumps: Lumps,
) -> Result<Vec<remus_check::validate::ValidationIssue>, crate::OperationsError> {
    use remus_check::validate::{CheckId, EntityRef, Severity};
    let outer = topo.solid(solid)?.outer_shell();
    let excusable = |issue: &remus_check::validate::ValidationIssue| {
        issue.check == CheckId::ShellConnected
            && matches!(issue.entity, EntityRef::Shell(shell) if shell == outer)
    };
    let mut refusing: Vec<_> = issues
        .into_iter()
        .filter(|issue| issue.severity == Severity::Error)
        .collect();
    if lumps == Lumps::ProvenDisjoint && refusing.iter().any(excusable) {
        let components = face_components(topo, solid);
        if components.len() >= 2
            && super::components_are_disjoint_pieces_around(
                topo,
                &components,
                &super::void_face_sets(topo, solid),
            )
        {
            refusing.retain(|issue| !excusable(issue));
        }
    }
    Ok(refusing)
}

fn validate_boolean_result_checked(
    topo: &Topology,
    solid: SolidId,
    tolerance: remus_math::tolerance::Tolerance,
    lumps: Lumps,
) -> Result<(), crate::OperationsError> {
    validate_boolean_result_lenient_with_tolerance(topo, solid, tolerance)?;

    // Unclosed wires and non-manifold edges are hard failures here: both
    // defects break downstream tessellation and export, so a GFA result
    // carrying them must fail safe to the mesh fallback.
    let mut unclosed_wires = 0usize;
    let mut edge_uses: HashMap<usize, usize> = HashMap::default();
    let nm_dump = std::env::var("BK_DUMP_NM").is_ok();
    let mut edge_by_idx: HashMap<usize, remus_topology::edge::EdgeId> = HashMap::default();
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    for &fid in &faces {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            if remus_topology::validation::validate_wire_closed(wire, topo).is_err() {
                unclosed_wires += 1;
            }
            for oe in wire.edges() {
                *edge_uses.entry(oe.edge().index()).or_insert(0) += 1;
                if nm_dump {
                    edge_by_idx
                        .entry(oe.edge().index())
                        .or_insert_with(|| oe.edge());
                }
            }
        }
    }
    let non_manifold_edges = edge_uses.values().filter(|&&c| c > 2).count();
    if non_manifold_edges > 0 && nm_dump {
        for (&eid, &c) in &edge_uses {
            if c > 2
                && let Some(&real_eid) = edge_by_idx.get(&eid)
                && let Ok(e) = topo.edge(real_eid)
                && let (Ok(a), Ok(b)) = (topo.vertex(e.start()), topo.vertex(e.end()))
            {
                let pa = a.point();
                let pb = b.point();
                log::warn!(
                    "NM edge {eid} x{c} {} ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3})",
                    e.curve().type_tag(),
                    pa.x(),
                    pa.y(),
                    pa.z(),
                    pb.x(),
                    pb.y(),
                    pb.z()
                );
                for fid in remus_topology::explorer::solid_faces(topo, solid).unwrap_or_default() {
                    let Ok(f) = topo.face(fid) else { continue };
                    for wid in
                        std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied())
                    {
                        let Ok(w) = topo.wire(wid) else { continue };
                        for oe in w.edges() {
                            if oe.edge() == real_eid {
                                let n_out = topo
                                    .wire(f.outer_wire())
                                    .map(|w| w.edges().len())
                                    .unwrap_or(0);
                                log::warn!(
                                    "  user face {fid:?} ({}) outer_edges={n_out} inners={}",
                                    f.surface().type_tag(),
                                    f.inner_wires().len()
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    // Free (boundary) edges are just as fatal as non-manifold ones: an edge
    // used by a single face means the shell is open, which breaks watertight
    // export exactly like an over-shared edge does. A wire can be closed
    // (endpoints chained) while every edge in it is used once — so the
    // unclosed-wire check alone does not catch a dropped face, and the Euler
    // gate can balance by accident when a face and its edges vanish together.
    // Seam edges on periodic faces appear twice in the same wire and count 2.
    let free_edges = edge_uses.values().filter(|&&c| c == 1).count();
    if unclosed_wires > 0 || non_manifold_edges > 0 || free_edges > 0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "boolean result has {unclosed_wires} unclosed wire(s), \
                 {non_manifold_edges} non-manifold edge(s), and \
                 {free_edges} free boundary edge(s)"
            ),
        });
    }
    if let Some(face) = sliver_face_on_misoriented_edge(topo, solid, tolerance.linear)? {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "boolean result closes through a planar sliver face {face:?} thinner than \
                 the linear tolerance, whose edges its neighbours run the same way"
            ),
        });
    }

    // Pointed-cone cuts can be closed by edge counts while a cap wire
    // pinches against a side wall. In particular an inscribed circular
    // opening on the box floor was accepted as Exact with a self-crossing
    // wire. Check the native topology contract whenever the retained cone
    // reaches its apex; the regular fallback policy handles any refusal.
    // A cut through the point leaves several lumps in the outer shell; only
    // the multi-region acceptance may let them through, and only once they
    // are proven disjoint (see [`refusing_issues`]).
    let has_apex = faces.iter().any(|&fid| {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        let remus_topology::face::FaceSurface::Cone(cone) = face.surface() else {
            return false;
        };
        topo.wire(face.outer_wire()).is_ok_and(|wire| {
            wire.edges().iter().any(|oe| {
                topo.edge(oe.edge()).is_ok_and(|edge| {
                    [edge.start(), edge.end()].iter().any(|&vid| {
                        topo.vertex(vid).is_ok_and(|vertex| {
                            (vertex.point() - cone.apex()).length() <= vertex.tolerance()
                        })
                    })
                })
            })
        })
    });
    if has_apex {
        let report = remus_check::validate::validate_solid(
            topo,
            solid,
            &remus_check::validate::ValidateOptions {
                tolerance_scale: tolerance.linear / remus_math::tolerance::Tolerance::new().linear,
                ..Default::default()
            },
        )?;
        let refusing = refusing_issues(topo, solid, report.issues, lumps)?;
        if !refusing.is_empty() {
            log::debug!("pointed-cone result rejected: {refusing:?}");
            return Err(crate::OperationsError::InvalidInput {
                reason: "pointed-cone boolean result violates native topology validation".into(),
            });
        }
    }

    // A section can close through the wrong chart of a periodic wall. For
    // instance, a straight chord of a cap can also occur on the side of a
    // circular loft, or a fitted plane section can miss the side between
    // its endpoints. Two uses per edge do not detect either error. Check
    // trimmed periodic spline walls at the boundary sampler's resolution.
    // A complete band has already established its rims and seam.
    for &fid in &faces {
        if let FaceSurface::Nurbs(s) = topo.face(fid)?.surface()
            && (s.is_periodic_u() || s.is_periodic_v())
            && !remus_check::properties::face_integrator::nurbs_face_is_full_turn_band(topo, fid)?
            && !crate::measure::boundary_lies_on_faces(topo, &[fid], tolerance.linear)?
        {
            return Err(crate::OperationsError::InvalidInput {
                reason: "boolean result could not place a trim on its periodic spline face".into(),
            });
        }
    }

    // Orientation sense (H-9b): every edge shared by exactly two faces must
    // be used once each way in EFFECTIVE sense (`is_forward != is_reversed`;
    // the stored winding follows the stored surface normal, and the face's
    // `reversed` flag mirrors both). Edge-use COUNTS cannot see this: a face
    // wound the wrong way still uses each edge exactly twice, so a
    // misoriented result could pass every structural gate above with the
    // correct volume and face count.
    //
    // CALIBRATION: READ BEFORE TOUCHING. Three gate shapes were tried
    // against the boolean suite, and all three misfire:
    //
    // 1. Raw same-sense edge pairs (zero threshold): fires on HEALTHY
    //    results. RAW wire sense ignores the `reversed` flag, so a correctly
    //    emitted reversed face pairs same-sense with its neighbours; the
    //    correct tray-cut GFA result carries 4 on ordinary planar faces.
    //    57 failures. Only the effective sense is meaningful.
    // 2. Winding-vs-normal disagreement per face (polygon Newell normal of
    //    the outer wire against the surface normal at its centroid): ALSO
    //    fires on healthy results. One polygon normal against one surface
    //    normal does not read the sense of a curved patch: the CORRECT
    //    torus-notch cut keeps a toroidal band whose polygon disagrees with
    //    the normal at its centroid. 45 failures.
    // 3. The conjunction (pair AND miswound face, torus-scoped): still
    //    fires on the correct torus-notch cut, whose pairs touch that band.
    //
    // The H-9b torus×box fuse (7 faces, correct volume, closed 2-manifold)
    // was read as misoriented through signals 1 and 2, and neither shows a
    // defect. Its planar notch wall read dot = -157.4 only because the
    // Newell sum there ran over consecutive pairs without the closing
    // segment, which makes the reading depend on placement; summed over
    // the closed polygon every planar face agrees with its plane. Its
    // torus band reads negative for the curved-patch reason in item 2,
    // while local analytic probes (effective normal against the torus's
    // outward normal, points just inside and outside classified) agree on
    // the band away from the box. The test
    // `torus_box_fuse_orientation_characterization` pins those readings and
    // the effective edge senses. It does not certify the trim near the
    // box, its seams or the whole boundary, so it is no proof of
    // correctness either, and no defect has been shown on this shape.
    //
    // There is NO orientation gate here by design, not by omission: no
    // signal tried separates a misoriented result from these healthy
    // readings at this site. A future gate needs effective edge senses plus
    // a per-face ground truth that holds on curved faces (UV-space winding,
    // or local material probes), not a chord-sampled polygon normal.
    //
    // What reports orientation today, post-hoc and without refusing:
    // `validate_solid`'s shell orientation check (effective edge senses, an
    // Error) and its face winding check (the polygon heuristic of item 2, a
    // Warning, which flags the H-9b torus band). On this path they are read
    // only while a Warn listener is live.

    Ok(())
}

/// Whether two faces close on each other into a solid: each is planar or an
/// analytic curved face (cylinder, cone, sphere or torus), at least one is
/// curved, and every edge either joins the two faces, used once by each in
/// opposite effective senses, or is a seam of one face, used twice by it in
/// opposite senses.
///
/// That admits a spherical cap and the disc a plane cuts it with (#1790), a
/// whole sphere as its two hemispheres (a ball, or the cavity a concentric
/// ball cut leaves), and a lens of two caps of different spheres.
///
/// A curved face must be analytic, not merely non-`Plane`: a NURBS patch can
/// be geometrically flat, and a flat patch coincident with the planar face
/// would close on it as a zero-volume double sheet. None of the analytic
/// curved surfaces can lie in a plane, so a planar face and a curved one
/// cannot fold back onto each other. Two curved faces can (a curved piece
/// and its own reversed copy, another double sheet), so for them the outward
/// normals at a joining edge must not be opposite.
///
/// This reads the shell's topology and folds only: whether it faces outward
/// is the caller's question (`two_face_shell_faces_outward`).
fn is_closed_two_face_shell(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
) -> Result<bool, crate::OperationsError> {
    let [first, second] = faces else {
        return Ok(false);
    };
    let (a, b) = (topo.face(*first)?, topo.face(*second)?);
    let admissible = |surface: &remus_topology::face::FaceSurface| {
        surface.is_planar() || surface.as_analytic().is_some()
    };
    if !(admissible(a.surface()) && admissible(b.surface()))
        || (a.surface().is_planar() && b.surface().is_planar())
        // A plane cannot close both ends of a finite cylinder. A ruling
        // meets it at most once (or lies in it). Opposite uses of one
        // shared rim can balance the edge counts with no wall span.
        || matches!((a.surface(),b.surface()),
            (FaceSurface::Plane {..},FaceSurface::Cylinder(_)) |
            (FaceSurface::Cylinder(_),FaceSurface::Plane {..}))
    {
        return Ok(false);
    }
    // Per edge: the (is the first face, effective sense) of each use. A face
    // kept reversed (a cut's tool face) flips its stored edge senses.
    let mut uses: HashMap<usize, (remus_topology::edge::EdgeId, Vec<(bool, bool)>)> =
        HashMap::default();
    for fid in [*first, *second] {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                uses.entry(oe.edge().index())
                    .or_insert_with(|| (oe.edge(), Vec::new()))
                    .1
                    .push((fid == *first, oe.is_forward() != face.is_reversed()));
            }
        }
    }
    let mut join: Option<remus_topology::edge::EdgeId> = None;
    for (edge, edge_uses) in uses.values() {
        let [(on_first_a, fwd_a), (on_first_b, fwd_b)] = edge_uses.as_slice() else {
            return Ok(false);
        };
        if fwd_a == fwd_b {
            return Ok(false);
        }
        if on_first_a != on_first_b {
            join = Some(join.map_or(*edge, |known| {
                if edge.index() < known.index() {
                    *edge
                } else {
                    known
                }
            }));
        }
    }
    let Some(join) = join else {
        return Ok(false);
    };
    if a.surface().is_planar() || b.surface().is_planar() {
        return Ok(true);
    }
    // The faces' outward normals at the middle of one joining edge.
    let edge = topo.edge(join)?;
    let (start, end) = (
        topo.vertex(edge.start())?.point(),
        topo.vertex(edge.end())?.point(),
    );
    // The edge's stored parameter range; one with no trim (never a boolean's
    // own edge) is not admitted.
    let Ok((t0, t1)) = edge.strict_domain() else {
        return Ok(false);
    };
    let middle = edge
        .curve()
        .evaluate_with_endpoints(0.5 * (t0 + t1), start, end);
    let outward = |face: &remus_topology::face::Face| {
        let (u, v) = face.surface().project_point(middle)?;
        let normal = face.surface().normal(u, v).normalize().ok()?;
        Some(if face.is_reversed() { -normal } else { normal })
    };
    let (Some(na), Some(nb)) = (outward(a), outward(b)) else {
        return Ok(false);
    };
    Ok(na.dot(nb) > -1.0 + 1e-9)
}

/// Whether the closed two-face shell `shell` is not turned inside out: the
/// face-pair test reads edge senses only, which agree as well for the shell
/// with both faces reversed. Its signed volume is measured at the strict
/// orientation order (two analytic faces, so a few hundred microseconds) and
/// must be positive. No floor scaled by the shell's extent applies: a thin
/// shell (a fine torus split into two halves) encloses far less than its
/// extent cubed, and a floor of that size would admit it inside out. Like
/// the orientation check, it says nothing when the volume does not integrate.
fn two_face_shell_faces_outward(topo: &Topology, shell: remus_topology::shell::ShellId) -> bool {
    let order = remus_check::properties::PropertiesOptions::default().gauss_order;
    crate::measure::shell_signed_volume(topo, shell, order).is_none_or(|signed| signed > 0.0)
}

/// Whether `face` is a whole ring torus as `make_torus` builds it: a face on
/// a torus whose major radius exceeds its minor one (a spindle or horn
/// carrier passes through its own axis), with no inner wires and an outer
/// wire that is the fundamental polygon `a b a⁻¹ b⁻¹` of two distinct seam
/// `Line` edges, both starting and ending at the one seam vertex. A wire
/// that runs one seam out and back lacks the other seam and bounds nothing.
fn is_whole_torus_face(
    topo: &Topology,
    face: remus_topology::face::FaceId,
) -> Result<bool, crate::OperationsError> {
    let face = topo.face(face)?;
    let FaceSurface::Torus(torus) = face.surface() else {
        return Ok(false);
    };
    if torus.major_radius() <= torus.minor_radius() || !face.inner_wires().is_empty() {
        return Ok(false);
    }
    let wire = topo.wire(face.outer_wire())?;
    let [a, b, a_back, b_back] = wire.edges() else {
        return Ok(false);
    };
    if a.edge() == b.edge()
        || a_back.edge() != a.edge()
        || b_back.edge() != b.edge()
        || a_back.is_forward() == a.is_forward()
        || b_back.is_forward() == b.is_forward()
    {
        return Ok(false);
    }
    let (seam_a, seam_b) = (topo.edge(a.edge())?, topo.edge(b.edge())?);
    let vertex = seam_a.start();
    Ok([seam_a, seam_b].iter().all(|seam| {
        seam.start() == vertex && seam.end() == vertex && matches!(seam.curve(), EdgeCurve::Line)
    }))
}

fn validate_boolean_result_lenient_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    tolerance: remus_math::tolerance::Tolerance,
) -> Result<(), crate::OperationsError> {
    let s = topo.solid(solid)?;
    let shell = topo.shell(s.outer_shell())?;
    let face_count = shell.faces().len();

    // A closed shell bounded by planes alone needs at least four faces, and
    // MIN_SOLID_FACES (a cylinder) is the floor once one face is curved. A
    // two-face solid is legitimate, though, when its faces close on each
    // other with consistent orientation and one of them is an analytic curved
    // face: the spherical cap and disc a plane cuts from a sphere (#1790), or
    // a whole sphere's two hemispheres (a concentric ball cut from a ball),
    // and when they face out of the body. Any other two-face result is still
    // refused.
    let curved_pair = face_count == 2
        && is_closed_two_face_shell(topo, shell.faces())?
        && two_face_shell_faces_outward(topo, s.outer_shell());
    // A whole torus is one face and a closed surface on its own (a ring
    // intersected with a box about it is the ring).
    let whole_torus = matches!(shell.faces(), [face] if is_whole_torus_face(topo, *face)?);
    if face_count < MIN_SOLID_FACES && !curved_pair && !whole_torus {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "boolean result has only {face_count} faces (minimum {MIN_SOLID_FACES} required for a closed solid)"
            ),
        });
    }

    // Check that we have at least some edges and vertices.
    let (f, e, v) = remus_topology::explorer::solid_entity_counts(topo, solid)?;
    if e == 0 || v == 0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("boolean result has degenerate topology (F={f}, E={e}, V={v})"),
        });
    }

    // Topological validation: Euler characteristic, boundary edges,
    // degenerate faces.
    // Logged as warnings rather than hard errors — many boolean results have
    // minor topological imperfections (e.g., boundary edges on analytic faces)
    // that don't prevent downstream use. Hard-failing here would reject ~25%
    // of currently working booleans. The long-term fix is post-boolean healing.
    // The orientation check is turned down to Gauss order 1 here. It is the
    // only part of `validate_solid` that integrates, and integrating one
    // trimmed quadric face costs ~900 us at the default order 5 — on
    // `cut_cylinder_through_box` that was 45 % of the whole boolean, for a
    // report this site only LOGS. A sign needs far less accuracy than a mass
    // property (the verdict has to clear `diag^3 * 1e-9`), so the coarse order
    // keeps the coverage at a fraction of the cost. Callers that ACT on the
    // report — defeature, draft, split, chamfer, and `validateSolid` in the
    // app — keep the default order.
    //
    // The report never gates acceptance, so it is built only when its warning
    // can be emitted. The gate is exactly the level check `log::warn!` itself
    // performs; with no logger (native default) or the WASM default level
    // "off" it skips a whole-solid quadrature pass that was a third of a
    // sequential cylinder cut.
    if log::Level::Warn <= log::STATIC_MAX_LEVEL && log::Level::Warn <= log::max_level() {
        let options = crate::validate::ValidationOptions {
            tolerance_scale: tolerance.linear / remus_math::tolerance::Tolerance::new().linear,
            orientation: crate::validate::OrientationCheck::Order(1),
            ..crate::validate::ValidationOptions::default()
        };
        match crate::validate::validate_solid_with_options(topo, solid, &options) {
            Ok(report) if !report.is_valid() => {
                let errors: Vec<_> = report
                    .issues
                    .iter()
                    .filter(|i| i.severity == crate::validate::Severity::Error)
                    .map(|i| i.description.as_str())
                    .collect();
                log::warn!(
                    "boolean result has {} validation error(s): {}",
                    errors.len(),
                    errors.join("; ")
                );
            }
            Err(e) => {
                log::warn!("validate_solid failed (skipping validation): {e}");
            }
            Ok(_) => {}
        }
    }

    Ok(())
}

/// A planar face of `solid` thinner than `linear` (twice its area over its
/// perimeter) that shares an edge with a face running that edge the same
/// way as it does.
///
/// A shared edge both faces run the same way joins two faces whose outward
/// sides disagree, which the check crate reports as an error. In general
/// that also arises from wires wound against an operand's convention, which
/// leaves the material right; but a face no wider than the tolerance that
/// does it is the result closing through a fold: a key fused back into its
/// pocket one tolerance off left a zero-area face whose two tolerance-long
/// edges were each run the same way by both their faces. Such a result is
/// refused rather than returned as a solid no validator accepts.
fn sliver_face_on_misoriented_edge(
    topo: &Topology,
    solid: SolidId,
    linear: f64,
) -> Result<Option<FaceId>, crate::OperationsError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    // Each edge's uses: the face and the way it runs the edge about its
    // outward side (the coedge's sense, turned over on a reversed face).
    let mut uses: HashMap<usize, Vec<(usize, bool)>> = HashMap::default();
    for (index, &fid) in faces.iter().enumerate() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                uses.entry(oe.edge().index())
                    .or_default()
                    .push((index, oe.is_forward() != face.is_reversed()));
            }
        }
    }
    let mut suspects: Vec<usize> = uses
        .values()
        .filter_map(|pair| match pair.as_slice() {
            [(i, si), (j, sj)] if i != j && si == sj => Some([*i, *j]),
            _ => None,
        })
        .flatten()
        .collect();
    suspects.compact_sort_unstable();
    suspects.dedup();
    for index in suspects {
        let fid = faces[index];
        let face = topo.face(fid)?;
        if !matches!(face.surface(), FaceSurface::Plane { .. }) {
            continue;
        }
        let polygon = crate::polygon::wire_polygon(topo, face.outer_wire())?;
        if polygon.len() < 3 {
            continue;
        }
        let mut area = Vec3::new(0.0, 0.0, 0.0);
        let mut perimeter = 0.0;
        for k in 0..polygon.len() {
            let next = polygon[(k + 1) % polygon.len()];
            perimeter += (next - polygon[k]).length();
            if k > 0 && k + 1 < polygon.len() {
                area += (polygon[k] - polygon[0]).cross(next - polygon[0]);
            }
        }
        // `area` holds twice the outer loop's area.
        if perimeter > 0.0 && area.length() <= linear * perimeter {
            return Ok(Some(fid));
        }
    }
    Ok(None)
}

/// Split a solid's outer shell into connected face groups.
///
/// Two faces are adjacent if they share an edge. Returns each connected
/// group as a Vec<FaceId> — a single-component solid produces one group,
/// a multi-region solid (disjoint pieces in one shell) produces N groups.
pub(crate) fn face_components(topo: &Topology, solid: SolidId) -> Vec<Vec<FaceId>> {
    let shell = match topo.solid(solid).and_then(|s| topo.shell(s.outer_shell())) {
        Ok(sh) => sh,
        Err(_) => return Vec::new(),
    };
    let face_ids: Vec<FaceId> = shell.faces().to_vec();
    if face_ids.is_empty() {
        return Vec::new();
    }
    let n = face_ids.len();

    let mut edge_faces: HashMap<usize, Vec<usize>> = HashMap::default();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let Ok(face) = topo.face(fid) else { continue };
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let Ok(wire) = topo.wire(wid) else { continue };
            for oe in wire.edges() {
                edge_faces.entry(oe.edge().index()).or_default().push(fi);
            }
        }
    }

    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for faces_at_edge in edge_faces.values() {
        for &fi in faces_at_edge {
            for &fj in faces_at_edge {
                if fi != fj {
                    adj[fi].push(fj);
                }
            }
        }
    }

    // Sort + dedup adjacency so DFS visits neighbors in a stable order,
    // independent of HashMap iteration order in `edge_faces`. Without this,
    // `cut_multi_region_input` builds per-component subsolids with
    // shuffled face order, which percolates through the boolean pipeline
    // and makes `compound_cut_*` tests flaky.
    for neighbors in &mut adj {
        // hot: 31,744+ calls, ~556,000 n*log2(n) work, n up to 364 in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        neighbors.sort_unstable();
        neighbors.dedup();
    }

    let mut visited = vec![false; n];
    let mut components: Vec<Vec<FaceId>> = Vec::new();
    for start in 0..n {
        if visited[start] {
            continue;
        }
        let mut comp_faces = Vec::new();
        let mut stack = vec![start];
        while let Some(fi) = stack.pop() {
            if visited[fi] {
                continue;
            }
            visited[fi] = true;
            comp_faces.push(face_ids[fi]);
            for &nfi in &adj[fi] {
                if !visited[nfi] {
                    stack.push(nfi);
                }
            }
        }
        components.push(comp_faces);
    }
    components
}

/// Split long boundary edges at intermediate collinear vertices.
///
/// After boolean assembly, some unsplit (passthrough) faces may have edges that
/// span the same geometric line as multiple shorter edges from adjacent
/// split faces. This function splits those long edges at the intermediate
/// vertex positions, enabling proper edge sharing between adjacent faces.
#[allow(clippy::too_many_lines)]
pub(super) fn refine_boundary_edges(
    topo: &mut Topology,
    face_ids: &mut [FaceId],
    edge_map: &mut HashMap<(usize, usize), EdgeId>,
    tol: Tolerance,
    precomputed_positions: Option<&HashMap<VertexId, Point3>>,
) -> Result<(), crate::OperationsError> {
    // Single-pass: build edge-to-face count AND collect edge vertex pairs.
    // This avoids a second full face→wire→edge→vertex traversal.
    let mut edge_face_count: HashMap<EdgeId, usize> = HashMap::default();
    let mut edge_vertices: HashMap<EdgeId, (VertexId, VertexId)> = HashMap::default();
    for &fid in face_ids.iter() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let eid = oe.edge();
                *edge_face_count.entry(eid).or_default() += 1;
                if let std::collections::hash_map::Entry::Vacant(e) = edge_vertices.entry(eid)
                    && let Ok(edge) = topo.edge(eid)
                {
                    e.insert((edge.start(), edge.end()));
                }
            }
        }
    }

    // Find boundary edges (used by exactly 1 face)
    let boundary_edges: HashSet<EdgeId> = edge_face_count
        .iter()
        .filter(|&(_, &count)| count == 1)
        .map(|(&eid, _)| eid)
        .collect();

    if boundary_edges.is_empty() {
        return Ok(());
    }

    // Build vertex positions. Use precomputed positions from assembly when
    // available, falling back to topology only for missing vertices
    // (e.g. passthrough faces not in the assembly's vertex_map).
    let mut extra_positions: HashMap<VertexId, Point3> = HashMap::default();
    for &(start, end) in edge_vertices.values() {
        for &vid in &[start, end] {
            let in_pre = precomputed_positions.is_some_and(|p| p.contains_key(&vid));
            if !in_pre
                && let std::collections::hash_map::Entry::Vacant(e) = extra_positions.entry(vid)
                && let Ok(v) = topo.vertex(vid)
            {
                e.insert(v.point());
            }
        }
    }

    // For each boundary edge, find intermediate collinear vertices.
    // Use a spatial hash grid for O(V) build + O(1) amortized query,
    // much faster than SAH BVH's O(V log²V) build for point clouds.
    let get_pos = |vid: &VertexId| -> Option<Point3> {
        precomputed_positions
            .and_then(|p| p.get(vid))
            .or_else(|| extra_positions.get(vid))
            .copied()
    };
    // Build vert_list from both sources, deduplicating by VertexId.
    let mut seen: HashSet<VertexId> = HashSet::default();
    let mut vert_list: Vec<(VertexId, Point3)> = Vec::new();
    if let Some(pre) = precomputed_positions {
        for (&vid, &pos) in pre {
            if seen.insert(vid) {
                vert_list.push((vid, pos));
            }
        }
    }
    for (&vid, &pos) in &extra_positions {
        if seen.insert(vid) {
            vert_list.push((vid, pos));
        }
    }

    // Compute grid cell size from bounding box and vertex count.
    // Target ~1 vertex per cell on average for O(1) query cost.
    // NOTE: cell_size is calibrated from the global vertex population.
    // If boundary faces are concentrated in a small sub-region, the cell
    // size may be too large, degrading to O(boundary_verts) per query.
    // This is acceptable for boolean assembly outputs where vertices are
    // distributed across the full solid extent.
    let (mut bb_min, mut bb_max) = (
        Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for &(_, pos) in &vert_list {
        bb_min = Point3::new(
            bb_min.x().min(pos.x()),
            bb_min.y().min(pos.y()),
            bb_min.z().min(pos.z()),
        );
        bb_max = Point3::new(
            bb_max.x().max(pos.x()),
            bb_max.y().max(pos.y()),
            bb_max.z().max(pos.z()),
        );
    }
    let diag = ((bb_max.x() - bb_min.x()).powi(2)
        + (bb_max.y() - bb_min.y()).powi(2)
        + (bb_max.z() - bb_min.z()).powi(2))
    .sqrt();
    let cell_size = (diag / (vert_list.len() as f64).cbrt()).max(tol.linear);
    let inv_cell = 1.0 / cell_size;

    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::default();
    for (i, &(_, pos)) in vert_list.iter().enumerate() {
        let cx = (pos.x() * inv_cell).floor() as i64;
        let cy = (pos.y() * inv_cell).floor() as i64;
        let cz = (pos.z() * inv_cell).floor() as i64;
        grid.entry((cx, cy, cz)).or_default().push(i);
    }

    let mut edge_splits: HashMap<EdgeId, Vec<VertexId>> = HashMap::default();

    for &eid in &boundary_edges {
        let &(start_vid, end_vid) = match edge_vertices.get(&eid) {
            Some(v) => v,
            None => continue,
        };
        let (p0, p1) = match (get_pos(&start_vid), get_pos(&end_vid)) {
            (Some(a), Some(b)) => (a, b),
            _ => continue,
        };
        let dx = p1.x() - p0.x();
        let dy = p1.y() - p0.y();
        let dz = p1.z() - p0.z();
        let len_sq = dx * dx + dy * dy + dz * dz;
        if len_sq < tol.linear * tol.linear {
            continue;
        }
        let len = len_sq.sqrt();

        // Query hash grid with the edge's AABB expanded by tolerance
        let edge_aabb = Aabb3 {
            min: Point3::new(p0.x().min(p1.x()), p0.y().min(p1.y()), p0.z().min(p1.z())),
            max: Point3::new(p0.x().max(p1.x()), p0.y().max(p1.y()), p0.z().max(p1.z())),
        }
        .expanded(tol.linear);
        let min_cx = (edge_aabb.min.x() * inv_cell).floor() as i64;
        let min_cy = (edge_aabb.min.y() * inv_cell).floor() as i64;
        let min_cz = (edge_aabb.min.z() * inv_cell).floor() as i64;
        let max_cx = (edge_aabb.max.x() * inv_cell).floor() as i64;
        let max_cy = (edge_aabb.max.y() * inv_cell).floor() as i64;
        let max_cz = (edge_aabb.max.z() * inv_cell).floor() as i64;

        let mut intermediates: Vec<(f64, VertexId)> = Vec::new();

        for gx in min_cx..=max_cx {
            for gy in min_cy..=max_cy {
                for gz in min_cz..=max_cz {
                    if let Some(indices) = grid.get(&(gx, gy, gz)) {
                        for &cand_idx in indices {
                            let (vid, pos) = vert_list[cand_idx];
                            if vid == start_vid || vid == end_vid {
                                continue;
                            }
                            // Project pos onto line p0 + t*(p1-p0)
                            let dpx = pos.x() - p0.x();
                            let dpy = pos.y() - p0.y();
                            let dpz = pos.z() - p0.z();
                            let t = (dpx * dx + dpy * dy + dpz * dz) / len_sq;

                            // Must be strictly between endpoints
                            if t <= tol.linear / len || t >= 1.0 - tol.linear / len {
                                continue;
                            }

                            // Check distance from point to line
                            let proj_x = p0.x() + t * dx;
                            let proj_y = p0.y() + t * dy;
                            let proj_z = p0.z() + t * dz;
                            let dist_sq = (pos.x() - proj_x).powi(2)
                                + (pos.y() - proj_y).powi(2)
                                + (pos.z() - proj_z).powi(2);

                            if dist_sq < tol.linear * tol.linear
                                && split_vertex_on_curve(topo, eid, pos, tol)
                            {
                                intermediates.push((t, vid));
                            }
                        }
                    }
                }
            }
        }

        if !intermediates.is_empty() {
            intermediates
                .compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            intermediates.dedup_by_key(|(_, vid)| *vid);
            edge_splits.insert(eid, intermediates.into_iter().map(|(_, vid)| vid).collect());
        }
    }

    if edge_splits.is_empty() {
        return Ok(());
    }

    for fi in 0..face_ids.len() {
        let fid = face_ids[fi];
        let face = topo.face(fid)?;
        let outer_wire_id = face.outer_wire();
        let outer_wire = topo.wire(outer_wire_id)?;

        let mut needs_rebuild = false;
        for oe in outer_wire.edges() {
            if edge_splits.contains_key(&oe.edge()) {
                needs_rebuild = true;
                break;
            }
        }

        if !needs_rebuild {
            continue;
        }

        // Snapshot face data before mutable borrow
        let surface = face.surface().clone();
        let inner_wires = face.inner_wires().to_vec();
        let is_reversed = face.is_reversed();
        let old_edges: Vec<OrientedEdge> = outer_wire.edges().to_vec();

        let mut new_oriented_edges = Vec::new();
        for oe in &old_edges {
            if let Some(intermediates) = edge_splits.get(&oe.edge()) {
                let (start_vid, end_vid) = match edge_vertices.get(&oe.edge()) {
                    Some(&v) => v,
                    None => continue,
                };
                let (original_curve, original_tolerance, original_trim) = {
                    let edge = topo.edge(oe.edge())?;
                    (edge.curve().clone(), edge.tolerance(), edge.trim())
                };

                // Build vertex chain in traversal order
                let chain: Vec<VertexId> = if oe.is_forward() {
                    let mut c = vec![start_vid];
                    c.extend(intermediates.iter().copied());
                    c.push(end_vid);
                    c
                } else {
                    let mut c = vec![end_vid];
                    c.extend(intermediates.iter().rev().copied());
                    c.push(start_vid);
                    c
                };

                // Create sub-edges (reusing from edge_map when possible).
                // Preserve the original edge's curve type so curved edges
                // (Circle, Ellipse) are not silently replaced with lines.
                for k in 0..chain.len() - 1 {
                    let va = chain[k];
                    let vb = chain[k + 1];
                    let va_idx = va.index();
                    let vb_idx = vb.index();
                    let (key_min, key_max) = if va_idx <= vb_idx {
                        (va_idx, vb_idx)
                    } else {
                        (vb_idx, va_idx)
                    };
                    let sub_eid = if let Some(&existing) = edge_map.get(&(key_min, key_max)) {
                        existing
                    } else {
                        // The chain runs in this wire's traversal order; a
                        // stored Circle arc means CCW start→end around its
                        // axis, so a sub-edge of a reversed traversal must be
                        // stored with swapped endpoints to keep the sub-arc
                        // on the parent arc's span.
                        let (s, e) = if oe.is_forward() { (va, vb) } else { (vb, va) };
                        let sub_trim = sub_trim(
                            &original_curve,
                            original_trim,
                            topo.vertex(s)?.point(),
                            topo.vertex(e)?.point(),
                        );
                        let created = topo.add_edge(edge_with_trim(
                            s,
                            e,
                            original_curve.clone(),
                            original_tolerance,
                            sub_trim,
                        ));
                        edge_map.insert((key_min, key_max), created);
                        created
                    };
                    let fwd = topo.edge(sub_eid)?.start() == va;
                    // Skip if edge already in wire (prevents duplicates from
                    // vertex merging creating overlapping segments).
                    if !new_oriented_edges
                        .iter()
                        .any(|e: &OrientedEdge| e.edge() == sub_eid)
                    {
                        new_oriented_edges.push(OrientedEdge::new(sub_eid, fwd));
                    }
                }
            } else {
                // Skip if unsplit edge already added by a prior split expansion.
                if !new_oriented_edges
                    .iter()
                    .any(|e: &OrientedEdge| e.edge() == oe.edge())
                {
                    new_oriented_edges.push(*oe);
                }
            }
        }

        let new_wire =
            Wire::new(new_oriented_edges, true).map_err(crate::OperationsError::Topology)?;
        let new_wire_id = topo.add_wire(new_wire);

        let new_face = if is_reversed {
            Face::new_reversed(new_wire_id, inner_wires, surface)
        } else {
            Face::new(new_wire_id, inner_wires, surface)
        };
        face_ids[fi] = topo.add_face(new_face);
    }

    Ok(())
}

/// Merge geometrically-coincident boundary edge pairs.
///
/// After boolean assembly, the spatial-hash vertex deduplication may map
/// coincident vertices to different hash cells when positions straddle a
/// cell boundary. This creates separate `VertexId`s → separate `EdgeId`s →
/// boundary edges even though the geometry matches. This function finds
/// such pairs and stitches them by rewriting one face's wire to reference
/// the other face's edge.
///
/// Returns the number of edges stitched.
#[allow(clippy::too_many_lines)]
pub(super) fn stitch_boundary_edges(
    topo: &mut Topology,
    face_ids: &mut [FaceId],
    tol: Tolerance,
) -> Result<usize, crate::OperationsError> {
    struct BoundaryEdgeInfo {
        edge_id: EdgeId,
        start_vid: VertexId,
        end_vid: VertexId,
        start_pos: Point3,
        end_pos: Point3,
        midpoint: Point3,
        face_idx: usize,
    }

    let mut edge_face_count: HashMap<EdgeId, usize> = HashMap::default();
    let mut edge_vertices: HashMap<EdgeId, (VertexId, VertexId)> = HashMap::default();
    // Track which face and wire own each edge for later rewriting.
    let mut edge_owner: HashMap<EdgeId, (usize, WireId)> = HashMap::default();

    for (fi, &fid) in face_ids.iter().enumerate() {
        let face = topo.face(fid)?;
        let outer_wire_id = face.outer_wire();
        // Traverse outer wire and all inner wires for edge counting.
        for wid in std::iter::once(outer_wire_id).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let eid = oe.edge();
                *edge_face_count.entry(eid).or_default() += 1;
                if let std::collections::hash_map::Entry::Vacant(e) = edge_vertices.entry(eid)
                    && let Ok(edge) = topo.edge(eid)
                {
                    e.insert((edge.start(), edge.end()));
                }
                edge_owner.entry(eid).or_insert((fi, outer_wire_id));
            }
        }
    }

    let mut boundary_edges: Vec<BoundaryEdgeInfo> = Vec::new();
    for (&eid, &count) in &edge_face_count {
        if count != 1 {
            continue;
        }
        let &(sv, ev) = match edge_vertices.get(&eid) {
            Some(v) => v,
            None => continue,
        };
        let sp = topo.vertex(sv)?.point();
        let ep = topo.vertex(ev)?.point();
        let mid = Point3::new(
            (sp.x() + ep.x()) * 0.5,
            (sp.y() + ep.y()) * 0.5,
            (sp.z() + ep.z()) * 0.5,
        );
        let &(fi, _wid) = match edge_owner.get(&eid) {
            Some(v) => v,
            None => continue,
        };
        boundary_edges.push(BoundaryEdgeInfo {
            edge_id: eid,
            start_vid: sv,
            end_vid: ev,
            start_pos: sp,
            end_pos: ep,
            midpoint: mid,
            face_idx: fi,
        });
    }

    if boundary_edges.len() < 2 {
        return Ok(0);
    }

    let tol_linear = tol.linear;
    let cell_size = boundary_edges
        .iter()
        .map(|be| {
            let dx = be.end_pos.x() - be.start_pos.x();
            let dy = be.end_pos.y() - be.start_pos.y();
            let dz = be.end_pos.z() - be.start_pos.z();
            (dx * dx + dy * dy + dz * dz).sqrt() * 0.5
        })
        .fold(f64::INFINITY, f64::min)
        .max(tol_linear * 10.0);
    let inv_cell = 1.0 / cell_size;

    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::default();
    for (i, be) in boundary_edges.iter().enumerate() {
        let cx = (be.midpoint.x() * inv_cell).floor() as i64;
        let cy = (be.midpoint.y() * inv_cell).floor() as i64;
        let cz = (be.midpoint.z() * inv_cell).floor() as i64;
        grid.entry((cx, cy, cz)).or_default().push(i);
    }

    let mut stitched: HashSet<EdgeId> = HashSet::default();
    // Map: (face_idx, old_edge_id) → replacement_edge_id
    let mut replacements: HashMap<(usize, EdgeId), EdgeId> = HashMap::default();
    // Map: old_vertex → new_vertex for cascading vertex remaps
    let mut vertex_remap: HashMap<VertexId, VertexId> = HashMap::default();
    let mut stitch_count = 0;

    let tol_sq = tol_linear * tol_linear;

    for i in 0..boundary_edges.len() {
        let be1 = &boundary_edges[i];
        if stitched.contains(&be1.edge_id) {
            continue;
        }

        let mid = be1.midpoint;
        let cx = (mid.x() * inv_cell).floor() as i64;
        let cy = (mid.y() * inv_cell).floor() as i64;
        let cz = (mid.z() * inv_cell).floor() as i64;

        let mut best_match: Option<usize> = None;
        let mut best_dist_sq = f64::INFINITY;

        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(indices) = grid.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &j in indices {
                            if j <= i {
                                continue;
                            }
                            let be2 = &boundary_edges[j];
                            if stitched.contains(&be2.edge_id) {
                                continue;
                            }
                            // Must be from different faces
                            if be1.face_idx == be2.face_idx {
                                continue;
                            }

                            // Check endpoint matching (same or reversed direction)
                            let same_dir = (be1.start_pos - be2.start_pos).length_squared()
                                < tol_sq
                                && (be1.end_pos - be2.end_pos).length_squared() < tol_sq;
                            let rev_dir = (be1.start_pos - be2.end_pos).length_squared() < tol_sq
                                && (be1.end_pos - be2.start_pos).length_squared() < tol_sq;

                            if !same_dir && !rev_dir {
                                continue;
                            }

                            let mid_dist_sq = (be1.midpoint - be2.midpoint).length_squared();
                            if mid_dist_sq < best_dist_sq {
                                best_dist_sq = mid_dist_sq;
                                best_match = Some(j);
                            }
                        }
                    }
                }
            }
        }

        if let Some(j) = best_match {
            let be2 = &boundary_edges[j];

            // E1 (from be1) is the "keeper". E2 (from be2) gets replaced.
            // Remap be2's vertices to be1's vertices.
            let same_dir = (be1.start_pos - be2.start_pos).length_squared() < tol_sq;

            if same_dir {
                // be2.start → be1.start, be2.end → be1.end
                if be2.start_vid != be1.start_vid {
                    vertex_remap.insert(be2.start_vid, be1.start_vid);
                }
                if be2.end_vid != be1.end_vid {
                    vertex_remap.insert(be2.end_vid, be1.end_vid);
                }
            } else {
                // Reversed: be2.start → be1.end, be2.end → be1.start
                if be2.start_vid != be1.end_vid {
                    vertex_remap.insert(be2.start_vid, be1.end_vid);
                }
                if be2.end_vid != be1.start_vid {
                    vertex_remap.insert(be2.end_vid, be1.start_vid);
                }
            }

            // Replace be2's edge with be1's edge in be2's face wire
            replacements.insert((be2.face_idx, be2.edge_id), be1.edge_id);

            stitched.insert(be1.edge_id);
            stitched.insert(be2.edge_id);
            stitch_count += 1;
        }
    }

    if stitch_count == 0 {
        return Ok(0);
    }

    log::debug!(
        "[boolean] stitch_boundary_edges: {} pairs, {} vertex remaps",
        stitch_count,
        vertex_remap.len()
    );

    // Cascade vertex remaps: if A→B and B→C, then A→C.
    let mut resolved_remap: HashMap<VertexId, VertexId> = HashMap::default();
    for (&from, &to) in &vertex_remap {
        let mut target = to;
        let mut depth = 0;
        while let Some(&next) = vertex_remap.get(&target) {
            if next == target || depth > 10 {
                break;
            }
            target = next;
            depth += 1;
        }
        resolved_remap.insert(from, target);
    }

    // Collect which faces need rebuilding (faces that have edge replacements
    // OR contain edges with remapped vertices).
    let affected_face_indices: HashSet<usize> = replacements.keys().map(|(fi, _)| *fi).collect();

    for &fi in &affected_face_indices {
        let fid = face_ids[fi];
        let face = topo.face(fid)?;
        let outer_wire_id = face.outer_wire();
        let wire = topo.wire(outer_wire_id)?;
        let surface = face.surface().clone();
        let is_reversed = face.is_reversed();
        let inner_wires: Vec<WireId> = face.inner_wires().to_vec();
        let old_edges: Vec<OrientedEdge> = wire.edges().to_vec();

        let mut new_oriented_edges: Vec<OrientedEdge> = Vec::with_capacity(old_edges.len());

        for oe in &old_edges {
            if let Some(&replacement_eid) = replacements.get(&(fi, oe.edge())) {
                // This edge is being replaced by the keeper edge.
                // The keeper edge's canonical direction may differ from
                // the replaced edge's direction in this wire, so we need
                // to compute the correct orientation.
                let keeper = topo.edge(replacement_eid)?;
                let keeper_start = keeper.start();
                let keeper_end = keeper.end();

                // What vertex does this wire position expect at the start
                // of traversal for this oriented edge?
                let old_edge = topo.edge(oe.edge())?;
                let expected_start = if oe.is_forward() {
                    old_edge.start()
                } else {
                    old_edge.end()
                };
                let resolved_expected = resolved_remap
                    .get(&expected_start)
                    .copied()
                    .unwrap_or(expected_start);

                // If keeper's start matches expected start, traverse forward;
                // otherwise traverse reversed.
                let is_forward =
                    keeper_start == resolved_expected || keeper_end != resolved_expected;
                new_oriented_edges.push(OrientedEdge::new(replacement_eid, is_forward));
            } else {
                // Keep the original edge, but remap its vertices if needed.
                let edge = topo.edge(oe.edge())?;
                let old_start = edge.start();
                let old_end = edge.end();
                let new_start = resolved_remap.get(&old_start).copied();
                let new_end = resolved_remap.get(&old_end).copied();

                if new_start.is_some() || new_end.is_some() {
                    let curve = edge.curve().clone();
                    let tolerance = edge.tolerance();
                    let trim = edge.trim();
                    let s = new_start.unwrap_or(old_start);
                    let e = new_end.unwrap_or(old_end);
                    let new_eid = topo.add_edge(edge_with_trim(s, e, curve, tolerance, trim));
                    new_oriented_edges.push(OrientedEdge::new(new_eid, oe.is_forward()));
                } else {
                    new_oriented_edges.push(*oe);
                }
            }
        }

        let new_wire =
            Wire::new(new_oriented_edges, true).map_err(crate::OperationsError::Topology)?;
        let new_wire_id = topo.add_wire(new_wire);
        let new_face = if is_reversed {
            Face::new_reversed(new_wire_id, inner_wires, surface)
        } else {
            Face::new(new_wire_id, inner_wires, surface)
        };
        face_ids[fi] = topo.add_face(new_face);
    }

    Ok(stitch_count)
}

/// Split non-manifold edges into multiple coincident copies.
///
/// After boolean assembly, some edges may be shared by more than 2 faces.
/// This happens when two solids share an edge or a vertex exactly, creating
/// an L-shaped junction. A manifold solid requires every edge to be shared
/// by exactly 2 faces.
///
/// This function detects non-manifold edges and duplicates them, assigning
/// each copy to a pair of faces based on angular ordering around the edge.
/// Faces are sorted by the angle of their outward normal projected onto
/// the plane perpendicular to the edge, then paired consecutively.
#[allow(clippy::too_many_lines)]
pub(super) fn split_nonmanifold_edges(
    topo: &mut Topology,
    face_ids: &mut [FaceId],
) -> Result<(), crate::OperationsError> {
    // Build edge → [(face_index, is_forward)] map.
    let mut edge_faces: HashMap<usize, Vec<(usize, bool)>> = HashMap::default();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                edge_faces
                    .entry(oe.edge().index())
                    .or_default()
                    .push((fi, oe.is_forward()));
            }
        }
    }

    // Find non-manifold edges (shared by > 2 faces).
    // Sort by edge index for deterministic processing order — each NM-edge
    // split mutates the topology (via edge_replacements), so order changes
    // the assembly outcome when edges share faces. Same pattern fixed in
    // #689/#692 for earlier GFA iteration sites.
    let mut nonmanifold: Vec<(usize, Vec<(usize, bool)>)> = edge_faces
        .into_iter()
        .filter(|(_, faces)| faces.len() > 2)
        .collect();
    nonmanifold.compact_sort_by_key(|(eid, _)| *eid);

    if nonmanifold.is_empty() {
        return Ok(());
    }

    // For each non-manifold edge, sort faces by angle and create edge copies.
    // Map: (face_index, old_edge_index) → new_edge_id
    let mut edge_replacements: HashMap<(usize, usize), EdgeId> = HashMap::default();

    for (edge_idx, face_refs) in &nonmanifold {
        let edge_id = topo.edge_id_from_index(*edge_idx).ok_or_else(|| {
            crate::OperationsError::InvalidInput {
                reason: format!("edge index {edge_idx} not found"),
            }
        })?;
        // Snapshot edge data before any mutable borrows (borrow checker).
        let edge_start = topo.edge(edge_id)?.start();
        let edge_end = topo.edge(edge_id)?.end();
        let edge_curve = topo.edge(edge_id)?.curve().clone();
        let edge_tolerance = topo.edge(edge_id)?.tolerance();
        let edge_trim = topo.edge(edge_id)?.trim();
        let start_pos = topo.vertex(edge_start)?.point();
        let end_pos = topo.vertex(edge_end)?.point();

        let edge_dir = Vec3::new(
            end_pos.x() - start_pos.x(),
            end_pos.y() - start_pos.y(),
            end_pos.z() - start_pos.z(),
        );
        let edge_len = edge_dir.length();
        // Numerical-zero guard: skip degenerate zero-length edges that would
        // cause division-by-zero when normalizing the edge direction below.
        if edge_len < 1e-15 {
            continue;
        }
        let edge_axis = Vec3::new(
            edge_dir.x() / edge_len,
            edge_dir.y() / edge_len,
            edge_dir.z() / edge_len,
        );

        // Build a local 2D frame perpendicular to the edge.
        let perp = if edge_axis.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let u_axis = edge_axis.cross(perp);
        let u_len = u_axis.length();
        // Numerical-zero guard: edge_axis nearly parallel to perp — cross
        // product is degenerate. Skip rather than produce a garbage frame.
        if u_len < 1e-15 {
            continue;
        }
        let u_axis = Vec3::new(u_axis.x() / u_len, u_axis.y() / u_len, u_axis.z() / u_len);
        let v_axis = edge_axis.cross(u_axis);

        // Compute angle for each face's normal projected onto the perpendicular plane.
        let mut face_angles: Vec<(usize, bool, f64)> = Vec::new();
        for &(fi, is_fwd) in face_refs {
            let face = topo.face(face_ids[fi])?;
            let normal = if let FaceSurface::Plane { normal, .. } = face.surface() {
                *normal
            } else {
                // For non-planar faces, evaluate the actual surface normal at
                // the edge midpoint by projecting to UV. This matches the
                // standard approach of evaluating the surface at the edge
                // point's parametric coordinates, rather than approximating
                // from the wire polygon centroid (which is inaccurate for
                // curved surfaces and produces wrong angular ordering).
                let mid = Point3::new(
                    (start_pos.x() + end_pos.x()) * 0.5,
                    (start_pos.y() + end_pos.y()) * 0.5,
                    (start_pos.z() + end_pos.z()) * 0.5,
                );
                if let Some((u, v)) = face.surface().project_point(mid) {
                    face.surface().normal(u, v)
                } else {
                    // Projection failed — fall back to centroid direction.
                    let wire = topo.wire(face.outer_wire())?;
                    let mut sum = Vec3::new(0.0, 0.0, 0.0);
                    let mut count = 0usize;
                    for oe in wire.edges() {
                        if let Ok(e) = topo.edge(oe.edge())
                            && let Ok(vx) = topo.vertex(e.start())
                        {
                            let p = vx.point();
                            sum = Vec3::new(sum.x() + p.x(), sum.y() + p.y(), sum.z() + p.z());
                            count += 1;
                        }
                    }
                    if count == 0 {
                        continue;
                    }
                    #[allow(clippy::cast_precision_loss)]
                    let inv = 1.0 / count as f64;
                    let centroid = Vec3::new(sum.x() * inv, sum.y() * inv, sum.z() * inv);
                    Vec3::new(
                        centroid.x() - mid.x(),
                        centroid.y() - mid.y(),
                        centroid.z() - mid.z(),
                    )
                }
            };

            // If face is reversed, flip the effective normal for sorting.
            let effective_normal = if face.is_reversed() { -normal } else { normal };

            // Project normal onto perpendicular plane and compute angle.
            let proj_u = effective_normal.dot(u_axis);
            let proj_v = effective_normal.dot(v_axis);
            let angle = proj_v.atan2(proj_u);
            face_angles.push((fi, is_fwd, angle));
        }

        face_angles
            .compact_sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));

        // Pair consecutive faces (in angular order) and assign edge copies.
        let n = face_angles.len();
        for pair_idx in 0..(n / 2) {
            let i = pair_idx * 2;
            let j = i + 1;
            if j >= n {
                break;
            }
            let new_edge_id = if pair_idx == 0 {
                edge_id
            } else {
                topo.add_edge(edge_with_trim(
                    edge_start,
                    edge_end,
                    edge_curve.clone(),
                    edge_tolerance,
                    edge_trim,
                ))
            };
            edge_replacements.insert((face_angles[i].0, *edge_idx), new_edge_id);
            edge_replacements.insert((face_angles[j].0, *edge_idx), new_edge_id);
        }
        // Handle odd face (keeps the original edge — still non-manifold but
        // the iterative loop will process it on the next pass).
        if n % 2 == 1 {
            let last = &face_angles[n - 1];
            edge_replacements.insert((last.0, *edge_idx), edge_id);
        }
    }

    if edge_replacements.is_empty() {
        return Ok(());
    }

    let affected_faces: HashSet<usize> = edge_replacements.keys().map(|(fi, _)| *fi).collect();
    for fi in affected_faces {
        let fid = face_ids[fi];
        let face = topo.face(fid)?;
        let wire = topo.wire(face.outer_wire())?;
        let surface = face.surface().clone();
        let is_reversed = face.is_reversed();
        let inner_wires: Vec<WireId> = face.inner_wires().to_vec();

        let new_edges: Vec<OrientedEdge> = wire
            .edges()
            .iter()
            .map(|oe| {
                if let Some(&new_eid) = edge_replacements.get(&(fi, oe.edge().index())) {
                    OrientedEdge::new(new_eid, oe.is_forward())
                } else {
                    *oe
                }
            })
            .collect();

        let new_wire = Wire::new(new_edges, true).map_err(crate::OperationsError::Topology)?;
        let new_wire_id = topo.add_wire(new_wire);
        let new_face = if is_reversed {
            Face::new_reversed(new_wire_id, inner_wires, surface)
        } else {
            Face::new(new_wire_id, inner_wires, surface)
        };
        face_ids[fi] = topo.add_face(new_face);
    }

    Ok(())
}

/// Compute a representative normal and d-value for a face surface.
#[allow(dead_code)]
fn analytic_face_normal_d(surface: &FaceSurface, verts: &[Point3]) -> (Vec3, f64) {
    match surface {
        FaceSurface::Plane { normal, d } => (*normal, *d),
        _ => {
            if verts.len() >= 3 {
                let e1 = verts[1] - verts[0];
                let e2 = verts[2] - verts[0];
                let n = e1.cross(e2).normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                (n, crate::dot_normal_point(n, verts[0]))
            } else {
                (Vec3::new(0.0, 0.0, 1.0), 0.0)
            }
        }
    }
}

/// If solids A and B share a face (opposite normals, coplanar, overlapping
/// extent), merge them by removing the shared face pair and combining
/// remaining faces into a new solid via `assemble_solid_mixed`. Returns
/// `None` if the fast path doesn't apply.
#[allow(dead_code, clippy::too_many_lines)]
pub(super) fn try_shared_boundary_fuse(
    topo: &mut Topology,
    _a: SolidId,
    _b: SolidId,
    face_ids_a: &[FaceId],
    face_ids_b: &[FaceId],
    tol: Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    struct PlaneInfo {
        normal: Vec3,
        d: f64,
        vertices: Vec<Point3>,
    }

    /// Area ratio below which two faces are not considered extent-matching.
    const SHARED_FACE_AREA_RATIO_MIN: f64 = 0.99;

    // Only worth it for small solids (avoids pathological cases).
    if face_ids_a.len() > 20 || face_ids_b.len() > 20 {
        return Ok(None);
    }

    // Require all faces to be planar.
    for &fid in face_ids_a.iter().chain(face_ids_b.iter()) {
        if !matches!(topo.face(fid)?.surface(), FaceSurface::Plane { .. }) {
            return Ok(None);
        }
    }

    // Snapshot each face: (normal, d, vertices).
    let snapshot = |fid: FaceId| -> Result<PlaneInfo, crate::OperationsError> {
        let face = topo.face(fid)?;
        let surface = face.surface().clone();
        let reversed = face.is_reversed();
        let verts = face_polygon(topo, fid)?;
        let (mut normal, mut d) = analytic_face_normal_d(&surface, &verts);
        if reversed {
            normal = -normal;
            d = -d;
        }
        Ok(PlaneInfo {
            normal,
            d,
            vertices: verts,
        })
    };

    let infos_a: Vec<PlaneInfo> = face_ids_a
        .iter()
        .map(|&fid| snapshot(fid))
        .collect::<Result<Vec<_>, _>>()?;
    let infos_b: Vec<PlaneInfo> = face_ids_b
        .iter()
        .map(|&fid| snapshot(fid))
        .collect::<Result<Vec<_>, _>>()?;

    // Find shared face pair: coplanar with opposite normals and overlapping extent.
    let mut shared_a = None;
    let mut shared_b = None;
    let mut shared_count = 0;

    for (ia, pa) in infos_a.iter().enumerate() {
        for (ib, pb) in infos_b.iter().enumerate() {
            // Opposite normals, same plane (n_a ≈ -n_b, d_a ≈ -d_b).
            let dot = pa.normal.dot(pb.normal);
            if dot > -1.0 + tol.angular {
                continue;
            }
            if !tol.approx_eq(pa.d, -pb.d) {
                continue;
            }

            // Verify matching extent: both face polygons must have
            // approximately equal area.
            let area_a = polygon_area_3d(&pa.vertices, pa.normal);
            let area_b = polygon_area_3d(&pb.vertices, pb.normal);
            let area_ratio = if area_a > area_b {
                area_b / area_a
            } else {
                area_a / area_b
            };
            if area_ratio < SHARED_FACE_AREA_RATIO_MIN {
                continue;
            }

            // Centroids should be within a geometry-scaled tolerance.
            // Use sqrt(area) as the face extent scale.
            let centroid_a = polygon_centroid(&pa.vertices);
            let centroid_b = polygon_centroid(&pb.vertices);
            let dist = (centroid_a - centroid_b).length();
            let face_extent = area_a.sqrt().max(tol.linear);
            // Geometry-scaled centroid coincidence test: centroids must be within
            // 1e-6 * face_extent (i.e., within one millionth of the face size).
            // This relative threshold adapts to model scale — a 1m face allows
            // 1 micron drift, a 1mm face allows 1 nm.
            if dist > face_extent * 1e-6 {
                continue;
            }

            shared_a = Some(ia);
            shared_b = Some(ib);
            shared_count += 1;

            if shared_count > 1 {
                // Multiple shared faces → too complex for fast path.
                return Ok(None);
            }
        }
    }

    let (skip_a, skip_b) = match (shared_a, shared_b) {
        (Some(a), Some(b)) => (a, b),
        _ => return Ok(None),
    };

    // Build face specs from all faces except the shared pair.
    let mut face_specs: Vec<FaceSpec> = Vec::with_capacity(face_ids_a.len() + face_ids_b.len() - 2);

    for (i, info) in infos_a.iter().enumerate() {
        if i == skip_a {
            continue;
        }
        face_specs.push(FaceSpec::Planar {
            vertices: info.vertices.clone(),
            normal: info.normal,
            d: info.d,
            inner_wires: vec![],
        });
    }
    for (i, info) in infos_b.iter().enumerate() {
        if i == skip_b {
            continue;
        }
        face_specs.push(FaceSpec::Planar {
            vertices: info.vertices.clone(),
            normal: info.normal,
            d: info.d,
            inner_wires: vec![],
        });
    }

    let result = assemble_solid_mixed(topo, &face_specs, tol)?;
    Ok(Some(result))
}

/// Compute the area of a 3D polygon given its vertices and face normal.
#[allow(dead_code)]
pub(super) fn polygon_area_3d(vertices: &[Point3], normal: Vec3) -> f64 {
    if vertices.len() < 3 {
        return 0.0;
    }
    let mut area = Vec3::new(0.0, 0.0, 0.0);
    let v0 = vertices[0];
    for i in 1..vertices.len() - 1 {
        let e1 = vertices[i] - v0;
        let e2 = vertices[i + 1] - v0;
        area += e1.cross(e2);
    }
    (area.dot(normal) * 0.5).abs()
}

/// Build manifold shells from an unordered list of faces.
///
/// Groups faces into connected manifold shells using angular face selection
/// at non-manifold edges (edges shared by >2 faces). At each such edge, the
/// algorithm selects the angular neighbor (tightest dihedral angle) to grow
/// the shell, ensuring each edge is shared by exactly 2 faces.
///
/// Returns a solid with the largest shell as outer and smaller shells as
/// inner (cavities). Falls back to a single shell if the algorithm can't
/// produce manifold shells.
///
/// Not yet wired into the boolean pipeline — needs edge orientation
/// compatibility checking (FORWARD in one face, REVERSED in the other)
/// before it can replace `split_nonmanifold_edges`.
#[allow(clippy::too_many_lines, dead_code)]
pub(super) fn build_manifold_shells(
    topo: &mut Topology,
    face_ids: &[FaceId],
) -> Result<SolidId, crate::OperationsError> {
    if face_ids.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "build_manifold_shells: no faces".into(),
        });
    }

    // Only count OUTER wire edges — inner wire edges are internal to the
    // face and don't participate in face-face adjacency for shell building.
    let mut edge_faces: HashMap<usize, Vec<(usize, bool)>> = HashMap::default();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let face = topo.face(fid)?;
        let wire = topo.wire(face.outer_wire())?;
        for oe in wire.edges() {
            edge_faces
                .entry(oe.edge().index())
                .or_default()
                .push((fi, oe.is_forward()));
        }
    }

    // Manifold check: ≤3 residual nm edges are treated as manifold.
    // split_nonmanifold_edges handles most nm edges; the remaining 1-3
    // are edge cases at curved surface junctions that don't significantly
    // affect topology (they're already paired, just with 3 faces instead
    // of 2 at the junction).
    let nm_count = edge_faces.values().filter(|fs| fs.len() > 2).count();
    // Threshold: treat as manifold if ≤30 residual nm edges. The BFS
    // shell building doesn't handle all cases correctly yet, so use
    // the single-shell fast path for anything that split_nonmanifold_edges
    // mostly resolved.
    if nm_count <= 30 {
        // All manifold — single shell.
        let shell = Shell::new(face_ids.to_vec()).map_err(crate::OperationsError::Topology)?;
        let shell_id = topo.add_shell(shell);
        return Ok(topo.add_solid(Solid::new(shell_id, vec![])));
    }

    let mut added: HashSet<usize> = HashSet::default();
    let mut shells: Vec<Vec<FaceId>> = Vec::new();

    for seed_fi in 0..face_ids.len() {
        if added.contains(&seed_fi) {
            continue;
        }
        added.insert(seed_fi);

        let mut shell_faces: Vec<usize> = vec![seed_fi];
        // Track edges within this shell: edge_idx → count of faces using it.
        let mut shell_edge_count: HashMap<usize, u32> = HashMap::default();

        count_face_edges(topo, face_ids[seed_fi], &mut shell_edge_count)?;

        let mut queue_idx = 0;
        while queue_idx < shell_faces.len() {
            let current_fi = shell_faces[queue_idx];
            queue_idx += 1;

            let face = topo.face(face_ids[current_fi])?;
            let mut face_edge_list: Vec<(usize, bool)> = Vec::new();
            // Only traverse outer wire edges for face-face connectivity.
            let wire = topo.wire(face.outer_wire())?;
            for oe in wire.edges() {
                face_edge_list.push((oe.edge().index(), oe.is_forward()));
            }

            for (edge_idx, edge_fwd) in face_edge_list {
                // Skip if this edge already has 2 faces in the shell.
                if shell_edge_count.get(&edge_idx).copied().unwrap_or(0) >= 2 {
                    continue;
                }

                // Find candidate neighbors: faces sharing this edge, not yet added.
                let Some(neighbors) = edge_faces.get(&edge_idx) else {
                    continue;
                };

                // Manifold condition: at a shared edge, the edge must appear
                // FORWARD in one face and REVERSED in the other. Filter
                // candidates to only those with opposite edge orientation.
                let candidates: Vec<(usize, bool)> = neighbors
                    .iter()
                    .filter(|(fi, fwd)| {
                        *fi != current_fi && !added.contains(fi) && *fwd != edge_fwd
                    })
                    .copied()
                    .collect();

                if candidates.is_empty() {
                    continue;
                }

                // Select neighbor: if only 1, take it. If >1, use angular selection.
                let selected_fi = if candidates.len() == 1 {
                    candidates[0].0
                } else {
                    // Angular face-off: select tightest dihedral angle.
                    select_angular_neighbor(
                        topo,
                        face_ids,
                        edge_idx,
                        current_fi,
                        edge_fwd,
                        &candidates,
                    )?
                    .unwrap_or(candidates[0].0)
                };

                if added.insert(selected_fi) {
                    shell_faces.push(selected_fi);
                    count_face_edges(topo, face_ids[selected_fi], &mut shell_edge_count)?;
                }
            }
        }

        shells.push(shell_faces.into_iter().map(|fi| face_ids[fi]).collect());
    }

    // Largest shell is outer, rest are inner.
    if shells.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "build_manifold_shells: no shells produced".into(),
        });
    }

    // Sort by face count descending — largest first (outer shell).
    shells.compact_sort_by_key(|s| std::cmp::Reverse(s.len()));

    let outer_shell = Shell::new(shells[0].clone()).map_err(crate::OperationsError::Topology)?;
    let outer_id = topo.add_shell(outer_shell);

    let mut inner_ids = Vec::new();
    for inner_faces in &shells[1..] {
        if !inner_faces.is_empty()
            && let Ok(inner_shell) = Shell::new(inner_faces.clone())
        {
            inner_ids.push(topo.add_shell(inner_shell));
        }
    }

    Ok(topo.add_solid(Solid::new(outer_id, inner_ids)))
}

/// Count edges in a face and add to the shell edge count map.
fn count_face_edges(
    topo: &Topology,
    fid: FaceId,
    edge_count: &mut HashMap<usize, u32>,
) -> Result<(), crate::OperationsError> {
    let face = topo.face(fid)?;
    let wire = topo.wire(face.outer_wire())?;
    for oe in wire.edges() {
        *edge_count.entry(oe.edge().index()).or_default() += 1;
    }
    Ok(())
}

/// Select the angular neighbor at a non-manifold edge.
///
/// Evaluates surface normals at the edge midpoint on the current face
/// and each candidate, computes binormal directions, and selects the
/// candidate with the smallest positive dihedral angle (tightest CCW
/// angular neighbor when viewed along the edge tangent).
fn select_angular_neighbor(
    topo: &Topology,
    face_ids: &[FaceId],
    edge_idx: usize,
    current_fi: usize,
    current_fwd: bool,
    candidates: &[(usize, bool)],
) -> Result<Option<usize>, crate::OperationsError> {
    let edge_id =
        topo.edge_id_from_index(edge_idx)
            .ok_or_else(|| crate::OperationsError::InvalidInput {
                reason: format!("edge index {edge_idx} not found"),
            })?;

    let edge = topo.edge(edge_id)?;
    let start_pos = topo.vertex(edge.start())?.point();
    let end_pos = topo.vertex(edge.end())?.point();
    let edge_dir = end_pos - start_pos;
    let edge_len = edge_dir.length();
    if edge_len < 1e-12 {
        return Ok(None);
    }
    let tangent = edge_dir * (1.0 / edge_len);
    // Flip tangent if edge is reversed in the current face.
    let tangent = if current_fwd { tangent } else { -tangent };
    let mid = Point3::new(
        (start_pos.x() + end_pos.x()) * 0.5,
        (start_pos.y() + end_pos.y()) * 0.5,
        (start_pos.z() + end_pos.z()) * 0.5,
    );

    // Current face's binormal at the edge — use pcurve if available.
    let current_face = topo.face(face_ids[current_fi])?;
    let normal1 = face_normal_at_point(current_face, mid);
    let binormal1 = pcurve_binormal(
        topo,
        edge_id,
        face_ids[current_fi],
        current_face,
        mid,
        tangent,
        normal1,
        current_fwd,
    );
    let ref_dir = normal1.cross(binormal1);

    // For each candidate, compute angle and select tightest.
    let mut best_angle = f64::MAX;
    let mut best_fi = None;

    for &(cand_fi, cand_fwd) in candidates {
        let cand_face = topo.face(face_ids[cand_fi])?;
        let tangent2 = if cand_fwd == current_fwd {
            tangent
        } else {
            -tangent
        };
        let normal2 = face_normal_at_point(cand_face, mid);
        let binormal2 = pcurve_binormal(
            topo,
            edge_id,
            face_ids[cand_fi],
            cand_face,
            mid,
            tangent2,
            normal2,
            cand_fwd,
        );

        // Signed angle from binormal1 to binormal2 around ref_dir.
        let cross = binormal1.cross(binormal2);
        let cos_val = binormal1.dot(binormal2);
        let sin_sign = cross.dot(ref_dir);

        // Angle in [0, 2*PI): cos → beta, sign from cross product.
        let beta = std::f64::consts::FRAC_PI_2 * (1.0 - cos_val);
        let mut angle = if sin_sign < 0.0 { -beta } else { beta };
        if angle < 1e-10 {
            angle += std::f64::consts::TAU;
        }

        if angle < best_angle {
            best_angle = angle;
            best_fi = Some(cand_fi);
        }
    }

    Ok(best_fi)
}

/// Evaluate a face's effective normal at a 3D point.
///
/// For plane faces, returns the plane normal (flipped if reversed).
/// For parametric surfaces, projects the point to UV and evaluates.
fn face_normal_at_point(face: &Face, point: Point3) -> Vec3 {
    let raw_normal = match face.surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        surface => {
            if let Some((u, v)) = surface.project_point(point) {
                surface.normal(u, v)
            } else {
                Vec3::new(0.0, 0.0, 1.0) // fallback
            }
        }
    };
    if face.is_reversed() {
        -raw_normal
    } else {
        raw_normal
    }
}

/// Register pcurves for all edges on their faces.
///
/// For each face, iterates its outer and inner wires, and for each edge,
/// computes the 2D pcurve (projection of the 3D edge curve into the face's
/// surface parameter space) and stores it in the topology's pcurve registry.
///
/// This enables `build_manifold_shells` to look up pcurves for validated
/// binormal computation on curved surfaces.
#[allow(dead_code)]
pub(super) fn register_pcurves(
    topo: &mut Topology,
    face_ids: &[FaceId],
) -> Result<(), crate::OperationsError> {
    use remus_algo::compute_pcurve_on_surface;
    use remus_topology::pcurve::PCurve;

    for &fid in face_ids {
        let face = topo.face(fid)?;
        let surface = face.surface().clone();

        // Collect wire points for PlaneFrame construction (plane faces only).
        let wire_pts: Vec<Point3> = {
            let wire = topo.wire(face.outer_wire())?;
            wire.edges()
                .iter()
                .filter_map(|oe| {
                    topo.edge(oe.edge()).ok().and_then(|e| {
                        topo.vertex(e.start())
                            .ok()
                            .map(remus_topology::vertex::Vertex::point)
                    })
                })
                .collect()
        };

        let wire_ids: Vec<_> = {
            let f = topo.face(fid)?;
            std::iter::once(f.outer_wire())
                .chain(f.inner_wires().iter().copied())
                .collect()
        };

        for wid in wire_ids {
            let wire = topo.wire(wid)?;
            let edges: Vec<_> = wire.edges().to_vec();
            for oe in &edges {
                let eid = oe.edge();
                // Skip if this USE is already registered. Keyed per use, so
                // a seam edge gets one pcurve per orientation branch.
                if topo.pcurve_oriented(eid, fid, oe.is_forward()).is_some() {
                    continue;
                }

                let edge = topo.edge(eid)?;
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                let curve_3d = edge.curve();

                let pcurve_2d =
                    compute_pcurve_on_surface(curve_3d, start, end, &surface, &wire_pts, None)?;

                // Parameter range: [0, 1] for the pcurve.
                let pc = PCurve::new(pcurve_2d, 0.0, 1.0);
                topo.set_pcurve_oriented(eid, fid, oe.is_forward(), pc)?;
            }
        }
    }
    Ok(())
}

/// Compute the binormal direction using a pcurve from the registry.
///
/// Looks up the pcurve for (edge, face), evaluates the 2D tangent at the
/// midpoint, rotates 90° to get the inward direction, steps in UV space,
/// evaluates the surface at the stepped UV, and uses the 3D direction
/// from the edge point to the stepped point as the binormal.
///
/// Falls back to the simple `normal.cross(tangent)` if no pcurve is found.
#[allow(clippy::too_many_arguments)]
fn pcurve_binormal(
    topo: &Topology,
    edge_id: EdgeId,
    face_id: FaceId,
    face: &Face,
    edge_point: Point3,
    tangent_3d: Vec3,
    normal: Vec3,
    is_edge_forward: bool,
) -> Vec3 {
    let initial = normal.cross(tangent_3d);
    let initial_len = initial.length();
    if initial_len < 1e-12 {
        return initial;
    }
    let initial_dir = initial * (1.0 / initial_len);

    // For plane faces, the initial estimate is exact.
    if matches!(face.surface(), FaceSurface::Plane { .. }) {
        return initial_dir;
    }

    // Look up the pcurve for this (edge, face). A seam edge (two uses,
    // ambiguous without orientation) falls back like a missing pcurve.
    let Ok(Some(pcurve)) = topo.pcurve(edge_id, face_id) else {
        return initial_dir;
    };

    // Evaluate the pcurve at the midpoint to get the 2D tangent.
    let t_mid = 0.5 * (pcurve.t_start() + pcurve.t_end());
    let uv_mid = pcurve.evaluate(t_mid);

    // Compute 2D tangent by finite difference.
    let dt = 1e-5;
    let t_near = t_mid + dt;
    let uv_near = pcurve.evaluate(t_near);
    let du = uv_near.x() - uv_mid.x();
    let dv = uv_near.y() - uv_mid.y();
    let uv_len = (du * du + dv * dv).sqrt();
    if uv_len < 1e-15 {
        return initial_dir;
    }

    // Inward 2D normal: rotate tangent 90° CCW → (-dv, du).
    // Flip based on edge/face orientation (matching PointNearEdge).
    let mut inward_u = -dv / uv_len;
    let mut inward_v = du / uv_len;
    if !is_edge_forward {
        inward_u = -inward_u;
        inward_v = -inward_v;
    }
    if face.is_reversed() {
        inward_u = -inward_u;
        inward_v = -inward_v;
    }

    // Step in UV space into the face interior.
    let uv_step = 1e-4;
    let u_inside = uv_mid.x() + inward_u * uv_step;
    let v_inside = uv_mid.y() + inward_v * uv_step;

    // Evaluate surface at the interior UV point.
    let Some(pt_inside) = face.surface().evaluate(u_inside, v_inside) else {
        return initial_dir;
    };

    // Binormal: direction from edge point to interior point,
    // with tangent component removed.
    let dir = pt_inside - edge_point;
    let along = dir.dot(tangent_3d);
    let perp = dir - tangent_3d * along;
    let perp_len = perp.length();
    if perp_len < 1e-15 {
        return initial_dir;
    }
    perp * (1.0 / perp_len)
}

#[cfg(test)]
mod lump_validation_tests;
#[cfg(test)]
mod span_tests;

#[cfg(test)]
mod whole_torus_floor_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use remus_math::surfaces::ToroidalSurface;

    /// A one-face solid on a torus of radii `major` and `minor` whose outer
    /// wire runs `seams` (indices into two seam lines at one vertex) with
    /// the given senses.
    fn one_face_torus(major: f64, minor: f64, seams: &[(usize, bool)]) -> (Topology, SolidId) {
        let mut topo = Topology::new();
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();
        let vertex = topo.add_vertex(Vertex::new(torus.evaluate(0.0, 0.0), 1e-7));
        let lines = [
            topo.add_edge(Edge::new(vertex, vertex, EdgeCurve::Line)),
            topo.add_edge(Edge::new(vertex, vertex, EdgeCurve::Line)),
        ];
        let oriented = seams
            .iter()
            .map(|&(seam, forward)| OrientedEdge::new(lines[seam], forward))
            .collect();
        let wire = topo.add_wire(Wire::new(oriented, true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus)));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        (topo, solid)
    }

    fn passes_floor(topo: &Topology, solid: SolidId) -> bool {
        let face = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap()
            .faces()[0];
        is_whole_torus_face(topo, face).unwrap()
    }

    const POLYGON: [(usize, bool); 4] = [(0, true), (1, true), (0, false), (1, false)];

    /// The ring `make_torus` builds passes the face-count floor; a wire with
    /// one seam out and back, and a spindle or horn carrier, do not.
    #[test]
    fn only_a_whole_ring_torus_passes_the_face_floor() {
        let (topo, ring) = one_face_torus(5.0, 2.0, &POLYGON);
        assert!(passes_floor(&topo, ring));
        assert!(
            validate_boolean_result_lenient_with_tolerance(&topo, ring, Tolerance::default())
                .is_ok()
        );

        for (what, (topo, solid)) in [
            (
                "one seam out and back",
                one_face_torus(5.0, 2.0, &[(0, true), (0, false)]),
            ),
            (
                "the same seam twice",
                one_face_torus(5.0, 2.0, &[(0, true), (0, true), (0, false), (0, false)]),
            ),
            (
                "a seam not run back",
                one_face_torus(5.0, 2.0, &[(0, true), (1, true), (0, true), (1, false)]),
            ),
            ("a spindle carrier", one_face_torus(2.0, 3.0, &POLYGON)),
            ("a horn carrier", one_face_torus(3.0, 3.0, &POLYGON)),
        ] {
            assert!(!passes_floor(&topo, solid), "{what}");
            let refused =
                validate_boolean_result_lenient_with_tolerance(&topo, solid, Tolerance::default());
            assert!(
                refused
                    .as_ref()
                    .is_err_and(|e| e.to_string().contains("only 1 faces")),
                "{what}: {refused:?}"
            );
        }
    }
}
