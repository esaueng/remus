// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Non-planar CDT and fallback paths for face tessellation.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::wire::OrientedEdge;

use std::f64::consts::TAU;

use super::PointMergeMap;
use super::edge_sampling::{sample_edge, segments_for_chord_deviation_a};
use super::face_cache::WallFill;
use super::rim_chain::collect_full_turn_rim_cycles;
use super::sphere_region_patch::{
    bounds_wide_side, fill_sphere_region_patch, holds_a_pole, is_stored_turned,
};
use super::{BodyShells, MERGE_GRID, TriangleMesh, point_merge_key};

/// Maps a 3D point to its `(u, v)` surface parameters.
type ProjectFn = Box<dyn Fn(Point3) -> (f64, f64)>;
/// Maps `(u, v)` surface parameters to a 3D surface point.
type EvalFn = Box<dyn Fn(f64, f64) -> Point3>;
/// Maps `(u, v)` surface parameters to the outward surface normal.
type NormalFn = Box<dyn Fn(f64, f64) -> Vec3>;

fn rim_angles_match(a: &[f64], b: &[f64], tolerance: f64) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(&ua, &ub)| {
            let delta = (ua - ub + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
            delta.is_finite() && delta.abs() <= tolerance
        })
}

/// A short, level rim connector may be stored as a line after a boolean.
/// Its chord is a boundary edge, rather than a generator through the apex.
/// Admit it only when the entire chord stays within a quarter of the mesh
/// deflection of the cone: endpoint residual plus the exact circle sagitta.
fn is_cone_rim_chord(surface: &FaceSurface, start: Point3, end: Point3, deflection: f64) -> bool {
    let FaceSurface::Cone(cone) = surface else {
        return false;
    };
    let tolerance = remus_math::tolerance::Tolerance::default().linear;
    let (ua, va) = cone.project_point(start);
    let (ub, vb) = cone.project_point(end);
    if ![ua, va, ub, vb, deflection].iter().all(|x| x.is_finite())
        || deflection <= 0.0
        || va.min(vb) <= tolerance
        || (va - vb).abs() > tolerance
    {
        return false;
    }
    let residual = (start - cone.evaluate(ua, va))
        .length()
        .max((end - cone.evaluate(ub, vb)).length());
    if residual > tolerance {
        return false;
    }
    let angle = ((ub - ua + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0).abs();
    let radius = va.max(vb) * cone.half_angle().cos();
    // 2*sin²(angle/4) avoids cancellation for the tiny connector arcs.
    let sagitta = 2.0 * radius * (angle / 4.0).sin().powi(2);
    residual + sagitta <= deflection / 4.0
}

/// Per-face variant of the cycle-rim structured band: rims are sampled
/// LOCALLY at the requested deflection instead of pulled from the solid
/// tessellation's shared edge pool, so the `tessellate(topo, face, defl)`
/// route (which feeds `classify_point`'s meshes) gets the same watertight
/// wavy-band handling as the solid path. Also accepts a cone with a
/// single rim fanning to the apex. Otherwise the caller falls back.
pub(super) fn tessellate_band_face_local(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
) -> Result<Option<super::TriangleMeshUV>, crate::OperationsError> {
    if !face_data.inner_wires().is_empty() {
        return Ok(None);
    }
    let (project, surf_normal): (ProjectFn, NormalFn) = match face_data.surface() {
        FaceSurface::Cylinder(c) => {
            let (c1, c2) = (c.clone(), c.clone());
            (
                Box::new(move |p| c1.project_point(p)),
                Box::new(move |u, v| c2.normal(u, v)),
            )
        }
        FaceSurface::Cone(c) => {
            let (c1, c2) = (c.clone(), c.clone());
            (
                Box::new(move |p| c1.project_point(p)),
                Box::new(move |u, v| c2.normal(u, v)),
            )
        }
        // B24: exhaustive over `FaceSurface` — only cylinder/cone
        // bands admit the structured sweep; planes, spheres, tori,
        // and NURBS keep the fallback path.
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(None),
    };

    // Rim wire edges → endpoint-connected cycles (the pool version's
    // structure; a closed single-edge NURBS loop has no by-construction
    // winding, so decline).
    let wire = topo.wire(face_data.outer_wire())?;
    let mut curved: Vec<(
        remus_topology::edge::EdgeId,
        remus_topology::vertex::VertexId,
        remus_topology::vertex::VertexId,
    )> = Vec::new();
    let mut seen: std::collections::HashSet<usize> = std::collections::HashSet::new();
    let mut conic_rim = false;
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        match e.curve() {
            EdgeCurve::NurbsCurve(_) if e.start() == e.end() => return Ok(None),
            EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_) => {
                if seen.insert(oe.edge().index()) {
                    curved.push((oe.edge(), e.start(), e.end()));
                }
            }
            EdgeCurve::Line => {
                if is_cone_rim_chord(
                    face_data.surface(),
                    topo.vertex(e.start())?.point(),
                    topo.vertex(e.end())?.point(),
                    deflection,
                ) && seen.insert(oe.edge().index())
                {
                    curved.push((oe.edge(), e.start(), e.end()));
                }
            }
            // An oblique section's conic arcs rim a pointed cone's tip like
            // spline arcs do; the apex fan checks their winding. A closed
            // conic is a whole tip cap's rim with no seam. Only the fan takes
            // them: the two-rim band sweep below declines a conic rim.
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)
                if matches!(face_data.surface(), FaceSurface::Cone(_)) =>
            {
                conic_rim = true;
                if seen.insert(oe.edge().index()) {
                    curved.push((oe.edge(), e.start(), e.end()));
                }
            }
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                return Ok(None);
            }
        }
    }
    let mut by_vertex: std::collections::HashMap<remus_topology::vertex::VertexId, Vec<usize>> =
        std::collections::HashMap::new();
    for (j, &(_, sv, ev)) in curved.iter().enumerate() {
        by_vertex.entry(sv).or_default().push(j);
        by_vertex.entry(ev).or_default().push(j);
    }
    // A sector's rim runs from one ruling to another. The fan checks both
    // and their common apex before emitting any triangles.
    let sector = remus_check::util::cone_sector_walk(topo, face_data)?.is_some();
    let mut used = vec![false; curved.len()];
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    for start in 0..curved.len() {
        if used[start] {
            continue;
        }
        let (_, origin, mut at) = curved[start];
        used[start] = true;
        let mut cycle = vec![start];
        let mut closed = curved[start].1 == curved[start].2 || at == origin;
        while !closed {
            let Some(&next) = by_vertex
                .get(&at)
                .and_then(|c| c.iter().find(|&&j| !used[j]))
            else {
                break;
            };
            used[next] = true;
            at = if curved[next].1 == at {
                curved[next].2
            } else {
                curved[next].1
            };
            cycle.push(next);
            closed = at == origin;
        }
        if !closed && !sector {
            return Ok(None);
        }
        cycles.push(cycle);
    }
    if sector || (cycles.len() == 1 && matches!(face_data.surface(), FaceSurface::Cone(_))) {
        let mut mesh = TriangleMesh::default();
        let mut pool = DetHashMap::default();
        let mut points = PointMergeMap::default();
        for oriented in wire.edges() {
            if pool.contains_key(&oriented.edge().index()) {
                continue;
            }
            let edge = topo.edge(oriented.edge())?;
            let mut ids = Vec::new();
            for point in sample_edge(topo, edge, deflection, angular_tol, false)? {
                let next = u32::try_from(mesh.positions.len()).map_err(|_| {
                    crate::OperationsError::InvalidInput {
                        reason: "cone face mesh exceeds index capacity".into(),
                    }
                })?;
                // Sampled endpoints are the exact topological vertices.
                // A grid weld could collapse adjacent samples on a small
                // sector, causing the fan to decline and the UV box to leak.
                let key = if sector {
                    let [x, y, z] = point.0.map(|v| v.to_bits().cast_signed());
                    (x, y, z)
                } else {
                    point_merge_key(point, MERGE_GRID)
                };
                let id = *points.entry(key).or_insert_with(|| {
                    mesh.positions.push(point);
                    let (u, v) = project(point);
                    mesh.normals.push(surf_normal(u, v));
                    next
                });
                ids.push(id);
            }
            pool.insert(oriented.edge().index(), ids);
        }
        if tessellate_cone_apex_fan_shared(topo, face_data, &pool, &mut mesh, deflection)? {
            let uvs = mesh
                .positions
                .iter()
                .map(|&p| {
                    let (u, v) = project(p);
                    [u, v]
                })
                .collect();
            return Ok(Some(super::TriangleMeshUV { mesh, uvs }));
        }
        return Ok(None);
    }
    if cycles.len() != 2 || conic_rim {
        return Ok(None);
    }
    let wrap_pi = |d: f64| -> f64 { (d + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0 };
    for cycle in &cycles {
        let mut winding = 0.0_f64;
        let mut whole_turn = false;
        let mut at: Option<remus_topology::vertex::VertexId> = None;
        for &ci in cycle {
            let (_, sv, ev) = curved[ci];
            if sv == ev {
                whole_turn = true;
                continue;
            }
            let (from, to) = match at {
                None => (sv, ev),
                Some(v) if v == sv => (sv, ev),
                Some(_) => (ev, sv),
            };
            let (u0, _) = project(topo.vertex(from)?.point());
            let (u1, _) = project(topo.vertex(to)?.point());
            if !u0.is_finite() || !u1.is_finite() {
                return Ok(None);
            }
            winding += wrap_pi(u1 - u0);
            at = Some(to);
        }
        if !whole_turn && (!winding.is_finite() || (winding.abs() - TAU).abs() > 1e-6) {
            return Ok(None);
        }
    }

    // Sample each rim's edges locally, dedup by quantized position, sort by
    // angle around the axis.
    let mut rims: Vec<Vec<Point3>> = Vec::with_capacity(2);
    let mut turns_back = false;
    for cycle in &cycles {
        let mut pts: Vec<Point3> = Vec::new();
        let mut keys: std::collections::HashSet<(i64, i64, i64)> = std::collections::HashSet::new();
        let mut travel = 0.0_f64;
        for &ci in cycle {
            let edge = topo.edge(curved[ci].0)?;
            let samples = sample_edge(topo, edge, deflection, angular_tol, false)?;
            travel += samples
                .windows(2)
                .map(|step| wrap_pi(project(step[1]).0 - project(step[0]).0).abs())
                .sum::<f64>();
            for p in samples {
                let k = point_merge_key(p, MERGE_GRID);
                if keys.insert(k) {
                    pts.push(p);
                }
            }
        }
        // One turn round, however it is cut into edges, unless it turns back.
        turns_back |= travel > TAU + 1e-6;
        if pts.len() < 3 {
            return Ok(None);
        }
        if pts.iter().any(|&point| {
            let (u, v) = project(point);
            !u.is_finite() || !v.is_finite()
        }) {
            return Ok(None);
        }
        pts.compact_sort_by(|a, b| {
            project(*a)
                .0
                .partial_cmp(&project(*b).0)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        rims.push(pts);
    }

    // Assemble the vertex arrays: ring 0 then ring 1.
    let n = rims[0].len();
    let m = rims[1].len();
    let mut positions: Vec<Point3> = Vec::with_capacity(n + m);
    positions.extend_from_slice(&rims[0]);
    positions.extend_from_slice(&rims[1]);
    let mut normals: Vec<Vec3> = Vec::with_capacity(n + m);
    let mut uvs: Vec<[f64; 2]> = Vec::with_capacity(n + m);
    for p in &positions {
        let (u, v) = project(*p);
        normals.push(surf_normal(u, v));
        uvs.push([u, v]);
    }

    // Angular zipper (the pool version's sweep, on local indices). Rotate
    // ring 1 to start just after ring 0's start angle.
    let ang = |i: usize| -> f64 { uvs[i][0] };
    let base = ang(0);
    let start1 = (0..m)
        .min_by(|&a, &b| {
            let ka = (ang(n + a) - base).rem_euclid(TAU);
            let kb = (ang(n + b) - base).rem_euclid(TAU);
            ka.partial_cmp(&kb).unwrap_or(std::cmp::Ordering::Equal)
        })
        .unwrap_or(0);
    let ring0: Vec<usize> = (0..n).collect();
    let mut ring1: Vec<usize> = (n..n + m).collect();
    ring1.rotate_left(start1);
    let unwrap = |a: f64| (a - base).rem_euclid(TAU);
    let a0: Vec<f64> = ring0.iter().map(|&i| unwrap(ang(i))).collect();
    let a1: Vec<f64> = ring1.iter().map(|&i| unwrap(ang(i))).collect();

    // The order of angles is not a rim's own where it turns back; such a rim
    // keeps the sweep below.
    if !turns_back {
        #[allow(clippy::cast_possible_truncation)]
        let ring = |ids: &[usize]| -> LatRing { ids.iter().map(|&i| (ang(i), i as u32)).collect() };
        let join = join_rims(&ring(&ring0), &ring(&ring1), |[a, b, c]| {
            let [pa, pb, pc] = [a, b, c].map(|id| positions[id as usize]);
            let [u, v] = uvs[a as usize];
            Facing::of([pa, pb, pc], surf_normal(u, v))
        });
        if let RimJoin::Reordered {
            triangles,
            folded: false,
        } = join
        {
            return Ok(Some(super::TriangleMeshUV {
                mesh: TriangleMesh {
                    positions,
                    normals,
                    indices: triangles.into_iter().flatten().collect(),
                },
                uvs,
            }));
        }
    }

    let mut indices: Vec<u32> = Vec::with_capacity((n + m) * 3);
    let mut emit = |a: usize, b: usize, c: usize| {
        let (pa, pb, pc) = (positions[a], positions[b], positions[c]);
        let geo = (pb - pa).cross(pc - pa);
        if geo.length() < 1e-20 {
            return;
        }
        let (u, v) = project(pa);
        let outward = surf_normal(u, v);
        #[allow(clippy::cast_possible_truncation)]
        let mut tri = [a as u32, b as u32, c as u32];
        if geo.dot(outward) < 0.0 {
            tri.swap(1, 2);
        }
        indices.extend_from_slice(&tri);
    };
    let (mut i, mut j) = (0usize, 0usize);
    let (mut done0, mut done1) = (0usize, 0usize);
    while done0 < n || done1 < m {
        let next0 = if done0 >= n {
            f64::INFINITY
        } else if i + 1 < n {
            a0[i + 1]
        } else {
            a0[0] + TAU
        };
        let next1 = if done1 >= m {
            f64::INFINITY
        } else if j + 1 < m {
            a1[j + 1]
        } else {
            a1[0] + TAU
        };
        if next0 <= next1 {
            let ni = (i + 1) % n;
            emit(ring0[i], ring1[j], ring0[ni]);
            i = ni;
            done0 += 1;
        } else {
            let nj = (j + 1) % m;
            emit(ring0[i], ring1[j], ring1[nj]);
            j = nj;
            done1 += 1;
        }
    }

    Ok(Some(super::TriangleMeshUV {
        mesh: TriangleMesh {
            positions,
            normals,
            indices,
        },
        uvs,
    }))
}

/// Slope past which a step of a wavy band rim stands still in angle. The band
/// sweep orders each rim by angle, so it reads a rim only as a graph over the
/// angle. A run that climbs the wall along a ruling (a boss-seam fillet's
/// contact) has no angular order: its samples move along the axis while their
/// arc length round the axis is rounding noise, and sorting scrambles them
/// into folded, inward-wound triangles (esaueng/remus#2115). A step is judged
/// by its axial climb against the arc length it sweeps round the axis at its
/// own radius, so a legitimately short piece (a rim split a fraction of a
/// nanoradian from its seam) advances however small its angle, at any
/// radius. A rim with a stalled step is reported as [`BandOutcome::Stalled`].
const WAVY_RIM_STALL_SLOPE: f64 = 1e6;

/// What the structured revolution band did with a face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum BandOutcome {
    /// The band was meshed.
    Meshed,
    /// The face is not a band this mesher reads.
    Declined,
    /// A wavy rim stands still in angle over some step (see
    /// [`WAVY_RIM_STALL_SLOPE`]), or the two rims' samples were not joined
    /// without a fold; nothing was emitted. The sweep can still be run with
    /// [`StalledRims::Sweep`].
    Stalled,
}

/// Whether the structured revolution band sweeps a wavy rim that stands
/// still in angle over some step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum StalledRims {
    /// Report [`BandOutcome::Stalled`] and emit nothing.
    Decline,
    /// Sweep it all the same, ordered by angle.
    Sweep,
}

/// Tessellate a cylinder/cone lateral "standard band" face directly from the
/// shared rim edge vertices, bypassing the snap path's proximity reconciliation.
///
/// The snap path tessellates the cylinder independently and snaps its rim
/// vertices to the shared edge pool by 1e-6 proximity; when the independent rim
/// sampling and the shared-edge sampling diverge by one segment (a radius/
/// deflection-dependent off-by-one) the rim vertices land at different angles,
/// fail the snap, and become near-coincident duplicates that crack the mesh
/// (issue #696: a drilled magnet hole). Reusing the shared rim vertices makes
/// the band watertight by construction.
///
/// A "simple band" has exactly two rims and, in the outer wire,
/// everything else a seam line. The second rim may also arrive as the face's
/// single inner wire — the two-ring representation of issue #264 — accepted
/// only when neither wire carries any other edge kind. Each rim is either one
/// **closed** circle edge or a CHAIN of open circle arcs at one constant `v`
/// whose spans sum to a full revolution — a boolean that splits a rim at
/// tangency or crossing points (e.g. the cone∪box inscribed-rim fuse, whose
/// z=6 rim arrives as four arcs each shared with a different corner face)
/// still gets the structured watertight band. Rims with equal shared-vertex
/// counts sweep index-paired exactly as before; unequal counts (each rim's
/// sampling is dictated by its own neighbours) are stitched with an angular
/// zipper merge.
///
/// Returns [`BandOutcome::Meshed`] when the band was handled here,
/// [`BandOutcome::Declined`] when it is not a simple band (the caller then
/// falls back to the snap or CDT path), and [`BandOutcome::Stalled`] when a
/// wavy rim stands still in angle over some step, or the join would still
/// fold, and `stalled` is [`StalledRims::Decline`].
#[allow(clippy::too_many_lines)]
pub(super) fn revolution_band_shared(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    stalled: StalledRims,
) -> Result<BandOutcome, crate::OperationsError> {
    // The second rim may arrive in the outer wire (canonical doubled-seam
    // band) or as the face's single inner wire (the two-ring representation
    // of issue #264, produced by direct face construction). Anything else —
    // holes, extra rims, seam lines mixed with a two-ring layout — declines.
    let two_ring = !face_data.inner_wires().is_empty();
    if two_ring && face_data.inner_wires().len() != 1 {
        return Ok(BandOutcome::Declined);
    }

    let (project, surf_normal): (ProjectFn, NormalFn) = match face_data.surface() {
        FaceSurface::Cylinder(c) => {
            let (c1, c2) = (c.clone(), c.clone());
            (
                Box::new(move |p| c1.project_point(p)),
                Box::new(move |u, v| c2.normal(u, v)),
            )
        }
        FaceSurface::Cone(c) => {
            let (c1, c2) = (c.clone(), c.clone());
            (
                Box::new(move |p| c1.project_point(p)),
                Box::new(move |u, v| c2.normal(u, v)),
            )
        }
        // B24: exhaustive over `FaceSurface` — only cylinder/cone
        // bands admit the structured sweep; planes, spheres, tori,
        // and NURBS keep the fallback path.
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(BandOutcome::Declined),
    };

    // Collect rim edges as endpoint-connected CYCLES of curved edges;
    // everything else must be a seam line. A rim is any cycle whose net
    // surface-u winding is a full revolution: one closed circle, a chain of
    // ring arcs, or a wavy mixed circle+NURBS chain (the winding-chain band
    // separator). A cycle that does not wind — a lens hole, a partial band
    // arc run bounded by non-seam generators — declines the structured
    // sweep, which would otherwise skin across the removed region.
    let wire = topo.wire(face_data.outer_wire())?;
    let mut curved: Vec<(
        usize,
        remus_topology::vertex::VertexId,
        remus_topology::vertex::VertexId,
    )> = Vec::new();
    let mut seen: std::collections::HashSet<usize> = std::collections::HashSet::new();
    let mut outer_had_line = false;
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        match e.curve() {
            // A closed single-edge NURBS loop has no by-construction winding
            // (unlike a closed circle) — decline rather than guess.
            EdgeCurve::NurbsCurve(_) if e.start() == e.end() => return Ok(BandOutcome::Declined),
            EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_) => {
                if seen.insert(oe.edge().index()) {
                    curved.push((oe.edge().index(), e.start(), e.end()));
                }
            }
            EdgeCurve::Ellipse(ellipse)
                if (ellipse.semi_major() - ellipse.semi_minor()).abs()
                    <= ellipse.semi_major() * 1e-10 =>
            {
                if seen.insert(oe.edge().index()) {
                    curved.push((oe.edge().index(), e.start(), e.end()));
                }
            }
            EdgeCurve::Line => {
                outer_had_line = true;
            }
            // Ellipse rims keep the CDT path.
            // B24: exhaustive over `EdgeCurve` — lines, circles, and
            // NURBS are handled above; near-circle ellipses join the
            // collected rims while genuine ellipses, hyperbolas, and
            // parabolas decline.
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                return Ok(BandOutcome::Declined);
            }
        }
    }
    let project_u = |point| project(point).0;
    let cycles = if two_ring {
        // Two-ring band: the outer wire is one full-turn rim (and nothing
        // else — a seam line would mean a partial band) and the single inner
        // wire is the other rim. The CDT fallback mis-triangulates these ring
        // boundaries, so accept exactly this shape and sweep it like the
        // canonical band.
        let Some(one) = collect_full_turn_rim_cycles(topo, &curved, &project_u, 1)? else {
            return Ok(BandOutcome::Declined);
        };
        if outer_had_line {
            return Ok(BandOutcome::Declined);
        }
        let inner_wire = topo.wire(face_data.inner_wires()[0])?;
        let mut inner_curved = Vec::new();
        let mut inner_seen = std::collections::HashSet::new();
        for oe in inner_wire.edges() {
            let e = topo.edge(oe.edge())?;
            match e.curve() {
                EdgeCurve::NurbsCurve(_) if e.start() == e.end() => {
                    return Ok(BandOutcome::Declined);
                }
                EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_) => {
                    if inner_seen.insert(oe.edge().index()) {
                        inner_curved.push((oe.edge().index(), e.start(), e.end()));
                    }
                }
                // B24: exhaustive over `EdgeCurve` — lines are
                // rejected above by shape, circles and NURBS are
                // collected; ellipses, hyperbolas, and parabolas
                // decline.
                EdgeCurve::Line
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return Ok(BandOutcome::Declined),
            }
        }
        let Some(two) = collect_full_turn_rim_cycles(topo, &inner_curved, &project_u, 1)? else {
            return Ok(BandOutcome::Declined);
        };
        let mut cycles = one;
        cycles.extend(two);
        cycles
    } else {
        let Some(cycles) = collect_full_turn_rim_cycles(topo, &curved, &project_u, 2)? else {
            return Ok(BandOutcome::Declined);
        };
        cycles
    };

    // A wavy separator is safe to sweep only when it stays on the carrier,
    // winds monotonically once, and stays axially separate from the other rim.
    // Tangent-contact fits can wind while leaving the carrier (issue #265).
    // Preserve the established planar-rim path; qualify non-planar fits below.
    let axis = match face_data.surface() {
        FaceSurface::Cylinder(c) => c.axis(),
        FaceSurface::Cone(c) => c.axis(),
        // B24: exhaustive over `FaceSurface` — only cylinder/cone
        // bands carry a revolution axis; planes, spheres, tori,
        // and NURBS decline.
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(BandOutcome::Declined),
    };
    let flat_tol = 1e-4 * estimate_surface_radius(face_data.surface()).max(1.0);
    let mut axial_ranges = Vec::new();
    let mut has_wavy = false;
    let mut support_error = 0.0_f64;
    for cycle in &cycles {
        let mut has_nurbs = false;
        let mut axial_min = f64::INFINITY;
        let mut axial_max = f64::NEG_INFINITY;
        for &edge_index in &cycle.edge_indices {
            let Some(edge_id) = topo.edge_id_from_index(edge_index) else {
                return Ok(BandOutcome::Declined);
            };
            if matches!(topo.edge(edge_id)?.curve(), EdgeCurve::NurbsCurve(_)) {
                has_nurbs = true;
            }
            let Some(gids) = edge_global_indices.get(&edge_index) else {
                return Ok(BandOutcome::Declined);
            };
            for &gid in gids {
                let point = merged.positions[gid as usize];
                let (u, v) = project(point);
                let Some(on_surface) = face_data.surface().evaluate(u, v) else {
                    return Ok(BandOutcome::Declined);
                };
                support_error = support_error.max((point - on_surface).length());
                let axial = axis.dot(Vec3::new(point.x(), point.y(), point.z()));
                axial_min = axial_min.min(axial);
                axial_max = axial_max.max(axial);
            }
        }
        if has_nurbs && axial_max - axial_min > flat_tol {
            has_wavy = true;
        }
        axial_ranges.push((axial_min, axial_max));
    }
    if has_wavy && support_error > 1e-8 {
        return Ok(BandOutcome::Declined);
    }
    if has_wavy
        && !(axial_ranges[0].1 < axial_ranges[1].0 - flat_tol
            || axial_ranges[1].1 < axial_ranges[0].0 - flat_tol)
    {
        return Ok(BandOutcome::Declined);
    }

    if has_wavy {
        // Distance from the axis, and the rounding floor under which a
        // step's climb is no climb at all.
        let on_axis = match face_data.surface() {
            FaceSurface::Cylinder(c) => c.origin(),
            FaceSurface::Cone(c) => c.apex(),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return Ok(BandOutcome::Declined),
        };
        let off_axis = |p: Point3| {
            let d = p - on_axis;
            (d - axis * axis.dot(d)).length()
        };
        let stall_floor = 1e-12 * estimate_surface_radius(face_data.surface()).max(1.0);
        let mut rim_stalls = false;
        for cycle in &cycles {
            let mut at = None;
            let mut walk: Vec<u32> = Vec::new();
            let mut angles = Vec::new();
            for &index in &cycle.edge_indices {
                let Some(id) = topo.edge_id_from_index(index) else {
                    return Ok(BandOutcome::Declined);
                };
                let edge = topo.edge(id)?;
                let forward = at.is_none_or(|vertex| vertex == edge.start());
                if at.is_some_and(|vertex| vertex != edge.start() && vertex != edge.end()) {
                    return Ok(BandOutcome::Declined);
                }
                at = Some(if forward { edge.end() } else { edge.start() });
                let Some(gids) = edge_global_indices.get(&index) else {
                    return Ok(BandOutcome::Declined);
                };
                let ids: Vec<_> = if forward {
                    gids.clone()
                } else {
                    gids.iter().rev().copied().collect()
                };
                // A joint vertex closes one piece and opens the next: read
                // it once, so every step below is between distinct samples.
                for gid in ids {
                    if walk.last() != Some(&gid) {
                        walk.push(gid);
                    }
                }
            }
            if walk.len() > 1 && walk.first() == walk.last() {
                walk.pop();
            }
            angles.extend(
                walk.iter()
                    .map(|&gid| project(merged.positions[gid as usize]).0),
            );
            if angles.is_empty() {
                return Ok(BandOutcome::Declined);
            }
            let (mut winding, mut travel) = (0.0_f64, 0.0_f64);
            for i in 0..angles.len() {
                let next = (i + 1) % angles.len();
                let delta = (angles[next] - angles[i] + std::f64::consts::PI).rem_euclid(TAU)
                    - std::f64::consts::PI;
                winding += delta;
                travel += delta.abs();
                // Climb along the axis against the arc swept round it at the
                // step's own radius (see `WAVY_RIM_STALL_SLOPE`).
                let (a, b) = (
                    merged.positions[walk[i] as usize],
                    merged.positions[walk[next] as usize],
                );
                let climb = axis.dot(b - a).abs();
                let radius = 0.5 * (off_axis(a) + off_axis(b));
                if climb > stall_floor && climb > WAVY_RIM_STALL_SLOPE * delta.abs() * radius {
                    rim_stalls = true;
                }
            }
            if (winding.abs() - TAU).abs() > 1e-6 || travel - winding.abs() > 1e-6 {
                return Ok(BandOutcome::Declined);
            }
        }
        if rim_stalls && stalled == StalledRims::Decline {
            return Ok(BandOutcome::Stalled);
        }
    }

    // Pull each rim's shared global vertex IDs. Chained pieces share their
    // joint vertices through the pool, so id-dedup merges the chain into one
    // ring; a closed circle carries its closing duplicate instead.
    let mut rims: Vec<Vec<u32>> = Vec::with_capacity(2);
    for cycle in &cycles {
        let mut ids: Vec<u32> = Vec::new();
        for &edge_index in &cycle.edge_indices {
            let Some(edge_ids) = edge_global_indices.get(&edge_index) else {
                return Ok(BandOutcome::Declined);
            };
            ids.extend_from_slice(edge_ids);
        }
        // hot: ~20,000 n*log2(n) work in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        ids.sort_unstable();
        ids.dedup();
        if ids.len() < 3 {
            return Ok(BandOutcome::Declined);
        }
        rims.push(ids);
    }
    // Sort each rim by angle around the axis so the two rings align by index.
    let angle_of = |gid: u32, merged: &TriangleMesh| project(merged.positions[gid as usize]).0;
    if rims.iter().flatten().any(|&gid| {
        let Some(&point) = merged.positions.get(gid as usize) else {
            return true;
        };
        let (u, v) = project(point);
        !u.is_finite() || !v.is_finite()
    }) {
        return Ok(BandOutcome::Declined);
    }
    for rim in &mut rims {
        // hot: ~23k n*log2(n) work in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        rim.sort_by(|&a, &b| {
            angle_of(a, merged)
                .partial_cmp(&angle_of(b, merged))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
    }
    let equal_counts = rims[0].len() == rims[1].len();
    let n = rims[0].len();

    let angular_samples_align = if equal_counts {
        let angles_a: Vec<f64> = rims[0].iter().map(|&gid| angle_of(gid, merged)).collect();
        let angles_b: Vec<f64> = rims[1].iter().map(|&gid| angle_of(gid, merged)).collect();
        rim_angles_match(&angles_a, &angles_b, 1e-6)
    } else {
        false
    };

    // Emit default-oriented (non-reversed) triangles: the geometric normal
    // matches the surface outward normal, the convention `tessellate_analytic`
    // uses. The caller (`tessellate_face_with_shared_edges`) applies the global
    // `is_reversed` winding flip afterward, so we must NOT apply it here.
    let emit = |merged: &mut TriangleMesh, a: u32, b: u32, c: u32| {
        let (pa, pb, pc) = (
            merged.positions[a as usize],
            merged.positions[b as usize],
            merged.positions[c as usize],
        );
        // Skip degenerate triangles (two rim points at the same position).
        let geo = (pb - pa).cross(pc - pa);
        if geo.length() < 1e-20 {
            return;
        }
        let (u, v) = project(pa);
        let outward = surf_normal(u, v);
        let mut tri = [a, b, c];
        if geo.dot(outward) < 0.0 {
            tri.swap(1, 2);
        }
        merged.indices.extend_from_slice(&tri);
    };

    if angular_samples_align {
        // Equal counts: the historical index-paired sweep (kept byte-identical
        // for the calibrated closed-rim cases).
        for i in 0..n {
            let j = (i + 1) % n;
            let (b0, b1) = (rims[0][i], rims[0][j]);
            let (t0, t1) = (rims[1][i], rims[1][j]);
            emit(merged, b0, b1, t1);
            emit(merged, b0, t1, t0);
        }
        return Ok(BandOutcome::Meshed);
    }

    // Rims with different counts or angular phases cannot pair
    // index-for-index. Merge them by angle instead, which still uses only
    // shared-pool vertices, so both neighbours stay crack-free without
    // twisting equal-length but differently refined imported rims.
    let with_angles = |rim: &[u32], merged: &TriangleMesh| -> LatRing {
        rim.iter()
            .map(|&gid| (angle_of(gid, merged), gid))
            .collect()
    };
    let lo = with_angles(&rims[0], merged);
    let hi = with_angles(&rims[1], merged);

    let join = join_rims(&lo, &hi, |[a, b, c]| {
        let [pa, pb, pc] = [a, b, c].map(|id| merged.positions[id as usize]);
        let (u, v) = project(pa);
        Facing::of([pa, pb, pc], surf_normal(u, v))
    });
    match join {
        RimJoin::ByAngle(triangles) => {
            for [a, b, c] in triangles {
                emit(merged, a, b, c);
            }
        }
        // Level rims fold only where two samples share an angle, as at a
        // joint whose arcs do not share their end; they keep the sweep.
        RimJoin::Reordered { folded: true, .. } if !has_wavy => {
            stitch_rings(merged, &lo, &hi, &emit);
        }
        RimJoin::Reordered { folded: true, .. } if stalled == StalledRims::Decline => {
            return Ok(BandOutcome::Stalled);
        }
        RimJoin::Reordered { triangles, .. } => {
            merged.indices.extend(triangles.into_iter().flatten());
        }
    }

    Ok(BandOutcome::Meshed)
}

/// [`revolution_band_shared`] declining stalled rims, as a yes or no.
#[cfg(test)]
pub(super) fn tessellate_revolution_band_shared(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
) -> Result<bool, crate::OperationsError> {
    Ok(revolution_band_shared(
        topo,
        face_data,
        edge_global_indices,
        merged,
        StalledRims::Decline,
    )? == BandOutcome::Meshed)
}

/// Tessellate a point-tipped cone's lateral face as a fan from the shared rim
/// vertices to the shared apex vertex.
///
/// This is the one-rim sibling of [`tessellate_revolution_band_shared`]. A
/// pointed cone's lateral face is bounded by a SINGLE closed rim circle plus a
/// doubled degenerate seam line running out to the apex, so the two-rim band
/// path above declines it, the CDT path emits nothing (the seam collapses the
/// UV boundary), and the face used to fall through to
/// [`tessellate_nonplanar_snap`].
///
/// That fallback is what cracked the cone. The snap path tessellates the face
/// from the cone's OWN parametric grid, whose `u = 0` ray is the surface
/// frame's x-axis, and then reconciles with the shared pool by 1e-6 proximity.
/// The rim circle's `t = 0` ray is the *circle's* frame x-axis, and for a cone
/// built with `make_cone` the two frames are half a turn apart (the base circle
/// is normal `+axis`, the cone axis runs apex→base, i.e. `-axis`). With `n`
/// segments the two rings therefore coincide only when `n` is EVEN; when `n` is
/// odd every rim sample lands exactly half a segment (≈ `πr/n`, four orders of
/// magnitude past the snap tolerance at r = 3, n = 209) from its pool
/// counterpart, nothing snaps, and the cone and its base cap end up sharing no
/// vertices at all.
///
/// Fanning the shared rim to the shared apex removes the parity coincidence
/// entirely: the face is watertight against its cap by construction, at any
/// radius, deflection and scale.
///
/// Returns `Ok(true)` when the face matched this pattern and was tessellated,
/// `Ok(false)` when it did not (the caller falls back to CDT/snap unchanged).
pub(super) fn tessellate_cone_apex_fan_shared(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    deflection: f64,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Cone(cone) = face_data.surface() else {
        return Ok(false);
    };
    if !face_data.inner_wires().is_empty() {
        return Ok(false);
    }

    // A connected, monotone full-turn rim can include exact rational
    // side-wall sections. Its generators still fan to the same apex.
    // A sector has an open rim and two distinct rulings to the same
    // apex. Keep the shared rim order, from the one ruling round to the
    // other, and leave that fan open.
    let wire = topo.wire(face_data.outer_wire())?;
    let sector_walk = remus_check::util::cone_sector_walk(topo, face_data)?;
    let sector = sector_walk.is_some();
    let mut seam_edge_indices = Vec::new();
    let mut rim = Vec::new();
    let mut needs_winding_check = sector;
    let mut seam_uses = Vec::new();
    for oe in sector_walk.as_deref().unwrap_or_else(|| wire.edges()) {
        let edge = topo.edge(oe.edge())?;
        let rim_chord = matches!(edge.curve(), EdgeCurve::Line)
            && is_cone_rim_chord(
                face_data.surface(),
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
                deflection,
            );
        if matches!(edge.curve(), EdgeCurve::Line) && !rim_chord {
            seam_edge_indices.push(oe.edge().index());
            seam_uses.push(*oe);
            continue;
        }
        // An oblique section's conic lies on the cone like a spline rim
        // (a winding loop cutting off a pointed cone's tip): every ruling
        // from the apex to its samples is on the cone, so the fan holds the
        // rim chords' deflection once the winding check finds the rim
        // monotone through one turn.
        match edge.curve() {
            EdgeCurve::Circle(_) => {}
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Line
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => needs_winding_check = true,
        }
        let Some(ids) = edge_global_indices.get(&oe.edge().index()) else {
            return Ok(false);
        };
        let ordered: Vec<u32> = if oe.is_forward() {
            ids.clone()
        } else {
            ids.iter().rev().copied().collect()
        };
        if let Some(&last) = rim.last()
            && ordered.first() != Some(&last)
        {
            return Ok(false);
        }
        rim.extend(ordered.into_iter().skip(usize::from(!rim.is_empty())));
    }
    // A loop winding once round the axis with no ruling to the apex (an
    // oblique plane cutting off a pointed cone's tip, its section one closed
    // conic) bounds the tip cap: the rulings from the apex to its samples
    // cover it once, so it fans like a seamed cap, to an apex vertex of its
    // own that no other face meets.
    let seamless = seam_uses.is_empty();
    if seamless {
        if rim.len() < 4 || rim.first() != rim.last() {
            return Ok(false);
        }
        rim.pop();
        // Its loop must stay off the apex: a vertex there is a ruling's end
        // the loop would have to reach along a seam.
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            for vid in [edge.start(), edge.end()] {
                let vertex = topo.vertex(vid)?;
                if (vertex.point() - cone.apex()).length() <= vertex.tolerance() {
                    return Ok(false);
                }
            }
        }
        needs_winding_check = true;
    }
    let (first, second) = match seam_uses.as_slice() {
        [] => (None, None),
        [first, second] => (Some(first), Some(second)),
        _ => return Ok(false),
    };
    if sector {
        if rim.len() < 2 || rim.first() == rim.last() {
            return Ok(false);
        }
    } else if let (Some(first), Some(second)) = (first, second) {
        if first.is_forward() == second.is_forward() || rim.len() < 4 || rim.first() != rim.last() {
            return Ok(false);
        }
        rim.pop();
    }
    if rim.iter().any(|&g| (g as usize) >= merged.positions.len()) {
        return Ok(false);
    }
    if needs_winding_check {
        let mut winding = 0.0;
        let mut travel = 0.0;
        for i in 0..rim.len() - usize::from(sector) {
            let a = cone.project_point(merged.positions[rim[i] as usize]).0;
            let b = cone
                .project_point(merged.positions[rim[(i + 1) % rim.len()] as usize])
                .0;
            let step = (b - a + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI;
            winding += step;
            travel += step.abs();
        }
        let turns = if sector {
            winding.abs() < TAU
        } else {
            (winding.abs() - TAU).abs() <= 1e-6
        };
        if !turns || travel - winding.abs() > 1e-6 {
            return Ok(false);
        }
    }
    // The fan tip is the shared pool vertex sitting on the cone's apex. Take it
    // from the seam lines rather than interning a fresh point, so the cone and
    // any neighbour that also meets the apex agree on one vertex id.
    //
    // The match is relative to the rim's own radius, so it carries no length
    // unit: a scaled copy of the same cone accepts or rejects identically.
    let apex_pos = cone.apex();
    let rim_extent = rim
        .iter()
        .map(|&g| (merged.positions[g as usize] - apex_pos).length())
        .fold(0.0_f64, f64::max);
    if rim_extent <= 0.0 || !rim_extent.is_finite() {
        return Ok(false);
    }
    let apex_slack = rim_extent * 1e-9;
    if seamless
        && rim
            .iter()
            .any(|&g| (merged.positions[g as usize] - apex_pos).length() <= apex_slack)
    {
        return Ok(false);
    }
    let mut apex_gid: Option<u32> = None;
    for &se in &seam_edge_indices {
        let Some(ids) = edge_global_indices.get(&se) else {
            return Ok(false);
        };
        for &gid in ids {
            let Some(&pos) = merged.positions.get(gid as usize) else {
                return Ok(false);
            };
            if (pos - apex_pos).length() <= apex_slack {
                match apex_gid {
                    None => apex_gid = Some(gid),
                    // Two distinct vertex ids at the apex would leave the fan
                    // stitched to only one of them. Decline instead.
                    Some(existing) if existing == gid => {}
                    Some(_) => return Ok(false),
                }
            }
        }
    }
    // The seamless cap's apex is appended after the fan is proven sound.
    let apex_gid = match apex_gid {
        Some(gid) => gid,
        None if seamless => u32::try_from(merged.positions.len()).map_err(|_| {
            crate::OperationsError::InvalidInput {
                reason: "cone face mesh exceeds index capacity".into(),
            }
        })?,
        None => return Ok(false),
    };
    if rim.contains(&apex_gid) {
        return Ok(false);
    }

    if let (true, Some(first), Some(second)) = (sector, first, second) {
        // Each end must be joined directly to the tip. An intermediate
        // sample on a ruling would leave a T-junction on the neighbour.
        let other = |edge: &OrientedEdge| match *edge_global_indices
            .get(&edge.edge().index())?
            .as_slice()
        {
            [a, b] if a == apex_gid => Some(b),
            [a, b] if b == apex_gid => Some(a),
            _ => None,
        };
        let ends = (other(first), other(second));
        let (start, end) = (rim.first().copied(), rim.last().copied());
        if ends != (start, end) && ends != (end, start) {
            return Ok(false);
        }
    } else {
        // Order the rim by its angle around the cone axis so consecutive pairs are
        // adjacent on the circle. The ids are distinct, so an unstable sort is both
        // equivalent and cheaper (no merge buffer, less codegen).
        // ties: rim vertices at one angle tie, and their order picks the consecutive pairs.
        #[allow(clippy::disallowed_methods)]
        rim.sort_unstable_by(|&a, &b| {
            let ua = cone.project_point(merged.positions[a as usize]).0;
            let ub = cone.project_point(merged.positions[b as usize]).0;
            ua.partial_cmp(&ub).unwrap_or(std::cmp::Ordering::Equal)
        });
    }
    // Emit default-oriented (non-reversed) triangles, matching the convention
    // of `tessellate_analytic`; `tessellate_face_with_shared_edges` applies the
    // face's `is_reversed` flip afterwards.
    // Built first and committed only if EVERY wedge is sound: a fan that
    // silently dropped one wedge would leave a two-triangle hole, which is the
    // failure this path exists to prevent.
    let n = rim.len();
    let mut tris: Vec<u32> = Vec::with_capacity(n * 3);
    let position = |g: u32| {
        if seamless && g == apex_gid {
            apex_pos
        } else {
            merged.positions[g as usize]
        }
    };
    for i in 0..(n - usize::from(sector)) {
        let (a, b, c) = (rim[i], rim[(i + 1) % n], apex_gid);
        let (pa, pb, pc) = (position(a), position(b), position(c));
        let (e1, e2) = (pb - pa, pc - pa);
        let geo = e1.cross(e2);
        // Relative degeneracy test: a sliver is one whose normal is negligible
        // against the product of its own edge lengths, which is scale-free.
        if geo.length() <= e1.length() * e2.length() * 1e-12 {
            return Ok(false);
        }
        let (u, v) = cone.project_point(pa);
        let mut tri = [a, b, c];
        if geo.dot(cone.normal(u, v)) < 0.0 {
            tri.swap(1, 2);
        }
        tris.extend_from_slice(&tri);
    }
    if seamless {
        // The apex has no normal of its own; give it the rim's mean.
        let mean = rim.iter().fold(Vec3::new(0.0, 0.0, 0.0), |sum, &g| {
            let (u, v) = cone.project_point(merged.positions[g as usize]);
            sum + cone.normal(u, v)
        });
        let normal = mean.normalize().unwrap_or_else(|_| cone.axis());
        merged.positions.push(apex_pos);
        merged.normals.push(normal);
    }
    merged.indices.extend_from_slice(&tris);

    Ok(true)
}

/// Tessellate a torus band bounded by two full-turn circular rims and seamed by
/// ONE doubled open arc edge, in either orientation. Each rim may be one closed
/// circle edge or an endpoint-connected chain of open circle arcs:
///   * constant-`v` rims (latitude circles wrapping the ring angle `u`) — a
///     full analytic revolve of a profile arc, seamed by that arc; interior
///     full-`u` rows are swept along the tube angle;
///   * constant-`u` rims (tube circles wrapping `v`) — a PARTIAL-turn revolve
///     of a full circle profile, seamed by the vertex's sweep arc; interior
///     full-`v` rings are swept along the ring angle.
///
/// The rims split their periodic direction into two arcs; the seam arc's
/// midpoint picks which one the band covers (sweeping the wrong one would skin
/// the band across the material). Both rims reuse their SHARED pool vertices,
/// so the band meets its neighbour caps/walls crack-free — the CDT path
/// degenerates on these fully-wrapping UV images and the snap path re-samples
/// the rims independently (the #696 crack class).
///
/// Returns `Ok(false)` (caller falls back to CDT/snap) for any other torus
/// face.
pub(super) fn tessellate_torus_two_rim_band(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    use std::f64::consts::TAU;
    let FaceSurface::Torus(torus) = face_data.surface() else {
        return Ok(false);
    };
    if !face_data.inner_wires().is_empty() {
        return Ok(false);
    }

    let wire = topo.wire(face_data.outer_wire())?;
    let mut wire_edge_counts: DetHashMap<usize, usize> = DetHashMap::default();
    for oe in wire.edges() {
        let uses = wire_edge_counts.entry(oe.edge().index()).or_default();
        *uses += 1;
        if *uses > 2 {
            return Ok(false);
        }
    }

    // The seam is the one OPEN edge used exactly twice. A NURBS seam is the
    // analytic revolve of a recognised NURBS-circle profile arc; a line seam
    // is the rim-fillet band's degenerate chord between its contact circles.
    // The seam is midpoint-sampled only to select the covered arc, so its open
    // curve type is otherwise unrestricted.
    let mut seam_candidates = Vec::new();
    let mut seen: DetHashSet<usize> = DetHashSet::default();
    for oe in wire.edges() {
        if !seen.insert(oe.edge().index()) {
            continue;
        }
        let edge = topo.edge(oe.edge())?;
        if edge.start() != edge.end() && wire_edge_counts.get(&oe.edge().index()) == Some(&2) {
            seam_candidates.push(oe.edge());
        }
    }
    let [seam_eid] = seam_candidates.as_slice() else {
        return Ok(false);
    };
    let seam_eid = *seam_eid;

    // Every remaining edge must be a once-used circle. Closed circles form a
    // rim by themselves; open arcs are chained by endpoint identity below.
    let mut curved = Vec::new();
    seen.clear();
    for oe in wire.edges() {
        if !seen.insert(oe.edge().index()) || oe.edge() == seam_eid {
            continue;
        }
        if wire_edge_counts.get(&oe.edge().index()) != Some(&1) {
            return Ok(false);
        }
        let edge = topo.edge(oe.edge())?;
        match edge.curve() {
            EdgeCurve::Circle(_) => {
                curved.push((oe.edge().index(), edge.start(), edge.end()));
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Line
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        }
    }

    let (t1, t2, t3) = (torus.clone(), torus.clone(), torus.clone());
    let project = move |p: Point3| t1.project_point(p);
    let surf_eval = move |u: f64, v: f64| t2.evaluate(u, v);
    let surf_normal = move |u: f64, v: f64| t3.normal(u, v);

    // The periodic direction depends on which kind of torus band this is.
    // Walk the topology once for each candidate surface parameter; after the
    // constant-level test below establishes the mode, only its matching
    // full-turn result is accepted.
    let cycles_u = collect_full_turn_rim_cycles(topo, &curved, &|p| project(p).0, 2)?;
    let cycles_v = collect_full_turn_rim_cycles(topo, &curved, &|p| project(p).1, 2)?;
    let Some(pool_cycles) = cycles_u.as_ref().or(cycles_v.as_ref()) else {
        return Ok(false);
    };

    // Circular mean and max wrapped deviation of a set of angles.
    let circ_mean_spread = |angles: &[f64]| -> (f64, f64) {
        let (mut sx, mut sy) = (0.0_f64, 0.0_f64);
        for &a in angles {
            sx += a.cos();
            sy += a.sin();
        }
        let mean = sy.atan2(sx);
        let spread = angles
            .iter()
            .map(|&a| {
                let d = (a - mean + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI;
                d.abs()
            })
            .fold(0.0_f64, f64::max);
        (mean.rem_euclid(TAU), spread)
    };

    // Project each rim's shared pool vertices (wrap-safe: a rim at angle 0
    // projects samples on both sides of the period).
    let mut raw: Vec<Vec<(f64, f64, u32)>> = Vec::with_capacity(2);
    for cycle in pool_cycles {
        let mut seen_gids: DetHashSet<u32> = DetHashSet::default();
        let mut pts: Vec<(f64, f64, u32)> = Vec::new();
        for &edge_index in &cycle.edge_indices {
            let Some(gids) = edge_global_indices.get(&edge_index) else {
                return Ok(false);
            };
            for &g in gids {
                if !seen_gids.insert(g) {
                    continue;
                }
                let (u, v) = project(merged.positions[g as usize]);
                pts.push((u, v, g));
            }
        }
        if pts.len() < 3 {
            return Ok(false);
        }
        raw.push(pts);
    }

    // Both rims must be constant in the SAME parameter: constant-v (latitude
    // rims, swept along the tube angle) or constant-u (tube rims, swept along
    // the ring angle).
    let spread_of = |pts: &[(f64, f64, u32)], pick_u: bool| -> (f64, f64) {
        let angles: Vec<f64> = pts
            .iter()
            .map(|&(u, v, _)| if pick_u { u } else { v })
            .collect();
        circ_mean_spread(&angles)
    };
    let (u_stats0, v_stats0) = (spread_of(&raw[0], true), spread_of(&raw[0], false));
    let (u_stats1, v_stats1) = (spread_of(&raw[1], true), spread_of(&raw[1], false));
    let lat_mode = if v_stats0.1 <= 1e-6 && v_stats1.1 <= 1e-6 {
        true
    } else if u_stats0.1 <= 1e-6 && u_stats1.1 <= 1e-6 {
        false
    } else {
        return Ok(false);
    };
    if if lat_mode {
        cycles_u.is_none()
    } else {
        cycles_v.is_none()
    } {
        return Ok(false);
    }
    let (lvl0, lvl1) = if lat_mode {
        (v_stats0.0, v_stats1.0)
    } else {
        (u_stats0.0, u_stats1.0)
    };

    // Rings keyed by the wrapping parameter, sorted, covering its full circle.
    let mut rims: Vec<LatRing> = Vec::with_capacity(2);
    for pts in &raw {
        let mut ring: LatRing = pts
            .iter()
            .map(|&(u, v, g)| if lat_mode { (u, g) } else { (v, g) })
            .collect();
        ring.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let max_gap = ring
            .windows(2)
            .map(|w| w[1].0 - w[0].0)
            .chain(std::iter::once(ring[0].0 + TAU - ring[ring.len() - 1].0))
            .fold(0.0_f64, f64::max);
        if max_gap > std::f64::consts::PI {
            return Ok(false);
        }
        rims.push(ring);
    }

    // The seam arc's midpoint picks which of the two swept-parameter arcs
    // between the rims the band covers.
    let seam_edge = topo.edge(seam_eid)?;
    let sp = topo.vertex(seam_edge.start())?.point();
    let ep = topo.vertex(seam_edge.end())?.point();
    let (d0, d1) = crate::authoritative_edge_domain(seam_edge, "torus band seam")?;
    let seam_mid = seam_edge
        .curve()
        .evaluate_with_endpoints(f64::midpoint(d0, d1), sp, ep);
    let (mid_u, mid_v) = project(seam_mid);
    let mid = if lat_mode { mid_v } else { mid_u };
    let fwd_span = (lvl1 - lvl0).rem_euclid(TAU);
    if fwd_span < 1e-9 || (TAU - fwd_span) < 1e-9 {
        return Ok(false);
    }
    let mid_off = (mid - lvl0).rem_euclid(TAU);
    let sweep = if mid_off <= fwd_span {
        fwd_span
    } else {
        -(TAU - fwd_span)
    };

    // Interior rows along the swept parameter; each row wraps the other
    // parameter's full circle.
    let (sweep_radius, wrap_radius) = if lat_mode {
        (
            torus.minor_radius(),
            torus.major_radius() + torus.minor_radius(),
        )
    } else {
        (
            torus.major_radius() + torus.minor_radius(),
            torus.minor_radius(),
        )
    };
    let n_rows =
        segments_for_chord_deviation_a(sweep_radius, sweep.abs(), deflection, angular_tol, true)
            .max(1);
    let full_circle_cols =
        segments_for_chord_deviation_a(wrap_radius, TAU, deflection, angular_tol, true);
    let n_cols = rims[0].len().max(rims[1].len()).max(full_circle_cols);

    // Same work bound the CDT interior path applies. A band mesher declines
    // rather than erroring: the caller then routes the face to a path that
    // carries the bound itself, instead of the whole tessellation failing.
    if validate_interior_grid_size(n_cols, n_rows).is_err() {
        return Ok(false);
    }

    let emit = make_band_emit(&project, &surf_normal);
    let mut prev_ring: LatRing = rims[0].clone();
    for i in 1..n_rows {
        #[allow(clippy::cast_precision_loss)]
        let t = i as f64 / n_rows as f64;
        let level = lvl0 + sweep * t;
        let mut row: LatRing = Vec::with_capacity(n_cols);
        for j in 0..n_cols {
            #[allow(clippy::cast_precision_loss)]
            let a = TAU * (j as f64) / (n_cols as f64);
            let (u, v) = if lat_mode { (a, level) } else { (level, a) };
            let p = surf_eval(u, v);
            let key = point_merge_key(p, MERGE_GRID);
            let gid = *point_to_global.entry(key).or_insert_with(|| {
                #[allow(clippy::cast_possible_truncation)]
                let idx = merged.positions.len() as u32;
                merged.positions.push(p);
                merged.normals.push(surf_normal(u, v));
                idx
            });
            row.push((a, gid));
        }
        stitch_rings(merged, &prev_ring, &row, &emit);
        prev_ring = row;
    }
    stitch_rings(merged, &prev_ring, &rims[1], &emit);
    Ok(true)
}

/// A boundary ring of a latitude band: each entry is `(u_angle, global_id)`,
/// with `u_angle ∈ [0, 2π)`. Sorted ascending by angle so two rings align by
/// longitude during stitching.
type LatRing = Vec<(f64, u32)>;
type WindingRing = (LatRing, f64);

/// Relative rounding band, in units of `f64::EPSILON` of the larger
/// longitude, inside which [`stitch_rings`] treats two ring vertices as one
/// column: 16 ε is 16–32 ulp, about 2.2e-14 rad at 2π. That covers the 1–4
/// ulp by which `atan2` differs between libm implementations. Larger gaps keep
/// their order: rounding accumulated along rings of thousands of vertices
/// (up to ~1e-12 rad, identical on every target) and near-coincident columns
/// of unequal rings (8e-14 rad and up in the workspace suites).
const STITCH_TIE_EPSILONS: f64 = 16.0;

/// Whether `stitch_rings` advances the lower ring: its next longitude comes
/// first, or ties the upper ring's within the rounding band.
fn stitch_advances_lower(lo_next: f64, hi_next: f64) -> bool {
    // A finished ring's next longitude is +inf: it must never tie.
    lo_next <= hi_next
        || (lo_next.is_finite()
            && hi_next.is_finite()
            && lo_next - hi_next
                <= STITCH_TIE_EPSILONS * f64::EPSILON * lo_next.abs().max(hi_next.abs()))
}

fn single_period_winding(angles: &[f64]) -> Option<f64> {
    use std::f64::consts::{PI, TAU};

    if angles.len() < 2 {
        return None;
    }
    let unwrap_delta = |from: f64, to: f64| {
        let delta = to - from;
        delta - TAU * ((delta + PI) / TAU).floor()
    };
    let winding = angles
        .windows(2)
        .fold(0.0, |acc, pair| acc + unwrap_delta(pair[0], pair[1]))
        + unwrap_delta(angles[angles.len() - 1], angles[0]);
    ((winding.abs() - TAU).abs() <= 1.0e-6).then_some(winding)
}

#[cfg(test)]
fn has_single_period_winding(angles: &[f64]) -> bool {
    single_period_winding(angles).is_some()
}

/// Collect a torus face wire's boundary as a ring of `(tube-angle v, shared gid)`
/// sorted by `v`, taking the SHARED global vertices (so the ring shares the
/// notch walls' vertices) and projecting to the torus `(u, v)`. Accepts edges of
/// any curve type (the notch seam arcs are NURBS). Returns `None` if any edge is
/// missing from the shared pool, or its ordered edge samples do not have a
/// single full-period winding in `v`.
fn collect_torus_phi_ring(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    torus: &remus_math::surfaces::ToroidalSurface,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &TriangleMesh,
) -> Result<Option<WindingRing>, crate::OperationsError> {
    let wire = topo.wire(wire_id)?;
    let mut gids: Vec<u32> = Vec::new();
    let mut phi_path = Vec::new();
    for oe in wire.edges() {
        let Some(edge_gids) = edge_global_indices.get(&oe.edge().index()) else {
            return Ok(None);
        };
        gids.extend_from_slice(edge_gids);
        let edge = topo.edge(oe.edge())?;
        let (start, end) = (
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        let (d0, d1) = crate::authoritative_edge_domain(edge, "torus notch rim")?;
        for k in 0..=8 {
            let f = f64::from(k) / 8.0;
            let fraction = if oe.is_forward() { f } else { 1.0 - f };
            let t = d0 + (d1 - d0) * fraction;
            let point = edge.curve().evaluate_with_endpoints(t, start, end);
            phi_path.push(torus.project_point(point).1);
        }
    }
    let Some(winding) = single_period_winding(&phi_path) else {
        return Ok(None);
    };
    let mut seen: DetHashSet<u32> = DetHashSet::default();
    let mut ring: Vec<(f64, u32)> = Vec::with_capacity(gids.len());
    for g in gids {
        if !seen.insert(g) {
            continue;
        }
        let (_, v) = torus.project_point(merged.positions[g as usize]);
        ring.push((v, g));
    }
    if ring.len() < 3 {
        return Ok(None);
    }
    ring.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    Ok(Some((ring, winding)))
}

/// Tube angles where a notch-band boundary's ring angle turns around: local
/// extrema of its v-sorted `(v, u)` table with a sustained run on both sides,
/// so single-sample projection noise cannot nominate a fold. Only folds that
/// persist over several samples can be spanned by a uniform interior column.
fn table_u_fold_vs(table: &[(f64, f64)]) -> Vec<f64> {
    const RUN: usize = 3;
    const PROM: f64 = 1e-4;
    let n = table.len();
    if n < 7 {
        return Vec::new();
    }
    let mut out = Vec::new();
    for i in 0..n {
        let cur = table[i].1;
        // Sustained monotone runs on both sides (periodic indices).
        let mut down0 = true;
        let mut up0 = true;
        let mut down1 = true;
        let mut up1 = true;
        for k in 1..=RUN {
            let a = table[(i + n - k) % n].1;
            let b = table[(i + n - k + 1) % n].1;
            if b <= a {
                up0 = false;
            }
            if b >= a {
                down0 = false;
            }
            let c = table[(i + k - 1) % n].1;
            let d = table[(i + k) % n].1;
            if d <= c {
                up1 = false;
            }
            if d >= c {
                down1 = false;
            }
        }
        let is_max = up0 && down1;
        let is_min = down0 && up1;
        if !(is_max || is_min) {
            continue;
        }
        let prom = if is_max {
            let lo = (1..=RUN)
                .map(|k| table[(i + n - k) % n].1.min(table[(i + k) % n].1))
                .fold(f64::INFINITY, f64::min);
            cur - lo
        } else {
            let hi = (1..=RUN)
                .map(|k| table[(i + n - k) % n].1.max(table[(i + k) % n].1))
                .fold(f64::NEG_INFINITY, f64::max);
            hi - cur
        };
        if prom > PROM {
            out.push(table[i].0);
        }
    }
    // One column per corner: merge detections within 0.02 rad of tube angle.
    out.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mut merged: Vec<f64> = Vec::with_capacity(out.len());
    for v in out {
        if merged.last().is_none_or(|&last| (v - last).abs() > 0.02) {
            merged.push(v);
        }
    }
    merged
}

/// Tessellate a `torus ± box`-style notch band: a toroidal patch that
/// WRAPS the tube angle `v` fully and is bounded by TWO `v`-wrapping seam-arc
/// loops at the two ends of a ring-angle (`u`) span (the box notch's `±y` walls).
/// The band is swept structurally along `u` from one boundary loop to the other
/// material side selected by the outer loop's winding and outer/inner role,
/// with full-`v` interior rings. Swapping the already-oriented outer and inner
/// loops therefore selects the complementary band. Both boundary loops use
/// their SHARED wall vertices, so the band and the plane notch walls meet
/// crack-free (watertight). Returns
/// `false` (defer to the CDT path) for any torus face that is not this
/// two-`v`-loop notch band.
///
/// Distinct from [`tessellate_latitude_band_shared`]: there the two boundaries
/// are constant-`v` latitude circles swept along `v`; here they wrap `v` and the
/// sweep is along `u`.
pub(super) fn tessellate_torus_notch_band(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    use std::f64::consts::{PI, TAU};
    let FaceSurface::Torus(torus) = face_data.surface() else {
        return Ok(false);
    };
    if face_data.inner_wires().len() != 1 {
        return Ok(false);
    }
    // A rim that folds back over the tube angle is no function of it: the
    // rows below, swept across `v`-sorted rings, would join samples the wire
    // does not join.
    if torus_folded_band::tessellate_folded_torus_band(
        topo,
        face_data,
        torus,
        deflection,
        angular_tol,
        edge_global_indices,
        merged,
        point_to_global,
    )? {
        return Ok(true);
    }
    let t1 = torus.clone();
    let t2 = torus.clone();
    let project = move |p: Point3| t1.project_point(p);
    let surf_normal = move |u: f64, v: f64| t2.normal(u, v);

    // Both boundary loops wrap the tube (v) once, with their shared wall gids.
    let Some((ring_a, outer_winding)) = collect_torus_phi_ring(
        topo,
        face_data.outer_wire(),
        torus,
        edge_global_indices,
        merged,
    )?
    else {
        return Ok(false);
    };
    let Some((ring_b, _inner_winding)) = collect_torus_phi_ring(
        topo,
        face_data.inner_wires()[0],
        torus,
        edge_global_indices,
        merged,
    )?
    else {
        return Ok(false);
    };

    // Ring angle u of each loop as a function of the tube angle v: piecewise
    // linear over the loop's v-sorted shared vertices, unwrapped about the
    // loop's mean u. A loop sits at a u-BAND where a tool wall cuts the tube,
    // but it need not sit at one u: an oblique wall's composite loop (a wall
    // arc plus a cap arc) wanders ~13° of ring angle (B39's oblique torus–cone
    // cell). Interior rows at CONSTANT u, started past each loop's u-spread,
    // stitched every loop vertex to one far row — flat triangles ~0.8 long
    // across the curved tube, 3e-2 off the surface at a 5e-4 request and ~1 %
    // of the band's volume. Rows are therefore RULED between the loops at each
    // v, so every stitch stays local.
    let mean_u = |ring: &[(f64, u32)]| -> f64 {
        let (mut sx, mut sy) = (0.0, 0.0);
        for &(_, g) in ring {
            let (u, _) = project(merged.positions[g as usize]);
            sx += u.cos();
            sy += u.sin();
        }
        sy.atan2(sx).rem_euclid(TAU)
    };
    let wrap_pi = |d: f64| (d + PI).rem_euclid(TAU) - PI;
    let u_table = |ring: &[(f64, u32)], mean: f64| -> Vec<(f64, f64)> {
        ring.iter()
            .map(|&(v, g)| {
                let (u, _) = project(merged.positions[g as usize]);
                (v, mean + wrap_pi(u - mean))
            })
            .collect()
    };
    // Periodic linear interpolation of a v-sorted `(v, u)` table.
    let u_at = |table: &[(f64, f64)], v: f64| -> f64 {
        let n = table.len();
        let i = table.partition_point(|&(tv, _)| tv <= v);
        let (lo, hi) = if i == 0 || i == n {
            let (lv, lu) = table[n - 1];
            let (hv, hu) = table[0];
            ((lv, lu), (hv + TAU, hu))
        } else {
            (table[i - 1], table[i])
        };
        let vq = if v < lo.0 { v + TAU } else { v };
        let dv = hi.0 - lo.0;
        if dv <= f64::EPSILON {
            return f64::midpoint(lo.1, hi.1);
        }
        lo.1 + (hi.1 - lo.1) * ((vq - lo.0) / dv)
    };
    let table_a = u_table(&ring_a, mean_u(&ring_a));
    let table_b = u_table(&ring_b, mean_u(&ring_b));

    // The outer loop's v-winding selects the material side by the
    // oriented-surface boundary rule: positive v runs keep decreasing u;
    // negative v runs keep increasing u. `delta(v)` is the signed ring-angle
    // run from loop A to loop B across the kept band at tube angle v.
    let increasing = outer_winding < 0.0;
    let delta = |v: f64| -> f64 {
        let (ua, ub) = (u_at(&table_a, v), u_at(&table_b, v));
        if increasing {
            (ub - ua).rem_euclid(TAU)
        } else {
            -(ua - ub).rem_euclid(TAU)
        }
    };

    // v-resolution: a full tube circle.
    let n_v =
        segments_for_chord_deviation_a(torus.minor_radius(), TAU, deflection, angular_tol, true)
            .max(8);
    #[allow(clippy::cast_precision_loss)]
    let row_v = |j: usize| TAU * (j as f64) / (n_v as f64);
    // B70: a loop crossing a box edge turns around in ring angle, so its
    // `u(v)` table has a fold (local extremum) at the corner. A uniform-v
    // interior row straddling the fold fans one apex across the whole corner;
    // those fan triangles overlap the neighbour wall's side of the shared
    // edge and reuse its directed edge instead of opposing it (an index-open
    // mesh whose welded positions still agree). Break the interior sampling
    // at every significant fold so no fan spans one.
    let mut col_v: Vec<f64> = (0..n_v).map(row_v).collect();
    for table in [&table_a, &table_b] {
        for fv in table_u_fold_vs(table) {
            if col_v.iter().all(|&v| (v - fv).abs() > 1e-9) {
                col_v.push(fv);
            }
        }
    }
    col_v.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let deltas: Vec<f64> = col_v.iter().map(|&v| delta(v)).collect();
    // Loops touching (or crossing) in u bound no band here: defer.
    if deltas
        .iter()
        .any(|d| d.abs() < 1e-6 || d.abs() > TAU - 1e-6)
    {
        return Ok(false);
    }
    let span = deltas.iter().fold(0.0_f64, |m, d| m.max(d.abs()));

    // Interior rows stepped across the band, counted from chord deviation over
    // the band's widest u-arc-length (radius ≈ R, the ring).
    let n_u =
        segments_for_chord_deviation_a(torus.major_radius(), span, deflection, angular_tol, true)
            .max(2);

    // Same work bound the CDT interior path applies. A band mesher declines
    // rather than erroring: the caller then routes the face to a path that
    // carries the bound itself, instead of the whole tessellation failing.
    let n_v_cols = col_v.len();
    if !torus_band_within_grid_limit(n_u, n_v_cols) {
        return Ok(false);
    }

    // Interior row `s` (0 < s < 1 of the way from loop A to loop B), sorted by
    // v, of fresh vertices.
    let build_row =
        |s: f64, merged: &mut TriangleMesh, point_to_global: &mut PointMergeMap| -> LatRing {
            let mut row: LatRing = Vec::with_capacity(n_v_cols);
            for (&v, &d) in col_v.iter().zip(deltas.iter()) {
                let u = (u_at(&table_a, v) + s * d).rem_euclid(TAU);
                let p = torus.evaluate(u, v);
                let key = point_merge_key(p, MERGE_GRID);
                let gid = *point_to_global.entry(key).or_insert_with(|| {
                    let idx = merged.positions.len() as u32;
                    merged.positions.push(p);
                    merged.normals.push(surf_normal(u, v));
                    idx
                });
                row.push((v, gid));
            }
            row.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            row
        };

    let emit = make_band_emit(&project, &surf_normal);
    let idx_start = merged.indices.len();

    // Stitch ring_a -> interior rows -> ring_b. All rings sorted by v; `v` is the
    // ring parameter passed to `stitch_rings` (it walks the shared tube angle).
    let mut prev: LatRing = ring_a;
    for iu in 1..n_u {
        #[allow(clippy::cast_precision_loss)]
        let row = build_row(iu as f64 / n_u as f64, merged, point_to_global);
        stitch_rings(merged, &prev, &row, &emit);
        prev = row;
    }
    stitch_rings(merged, &prev, &ring_b, &emit);

    // Orient the whole band once against the torus outward normal.
    orient_triangle_run(merged, idx_start, &project, &surf_normal);
    Ok(true)
}

/// Tessellate a sphere/torus latitude band (the annular region between two
/// constant-`v` full-revolution boundaries) as a structured UV grid.
///
/// The CDT path cannot bound this band: each constant-`v` latitude boundary
/// projects to a back-and-forth horizontal segment of zero UV area, so the
/// 2D polygon degenerates and the triangulation fills the removed polar cap
/// (the tunnel mouth on a bored sphere is skinned over). Like the cylinder/cone
/// `tessellate_revolution_band_shared`, this builds the band directly from the
/// shared boundary vertices instead.
///
/// Unlike the ruled cylinder/cone band (whose two rims connect directly because
/// the surface is straight in `v`), a sphere/torus band bulges between its two
/// latitudes, so intermediate latitude rows are inserted until the chord error
/// in `v` stays within `deflection`. The two boundary rows reuse the shared rim
/// global vertex IDs (watertight by construction); interior-row vertices are new
/// face-local points evaluated on the surface across the full `u` ring.
///
/// Returns `Ok(true)` when the face is such a band and was handled here, else
/// `Ok(false)` (the caller then takes the CDT/snap path). Detection is
/// deliberately conservative: a face qualifies only if its surface is a sphere
/// or torus, it has exactly one inner wire, and both the outer and inner wires
/// are closed full-revolution loops. One boundary must have constant latitude;
/// the other may vary monotonically around longitude, including a qualified
/// NURBS section. Shared rim vertices keep the adjacent faces watertight.
#[allow(clippy::too_many_lines)]
pub(super) fn tessellate_latitude_band_shared(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    if face_data.inner_wires().len() != 1 {
        return Ok(false);
    }

    // The sphere whose chart the band is meshed in: the stored carrier, or the
    // one framed about the outer wire's plane. The collar's winding test reads
    // its offsets about this chart's axis, the one its samples are sorted by.
    let mut sphere_chart = None;
    let (project, surf_eval, surf_normal): (ProjectFn, EvalFn, NormalFn) = match face_data.surface()
    {
        FaceSurface::Sphere(s) => {
            let mut axis = remus_math::vec::Vec3::new(0.0, 0.0, 0.0);
            let wire = topo.wire(face_data.outer_wire())?;
            let points: Vec<_> = wire
                .edges()
                .iter()
                .map(|oe| {
                    let e = topo.edge(oe.edge())?;
                    Ok(topo.vertex(oe.oriented_start(e))?.point() - s.center())
                })
                .collect::<Result<_, remus_topology::TopologyError>>()?;
            for i in 0..points.len() {
                axis += points[i].cross(points[(i + 1) % points.len()]);
            }
            let planar_polygon = wire.edges().iter().all(|oe| {
                topo.edge(oe.edge())
                    .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
            });
            let framed = axis
                .normalize()
                .ok()
                .filter(|axis| {
                    planar_polygon && {
                        points
                            .iter()
                            .all(|p| p.dot(*axis).abs() < s.radius() * 1e-9)
                    }
                })
                .and_then(|axis| {
                    remus_math::surfaces::SphericalSurface::with_axis(s.center(), s.radius(), axis)
                        .ok()
                });
            let s = framed.as_ref().unwrap_or(s);
            sphere_chart = Some(s.clone());
            let (s1, s2, s3) = (s.clone(), s.clone(), s.clone());
            (
                Box::new(move |p| s1.project_point(p)),
                Box::new(move |u, v| s2.evaluate(u, v)),
                Box::new(move |u, v| s3.normal(u, v)),
            )
        }
        FaceSurface::Torus(t) => {
            let (t1, t2, t3) = (t.clone(), t.clone(), t.clone());
            (
                Box::new(move |p| t1.project_point(p)),
                Box::new(move |u, v| t2.evaluate(u, v)),
                Box::new(move |u, v| t3.normal(u, v)),
            )
        }
        // B24: exhaustive over `FaceSurface` — only sphere/torus
        // caps admit the structured sweep; planes, cylinders,
        // cones, and NURBS keep the fallback path.
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_) => return Ok(false),
    };

    let band_radius = match face_data.surface() {
        FaceSurface::Sphere(s) => s.radius(),
        FaceSurface::Torus(t) => t.minor_radius(),
        // B24: exhaustive over `FaceSurface` — only sphere/torus
        // caps reach this sweep; planes, cylinders, cones, and
        // NURBS keep the fallback path.
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_) => return Ok(false),
    };
    let emit = make_band_emit(project.as_ref(), surf_normal.as_ref());
    let full_circle_cols = segments_for_chord_deviation_a(
        band_radius,
        std::f64::consts::TAU,
        deflection,
        angular_tol,
        true,
    );

    let outer_wid = face_data.outer_wire();
    let inner_wid = face_data.inner_wires()[0];

    // Case 1 — both boundaries are single constant-v latitude circles (the
    // bored-quadric band, e.g. sphere − through-cylinder). Sweep constant-v
    // interior rows between them.
    let outer_const = collect_constant_v_ring(
        topo,
        outer_wid,
        project.as_ref(),
        edge_global_indices,
        merged,
    )?;
    let inner_const = collect_constant_v_ring(
        topo,
        inner_wid,
        project.as_ref(),
        edge_global_indices,
        merged,
    )?;

    if let (Some((v_outer, ring_outer)), Some((v_inner, ring_inner))) = (&outer_const, &inner_const)
    {
        let mut rings = [
            (*v_outer, ring_outer.clone()),
            (*v_inner, ring_inner.clone()),
        ];
        rings.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let (v_lo, ring_lo) = (&rings[0].0, &rings[0].1);
        let (v_hi, ring_hi) = (&rings[1].0, &rings[1].1);
        let (v_lo, v_hi) = (*v_lo, *v_hi);
        if (v_hi - v_lo).abs() < 1e-9 {
            return Ok(false);
        }
        let n_v =
            segments_for_chord_deviation_a(band_radius, v_hi - v_lo, deflection, angular_tol, true)
                .max(1);
        let n_u_interior = ring_lo.len().max(ring_hi.len()).max(full_circle_cols);

        // Same work bound the CDT interior path applies. A band mesher declines
        // rather than erroring: the caller then routes the face to a path that
        // carries the bound itself, instead of the whole tessellation failing.
        if validate_interior_grid_size(n_u_interior, n_v).is_err() {
            return Ok(false);
        }
        let mut prev_ring: LatRing = ring_lo.clone();
        for iv in 1..n_v {
            #[allow(clippy::cast_precision_loss)]
            let t = iv as f64 / n_v as f64;
            let v = v_lo + (v_hi - v_lo) * t;
            let row = build_interior_row(
                v,
                n_u_interior,
                surf_eval.as_ref(),
                surf_normal.as_ref(),
                merged,
                point_to_global,
            );
            stitch_rings(merged, &prev_ring, &row, &emit);
            prev_ring = row;
        }
        stitch_rings(merged, &prev_ring, ring_hi, &emit);
        return Ok(true);
    }

    // A collar can have its variable boundary on either wire: a scalloped
    // outer floor around a latitude cap, or a polar pocket inside an equator.
    // Interpolate each longitude column between the two boundaries.
    let (v_cap, cap_ring, variable_wid) = if let Some((v, ring)) = inner_const {
        (v, ring, outer_wid)
    } else if let Some((v, ring)) = outer_const {
        (v, ring, inner_wid)
    } else {
        return Ok(false);
    };
    // A boundary sample's offset from the carrier's axis, in the plane normal
    // to it: the variable ring must wind that axis (B366). The offset is read
    // from the sample's position, not back from its latitude (`asin` of a
    // height near the pole turns a rounding `e` of the height into an offset
    // error of `sqrt(2 r e)`, 5e-4 for an r6 sphere 1e5 out), so the
    // clearance only has to cover a few roundings of a coordinate at the
    // carrier's placement. A sphere's offsets are read about the axis of the
    // chart the band is meshed in (`sphere_chart`): its samples are sorted by
    // that chart's longitude, which need not be the stored carrier's.
    let roundings = |centre: Point3, extent: f64| {
        let magnitude = centre.x().abs().max(centre.y().abs()).max(centre.z().abs()) + extent;
        64.0 * f64::EPSILON * magnitude
    };
    let (axis_offset, clearance): (ProjectFn, f64) = match face_data.surface() {
        FaceSurface::Sphere(s) => {
            let s = sphere_chart.as_ref().unwrap_or(s);
            let (centre, x_axis, y_axis) = (s.center(), s.x_axis(), s.y_axis());
            (
                Box::new(move |p: Point3| {
                    let d = p - centre;
                    (x_axis.dot(d), y_axis.dot(d))
                }),
                roundings(centre, s.radius()),
            )
        }
        FaceSurface::Torus(t) => {
            let (centre, x_axis, y_axis) = (t.center(), t.x_axis(), t.y_axis());
            (
                Box::new(move |p: Point3| {
                    let d = p - centre;
                    (x_axis.dot(d), y_axis.dot(d))
                }),
                roundings(centre, t.major_radius().abs() + t.minor_radius()),
            )
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_) => return Ok(false),
    };
    let Some((floor, max_gap)) = collect_var_v_ring(
        topo,
        variable_wid,
        project.as_ref(),
        axis_offset.as_ref(),
        clearance,
        edge_global_indices,
        merged,
    )?
    else {
        return Ok(false);
    };
    // Near a pole, adjacent rim samples can span a large longitude
    // interval. Sweeping those columns out to the equator would carry
    // the same angular gap into every row, violating the chord budget.
    // Prefer the checked hemisphere chart for a tilted circular hole.
    // If that chart declines, keep the collar's boundary-preserving path.
    #[allow(clippy::cast_precision_loss)]
    let coarse_at_equator = max_gap * full_circle_cols as f64 > std::f64::consts::TAU;
    if variable_wid == inner_wid
        && coarse_at_equator
        && let FaceSurface::Sphere(sphere) = face_data.surface()
        && let [rim] = topo.wire(inner_wid)?.edges()
        && matches!(topo.edge(rim.edge())?.curve(), EdgeCurve::Circle(_))
        && tessellate_sphere_holed_hemisphere_shared(
            topo,
            face_data,
            sphere,
            deflection,
            angular_tol,
            edge_global_indices,
            merged,
            point_to_global,
        )?
    {
        return Ok(true);
    }
    // The collar must straddle the cap (the floor sits on the far side of the
    // cap latitude). Reject a near-flat outer wire (would be Case 1).
    let floor_v_min = floor.iter().map(|r| r.1).fold(f64::INFINITY, f64::min);
    let floor_v_max = floor.iter().map(|r| r.1).fold(f64::NEG_INFINITY, f64::max);
    if (floor_v_max - floor_v_min) <= 1e-6 {
        return Ok(false); // constant-v outer — Case 1 already tried it
    }
    let floor_v_near = if (v_cap - floor_v_max).abs() >= (v_cap - floor_v_min).abs() {
        floor_v_max
    } else {
        floor_v_min
    };
    if (v_cap - floor_v_near).abs() < 1e-9 {
        return Ok(false);
    }

    // The outer (scalloped) ring is the lower boundary; sweep up to the cap.
    // Use the absolute band height: the floor can sit above the cap latitude
    // (a southern collar), and a negative range trips the chord-deviation
    // helper's `<= 0` fallback (a fixed count) instead of scaling with height.
    let n_v = segments_for_chord_deviation_a(
        band_radius,
        (v_cap - floor_v_near).abs(),
        deflection,
        angular_tol,
        true,
    )
    .max(1);

    // Same work bound the CDT interior path applies. A band mesher declines
    // rather than erroring: the caller then routes the face to a path that
    // carries the bound itself, instead of the whole tessellation failing.
    if validate_interior_grid_size(floor.len().max(cap_ring.len()), n_v).is_err() {
        return Ok(false);
    }

    // Lower boundary ring as a LatRing (drop the v component; the gid carries
    // the shared scalloped-floor vertex).
    let floor_ring: LatRing = floor.iter().map(|&(u, _, g)| (u, g)).collect();

    // Emit the collar's triangles in the rings' consistent walk order WITHOUT a
    // per-triangle normal flip, then orient the whole collar once below. (The
    // per-triangle normal fix that the bored-band path uses is unstable for the
    // thin stitch triangles bridging the clustered floor to the even cap — it
    // flips neighbours inconsistently. A single decision keeps the collar a
    // coherent 2-manifold.)
    let collar_idx_start = merged.indices.len();
    let emit_raw = |merged: &mut TriangleMesh, a: u32, b: u32, c: u32| {
        if a == b || b == c || a == c {
            return;
        }
        let (pa, pb, pc) = (
            merged.positions[a as usize],
            merged.positions[b as usize],
            merged.positions[c as usize],
        );
        if (pb - pa).cross(pc - pa).length() < 1e-20 {
            return;
        }
        merged.indices.extend_from_slice(&[a, b, c]);
    };

    // Connect the floor to each interior row as COLUMN-ALIGNED quad strips
    // (same longitudes, same count), then zipper only the topmost interior row
    // to the cap (different longitude sampling) with `stitch_rings`.
    let mut prev_ring: LatRing = floor_ring;
    for iv in 1..n_v {
        #[allow(clippy::cast_precision_loss)]
        let t = iv as f64 / n_v as f64;
        let row = build_collar_row(
            &floor,
            v_cap,
            t,
            surf_eval.as_ref(),
            surf_normal.as_ref(),
            merged,
            point_to_global,
        );
        emit_aligned_quad_strip(merged, &prev_ring, &row, &emit_raw);
        prev_ring = row;
    }
    stitch_rings(merged, &prev_ring, &cap_ring, &emit_raw);

    // Orient the collar as a whole: pick the best-conditioned triangle (largest
    // area), compare its geometric normal to the surface outward normal at its
    // centroid, and flip every collar triangle's winding if they disagree.
    orient_triangle_run(
        merged,
        collar_idx_start,
        project.as_ref(),
        surf_normal.as_ref(),
    );

    Ok(true)
}

/// Make a contiguous run of triangles (added from `idx_start` onward) wind
/// consistently outward. The run is already wound coherently (one orientation)
/// by construction; this only decides whether that single orientation needs a
/// global flip, using the largest-area triangle (most reliable normal) against
/// the surface outward normal at its centroid.
fn orient_triangle_run(
    merged: &mut TriangleMesh,
    idx_start: usize,
    project: &dyn Fn(Point3) -> (f64, f64),
    surf_normal: &dyn Fn(f64, f64) -> Vec3,
) {
    let mut best_area = 0.0_f64;
    let mut flip = false;
    let mut t = idx_start;
    while t + 3 <= merged.indices.len() {
        let (a, b, c) = (
            merged.indices[t],
            merged.indices[t + 1],
            merged.indices[t + 2],
        );
        let (pa, pb, pc) = (
            merged.positions[a as usize],
            merged.positions[b as usize],
            merged.positions[c as usize],
        );
        let geo = (pb - pa).cross(pc - pa);
        let area = geo.length();
        if area > best_area {
            best_area = area;
            let centroid = Point3::new(
                (pa.x() + pb.x() + pc.x()) / 3.0,
                (pa.y() + pb.y() + pc.y()) / 3.0,
                (pa.z() + pb.z() + pc.z()) / 3.0,
            );
            let (u, v) = project(centroid);
            flip = geo.dot(surf_normal(u, v)) < 0.0;
        }
        t += 3;
    }
    if flip {
        let mut t = idx_start;
        while t + 3 <= merged.indices.len() {
            merged.indices.swap(t + 1, t + 2);
            t += 3;
        }
    }
}

/// Connect two column-aligned rings (identical longitude order and count) as a
/// quad strip: column `i` of `lo` joins column `i` of `hi`. Each quad is split
/// into two triangles via the supplied `emit` closure. The collar path passes
/// `emit_raw` (no per-triangle winding correction — the whole run is oriented
/// once afterward by [`orient_triangle_run`], which is stable for the thin
/// stitch triangles). Watertight by construction when the rings share columns.
fn emit_aligned_quad_strip(
    merged: &mut TriangleMesh,
    lo: &LatRing,
    hi: &LatRing,
    emit: &impl Fn(&mut TriangleMesh, u32, u32, u32),
) {
    let n = lo.len();
    if n < 2 || hi.len() != n {
        // Counts diverged (a merged-away duplicate column) — fall back to the
        // longitude zipper, which tolerates unequal counts.
        stitch_rings(merged, lo, hi, emit);
        return;
    }
    for i in 0..n {
        let j = (i + 1) % n;
        let (l0, l1) = (lo[i].1, lo[j].1);
        let (h0, h1) = (hi[i].1, hi[j].1);
        emit(merged, l0, l1, h1);
        emit(merged, l0, h1, h0);
    }
}

/// Collect a wire's shared boundary vertices as a `(v_level, ring)` pair, or
/// `None` if the wire is not a closed full-revolution loop at a single constant
/// `v` (built only from `Line`/`Circle` edges).
fn collect_constant_v_ring(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    project: &dyn Fn(Point3) -> (f64, f64),
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &TriangleMesh,
) -> Result<Option<(f64, LatRing)>, crate::OperationsError> {
    let wire = topo.wire(wire_id)?;
    let mut gids: Vec<u32> = Vec::new();
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        match e.curve() {
            EdgeCurve::Line | EdgeCurve::Circle(_) => {}
            // B24: exhaustive over `EdgeCurve` — only line/circle
            // edges bound a constant-v ring; ellipses, NURBS, and
            // open conics decline.
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
        let Some(edge_gids) = edge_global_indices.get(&oe.edge().index()) else {
            return Ok(None);
        };
        for &g in edge_gids {
            gids.push(g);
        }
    }
    if gids.len() < 3 {
        return Ok(None);
    }

    // Deduplicate to unique global IDs and check they all sit at one constant v
    // while their longitudes cover the full circle (a full revolution).
    let mut seen: DetHashSet<u32> = DetHashSet::default();
    let mut ring: LatRing = Vec::with_capacity(gids.len());
    let mut v_sum = 0.0;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for g in gids {
        if !seen.insert(g) {
            continue;
        }
        let p = merged.positions[g as usize];
        let (u, v) = project(p);
        v_sum += v;
        v_min = v_min.min(v);
        v_max = v_max.max(v);
        ring.push((u, g));
    }
    if ring.len() < 3 {
        return Ok(None);
    }
    if (v_max - v_min) > 1e-6 {
        return Ok(None);
    }
    ring.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    // Full-revolution check: the largest angular gap between consecutive
    // longitudes (including the wrap-around) must be well under a full turn —
    // otherwise this is a partial arc, not a closed latitude loop.
    let max_gap = ring
        .windows(2)
        .map(|w| w[1].0 - w[0].0)
        .chain(std::iter::once(
            ring[0].0 + std::f64::consts::TAU - ring[ring.len() - 1].0,
        ))
        .fold(0.0_f64, f64::max);
    if max_gap > std::f64::consts::PI {
        return Ok(None);
    }

    let v_level = v_sum / ring.len() as f64;
    Ok(Some((v_level, ring)))
}

/// A boundary ring whose latitude varies with longitude: `(u_angle, v, gid)`
/// sorted ascending by `u_angle`. Used for a collar's scalloped outer wire (the
/// great-circle/seam-arc "floor" of a box∩sphere patch), which encircles
/// longitude fully but at a non-constant `v`.
type VarRing = Vec<(f64, f64, u32)>;

/// Collect a wire's longitude-sorted [`VarRing`] and largest longitude gap,
/// or `None` if the wire is not a closed loop winding the carrier's axis once,
/// monotonically in longitude (built only from lines, circles, or NURBS
/// sections). Unlike [`collect_constant_v_ring`], the latitude may vary with
/// longitude.
///
/// `axis_offset` maps a sample's position to its offset from the axis in the
/// plane normal to it. The samples, in wire order, must wind the axis once,
/// every sample clear of it and every step turning the same way by less than
/// a half turn, each beyond the rounding of reading the offsets (`clearance`
/// a few roundings of a coordinate). The collar is built by sorting the
/// samples by longitude, which keeps their wire order exactly when their
/// longitudes advance monotonically once round; a chord between two samples
/// may still pass near or across the axis at a coarse deflection, as it
/// could before B366. The clearance is not the deflection: a rim that passes
/// within the deflection of the axis but winds it still bounds a collar, and
/// the meshers after this one cannot all carry its trim. A loop through the
/// pole (a box wall through a sphere's axis, B366) has no defined longitude
/// there: it does not bound a collar, and a sort by longitude invents a
/// boundary its neighbours do not share.
fn collect_var_v_ring(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    project: &dyn Fn(Point3) -> (f64, f64),
    axis_offset: &dyn Fn(Point3) -> (f64, f64),
    clearance: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &TriangleMesh,
) -> Result<Option<(VarRing, f64)>, crate::OperationsError> {
    let wire = topo.wire(wire_id)?;
    let mut gids: Vec<u32> = Vec::new();
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        match e.curve() {
            EdgeCurve::Line | EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_) => {}
            // B24: exhaustive over `EdgeCurve` — only
            // line/circle/NURBS edges bound a variable-v ring;
            // ellipses and open conics decline.
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                return Ok(None);
            }
        }
        let Some(edge_gids) = edge_global_indices.get(&oe.edge().index()) else {
            return Ok(None);
        };
        if oe.is_forward() {
            gids.extend_from_slice(edge_gids);
        } else {
            gids.extend(edge_gids.iter().rev().copied());
        }
    }
    if gids.len() < 3 {
        return Ok(None);
    }
    let mut seen: DetHashSet<u32> = DetHashSet::default();
    let mut ring: VarRing = Vec::with_capacity(gids.len());
    for g in gids {
        if !seen.insert(g) {
            continue;
        }
        let (u, v) = project(merged.positions[g as usize]);
        ring.push((u, v, g));
    }
    if ring.len() < 3 {
        return Ok(None);
    }
    // Sorting by longitude keeps the boundary only for a loop that winds the
    // axis once and monotonically; sorting a reversing seam, or a loop that
    // never winds the axis, would invent a different boundary.
    let offsets: Vec<(f64, f64)> = ring
        .iter()
        .map(|&(_, _, g)| axis_offset(merged.positions[g as usize]))
        .collect();
    if !ring_winds_axis_once(&offsets, clearance) {
        return Ok(None);
    }
    ring.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    // Full-revolution check: the largest longitude gap (including wrap-around)
    // must be under a full turn — else it is a partial arc, not a closed loop.
    let max_gap = ring
        .windows(2)
        .map(|w| w[1].0 - w[0].0)
        .chain(std::iter::once(
            ring[0].0 + std::f64::consts::TAU - ring[ring.len() - 1].0,
        ))
        .fold(0.0_f64, f64::max);
    if max_gap > std::f64::consts::PI {
        return Ok(None);
    }
    Ok(Some((ring, max_gap)))
}

/// Whether a [`VarRing`]'s samples, given in wire order by their offsets from
/// the carrier's axis, wind the axis exactly once: every sample farther than
/// `clearance` from it, and every step between consecutive samples turning
/// the same way, by more than the rounding of the two samples' longitudes
/// and by less than a half turn by more than it (see [`collect_var_v_ring`]).
/// A sample `d` from the axis reads its longitude within `clearance / d`.
fn ring_winds_axis_once(planar: &[(f64, f64)], clearance: f64) -> bool {
    if !clearance.is_finite() || clearance <= 0.0 || planar.len() < 3 {
        return false;
    }
    let mut winding = 0.0_f64;
    let mut positive: Option<bool> = None;
    for (i, &(ax, ay)) in planar.iter().enumerate() {
        let (bx, by) = planar[(i + 1) % planar.len()];
        let (da, db) = (ax.hypot(ay), bx.hypot(by));
        if !(da > clearance && db > clearance) {
            return false;
        }
        // The turn from one sample to the next about the axis, in (-pi, pi].
        let delta = ax.mul_add(by, -(ay * bx)).atan2(ax.mul_add(bx, ay * by));
        let rounding = clearance / da + clearance / db + 8.0 * f64::EPSILON;
        if !(delta.abs() > rounding && delta.abs() < std::f64::consts::PI - rounding) {
            return false;
        }
        if *positive.get_or_insert(delta > 0.0) != (delta > 0.0) {
            return false;
        }
        winding += delta;
    }
    (winding.abs() - TAU).abs() <= 1e-6
}

/// Build an interior latitude row of `n` evenly-spaced new vertices at constant
/// `v`, returning them as a ring sorted by longitude.
fn build_interior_row(
    v: f64,
    n: usize,
    surf_eval: &dyn Fn(f64, f64) -> Point3,
    surf_normal: &dyn Fn(f64, f64) -> Vec3,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> LatRing {
    let mut row: LatRing = Vec::with_capacity(n);
    for i in 0..n {
        let u = std::f64::consts::TAU * (i as f64) / (n as f64);
        let p = surf_eval(u, v);
        let key = point_merge_key(p, MERGE_GRID);
        let gid = *point_to_global.entry(key).or_insert_with(|| {
            let idx = merged.positions.len() as u32;
            merged.positions.push(p);
            merged.normals.push(surf_normal(u, v));
            idx
        });
        row.push((u, gid));
    }
    row
}

/// Build a collar interior row at the floor ring's exact longitudes — one
/// column per floor vertex — each column's `v` interpolated a fraction `t` from
/// that floor vertex's `v` up to the constant cap latitude `v_cap`. Keeping the
/// interior rows column-aligned with the scalloped floor lets them connect as
/// clean quad strips (no longitude zippering, so the scallop corners — where
/// the floor dips to the seam — produce no flipped slivers).
fn build_collar_row(
    floor: &VarRing,
    v_cap: f64,
    t: f64,
    surf_eval: &dyn Fn(f64, f64) -> Point3,
    surf_normal: &dyn Fn(f64, f64) -> Vec3,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> LatRing {
    let mut row: LatRing = Vec::with_capacity(floor.len());
    for &(u, v_floor, _) in floor {
        let v = v_floor + (v_cap - v_floor) * t;
        let p = surf_eval(u, v);
        let key = point_merge_key(p, MERGE_GRID);
        let gid = *point_to_global.entry(key).or_insert_with(|| {
            let idx = merged.positions.len() as u32;
            merged.positions.push(p);
            merged.normals.push(surf_normal(u, v));
            idx
        });
        row.push((u, gid));
    }
    row
}

/// A vertex's position bits and the outward reference taken there.
type VertexReference = ([u64; 3], Vec3);

/// Emit a default-oriented (non-reversed) triangle, mirroring the orientation
/// convention of [`tessellate_revolution_band_shared`]: the geometric normal is
/// flipped to match the surface outward normal. The caller applies the global
/// `is_reversed` winding flip afterward.
fn make_band_emit<'a>(
    project: &'a dyn Fn(Point3) -> (f64, f64),
    surf_normal: &'a dyn Fn(f64, f64) -> Vec3,
) -> impl Fn(&mut TriangleMesh, u32, u32, u32) + 'a {
    // The outward reference at a vertex is a function of its position alone,
    // and a band vertex is in about six triangles: keep each vertex's value,
    // keyed by its index and checked against its position bits (a caller may
    // truncate and refill the pool), instead of projecting it per triangle.
    // Keyed by index in a map, not a vector over the pool: the pool is shared
    // by every face of a solid, and each face's emitter touches only its own
    // vertices.
    let reference = std::cell::RefCell::new(DetHashMap::<u32, VertexReference>::default());
    move |merged: &mut TriangleMesh, a: u32, b: u32, c: u32| {
        if a == b || b == c || a == c {
            return;
        }
        let (pa, pb, pc) = (
            merged.positions[a as usize],
            merged.positions[b as usize],
            merged.positions[c as usize],
        );
        let geo = (pb - pa).cross(pc - pa);
        if geo.length() < 1e-20 {
            return;
        }
        // Reference the outward normal at all three vertices (averaged), not just
        // `pa`: a thin stitch triangle bridging a clustered ring to an even one
        // can sit nearly tangent to the surface, where the single-vertex normal
        // makes `geo.dot(outward)` sign-unstable and flips the triangle relative
        // to its neighbours. The averaged normal is stable across the triangle.
        let mut reference = reference.borrow_mut();
        let mut n_at = |index: u32, p: Point3| -> Vec3 {
            let bits = [p.x().to_bits(), p.y().to_bits(), p.z().to_bits()];
            if let Some(&(cached, normal)) = reference.get(&index)
                && cached == bits
            {
                return normal;
            }
            let (u, v) = project(p);
            let normal = surf_normal(u, v);
            reference.insert(index, (bits, normal));
            normal
        };
        let outward = n_at(a, pa) + n_at(b, pb) + n_at(c, pc);
        let mut tri = [a, b, c];
        if geo.dot(outward) < 0.0 {
            tri.swap(1, 2);
        }
        merged.indices.extend_from_slice(&tri);
    }
}

/// Triangulate the band between two coaxial latitude rings, both sorted by
/// longitude in `[0, 2π)`, whose vertex counts/phases may differ. Walks both
/// rings forward in longitude, at each step advancing whichever ring's next
/// vertex has the smaller longitude (relative to a monotonically increasing
/// base) and emitting one triangle per advance. Watertight by construction:
/// every interior quad diagonal is shared by exactly two triangles, and after
/// `nl + nh` advances each ring has been traversed once back to its start.
///
/// Longitudes within a rounding band ([`STITCH_TIE_EPSILONS`]) are a tie,
/// which advances `lo`. Aligned rings (a cap's interior row against its boundary
/// ring) tie exactly, but a boundary longitude comes from `project_point`'s
/// `atan2`, whose last bit differs between the native C runtime and wasm32's
/// libm; a strict comparison then picked the quad diagonal by that rounding
/// noise, so the two targets meshed the same sphere differently (B36).
fn stitch_rings(
    merged: &mut TriangleMesh,
    lo: &LatRing,
    hi: &LatRing,
    emit: &impl Fn(&mut TriangleMesh, u32, u32, u32),
) {
    stitch_ring_triangles(lo, hi, |[a, b, c]| emit(merged, a, b, c));
}

/// How a triangle lies against the wall it is on.
struct Facing {
    /// Twice its area as seen from outside the wall, negative where it faces
    /// in.
    out: f64,
    /// Whether that is its own doing, and not the rounding of three corners in
    /// line or of a triangle seen edge on, as between samples of a level arc.
    plain: bool,
}

impl Facing {
    fn of([a, b, c]: [Point3; 3], normal: Vec3) -> Self {
        let cross = (b - a).cross(c - a);
        let (out, size) = (cross.dot(normal), cross.length());
        let longest = [b - a, c - b, a - c]
            .iter()
            .map(|side| side.dot(*side))
            .fold(0.0, f64::max);
        Self {
            out,
            plain: out.abs() > 1e-3 * size && size > 1e-9 * longest,
        }
    }
}

/// The triangles that join a band's two rims (see [`join_rims`]).
enum RimJoin {
    /// Joined in the order of the samples' angles: every triangle, its corners
    /// in the join's order, faces out alike, or in alike.
    ByAngle(Vec<[u32; 3]>),
    /// Joined by [`join_without_folds`]; every triangle wound for the band to
    /// face out.
    Reordered {
        triangles: Vec<[u32; 3]>,
        /// Whether some triangle lies folded all the same.
        folded: bool,
    },
}

/// Join the two rims of a cylinder or cone band by [`stitch_rings`]'s order,
/// or, where that folds, by [`join_without_folds`]. Either way the join has as
/// many triangles as the rims have samples.
///
/// A rim that climbs the wall nearly along a ruling (a hole's rim beside its
/// widest point) has the wall on one side of its step only, and the other
/// rim's sample next in angle may stand on the other: the triangle between
/// them lies folded over its neighbours. Turned over by itself to face out, it
/// would run its sides the same way as the three beside it.
///
/// `facing` says how far a triangle, its corners in the order given, faces out
/// of the wall.
fn join_rims(lo: &LatRing, hi: &LatRing, facing: impl Fn([u32; 3]) -> Facing) -> RimJoin {
    // The join orders the corners of all its triangles alike, so all of them
    // face out or, with the rims the other way up, all of them in.
    let mut triangles = Vec::with_capacity(lo.len() + hi.len());
    stitch_ring_triangles(lo, hi, |tri| triangles.push(tri));
    let out: Vec<f64> = triangles.iter().map(|&tri| facing(tri).out).collect();
    let side = out.iter().sum::<f64>().signum();
    if out.iter().all(|out| out * side >= 0.0) {
        return RimJoin::ByAngle(triangles);
    }
    let facing = |tri| {
        let Facing { out, plain } = facing(tri);
        Facing {
            out: out * side,
            plain,
        }
    };
    let mut triangles = join_without_folds(lo, hi, facing);
    let folded = triangles.iter().any(|&tri| facing(tri).out < 0.0);
    if side < 0.0 {
        for tri in &mut triangles {
            tri.swap(1, 2);
        }
    }
    RimJoin::Reordered { triangles, folded }
}

/// A rim's sample: which rim of the two, and its vertex.
type RimSample = (usize, u32);

/// The triangles that join two rims as [`stitch_rings`] does, but for the
/// steps where that folds (`facing` below zero).
///
/// The strip between two rims in the order of their samples' angles is a
/// polygon no upright line crosses twice, and one pass over the samples in
/// that order, keeping the run no triangle has yet cut off, fills it with
/// triangles between its own corners. A step that folds is left open: the
/// next samples of its rim close it from their side where they can (a tab is
/// filled along its foot), and else the other rim's next sample does. So no
/// triangle reaches further round than one step of either rim, and every
/// sample is taken up and cut off once, however long the rims climb.
fn join_without_folds(
    lo: &LatRing,
    hi: &LatRing,
    facing: impl Fn([u32; 3]) -> Facing,
) -> Vec<[u32; 3]> {
    let mut triangles = Vec::with_capacity(lo.len() + hi.len());
    if lo.len() < 2 || hi.len() < 2 {
        return triangles;
    }
    // Cut the strip open between two samples, one of either rim, with none
    // between them in angle: that cut crosses neither rim.
    let ahead = |from: f64, to: f64| (to - from).rem_euclid(TAU);
    let (mut upper, mut gap) = (0, f64::INFINITY);
    for (k, sample) in hi.iter().enumerate() {
        let step = ahead(lo[0].0, sample.0);
        if step < gap {
            (upper, gap) = (k, step);
        }
    }
    let (mut lower, mut gap) = (0, f64::INFINITY);
    for (k, sample) in lo.iter().enumerate() {
        let step = ahead(sample.0, hi[upper].0);
        if step <= gap {
            (lower, gap) = (k, step);
        }
    }
    let from = |ring: &LatRing, first: usize| -> LatRing {
        let ring: LatRing = [&ring[first..], &ring[..first]].concat();
        // Once round, the first sample again at the end.
        let ids = ring.iter().chain(ring.first()).map(|&(_, id)| id);
        unwrapped_longitudes(&ring).into_iter().zip(ids).collect()
    };
    let rims = [from(lo, lower), from(hi, upper)];
    // The whole turns between the two rims' readings of the cut.
    let turns = ((rims[0][0].0 + gap - rims[1][0].0) / TAU).round() * TAU;

    // The triangle of two samples and a later one, wound as the sweep winds
    // it.
    let wound = |a: RimSample, b: RimSample, last: RimSample| match (a.0, b.0) {
        (0, 0) => [a.1, b.1, last.1],
        (0, _) => [a.1, last.1, b.1],
        (_, 0) => [b.1, last.1, a.1],
        _ => [last.1, b.1, a.1],
    };
    // The run not yet cut off: a sample of the one rim, then samples of the
    // other.
    let mut open: Vec<RimSample> = vec![(0, rims[0][0].1), (1, rims[1][0].1)];
    let mut take = |last: RimSample| {
        let top = open[open.len() - 1];
        if top.0 != last.0 {
            triangles.extend(open.windows(2).map(|run| wound(run[0], run[1], last)));
            open.clear();
            open.extend([top, last]);
            return;
        }
        while let [.., a, b] = open[..] {
            let tri = wound(a, b, last);
            let Facing { out, plain } = facing(tri);
            // Three samples of one rim in line have no wall between them.
            if out < 0.0 || (a.0 == b.0 && !plain) {
                break;
            }
            triangles.push(tri);
            open.pop();
        }
        open.push(last);
    };
    let (mut i, mut j) = (1, 1);
    while i < lo.len() || j < hi.len() {
        let next = |at: usize, ring: &LatRing| {
            if at < ring.len() - 1 {
                ring[at].0
            } else {
                f64::INFINITY
            }
        };
        if stitch_advances_lower(next(i, &rims[0]), next(j, &rims[1]) + turns) {
            take((0, rims[0][i].1));
            i += 1;
        } else {
            take((1, rims[1][j].1));
            j += 1;
        }
    }
    // The far side of the cut.
    take((0, rims[0][lo.len()].1));
    take((1, rims[1][hi.len()].1));
    triangles
}

/// The longitude reached after `k` forward steps round a ring, `k = 0..=len`,
/// unwrapped to increase strictly. Step 0 is the ring's first longitude; step
/// `len` returns to it plus one full turn.
fn unwrapped_longitudes(ring: &LatRing) -> Vec<f64> {
    let mut acc = Vec::with_capacity(ring.len() + 1);
    let mut prev = ring[0].0;
    acc.push(prev);
    for k in 1..=ring.len() {
        let raw = ring[k % ring.len()].0;
        // Forward gap to the next vertex, in (0, 2π]: a full turn on the
        // wrap-around step (k == len), the spacing otherwise.
        let mut gap = (raw - prev).rem_euclid(std::f64::consts::TAU);
        if gap <= 0.0 {
            gap = std::f64::consts::TAU;
        }
        prev += gap;
        acc.push(prev);
    }
    acc
}

/// The triangles of [`stitch_rings`], in order.
fn stitch_ring_triangles(lo: &LatRing, hi: &LatRing, mut emit: impl FnMut([u32; 3])) {
    if lo.len() < 2 || hi.len() < 2 {
        return;
    }
    let (nl, nh) = (lo.len(), hi.len());
    let lo_ang = unwrapped_longitudes(lo);
    let hi_ang = unwrapped_longitudes(hi);

    // Each ring is advanced exactly once around (nl + nh advances total). Once a
    // ring has completed its revolution (`i == nl` / `j == nh`) it must not
    // advance again, so its "next longitude" is treated as +inf.
    let (mut i, mut j) = (0usize, 0usize);
    for _ in 0..(nl + nh) {
        let li = lo[i % nl].1;
        let hj = hi[j % nh].1;
        let lo_next = if i < nl { lo_ang[i + 1] } else { f64::INFINITY };
        let hi_next = if j < nh { hi_ang[j + 1] } else { f64::INFINITY };
        // Advance whichever ring's next vertex comes first in longitude; the new
        // triangle's apex stays on the ring that did not advance.
        if stitch_advances_lower(lo_next, hi_next) {
            emit([li, lo[(i + 1) % nl].1, hj]);
            i += 1;
        } else {
            emit([li, hi[(j + 1) % nh].1, hj]);
            j += 1;
        }
    }
}

/// Tessellate a converted cylinder bounded by two full shared rims and a
/// straight ruling traversed once each way. The ruling can be a chain of
/// line edges. Stitch the ordered rim samples and keep those ruling vertices
/// on the two strips' shared edge.
pub(super) fn tessellate_converted_wall_band_shared(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Nurbs(nurbs) = face_data.surface() else {
        return Ok(false);
    };
    if !face_data.inner_wires().is_empty() {
        return Ok(false);
    }
    let Some(wall) = remus_algo::wall_chart(face_data.surface()) else {
        return Ok(false);
    };
    let wire = topo.wire(face_data.outer_wire())?;
    let Some(boundary) = converted_wall_boundary(topo, wire.edges())? else {
        return Ok(false);
    };
    let mut ruling = Vec::new();
    for oe in boundary.ruling {
        let Some(ids) = edge_global_indices.get(&oe.edge().index()) else {
            return Ok(false);
        };
        let join = if oe.is_forward() {
            ids.first()
        } else {
            ids.last()
        };
        if join.is_none() || (!ruling.is_empty() && ruling.last() != join) {
            return Ok(false);
        }
        let skip = usize::from(!ruling.is_empty());
        if oe.is_forward() {
            ruling.extend(ids.iter().skip(skip).copied());
        } else {
            ruling.extend(ids.iter().rev().skip(skip).copied());
        }
    }
    let (Some(&start), Some(&end)) = (ruling.first(), ruling.last()) else {
        return Ok(false);
    };
    let (reference_angle, start_v) = wall.project_point(merged.positions[start as usize]);
    let end_v = wall.project_point(merged.positions[end as usize]).1;
    let height = end_v - start_v;
    if !height.is_finite() || height.abs() <= 0.0 {
        return Ok(false);
    }
    let sign_v = height.signum();
    let reach = |p: Point3| {
        boundary.tolerance + 64.0 * f64::EPSILON * p.x().abs().max(p.y().abs()).max(p.z().abs())
    };
    let mut previous = None;
    for &gid in &ruling {
        let p = merged.positions[gid as usize];
        let (_, v) = wall.project_point(p);
        if (p - wall.evaluate(reference_angle, v)).length() > reach(p)
            || previous.is_some_and(|prev| sign_v * (v - prev) <= 0.0)
        {
            return Ok(false);
        }
        previous = Some(v);
    }
    let poles = nurbs.control_points();
    let axis0 = wall.project_point(poles[0][0]).1;
    let axis1 = wall.project_point(poles[0][1]).1;
    let mut rings = Vec::with_capacity(2);
    for (rim, seam, level) in [
        (boundary.rims[0], start, start_v),
        (boundary.rims[1], end, end_v),
    ] {
        let Some(pool) = edge_global_indices.get(&rim.index()) else {
            return Ok(false);
        };
        let seam_reach = reach(merged.positions[seam as usize]);
        if level < axis0.min(axis1) - seam_reach || level > axis0.max(axis1) + seam_reach {
            return Ok(false);
        }
        let Some(ring) = converted_wall_rim(
            pool,
            seam,
            (reference_angle, level),
            &wall,
            reach,
            &merged.positions,
        ) else {
            return Ok(false);
        };
        rings.push(ring);
    }
    // The chart's u direction may wind against the axis recovered from v.
    // Use the carrier's orientation here; the caller applies the face flag.
    let orientation = (poles[0][0] - poles[4][0])
        .cross(poles[2][0] - poles[6][0])
        .dot(wall.axis())
        .signum();
    let project = |point| wall.project_point(point);
    let normal = |u, v| wall.normal(u, v) * orientation;
    let emit = make_band_emit(&project, &normal);
    let subdivide = |mesh: &mut TriangleMesh, a, b, c| {
        let vertices = [a, b, c];
        if vertices.contains(&start) && vertices.contains(&end) {
            if let Some(&other) = vertices.iter().find(|&&id| id != start && id != end) {
                for pair in ruling.windows(2) {
                    emit(mesh, pair[0], pair[1], other);
                }
            }
        } else {
            emit(mesh, a, b, c);
        }
    };
    stitch_rings(merged, &rings[0], &rings[1], &subdivide);
    Ok(true)
}

struct ConvertedWallBoundary<'a> {
    rims: [EdgeId; 2],
    ruling: &'a [OrientedEdge],
    tolerance: f64,
}

fn converted_wall_boundary<'a>(
    topo: &Topology,
    uses: &'a [OrientedEdge],
) -> Result<Option<ConvertedWallBoundary<'a>>, crate::OperationsError> {
    let mut rims = Vec::with_capacity(2);
    let mut has_circle = false;
    let mut tolerance = remus_math::tolerance::Tolerance::new().linear;
    for (i, oe) in uses.iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        if edge.strict_domain().is_err() {
            return Ok(None);
        }
        match edge.curve() {
            EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_) if edge.start() == edge.end() => {
                if rims.len() == 2 {
                    return Ok(None);
                }
                rims.push(i);
                has_circle |= matches!(edge.curve(), EdgeCurve::Circle(_));
            }
            EdgeCurve::Line if edge.start() != edge.end() => {}
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
        tolerance = tolerance
            .max(edge.tolerance().unwrap_or(0.0))
            .max(topo.vertex(edge.start())?.tolerance())
            .max(topo.vertex(edge.end())?.tolerance());
    }
    // The primitive with two NURBS rims and a single seam keeps its normal
    // CDT path. Subdividing the ruling does not change the two-rim band.
    let [i, j] = rims.as_slice() else {
        return Ok(None);
    };
    if !has_circle && uses.len() == 4 {
        return Ok(None);
    }
    let forward = &uses[i + 1..*j];
    let backward = uses[j + 1..].iter().chain(&uses[..*i]);
    if forward.is_empty()
        || forward.len() != uses.len() - 2 - forward.len()
        || !backward
            .zip(forward.iter().rev())
            .all(|(a, b)| a.edge() == b.edge() && a.is_forward() != b.is_forward())
    {
        return Ok(None);
    }
    Ok(Some(ConvertedWallBoundary {
        rims: [uses[*i].edge(), uses[*j].edge()],
        ruling: forward,
        tolerance,
    }))
}

/// Verify one monotone turn using the stored sample order before sorting.
fn converted_wall_rim(
    pool: &[u32],
    seam: u32,
    (reference_angle, level): (f64, f64),
    wall: &remus_math::surfaces::CylindricalSurface,
    reach: impl Fn(Point3) -> f64,
    positions: &[Point3],
) -> Option<LatRing> {
    if pool.first() != Some(&seam) || pool.last() != Some(&seam) || pool.len() < 4 {
        return None;
    }
    let mut ring = Vec::with_capacity(pool.len() - 1);
    for &gid in &pool[..pool.len() - 1] {
        let p = positions[gid as usize];
        let (angle, _) = wall.project_point(p);
        if !angle.is_finite() || (p - wall.evaluate(angle, level)).length() > reach(p) {
            return None;
        }
        ring.push(((angle - reference_angle).rem_euclid(TAU), gid));
    }
    let (winding, travel) = (0..ring.len()).fold((0.0, 0.0), |(winding, travel), k| {
        let step = ring[(k + 1) % ring.len()].0 - ring[k].0;
        let step = (step + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
        (winding + step, travel + step.abs())
    });
    if (winding.abs() - TAU).abs() > 1e-6 || travel - winding.abs() > 1e-6 {
        return None;
    }
    ring.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    Some(ring)
}

/// Row order of a translated band whose stored rims begin on the seam.
/// A different loft section, a shifted seam or a walked blend keeps the
/// general projection and refinement path.
fn translated_rim_rows(
    surface: &remus_math::nurbs::NurbsSurface,
    starts: [Point3; 2],
) -> Option<[usize; 2]> {
    let rows = surface.control_points();
    if surface.degree_u() != 1
        || rows.len() != 2
        || rows[0].len() < 3
        || surface.weights()[0] != surface.weights()[1]
    {
        return None;
    }
    let magnitude = rows
        .iter()
        .flatten()
        .flat_map(|p| p.0)
        .map(f64::abs)
        .fold(1., f64::max);
    let tolerance = (128. * f64::EPSILON * magnitude).min(1e-7);
    let delta = rows[1][0] - rows[0][0];
    if delta.length() <= 2. * tolerance
        || rows[0]
            .iter()
            .zip(&rows[1])
            .any(|(&a, &b)| ((b - a) - delta).length() > tolerance)
    {
        return None;
    }
    [[0, 1], [1, 0]].into_iter().find(|&[a, b]| {
        (starts[0] - rows[a][0]).length() <= tolerance
            && (starts[1] - rows[b][0]).length() <= tolerance
    })
}

/// A far knot origin can round a projected v by more than the edge
/// tolerance in model space. Work in the translated chart throughout,
/// including evaluation of interior points and normals. By Sterbenz's
/// lemma the subtraction is exact when each knot is within a factor of
/// two of the origin and has the same sign.
fn local_band_chart(
    surface: &remus_math::nurbs::NurbsSurface,
) -> Option<remus_math::nurbs::NurbsSurface> {
    let origin = surface.domain_v().0;
    let bounds = if origin > 0. {
        origin * 0.5..=origin * 2.0
    } else if origin < 0. {
        origin * 2.0..=origin * 0.5
    } else {
        return None;
    };
    if !surface.knots_v().iter().all(|k| bounds.contains(k)) {
        return None;
    }
    remus_math::nurbs::NurbsSurface::new(
        surface.degree_u(),
        surface.degree_v(),
        surface.knots_u().to_vec(),
        surface.knots_v().iter().map(|k| k - origin).collect(),
        surface.control_points().to_vec(),
        surface.weights().to_vec(),
    )
    .ok()
}

/// Recognize the actual four-quarter row emitted by the circular loft,
/// including a common weight scale and a translation of the knot origin.
/// Checking every pole and weight keeps a nearby trim or a perturbed row
/// from acquiring an allowance meant only for floating-point evaluation.
pub(super) fn is_loft_circle_row(
    surface: &remus_math::nurbs::NurbsSurface,
    row: usize,
    circle: &remus_math::curves::Circle3D,
) -> bool {
    if surface.degree_v() != 2 || surface.control_points()[row].len() != 9 {
        return false;
    }
    let Ok(expected) = remus_geometry::convert::circle_to_nurbs(circle, 0., TAU) else {
        return false;
    };
    let origin = surface.domain_v().0;
    let weights = &surface.weights()[row];
    surface.control_points()[row] == expected.control_points()
        && surface
            .knots_v()
            .iter()
            .zip(expected.knots())
            .all(|(&v, &k)| (v - origin).to_bits() == k.to_bits())
        && weights
            .iter()
            .zip(expected.weights())
            .all(|(&w, &k)| w.to_bits() == (weights[0] * k).to_bits())
}

/// Model-space roundoff for the projected parameter, quadratic basis
/// products and rational divide on a circular loft row.
pub(super) fn loft_circle_roundoff(circle: &remus_math::curves::Circle3D) -> f64 {
    let scale = circle.radius()
        + circle
            .center()
            .0
            .into_iter()
            .map(f64::abs)
            .fold(0., f64::max);
    32. * f64::EPSILON * scale
}

struct BandRim<'a> {
    circle: Option<&'a remus_math::curves::Circle3D>,
    u: f64,
    ring: LatRing,
    edge_tolerance: f64,
    vertex_tolerance: f64,
}

/// Test exactly the same cross sections when planning a rim and when
/// meshing the wall. A single strip has no interior stations to project.
fn band_rows_fit(
    surface: &remus_math::nurbs::NurbsSurface,
    n_rows: usize,
    n_cols: usize,
    deflection: f64,
    angular_tol: f64,
) -> bool {
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    for row in 0..n_rows {
        #[allow(clippy::cast_precision_loss)]
        let ua = u0 + (u1 - u0) * row as f64 / n_rows as f64;
        #[allow(clippy::cast_precision_loss)]
        let ub = u0 + (u1 - u0) * (row + 1) as f64 / n_rows as f64;
        let um = f64::midpoint(ua, ub);
        for column in 0..n_cols.min(64) {
            #[allow(clippy::cast_precision_loss)]
            let v = v0 + (v1 - v0) * column as f64 / n_cols.min(64) as f64;
            let pa = surface.evaluate(ua, v);
            let pb = surface.evaluate(ub, v);
            let pm = surface.evaluate(um, v);
            let chord_mid = pa + (pb - pa) * 0.5;
            if (pm - chord_mid).length() > deflection {
                return false;
            }
            if angular_tol > 0.0 {
                let na = surface.normal(ua, v).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                let nb = surface.normal(ub, v).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                if na.dot(nb).clamp(-1.0, 1.0).acos() > angular_tol {
                    return false;
                }
            }
        }
    }
    true
}

/// The denser rim supplies interior stations. Ties use the low-u rim.
fn station_row(counts: [usize; 2]) -> usize {
    usize::from(counts[1] > counts[0])
}

/// Check only stations the wall would actually use. A replacement can
/// change both the column count and which rim supplies the interior grid.
/// The shared pools include a duplicate seam, unlike the wall's rings.
pub(super) fn loft_stations_fit(
    topo: &Topology,
    surface: &remus_math::nurbs::NurbsSurface,
    row: usize,
    candidate: (&remus_topology::edge::Edge, &[Point3]),
    opposite: Option<(&remus_topology::edge::Edge, &[Point3])>,
    deflection: f64,
    angular_tol: f64,
) -> bool {
    if candidate.1.len() < 4 || opposite.is_some_and(|(_, chain)| chain.len() < 4) {
        return false;
    }
    let local = local_band_chart(surface);
    let surface = local.as_ref().unwrap_or(surface);
    let mut source = row;
    let mut rim = candidate;
    if let Some(other) = opposite {
        if translated_rim_rows(surface, [candidate.1[0], other.1[0]]).is_some() {
            return true;
        }
        let mut counts = [other.1.len() - 1; 2];
        counts[row] = candidate.1.len() - 1;
        source = station_row(counts);
        if band_rows_fit(surface, 1, counts[source].max(8), deflection, angular_tol) {
            return true;
        }
        if source != row {
            rim = other;
        }
    }
    let (edge, chain) = rim;
    let last = chain.len() - 1;
    let Ok(vertex) = topo.vertex(edge.start()) else {
        return false;
    };
    let Ok(probe) =
        remus_math::nurbs::projection::project_point_to_surface(surface, chain[0], 1e-7)
    else {
        return false;
    };
    let tangent = surface.derivatives(probe.u, probe.v, 1)[0][1];
    let reverse = (chain[1] - chain[last - 1]).dot(tangent) < 0.;
    let mut ordered = (0..last).map(|i| chain[if reverse && i != 0 { last - i } else { i }]);
    project_rim_stations(
        surface,
        source,
        if let EdgeCurve::Circle(circle) = edge.curve() {
            Some(circle)
        } else {
            None
        },
        edge.effective_tolerance(vertex.tolerance()),
        vertex.tolerance(),
        &mut ordered,
        deflection,
    )
    .is_some()
}

/// Carry the denser rim's stations through every interior row of a ruled
/// band. A shifted seam need not be v0, and equal angles around a rational
/// circle are not equal steps in its knot parameter.
fn ruled_band_stations(
    surface: &remus_math::nurbs::NurbsSurface,
    rims: &[BandRim<'_>],
    positions: &[Point3],
    columns: usize,
    deflection: f64,
) -> Option<Vec<f64>> {
    // The rims are in increasing u order and each runs in increasing v.
    let row = station_row([rims[0].ring.len(), rims[1].ring.len()]);
    let boundary = &rims[row];
    let stations = project_rim_stations(
        surface,
        row,
        boundary.circle,
        boundary.edge_tolerance,
        boundary.vertex_tolerance,
        &mut boundary
            .ring
            .iter()
            .map(|&(_, gid)| positions[gid as usize]),
        deflection,
    )?;
    let (v0, v1) = surface.domain_v();
    if stations.len() == columns {
        return Some(stations);
    }
    // Only a coarse pair with fewer than eight samples needs the grid
    // minimum. Interpolate across the periodic cut in the forward sense.
    let period = v1 - v0;
    Some(
        (0..columns)
            .map(|column| {
                let k = column * stations.len();
                let a = stations[k / columns];
                let b = stations[(k / columns + 1) % stations.len()];
                #[allow(clippy::cast_precision_loss)]
                let t = (k % columns) as f64 / columns as f64;
                v0 + (a - v0 + t * (b - a).rem_euclid(period)).rem_euclid(period)
            })
            .collect(),
    )
}

/// Shared by boundary planning and the wall. Points start at the seam
/// and make one increasing turn, without duplicating the seam at the end.
fn project_rim_stations(
    surface: &remus_math::nurbs::NurbsSurface,
    row: usize,
    circle: Option<&remus_math::curves::Circle3D>,
    edge_tolerance: f64,
    vertex_tolerance: f64,
    points: &mut dyn ExactSizeIterator<Item = Point3>,
    deflection: f64,
) -> Option<Vec<f64>> {
    let rim = remus_math::nurbs::NurbsCurve::new(
        surface.degree_v(),
        surface.knots_v().to_vec(),
        surface.control_points()[row].clone(),
        surface.weights()[row].clone(),
    )
    .ok()?;
    // A tight edge must not stop Newton at the usual 1e-10 point
    // coincidence threshold. Even at convergence, rounding v and evaluating
    // the rational basis leave a few ulps of residual on an identical row.
    let precision = edge_tolerance.min(1e-10);
    let mut identical = None;
    let (v0, v1) = surface.domain_v();
    let (u0, u1) = surface.domain_u();
    let u = [u0, u1][row];
    let mut stations = Vec::with_capacity(points.len());
    for (index, point) in points.enumerate() {
        let foot =
            remus_math::nurbs::projection::project_point_to_curve(&rim, point, precision).ok()?;
        // Check the station on the actual surface row. Only the shared seam
        // sample may use the vertex's tolerance in addition to the edge's.
        if !(v0..=v1).contains(&foot.parameter) {
            return None;
        }
        let v = if foot.parameter >= v1 {
            v0
        } else {
            foot.parameter
        };
        let tolerance = if index == 0 {
            edge_tolerance.max(vertex_tolerance)
        } else {
            edge_tolerance
        };
        let gap = (surface.evaluate(u, v) - point).length();
        if !gap.is_finite() || gap > deflection {
            return None;
        }
        if gap > tolerance {
            let circle = circle?;
            if gap > loft_circle_roundoff(circle)
                || !*identical.get_or_insert_with(|| is_loft_circle_row(surface, row, circle))
            {
                return None;
            }
        }
        stations.push(v);
    }
    // One strictly increasing turn, starting anywhere on the period.
    // Distinct samples must not collapse onto one station or backtrack.
    let mut cuts = 0;
    let mut previous = *stations.last()?;
    for &v in &stations {
        match v.partial_cmp(&previous)? {
            std::cmp::Ordering::Less => cuts += 1,
            std::cmp::Ordering::Equal => return None,
            std::cmp::Ordering::Greater => {}
        }
        previous = v;
    }
    if cuts != 1 {
        return None;
    }
    Some(stations)
}

/// Tessellate a periodic-v NURBS band from its two shared closed rims.
///
/// Walking blends and extruded closed conics both have a rectangular UV
/// boundary whose periodic sides collapse to a doubled open seam, a shape the
/// planar CDT cannot represent without dropping most boundary constraints.
pub(super) fn tessellate_nurbs_blend_band_shared(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Nurbs(surface) = face_data.surface() else {
        return Ok(false);
    };
    if !face_data.inner_wires().is_empty() || !surface.is_periodic_v() {
        return Ok(false);
    }

    let wire = topo.wire(face_data.outer_wire())?;
    let mut counts: DetHashMap<usize, usize> = DetHashMap::default();
    for edge_use in wire.edges() {
        *counts.entry(edge_use.edge().index()).or_default() += 1;
    }
    let mut contacts = Vec::new();
    let mut doubled_open = 0;
    let mut seen: DetHashSet<usize> = DetHashSet::default();
    for edge_use in wire.edges() {
        if !seen.insert(edge_use.edge().index()) {
            continue;
        }
        let edge = topo.edge(edge_use.edge())?;
        match (counts[&edge_use.edge().index()], edge.is_closed()) {
            (1, true) => contacts.push(edge_use.edge()),
            (2, false) => doubled_open += 1,
            _ => return Ok(false),
        }
    }
    if contacts.len() != 2 || doubled_open != 1 {
        return Ok(false);
    }

    let mut rims = Vec::with_capacity(2);
    let (u0, u1) = surface.domain_u();
    let translated = translated_rim_rows(
        surface,
        [
            topo.vertex(topo.edge(contacts[0])?.start())?.point(),
            topo.vertex(topo.edge(contacts[1])?.start())?.point(),
        ],
    );
    let ruled = surface.degree_u() == 1 && surface.control_points().len() == 2;
    let local = if ruled && translated.is_none() {
        local_band_chart(surface)
    } else {
        None
    };
    let surface = local.as_ref().unwrap_or(surface);
    let (v0, v1) = surface.domain_v();
    let rows = surface.control_points();
    for (index, contact) in contacts.into_iter().enumerate() {
        let Some(pool) = edge_global_indices.get(&contact.index()) else {
            return Ok(false);
        };
        let mut gids = pool.clone();
        if gids.len() > 2
            && (gids.first() == gids.last()
                || (merged.positions[*gids.first().unwrap_or(&0) as usize]
                    - merged.positions[*gids.last().unwrap_or(&0) as usize])
                    .length()
                    < 1e-10)
        {
            gids.pop();
        }
        let mut unique = DetHashSet::default();
        gids.retain(|gid| unique.insert(*gid));
        if gids.len() < 3 {
            return Ok(false);
        }

        let probe = merged.positions[gids[0] as usize];
        let (u, tangent) = if let Some(order) = translated {
            // Both pools start at the seam. Read the row and increasing v
            // there, without projecting through a nearly tangent sweep.
            let row = order[index];
            ([u0, u1][row], Some(rows[row][1] - rows[row][0]))
        } else {
            let Ok(projected) =
                remus_math::nurbs::projection::project_point_to_surface(surface, probe, 1e-7)
            else {
                return Ok(false);
            };
            let tangent = ruled.then(|| surface.derivatives(projected.u, projected.v, 1)[0][1]);
            (projected.u, tangent)
        };
        // Each ruled rim must run in increasing v, like the interior rows.
        // Aligning the pools only with each other can leave both backwards.
        if let Some(tangent) = tangent {
            let chord = merged.positions[gids[1] as usize]
                - merged.positions[gids[gids.len() - 1] as usize];
            if chord.dot(tangent) < 0. {
                gids[1..].reverse();
            }
        }
        let count = gids.len();
        let ring = gids
            .into_iter()
            .enumerate()
            .map(|(index, gid)| {
                #[allow(clippy::cast_precision_loss)]
                let angle = TAU * index as f64 / count as f64;
                (angle, gid)
            })
            .collect::<LatRing>();
        let edge = topo.edge(contact)?;
        let vertex_tolerance = topo.vertex(edge.start())?.tolerance();
        rims.push(BandRim {
            circle: if let EdgeCurve::Circle(c) = edge.curve() {
                Some(c)
            } else {
                None
            },
            u,
            ring,
            edge_tolerance: edge.effective_tolerance(vertex_tolerance),
            vertex_tolerance,
        });
    }
    rims.compact_sort_by(|a, b| a.u.total_cmp(&b.u));

    if (rims[0].u - u0).abs() > 1e-4 || (rims[1].u - u1).abs() > 1e-4 {
        return Ok(false);
    }
    if translated.is_some() {
        // stitch_rings emits dv × du. Flip the whole strip once to the
        // native du × dv. The caller applies the face reversal afterwards.
        stitch_rings(merged, &rims[0].ring, &rims[1].ring, &|mesh, a, b, c| {
            mesh.indices.extend_from_slice(&[a, c, b]);
        });
        return Ok(true);
    }
    let n_cols = rims[0].ring.len().max(rims[1].ring.len()).max(8);

    // Refine the rational cross-section until both chord sag and tangent turn
    // satisfy the caller's tessellation policy. Sampling all ring stations
    // avoids assuming a constant section radius on variable-radius blends.
    let mut n_rows = 1_usize;
    while !band_rows_fit(surface, n_rows, n_cols, deflection, angular_tol) {
        n_rows = n_rows.saturating_mul(2);
        if n_rows > 1024 || validate_interior_grid_size(n_rows, n_cols).is_err() {
            return Ok(false);
        }
    }

    let stations = if ruled && n_rows > 1 {
        let Some(stations) =
            ruled_band_stations(surface, &rims, &merged.positions, n_cols, deflection)
        else {
            return Ok(false);
        };
        Some(stations)
    } else {
        None
    };
    let (s1, s2) = (surface.clone(), surface.clone());
    let project = move |point: Point3| {
        remus_math::nurbs::projection::project_point_to_surface(&s1, point, 1e-7).map_or_else(
            |_| (f64::midpoint(u0, u1), f64::midpoint(v0, v1)),
            |p| (p.u, p.v),
        )
    };
    let normal = move |u: f64, v: f64| s2.normal(u, v).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
    let emit = make_band_emit(&project, &normal);
    let mut previous = rims[0].ring.clone();
    for row in 1..n_rows {
        #[allow(clippy::cast_precision_loss)]
        let u = u0 + (u1 - u0) * row as f64 / n_rows as f64;
        let mut ring = Vec::with_capacity(n_cols);
        for column in 0..n_cols {
            #[allow(clippy::cast_precision_loss)]
            let fraction = column as f64 / n_cols as f64;
            let v = stations
                .as_ref()
                .map_or_else(|| v0 + (v1 - v0) * fraction, |values| values[column]);
            let point = surface.evaluate(u, v);
            let key = point_merge_key(point, MERGE_GRID);
            let gid = *point_to_global.entry(key).or_insert_with(|| {
                let index = merged.positions.len() as u32;
                merged.positions.push(point);
                merged.normals.push(normal(u, v));
                index
            });
            ring.push((TAU * fraction, gid));
        }
        stitch_rings(merged, &previous, &ring, &emit);
        previous = ring;
    }
    stitch_rings(merged, &previous, &rims[1].ring, &emit);
    Ok(true)
}

/// The chart points of a face's boundary samples, with any sample whose own
/// projection failed recovered from its neighbours.
///
/// Newton can stall on a sample its neighbours chart without trouble: on a
/// walked band's contact row, where the domain's edge clamps every step, it
/// oscillates until the iteration cap. One such sample used to fail the
/// whole CDT, and the face fell back to the snapped rectangular mesh, which
/// fans inside-out wedges across a band that runs out to a point. The sample
/// is re-projected from the nearest charted sample on each side, and failing
/// that takes their midpoint; it is accepted only within `deflection` of the
/// surface, so a sample that really is off the face still fails.
fn recover_unprojected_boundary_samples(
    frame: Option<&NurbsFrame>,
    boundary: &[(Point3, u32, remus_topology::edge::EdgeId, bool)],
    charted: Vec<Result<(f64, f64), crate::OperationsError>>,
    deflection: f64,
) -> Result<Vec<(f64, f64)>, crate::OperationsError> {
    let Some(frame) = frame else {
        return charted.into_iter().collect();
    };
    let n = charted.len();
    let known: Vec<Option<(f64, f64)>> =
        charted.iter().map(|uv| uv.as_ref().ok().copied()).collect();
    let nearest = |i: usize, step: usize| (1..n).find_map(|offset| known[(i + step * offset) % n]);
    let limit = deflection.max(1e-9);
    charted
        .into_iter()
        .enumerate()
        .map(|(i, uv)| {
            let Err(error) = uv else {
                return uv;
            };
            let point = boundary[i].0;
            let (before, after) = (nearest(i, n - 1), nearest(i, 1));
            let mut best: Option<((f64, f64), f64)> = None;
            let mut consider = |candidate: (f64, f64), distance: f64| {
                if distance <= limit && best.is_none_or(|(_, d)| distance < d) {
                    best = Some((candidate, distance));
                }
            };
            for seed in before.into_iter().chain(after) {
                if let Some((candidate, distance)) = frame.project_seeded(point, seed) {
                    consider(candidate, distance);
                }
            }
            if let (Some(a), Some(b)) = (before, after) {
                let midpoint = (f64::midpoint(a.0, b.0), f64::midpoint(a.1, b.1));
                consider(midpoint, frame.residual(point, midpoint));
            }
            best.map(|(candidate, _)| candidate).ok_or(error)
        })
        .collect()
}

/// Immutable segment data for the nonplanar grid's boundary-clearance query.
/// Polygon containment and the distance predicate retain their original order.
struct PreparedBoundarySegments {
    segments: Vec<PreparedBoundarySegment>,
    blocks: Vec<Option<([f64; 2], [f64; 2])>>,
    clearance: f64,
}

const BOUNDARY_SEGMENTS_PER_BLOCK: usize = 16;

struct PreparedBoundarySegment {
    start: remus_math::vec::Point2,
    edge: remus_math::vec::Vec2,
    length_squared: f64,
    bounds: Option<([f64; 2], [f64; 2])>,
}

impl PreparedBoundarySegments {
    fn new(outer: &[(f64, f64)], holes: &[Vec<(f64, f64)>], clearance: f64) -> Self {
        // A rejected coordinate must force the ORIGINAL rounded norm above
        // clearance. Verify that implication in the same arithmetic: the
        // rounded nonnegative sum of squares is at least either rounded
        // square, and sqrt is monotone. The extra ULPs are a broad-phase
        // roundoff margin only; the narrow predicate still uses clearance.
        let radius = clearance.next_up().next_up();
        let radius = (clearance >= 0.0
            && clearance.is_finite()
            && radius.is_finite()
            && (radius * radius).sqrt() > clearance)
            .then_some(radius);
        let segments: Vec<_> = std::iter::once(outer)
            .chain(holes.iter().map(Vec::as_slice))
            .flat_map(|wire| {
                (0..wire.len()).map(move |index| {
                    let (ax, ay) = wire[index];
                    let (bx, by) = wire[(index + 1) % wire.len()];
                    PreparedBoundarySegment::new(
                        remus_math::vec::Point2::new(ax, ay),
                        remus_math::vec::Point2::new(bx, by),
                        radius,
                    )
                })
            })
            .collect();
        // These are unions of the existing outward-rounded bounds, so a
        // rejected block contains no segment the narrow predicate can accept.
        // Keep an unknown block unfiltered; the segment order and arithmetic
        // remain unchanged, including nonfinite/overflow fallbacks.
        let blocks = segments
            .chunks(BOUNDARY_SEGMENTS_PER_BLOCK)
            .map(|chunk| {
                chunk.iter().try_fold(
                    ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
                    |(lower, upper), segment| {
                        let (lo, hi) = segment.bounds?;
                        Some((
                            [lower[0].min(lo[0]), lower[1].min(lo[1])],
                            [upper[0].max(hi[0]), upper[1].max(hi[1])],
                        ))
                    },
                )
            })
            .collect();
        Self {
            segments,
            blocks,
            clearance,
        }
    }

    fn is_on_boundary(&self, point: remus_math::vec::Point2) -> bool {
        let finite_query = point.x().is_finite() && point.y().is_finite();
        self.segments
            .chunks(BOUNDARY_SEGMENTS_PER_BLOCK)
            .zip(&self.blocks)
            .any(|(segments, bounds)| {
                if finite_query
                    && let Some((lower, upper)) = bounds
                    && (point.x() < lower[0]
                        || point.x() > upper[0]
                        || point.y() < lower[1]
                        || point.y() > upper[1])
                {
                    return false;
                }
                segments.iter().any(|segment| {
                    #[cfg(test)]
                    boundary_clearance_tests::record_segment_test();
                    if finite_query
                        && let Some((lower, upper)) = segment.bounds
                        && (point.x() < lower[0]
                            || point.x() > upper[0]
                            || point.y() < lower[1]
                            || point.y() > upper[1])
                    {
                        return false;
                    }
                    #[cfg(test)]
                    boundary_clearance_tests::record_distance_test();
                    let fraction = if segment.length_squared > 1e-30 {
                        ((point - segment.start).dot(segment.edge) / segment.length_squared)
                            .clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let nearest = segment.start + segment.edge * fraction;
                    (point - nearest).length() <= self.clearance
                })
            })
    }
}

impl PreparedBoundarySegment {
    fn new(
        start: remus_math::vec::Point2,
        end: remus_math::vec::Point2,
        radius: Option<f64>,
    ) -> Self {
        let edge = end - start;
        let length_squared = edge.dot(edge);
        let bounds = radius.and_then(|radius| {
            if ![start.x(), start.y(), edge.x(), edge.y(), length_squared]
                .into_iter()
                .all(f64::is_finite)
            {
                return None;
            }
            // The clamped fraction is in [0,1]. Rounded multiplication and
            // addition are monotone, so each COMPUTED nearest coordinate is
            // between start and start + edge, even when subtracting the
            // original endpoints rounded edge away from their ideal delta.
            // A NaN fraction cannot satisfy the narrow distance predicate.
            // The degenerate branch always uses fraction=0.
            let other = if length_squared > 1e-30 {
                start + edge
            } else {
                start
            };
            let lower = [
                (start.x().min(other.x()) - radius).next_down(),
                (start.y().min(other.y()) - radius).next_down(),
            ];
            let upper = [
                (start.x().max(other.x()) + radius).next_up(),
                (start.y().max(other.y()) + radius).next_up(),
            ];
            // Outward rounding bounds the REAL expanded sums too. Outside
            // that interval, rounded point-nearest is at least radius, whose
            // rounded single-coordinate norm was checked above. Overflow or
            // an unknown range retains the complete narrow scan.
            if !other.x().is_finite() || !other.y().is_finite() {
                return None;
            }
            lower
                .into_iter()
                .chain(upper)
                .all(f64::is_finite)
                .then_some((lower, upper))
        });
        Self {
            start,
            edge,
            length_squared,
            bounds,
        }
    }
}

#[cfg(test)]
#[path = "nonplanar/tests.rs"]
mod boundary_clearance_tests;

#[cfg(test)]
#[path = "nonplanar/sphere_chart_tests.rs"]
mod sphere_chart_tests;

#[cfg(test)]
#[path = "nonplanar/row_containment_tests.rs"]
mod row_containment_tests;

#[cfg(test)]
#[path = "nonplanar/band_emit_oracle_tests.rs"]
mod band_emit_oracle_tests;

#[cfg(test)]
#[path = "nonplanar/frame_storage_oracle_tests.rs"]
mod frame_storage_oracle_tests;

#[cfg(test)]
#[path = "nonplanar/stitch_tie_tests.rs"]
mod stitch_tie_tests;

#[cfg(test)]
#[path = "nonplanar/steep_rim_tests.rs"]
mod steep_rim_tests;

thread_local! {
    /// Set while [`with_spliced_cylinder_walks`] runs its attempt.
    static SPLICE_CYLINDER_WALKS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// How spliced cylinder attempts run (test hook).
#[cfg(test)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SplicedAttempts {
    /// As in production.
    Normal,
    /// Every attempt fails before it starts.
    Fail,
    /// Every attempt runs to the end (vertices inserted, triangles emitted)
    /// and is then reported failed, so callers must roll all of it back.
    FailLate,
    /// No attempt is made: the stored-wire path alone, the code path
    /// without the splice.
    Skip,
}

#[cfg(test)]
thread_local! {
    static SPLICED_ATTEMPTS: std::cell::Cell<SplicedAttempts> =
        const { std::cell::Cell::new(SplicedAttempts::Normal) };
}

/// Runs `f` with spliced cylinder attempts run as `mode` (test hook).
#[cfg(test)]
pub(super) fn with_spliced_attempts<T>(mode: SplicedAttempts, f: impl FnOnce() -> T) -> T {
    struct Reset(SplicedAttempts);
    impl Drop for Reset {
        fn drop(&mut self) {
            SPLICED_ATTEMPTS.with(|cell| cell.set(self.0));
        }
    }
    let _reset = Reset(SPLICED_ATTEMPTS.with(|cell| cell.replace(mode)));
    f()
}

/// Whether `face_data` is a cylinder wall whose touching inner cycles join
/// its outer wire ([`remus_topology::touching_cycles::chart_walks`]), the
/// faces a spliced attempt ([`with_spliced_cylinder_walks`]) is made for.
pub(super) fn has_spliced_cylinder_walks(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
) -> Result<bool, crate::OperationsError> {
    #[cfg(test)]
    if SPLICED_ATTEMPTS.with(std::cell::Cell::get) == SplicedAttempts::Skip {
        return Ok(false);
    }
    Ok(matches!(face_data.surface(), FaceSurface::Cylinder(_))
        && !face_data.inner_wires().is_empty()
        && remus_topology::touching_cycles::chart_walks(topo, face_data, true)?.spliced)
}

/// Runs `attempt` with cylinder walls read as their spliced walk by
/// [`tessellate_nonplanar_cdt`].
///
/// A splice may only add a mesh: a caller treats an error here, or an
/// attempt that emits no triangle, as no attempt at all, rolls back
/// everything it wrote and runs the stored-wire path, so its result is
/// exactly that path's, as without the splice.
pub(super) fn with_spliced_cylinder_walks<T>(
    attempt: impl FnOnce() -> Result<T, crate::OperationsError>,
) -> Result<T, crate::OperationsError> {
    struct Reset(bool);
    impl Drop for Reset {
        fn drop(&mut self) {
            SPLICE_CYLINDER_WALKS.with(|cell| cell.set(self.0));
        }
    }
    #[cfg(test)]
    if SPLICED_ATTEMPTS.with(std::cell::Cell::get) == SplicedAttempts::Fail {
        return Err(crate::OperationsError::InvalidInput {
            reason: "spliced attempt failed by the test hook".into(),
        });
    }
    let _reset = Reset(SPLICE_CYLINDER_WALKS.with(|cell| cell.replace(true)));
    let result = attempt();
    #[cfg(test)]
    if SPLICED_ATTEMPTS.with(std::cell::Cell::get) == SplicedAttempts::FailLate {
        return Err(crate::OperationsError::InvalidInput {
            reason: "spliced attempt failed late by the test hook".into(),
        });
    }
    result
}

/// CDT-based tessellation for non-planar faces with exact boundary constraints.
///
/// Projects shared edge points into (u,v) parameter space, generates interior
/// sample points, then runs Constrained Delaunay Triangulation. Boundary
/// vertices use their pre-existing global IDs (watertight by construction).
#[allow(clippy::too_many_arguments)]
pub(super) fn tessellate_nonplanar_cdt(
    topo: &Topology,
    face_id: FaceId,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    allow_cylinder_strip: bool,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<(), crate::OperationsError> {
    tessellate_nonplanar_cdt_filled(
        topo,
        face_id,
        face_data,
        deflection,
        angular_tol,
        circle_floor,
        allow_cylinder_strip,
        WallFill::Even,
        edge_global_indices,
        merged,
        point_to_global,
    )
}

/// [`tessellate_nonplanar_cdt`] with a cylinder wall filled as `wall_fill` says.
#[allow(clippy::too_many_arguments)]
pub(super) fn tessellate_nonplanar_cdt_filled(
    topo: &Topology,
    face_id: FaceId,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    allow_cylinder_strip: bool,
    wall_fill: WallFill,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<(), crate::OperationsError> {
    let first = match wall_fill {
        WallFill::Even => WallLayout::Usual,
        WallFill::SparseDisplay => WallLayout::Sparse,
    };
    // Whether a wall is better laid out by its rulings shows on its triangles
    // (see `ruled_wall`).
    for layout in [first, WallLayout::Ruled] {
        if tessellate_nonplanar_cdt_in(
            topo,
            face_id,
            face_data,
            deflection,
            angular_tol,
            circle_floor,
            allow_cylinder_strip,
            layout,
            edge_global_indices,
            merged,
            point_to_global,
        )? {
            break;
        }
    }
    Ok(())
}

/// How [`tessellate_nonplanar_cdt_in`] lays out a wall.
#[derive(Clone, Copy, PartialEq, Eq)]
enum WallLayout {
    /// In the usual box, filled as its trim asks.
    Usual,
    /// A cylinder wall by its rulings where its trim would fill the usual box
    /// with rows of points, and in the usual box otherwise. A spline wall
    /// between two level rims with the rows it needs along them.
    Sparse,
    /// A cylinder wall by its rulings, whatever its trim.
    Ruled,
}

/// [`tessellate_nonplanar_cdt`] in one `layout`. `Ok(false)` emits nothing:
/// the usual box left a cylinder wall triangles that span more than the
/// deflection allows, and it is to be laid out by its rulings.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn tessellate_nonplanar_cdt_in(
    topo: &Topology,
    face_id: FaceId,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    allow_cylinder_strip: bool,
    layout: WallLayout,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    use remus_math::cdt::Cdt;
    use remus_math::vec::Point2;
    use remus_topology::edge::EdgeId;

    // A torus face's cycles that touch its outer wire join it into one
    // boundary walk (see `remus_topology::touching_cycles`), as they always
    // have. A cylinder wall's (a unified boss wall's lower part, seam slit
    // and upper ring) join only inside a spliced attempt
    // ([`with_spliced_cylinder_walks`]), which its callers follow with the
    // stored-wire path whenever the attempt fails. Other carriers keep their
    // wires exactly as stored.
    let chart_wires = remus_topology::touching_cycles::chart_walks(
        topo,
        face_data,
        match face_data.surface() {
            FaceSurface::Torus(_) => true,
            FaceSurface::Cylinder(_) => SPLICE_CYLINDER_WALKS.with(std::cell::Cell::get),
            FaceSurface::Plane { .. }
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Nurbs(_) => false,
        },
    )?;
    let outer_edges: &[remus_topology::wire::OrientedEdge] = &chart_wires.outer;
    let tol_dup = 1e-10;
    // A NURBS carrier is charted in its own frame (PERF-D01): boundary
    // projection, grid sizing and normals read the control net relative to
    // its first control point, so a rigidly translated face charts and
    // meshes bit for bit like its source (see `NurbsFrame`).
    let nurbs_frame = match face_data.surface() {
        FaceSurface::Nurbs(surface) => NurbsFrame::new(surface),
        // Analytic carriers chart in their own closed-form parameterization
        // (below); only a NURBS net needs the anchored frame.
        FaceSurface::Plane { .. }
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    let chart_surface = nurbs_frame
        .as_ref()
        .map_or_else(|| face_data.surface(), NurbsFrame::surface);
    // GFA band faces (wire carries a section Circle) project through the
    // exact wall chart (see below); a converted PRIMITIVE wall keeps the
    // established Newton path the seam-wall regression test pins.
    let has_section_circle = outer_edges.iter().any(|oe| {
        topo.edge(oe.edge())
            .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Circle(_)))
    });

    // Fourth element: is_forward flag -- needed for seam UV assignment.
    let mut boundary_3d: Vec<(Point3, u32, EdgeId, bool)> = Vec::new();
    for oe in outer_edges {
        let edge_id_local = oe.edge();
        let edge_idx = edge_id_local.index();
        let is_fwd = oe.is_forward();
        if let Some(global_ids) = edge_global_indices.get(&edge_idx) {
            let ordered: Vec<u32> = if is_fwd {
                global_ids.clone()
            } else {
                global_ids.iter().rev().copied().collect()
            };
            for (j, &gid) in ordered.iter().enumerate() {
                if j == 0 && !boundary_3d.is_empty() {
                    let (_, last_gid, _, _) = boundary_3d[boundary_3d.len() - 1];
                    if last_gid == gid
                        || (merged.positions[last_gid as usize] - merged.positions[gid as usize])
                            .length()
                            < tol_dup
                    {
                        continue;
                    }
                }
                boundary_3d.push((merged.positions[gid as usize], gid, edge_id_local, is_fwd));
            }
        } else {
            // Edge not in shared pool -- insert directly.
            let edge_data = topo.edge(oe.edge())?;
            let points = sample_edge(topo, edge_data, deflection, angular_tol, circle_floor)?;
            let ordered: Vec<Point3> = if is_fwd {
                points
            } else {
                points.into_iter().rev().collect()
            };
            for (j, &pt) in ordered.iter().enumerate() {
                if j == 0 && !boundary_3d.is_empty() {
                    let (last_pos, _, _, _) = boundary_3d[boundary_3d.len() - 1];
                    if (last_pos - pt).length() < tol_dup {
                        continue;
                    }
                }
                let key = point_merge_key(pt, MERGE_GRID);
                let gid = *point_to_global.entry(key).or_insert_with(|| {
                    let idx = merged.positions.len() as u32;
                    merged.positions.push(pt);
                    merged.normals.push(Vec3::new(0.0, 0.0, 0.0));
                    idx
                });
                boundary_3d.push((pt, gid, edge_id_local, is_fwd));
            }
        }
    }

    if boundary_3d.len() > 2
        && let (Some(&(_, first_gid, _, _)), Some(&(_, last_gid, _, _))) =
            (boundary_3d.first(), boundary_3d.last())
        && (first_gid == last_gid
            || (merged.positions[first_gid as usize] - merged.positions[last_gid as usize])
                .length()
                < tol_dup)
    {
        boundary_3d.pop();
    }

    let n_boundary = boundary_3d.len();
    if n_boundary < 3 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "non-planar face has fewer than 3 boundary vertices".to_string(),
        });
    }

    // Torus holes must unwrap into the same bounded chart as the outer wire;
    // this is checked below before CDT constraints are inserted.
    if !chart_wires.holes.is_empty()
        && !matches!(face_data.surface(), FaceSurface::Torus(_))
        && !matches!(face_data.surface(), FaceSurface::Nurbs(surface) if !surface.is_periodic_u() && !surface.is_periodic_v())
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: "holed non-planar tessellation requires a non-periodic NURBS carrier".into(),
        });
    }

    let mut hole_boundaries_3d: Vec<Vec<(Point3, u32, EdgeId, bool)>> = Vec::new();
    for hole_wire in &chart_wires.holes {
        let mut hole: Vec<(Point3, u32, EdgeId, bool)> = Vec::new();
        for oe in hole_wire {
            let edge_id = oe.edge();
            let is_forward = oe.is_forward();
            let points_and_ids: Vec<(Point3, u32)> = if let Some(global_ids) =
                edge_global_indices.get(&edge_id.index())
            {
                let ordered: Vec<u32> = if is_forward {
                    global_ids.clone()
                } else {
                    global_ids.iter().rev().copied().collect()
                };
                ordered
                    .into_iter()
                    .map(|gid| (merged.positions[gid as usize], gid))
                    .collect()
            } else {
                let edge = topo.edge(edge_id)?;
                let mut points = sample_edge(topo, edge, deflection, angular_tol, circle_floor)?;
                if !is_forward {
                    points.reverse();
                }
                points
                    .into_iter()
                    .map(|point| {
                        let key = point_merge_key(point, MERGE_GRID);
                        let gid = *point_to_global.entry(key).or_insert_with(|| {
                            let id = merged.positions.len() as u32;
                            merged.positions.push(point);
                            merged.normals.push(Vec3::new(0.0, 0.0, 0.0));
                            id
                        });
                        (point, gid)
                    })
                    .collect()
            };

            for (index, (point, gid)) in points_and_ids.into_iter().enumerate() {
                if index == 0
                    && hole.last().is_some_and(|&(last, last_gid, _, _)| {
                        last_gid == gid || (last - point).length() < tol_dup
                    })
                {
                    continue;
                }
                hole.push((point, gid, edge_id, is_forward));
            }
        }
        if hole.len() > 2
            && hole.first().zip(hole.last()).is_some_and(
                |(&(first, first_gid, _, _), &(last, last_gid, _, _))| {
                    first_gid == last_gid || (first - last).length() < tol_dup
                },
            )
        {
            hole.pop();
        }
        if hole.len() < 3 {
            return Err(crate::OperationsError::InvalidInput {
                reason: "non-planar cap hole has fewer than three boundary vertices".into(),
            });
        }
        hole_boundaries_3d.push(hole);
    }

    // A face charted on another carrier than its stored one (a lower-nappe
    // cone wall, see `cone_chart`) never reads its stored pcurves: they are
    // in the stored chart, and a shallow cone can put an old-chart point
    // within the on-surface check of the new chart.
    let stored_pcurves = super::cone_chart::reads_stored_pcurves(topo, face_id, face_data);
    let boundary_uv: Vec<Result<(f64, f64), crate::OperationsError>> = boundary_3d
        .iter()
        .map(|(pt, _, edge_id_local, is_fwd)| {
            // Prefer the GFA-carried pcurve (fitted through exact-chart
            // samples, seam-unwrapped) over raw Newton projection, which
            // collapses the seam side of a closed wall chart. Seam edges
            // (two uses on this face) address their own branch via the
            // oriented key; a missing pcurve falls back to projection.
            if stored_pcurves
                && let Some(pcurve) = topo.pcurve_oriented(*edge_id_local, face_id, *is_fwd)
                && let Some(uv) = pcurve_uv(pcurve, *pt, face_data.surface(), nurbs_frame.as_ref())
            {
                return Ok(uv);
            }
            // A recognized exact-rational cylinder wall carried as NURBS
            // projects EXACTLY via the recovered cylinder (closed-form angle
            // + axial rescaled to the knot chart), not via Newton, which
            // converges to the nearest chart branch and collapses the seam
            // side: both u≈0 and u≈1 samples land on the same copy and a
            // full-turn band boundary measures a folded strip. The CDT
            // unwrap below then restores one continuous period copy.
            // Gated to GFA band faces (wire carries a section Circle):
            // a converted PRIMITIVE wall has no section and keeps the
            // established Newton path the seam-wall regression test pins.
            if let FaceSurface::Nurbs(nurbs) = face_data.surface()
                && has_section_circle
                && let Some(wall) = remus_algo::wall_chart(face_data.surface())
                && let Some((u, v)) = remus_algo::wall_chart_uv(&wall, nurbs, *pt)
            {
                return Ok((u, v));
            }
            chart_uv(face_data.surface(), nurbs_frame.as_ref(), *pt)
        })
        .collect::<Vec<_>>();
    let mut boundary_uv = recover_unprojected_boundary_samples(
        nurbs_frame.as_ref(),
        &boundary_3d,
        boundary_uv,
        deflection,
    )?;
    // The apex of a cone sector (see `cone_sector_walk`) is a segment of its
    // chart, from the one ruling to the other. Lift the rest of the boundary
    // on its own, from ruling to ruling; the segment closes it below.
    let sector_apex = take_sector_apex(topo, face_data, &mut boundary_3d, &mut boundary_uv)?;

    // A boundary sample lies on the face, so a chart point that misses it by
    // more than the deflection came from a Newton start in the wrong basin.
    // Near a pole every node of the collapsed row ties for nearest, the first
    // in scan order wins, and Newton stalls on the singular row: a sample a
    // little way along one side lands on the far side's corner and the CDT
    // drops the triangle at the pole. A patch with a collapsed boundary row
    // traps the coarse seed the same way far from any pole: every sample of
    // a short straight span between two collapsed corners charted onto a
    // corner, centimetres off. Re-seed such a sample from the per-span seed
    // grid and from its neighbours' chart points and keep the closest answer.
    if let Some(frame) = nurbs_frame.as_ref() {
        let limit = deflection.max(1e-9);
        let n = boundary_uv.len();
        for i in 0..n {
            let point = boundary_3d[i].0;
            let mut best = frame.residual(point, boundary_uv[i]);
            if best <= limit {
                continue;
            }
            if let Some((uv, distance)) = frame.project_spans(point)
                && distance < best
            {
                best = distance;
                boundary_uv[i] = uv;
            }
            for seed in [boundary_uv[(i + n - 1) % n], boundary_uv[(i + 1) % n]] {
                if let Some((uv, distance)) = frame.project_seeded(point, seed)
                    && distance < best
                {
                    best = distance;
                    boundary_uv[i] = uv;
                }
            }
        }
    }
    // A NURBS side whose iso-curve collapses to one point (a pole, or a blend
    // rolling round a corner of its own radius) charts every boundary sample
    // at that point ambiguously along the side; spread them monotonically
    // over the collapsed interval so the chart polygon does not fold back on
    // itself (see `collapsed_boundary`). Read in the frame's anchored copy so
    // a translated face charts exactly like its source.
    if let Some(frame) = nurbs_frame.as_ref()
        && let FaceSurface::Nurbs(relative) = frame.surface()
    {
        let tol = (deflection * 1e-3).max(1e-9);
        // A periodic direction wraps: its neighbours can sit a period apart,
        // and the seam unwrap below owns that geometry.
        let mut sides = collapsed_boundary::collapsed_sides(relative, tol);
        sides.retain(|side| {
            !(if side.along_u {
                relative.is_periodic_u()
            } else {
                relative.is_periodic_v()
            })
        });
        if !sides.is_empty() {
            let points: Vec<Point3> = boundary_3d
                .iter()
                .map(|sample| self_relative(sample.0, frame.anchor))
                .collect();
            collapsed_boundary::respread_collapsed_samples(
                &sides,
                &points,
                &mut boundary_uv,
                (relative.domain_u(), relative.domain_v()),
                tol,
            );
        }
    }
    // A horn torus (a foot-corner fillet's patch) closes on its own axis at
    // its centre, where `u` is undefined: a boundary sample there charts at
    // whatever `u` the rounding of its position gives, which can fold the
    // chart polygon over the whole face. In `(u, v)` that pole is a segment
    // along the inner equator; give each pole sample the `u` of the sample
    // before it, so the polygon runs straight on from that side's meridian
    // and the next step crosses the equator to the other side.
    if let FaceSurface::Torus(torus) = face_data.surface()
        && let Some(pole) = super::horn_torus_pole(torus)
    {
        let tol = remus_math::tolerance::Tolerance::default().linear;
        let at_pole: Vec<bool> = boundary_3d
            .iter()
            .map(|sample| (sample.0 - pole).length() <= tol)
            .collect();
        if let Some(start) = at_pole.iter().position(|&pole| !pole) {
            let n = boundary_uv.len();
            for k in 1..n {
                let i = (start + k) % n;
                if at_pole[i] {
                    boundary_uv[i].0 = boundary_uv[(i + n - 1) % n].0;
                }
            }
        }
    }

    // Step 2a: Unwrap periodic u across the seam for polyline boundaries.
    //
    // Analytic revolution surfaces have period TAU; a NURBS surface that is
    // closed in u (a converted or imported cylinder/cone wall) has period
    // equal to its u knot-domain width, and its face wire's seam meridian
    // need not coincide with the surface's parameterization seam — the
    // unwrapped rectangle can straddle the knot-domain boundary, which is
    // why interior evaluation below wraps u back into the domain.
    {
        let u_periodic = match face_data.surface() {
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => Some((std::f64::consts::TAU, std::f64::consts::PI)),
            FaceSurface::Nurbs(s) if s.is_periodic_u() => {
                // A GFA band face on a recognized wall projects through the
                // exact chart (period 1.0 in u), not the knot domain — unwrap
                // with the chart period so the seam jump is one full turn,
                // not a knot-width artefact. Converted primitives keep the
                // knot-domain period the seam-wall regression test pins.
                if has_section_circle && remus_algo::wall_chart(face_data.surface()).is_some() {
                    Some((1.0, 0.5))
                } else {
                    let (du0, du1) = s.domain_u();
                    (du1 > du0).then(|| (du1 - du0, f64::midpoint(du0, du1)))
                }
            }
            // B24: exhaustive over `FaceSurface` — planes carry no UV
            // parameterization, and non-periodic NURBS walls need no
            // seam unwrap; both decline.
            FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => None,
        };
        if let Some((period, target_mid)) = u_periodic
            && !boundary_uv.is_empty()
        {
            for i in 1..boundary_uv.len() {
                let prev_u = boundary_uv[i - 1].0;
                let mut u = boundary_uv[i].0;
                let diff = u - prev_u;
                let shifts = (diff / period + 0.5).floor();
                u -= shifts * period;
                boundary_uv[i].0 = u;
            }
            let first_u = boundary_uv[0].0;
            let last_u = boundary_uv.last().map_or(first_u, |p| p.0);
            let close_diff = first_u - last_u;
            if close_diff.abs() > period * 0.5 && sector_apex.is_none() {
                let u_mid = boundary_uv.iter().map(|p| p.0).sum::<f64>() / boundary_uv.len() as f64;
                let shift = target_mid - u_mid;
                for pt in &mut boundary_uv {
                    pt.0 += shift;
                }
            }
        }

        // The tube angle (v) is periodic on a torus too. A toroidal band (a rim
        // fillet) is bounded by two rims at distinct v, joined by a seam where v
        // jumps by nearly a full turn; without unwrapping, the v-bbox spans the
        // long arc (the bulging 270° of the tube) instead of the short fillet
        // arc, and the interior CDT samples cover the wrong side. Unwrap v the
        // same way u is unwrapped so consecutive boundary points stay within
        // half a turn, collapsing the band to its true (short-arc) v-extent.
        if matches!(face_data.surface(), FaceSurface::Torus(_)) && !boundary_uv.is_empty() {
            for i in 1..boundary_uv.len() {
                let prev_v = boundary_uv[i - 1].1;
                let mut v = boundary_uv[i].1;
                let diff = v - prev_v;
                let shifts = (diff / std::f64::consts::TAU + 0.5).floor();
                v -= shifts * std::f64::consts::TAU;
                boundary_uv[i].1 = v;
            }
        }
    }

    if let Some(apex) = sector_apex {
        for end in [boundary_uv.len() - 1, 0] {
            boundary_uv.push((boundary_uv[end].0, 0.0));
            boundary_3d.push(apex);
        }
    }
    let n_boundary = boundary_3d.len();

    // A spliced walk is a chart polygon only if its lift closes: the step
    // back from the last sample to the first, read in the unwrapped chart,
    // must be one boundary step, not a period. A spliced boundary that still
    // winds a period bounds no cut-open chart region; refuse it as an
    // unspliced winding hole is refused below. Only the periodic coordinates
    // are read: the angle u on both spliced carriers, and the tube angle v on
    // a torus. A cylinder's v is an axial length, and a long axial edge that
    // happens to end the walk is one step of any size.
    if chart_wires.spliced
        && let (Some(first), Some(last)) = (boundary_uv.first(), boundary_uv.last())
        && ((first.0 - last.0).abs() > std::f64::consts::PI
            || (matches!(face_data.surface(), FaceSurface::Torus(_))
                && (first.1 - last.1).abs() > std::f64::consts::PI))
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "{} boundary winds a parameter period",
                face_data.surface().type_tag()
            ),
        });
    }

    // Compute (u,v) bounding box from a set of UV pairs.
    #[allow(clippy::items_after_statements)]
    fn uv_bounds(uvs: &[(f64, f64)]) -> (f64, f64, f64, f64) {
        uvs.iter().fold(
            (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ),
            |(u_lo, u_hi, v_lo, v_hi), &(u, v)| {
                (u_lo.min(u), u_hi.max(u), v_lo.min(v), v_hi.max(v))
            },
        )
    }
    let (u_min, u_max, v_min, v_max) = uv_bounds(&boundary_uv);

    // Step 2b: Detect and fix degenerate seam edges.
    let (u_min, u_max, v_min, v_max) = {
        let mut wire_edge_counts: DetHashMap<usize, usize> = DetHashMap::default();
        for oe in outer_edges {
            *wire_edge_counts.entry(oe.edge().index()).or_default() += 1;
        }
        let seam_edge_indices: DetHashSet<usize> = wire_edge_counts
            .iter()
            .filter(|&(_, &c)| c > 1)
            .map(|(&idx, _)| idx)
            .collect();

        if !seam_edge_indices.is_empty() {
            let non_seam_uvs: Vec<(f64, f64)> = boundary_uv
                .iter()
                .enumerate()
                .filter(|(i, _)| !seam_edge_indices.contains(&boundary_3d[*i].2.index()))
                .map(|(_, &uv)| uv)
                .collect();
            let (u_min_bnd, u_max_bnd, v_min_bnd, v_max_bnd) = if non_seam_uvs.is_empty() {
                (u_min, u_max, v_min, v_max)
            } else {
                uv_bounds(&non_seam_uvs)
            };

            #[allow(clippy::items_after_statements)]
            struct SeamRun {
                indices: Vec<usize>,
                is_forward: bool,
            }
            let mut seam_runs: Vec<SeamRun> = Vec::new();
            let mut current_indices: Vec<usize> = Vec::new();
            let mut current_fwd: Option<bool> = None;
            for i in 0..n_boundary {
                let (_, _, edge_id, is_fwd) = boundary_3d[i];
                if seam_edge_indices.contains(&edge_id.index()) {
                    current_indices.push(i);
                    if current_fwd.is_none() {
                        current_fwd = Some(is_fwd);
                    }
                } else if !current_indices.is_empty() {
                    seam_runs.push(SeamRun {
                        indices: std::mem::take(&mut current_indices),
                        is_forward: current_fwd.unwrap_or(true),
                    });
                    current_fwd = None;
                }
            }
            if !current_indices.is_empty() {
                let tail_fwd = current_fwd.unwrap_or(true);
                if !seam_runs.is_empty()
                    && seam_edge_indices.contains(&boundary_3d[0].2.index())
                    && seam_runs[0].is_forward == tail_fwd
                {
                    current_indices.extend(seam_runs.remove(0).indices);
                }
                seam_runs.push(SeamRun {
                    indices: current_indices,
                    is_forward: tail_fwd,
                });
            }

            // The seam's own corner vertices belong to the seam runs, so the
            // non-seam interval ends at the last rim sample BEFORE the seam
            // and a genuine seam sits up to one sample gap beyond it. A
            // notched full-revolution wall (the slot cut of #195) put its seam
            // 0.0123 rad past `u_max_bnd`; the old 1e-6 margin took that for
            // the degenerate case, re-pinned the seam onto the rim sample's u,
            // collapsed the sliver between them to a zero-width polygon edge,
            // and left a triangle-sized hole at the seam/rim corner.
            let sample_gap = boundary_uv
                .windows(2)
                .zip(boundary_3d.windows(2))
                .filter(|(_, b)| {
                    !seam_edge_indices.contains(&b[0].2.index())
                        && !seam_edge_indices.contains(&b[1].2.index())
                })
                .map(|(w, _)| (w[1].0 - w[0].0).abs())
                .fold(0.0_f64, f64::max);
            let seam_margin = sample_gap + 1e-6;

            for run in &seam_runs {
                // The periodic walk may already have placed a genuine seam
                // inside the non-seam boundary's unwrapped u interval.  Keep
                // that valid CDT boundary instead of snapping it back to an
                // endpoint; re-pin only the degenerate out-of-range case this
                // fallback was introduced to repair.
                let already_unwrapped = run.indices.iter().all(|&i| {
                    let u = boundary_uv[i].0;
                    u >= u_min_bnd - seam_margin && u <= u_max_bnd + seam_margin
                });
                if already_unwrapped {
                    continue;
                }

                let u_assign = if run.is_forward { u_max_bnd } else { u_min_bnd };
                let n_pts = run.indices.len();

                let v_first = boundary_uv[run.indices[0]].1;
                let (v_start, v_end) = if (v_first - v_min_bnd).abs() < (v_first - v_max_bnd).abs()
                {
                    (v_min_bnd, v_max_bnd)
                } else {
                    (v_max_bnd, v_min_bnd)
                };

                for (k, &i) in run.indices.iter().enumerate() {
                    let t = if n_pts > 1 {
                        k as f64 / (n_pts - 1) as f64
                    } else {
                        0.5
                    };
                    let v = v_start + t * (v_end - v_start);
                    boundary_uv[i] = (u_assign, v);
                }
            }
        }

        // Recompute UV bounding box after seam fix.
        uv_bounds(&boundary_uv)
    };

    let mut hole_uvs: Vec<Vec<(f64, f64)>> = hole_boundaries_3d
        .iter()
        .map(|hole| {
            hole.iter()
                .map(|(point, _, edge_id, is_fwd)| {
                    if stored_pcurves
                        && let Some(pcurve) = topo.pcurve_oriented(*edge_id, face_id, *is_fwd)
                        && let Some(uv) =
                            pcurve_uv(pcurve, *point, face_data.surface(), nurbs_frame.as_ref())
                    {
                        return Ok(uv);
                    }
                    chart_uv(face_data.surface(), nurbs_frame.as_ref(), *point)
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, crate::OperationsError>>()?;
    if matches!(face_data.surface(), FaceSurface::Torus(_)) {
        let tau = std::f64::consts::TAU;
        for hole in &mut hole_uvs {
            for i in 1..hole.len() {
                let previous = hole[i - 1];
                hole[i].0 -= tau * ((hole[i].0 - previous.0) / tau).round();
                hole[i].1 -= tau * ((hole[i].1 - previous.1) / tau).round();
            }
            let first = hole[0];
            let last = hole[hole.len() - 1];
            if (first.0 - last.0).abs() > tau * 0.5 || (first.1 - last.1).abs() > tau * 0.5 {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "torus hole winds a parameter period".into(),
                });
            }
            let (hu0, hu1, hv0, hv1) = uv_bounds(hole);
            let u_shift =
                tau * ((f64::midpoint(u_min, u_max) - f64::midpoint(hu0, hu1)) / tau).round();
            let v_shift =
                tau * ((f64::midpoint(v_min, v_max) - f64::midpoint(hv0, hv1)) / tau).round();
            for point in hole {
                point.0 += u_shift;
                point.1 += v_shift;
            }
        }
    }
    for hole in &hole_uvs {
        if hole
            .iter()
            .any(|&(u, v)| !point_in_polygon_2d(&boundary_uv, Point2::new(u, v)))
        {
            return Err(crate::OperationsError::InvalidInput {
                reason: "non-planar cap hole leaves its outer parameter boundary".into(),
            });
        }
    }

    if allow_cylinder_strip
        && angular_tol > 0.0
        && let FaceSurface::Cylinder(cylinder) = chart_surface
        && hole_uvs.is_empty()
        && let Some(triangles) = cylinder_strip::triangles(
            cylinder,
            &boundary_uv,
            &boundary_3d,
            deflection,
            angular_tol,
        )
    {
        merged.indices.extend(triangles);
        return Ok(true);
    }
    let du = u_max - u_min;
    let dv = v_max - v_min;

    // A boundary with no parametric height is not a polygon. A primitive
    // hemisphere's rim sits at constant v; near the origin it projects to
    // exactly v = 0 and the CDT below finds nothing to triangulate, but far
    // from the origin the projection carries rounding noise (~1e-13), and the
    // square-box rescale below would blow that noise up into a real polygon
    // and fan slivers over the rim while the other hemisphere got nothing
    // (B41). Decline instead, so the caller's structured or sweep path takes
    // the face exactly as it does at the origin.
    let negligible = |short: f64, long: f64| short <= 1e-9 * long.max(1e-12);
    if negligible(dv, du) || negligible(du, dv) {
        return Ok(true);
    }

    // Triangulate in a SQUARE parameter box, not the raw (u, v) one.
    //
    // A cylindrical or conical band is an angle across and a length along, and
    // those are not the same units: a 90-degree blend wall 39.5 mm tall lands
    // in a 1.57 x 39.5 box, a 25:1 sliver. The incremental Delaunay insertion
    // loses triangles on such a box — the wall above meshes to 181.6 mm2
    // against its own exact 186.1 — so scale the long axis down to the short
    // one's length before inserting, and scale back when reading vertices out.
    // The triangulation is affine-invariant in topology, so nothing else about
    // the result changes.
    //
    // An open NURBS chart whose parameter lines run nearly parallel in space
    // (a thread flank) triangulates in its metric chart instead, where the
    // grid and the Delaunay criterion see lengths on the surface (see
    // `sheared_chart`). Section-circle walls and ellipse trims keep the
    // parameter box: their special-case seeding reads raw parameter spans.
    // Every other NURBS chart keeps its per-axis grid but scales `v` by the
    // averaged metric rather than squaring the box (see `v_scale`): Delaunay
    // is not invariant under an axis scale, and a box squared in knot units
    // can misstate the surface's aspect a hundredfold.
    let sheared = match chart_surface {
        FaceSurface::Nurbs(surface)
            if !has_section_circle
                && !outer_edges.iter().any(|oriented| {
                    topo.edge(oriented.edge())
                        .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Ellipse(_)))
                }) =>
        {
            sheared_chart::ShearedChart::detect(surface, (u_min, u_max, v_min, v_max))
                .map(|chart| (chart, surface))
        }
        FaceSurface::Nurbs(_)
        | FaceSurface::Plane { .. }
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    // A short, wide cylinder band trimmed by a curve that climbs through it
    // (a modeled thread's half-turn land: 1.5 mm tall, 60 mm around) squared
    // into the parameter box needs `n_u` dense trim rows to stay isotropic
    // there, about forty times the rows its surface needs: ~3.7k interior
    // points per land, 1.1M triangles on one threaded part. A cylinder
    // unrolls isometrically, so triangulate such a band in its unrolled chart
    // (`v` over the radius, both axes in surface lengths), where rows the
    // columns' arc apart are isotropic.
    //
    // Only a band at least `UNROLLED_BAND_ASPECT` times wider than tall
    // qualifies: a cross-drilled bore wall (about as wide as long) keeps the
    // squared box, its dense rows and its mesh. The unrolled chart also
    // compresses `v` by that aspect against the squared box, so a band whose
    // boundary samples (any two) would land closer than `UNROLLED_MIN_SAMPLE_GAP`
    // there (a near-flat wall of a huge radius with a sliver-high side)
    // keeps the squared box rather than merge two samples in the CDT.
    let unrolled_radius = match chart_surface {
        FaceSurface::Cylinder(cylinder)
            if sheared.is_none()
                && cylinder.radius() * du >= UNROLLED_BAND_ASPECT * dv
                && climbing_nurbs_trim(topo, outer_edges, &boundary_uv, &boundary_3d, du, dv)
                && unrolled_samples_stay_apart(
                    &std::iter::once(boundary_uv.as_slice())
                        .chain(hole_uvs.iter().map(Vec::as_slice))
                        .collect::<Vec<_>>(),
                    cylinder.radius(),
                ) =>
        {
            Some(cylinder.radius())
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    // A cylinder wall the usual box left badly supported is laid out by its own
    // rule (see `ruled_wall`). So is, for a sparse display, one the box would
    // fill with rows of interior points as dense as its columns because its
    // trim crosses the rulings or steps along them.
    let ruled_wall = match chart_surface {
        FaceSurface::Cylinder(cylinder)
            if hole_uvs.is_empty()
                && (layout == WallLayout::Ruled
                    || layout == WallLayout::Sparse
                        && (has_ellipse_edge(topo, outer_edges)
                            || nurbs_trim_climbs(
                                topo,
                                outer_edges,
                                &boundary_uv,
                                &boundary_3d,
                                du,
                                dv,
                            )
                            || stepped_rim_levels(topo, face_data, outer_edges).is_some()
                            || {
                                let (n_u, n_v) = interior_grid_resolution(
                                    chart_surface,
                                    du,
                                    dv,
                                    deflection,
                                    angular_tol,
                                );
                                interior_rows_for_boundary(
                                    chart_surface,
                                    &boundary_uv,
                                    (v_min, v_max),
                                    du,
                                    n_u,
                                    n_v,
                                ) > n_v
                            })) =>
        {
            ruled_wall::RuledWall::plan(cylinder, &boundary_uv, (du, dv), deflection, angular_tol)
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    let v_scale = if let Some(wall) = ruled_wall {
        wall.v_scale
    } else if let Some(radius) = unrolled_radius {
        1.0 / radius
    } else if du > 1e-15 && dv > 1e-15 {
        // A NURBS chart triangulates in surface lengths along each axis
        // (see `sheared_chart::metric_v_scale`): its knot units are not
        // lengths, and squaring up its parameter box folded slivers on a
        // many-turn coil. Analytic carriers, and section-circle walls that
        // chart through their recovered cylinder, keep the squared box.
        let metric = match chart_surface {
            FaceSurface::Nurbs(surface)
                if sheared.is_none()
                    && !(has_section_circle
                        && remus_algo::wall_chart(face_data.surface()).is_some()) =>
            {
                sheared_chart::metric_v_scale(surface, (u_min, u_max, v_min, v_max))
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => None,
        };
        metric.unwrap_or(du / dv)
    } else {
        1.0
    };
    // In the usual box no triangle of a cylinder wall may span more than the
    // deflection allows either: a run that stops part of
    // the way up it, a notch or a lens, is no reason for rows of its own and
    // can leave the triangles beside it unsupported.
    let watched_wall = ruled_wall.or_else(|| match chart_surface {
        FaceSurface::Cylinder(cylinder) if hole_uvs.is_empty() && sheared.is_none() => {
            ruled_wall::RuledWall::watching(cylinder.radius(), v_scale, deflection)
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    });
    let to_cdt = |u: f64, v: f64| {
        sheared.map_or_else(
            || Point2::new(u, v * v_scale),
            |(chart, _)| chart.forward(u, v),
        )
    };
    let from_cdt =
        |p: Point2| sheared.map_or_else(|| (p.x(), p.y() / v_scale), |(chart, _)| chart.inverse(p));

    let margin = 0.01;
    let bounds = sheared.map_or_else(
        || {
            (
                to_cdt(u_min - margin, v_min - margin),
                to_cdt(u_max + margin, v_max + margin),
            )
        },
        |(chart, _)| {
            chart.bounds(
                (u_min - margin, u_max + margin),
                (v_min - margin, v_max + margin),
            )
        },
    );
    // The constrained CDT of the face's boundary and holes, before any
    // interior point: built once here, and again from scratch only by a cone
    // face's fold repair (B289, see `cone_fold_repair`), which must leave
    // every other face's work unchanged.
    let boundary_pts: Vec<Point2> = boundary_uv.iter().map(|&(u, v)| to_cdt(u, v)).collect();
    let build_constrained = || -> Result<ConstrainedCdt, crate::OperationsError> {
        let mut cdt = Cdt::with_capacity(bounds, n_boundary);

        let mut cdt_to_global: Vec<Option<u32>> = vec![None; 3]; // 3 super-triangle verts

        let boundary_cdt_ids = cdt
            .insert_points_hilbert(&boundary_pts)
            .map_err(crate::OperationsError::Math)?;
        let max_cdt_idx = boundary_cdt_ids.iter().copied().max().unwrap_or(2);
        if cdt_to_global.len() <= max_cdt_idx {
            cdt_to_global.resize(max_cdt_idx + 1, None);
        }
        for (i, &cdt_idx) in boundary_cdt_ids.iter().enumerate() {
            cdt_to_global[cdt_idx] = Some(boundary_3d[i].1);
        }

        for i in 0..n_boundary {
            let v0 = boundary_cdt_ids[i];
            let v1 = boundary_cdt_ids[(i + 1) % n_boundary];
            cdt.insert_constraint(v0, v1)
                .map_err(crate::OperationsError::Math)?;
        }

        let mut hole_cdt_ids: Vec<Vec<usize>> = Vec::with_capacity(hole_uvs.len());
        let mut hole_pairs: Vec<(usize, usize)> = Vec::new();
        for (hole, hole_3d) in hole_uvs.iter().zip(&hole_boundaries_3d) {
            let points: Vec<Point2> = hole.iter().map(|&(u, v)| to_cdt(u, v)).collect();
            let ids = cdt
                .insert_points_hilbert(&points)
                .map_err(crate::OperationsError::Math)?;
            let max_id = ids.iter().copied().max().unwrap_or(2);
            if cdt_to_global.len() <= max_id {
                cdt_to_global.resize(max_id + 1, None);
            }
            for (&id, &(_, global_id, _, _)) in ids.iter().zip(hole_3d) {
                if cdt_to_global[id].replace(global_id).is_some() {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "non-planar cap hole collapses in parameter space".into(),
                    });
                }
            }
            for index in 0..ids.len() {
                let pair = (ids[index], ids[(index + 1) % ids.len()]);
                cdt.insert_constraint(pair.0, pair.1)
                    .map_err(crate::OperationsError::Math)?;
                hole_pairs.push(pair);
            }
            hole_cdt_ids.push(ids);
        }
        Ok((
            cdt,
            cdt_to_global,
            boundary_cdt_ids,
            hole_cdt_ids,
            hole_pairs,
        ))
    };
    let (mut cdt, mut cdt_to_global, boundary_cdt_ids, hole_cdt_ids, hole_pairs) =
        build_constrained()?;

    // Surface point and normal of an interior (non-boundary) CDT vertex.
    let interior_point_3d = |cdt_pt: Point2| -> (Point3, Vec3) {
        let (pu_raw, pv) = from_cdt(cdt_pt);
        let surface = face_data.surface();
        // The unwrapped rectangle of a closed-u NURBS face can straddle
        // its knot-domain boundary; NURBS evaluation clamps out-of-domain
        // parameters, which would collapse every straddling vertex onto
        // the seam meridian. Wrap by the period instead. Analytic
        // surfaces evaluate trigonometrically and need no wrap.
        let pu = if let FaceSurface::Nurbs(s) = surface {
            let (du0, du1) = s.domain_u();
            if s.is_periodic_u() && du1 > du0 && (pu_raw < du0 || pu_raw > du1) {
                du0 + (pu_raw - du0).rem_euclid(du1 - du0)
            } else {
                pu_raw
            }
        } else {
            pu_raw
        };
        // `eval_surface_point(surface, ..)` and `chart_surface.normal(..)`,
        // bit for bit, from one basis solve where the carriers share knots.
        let (pt3, base_nrm) = surface.point_and_normal_in(chart_surface, pu, pv);
        let pt3 = pt3.unwrap_or(Point3::new(0.0, 0.0, 0.0));
        // A GFA band face on a recognized wall evaluates its interior
        // grid through the EXACT chart too: the unwrapped CDT rectangle
        // straddles the knot-domain seam (u in [0.75, 1.75] on a [0, 1]
        // chart), and raw NURBS evaluation clamps the overhang onto the
        // seam meridian — collapsing every straddling vertex (the wrap
        // arm above only fixes periodic-u surfaces via the knot width,
        // not the chart period). Map chart-u back to the knot domain by
        // the period before evaluating. Converted primitives keep the
        // established knot-width wrap.
        let (pt3, nrm) = match surface {
            FaceSurface::Nurbs(nurbs)
                if has_section_circle && remus_algo::wall_chart(surface).is_some() =>
            {
                let (du0, _du1) = nurbs.domain_u();
                let wrapped_u = du0 + (pu_raw - du0).rem_euclid(1.0);
                let pt = nurbs.evaluate(wrapped_u, pv);
                // Outward normal from the recovered cylinder (exact for
                // a wall; the NURBS normal at a clamped seam sample is
                // not defined by the chart copy the CDT means).
                let n = remus_algo::wall_chart(surface)
                    .map(|wall| {
                        let (ang, _) = wall.project_point(pt);
                        wall.normal(ang, 0.0)
                    })
                    .unwrap_or(base_nrm);
                (pt, n)
            }
            // B24: exhaustive over `FaceSurface` — only a
            // recognized-wall NURBS face re-charts its interior
            // grid; every other carrier keeps raw evaluation.
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => (pt3, base_nrm),
        };

        (pt3, nrm)
    };
    // The surface sample each interior point was given at the merge-cell
    // filter, by CDT id, beside the point itself: emission reuses it when the
    // CDT still holds that point bit for bit (the closure is pure).
    let mut interior_samples: Vec<Option<(Point2, (Point3, Vec3))>> = Vec::new();
    // A cone face's interior points and their samples, kept for its fold
    // repair (B289, see `cone_fold_repair`); moved, never copied.
    let mut cone_interior: Option<ConeInterior> = None;
    // A ruled wall's interior points, their samples and the merge cells
    // taken, for the points its triangles still ask for.
    let mut wall_interior: Option<(ConeInterior, MergeCells)> = None;

    if du > 1e-15 && dv > 1e-15 {
        let sheared_grid = sheared.map(|(chart, surface)| {
            (
                chart,
                chart.grid(
                    surface,
                    &boundary_uv,
                    (u_min, u_max, v_min, v_max),
                    deflection,
                    angular_tol,
                ),
            )
        });
        let (n_u, n_v) = if let Some((_, grid)) = sheared_grid {
            (grid.n_s, grid.n_v)
        } else if ruled_wall.is_some() {
            // Its own rows are laid below, clear of the boundary.
            (1, 1)
        } else {
            let (n_u, n_v) =
                interior_grid_resolution(chart_surface, du, dv, deflection, angular_tol);
            // For a sparse display a wall between two level rims takes few rows.
            // Its triangles join a rim's chords to the first row beside it. Where
            // the chords leave the surface (a straight edge across a rounded
            // end) long rows would carry that half way over the face. A few
            // times the deflection leaves room for a spline rim's sampling.
            let rims_on_face = || {
                nurbs_frame.as_ref().is_some_and(|frame| {
                    (0..n_boundary).all(|i| {
                        let next = (i + 1) % n_boundary;
                        let (a, b) = (boundary_3d[i].0, boundary_3d[next].0);
                        let (at, to) = (boundary_uv[i], boundary_uv[next]);
                        let middle = (f64::midpoint(at.0, to.0), f64::midpoint(at.1, to.1));
                        frame.residual(a, at) <= deflection
                            && frame.residual(a + (b - a) * 0.5, middle) <= 4.0 * deflection
                    })
                })
            };
            let (n_u, n_v) =
                if layout == WallLayout::Sparse && hole_uvs.is_empty() && rims_on_face() {
                    rows_between_level_rims(
                        chart_surface,
                        &boundary_uv,
                        ((u_min, u_max), (v_min, v_max)),
                        (n_u, n_v),
                        deflection,
                        angular_tol,
                    )
                } else {
                    (n_u, n_v)
                };
            let n_v = interior_rows_for_boundary(
                face_data.surface(),
                &boundary_uv,
                (v_min, v_max),
                du,
                n_u,
                n_v,
            );
            (n_u, n_v)
        };
        validate_interior_grid_size(n_u, n_v)?;
        // Column `iu` of the row at `v`. A sheared chart spaces its columns
        // evenly in `s`, so each row has its own `u` values.
        let grid_u = |iu: usize, v: f64| {
            sheared_grid.map_or_else(
                || u_min + du * (iu as f64 / n_u as f64),
                |(chart, grid)| {
                    chart.u_at(grid.s_span.mul_add(iu as f64 / n_u as f64, grid.s_min), v)
                },
            )
        };

        let boundary_uv_ref = &boundary_uv;
        let hole_uvs_ref = &hole_uvs;
        // Grid points on a shared boundary would create face-local subdivisions
        // absent from its neighbor, even though both start with the same rim.
        let boundary_clearance = 1e-10 * du.max(dv).max(1.0);
        let prepared_boundary =
            PreparedBoundarySegments::new(boundary_uv_ref, hole_uvs_ref, boundary_clearance);
        let on_boundary = |point: Point2| {
            #[cfg(test)]
            if boundary_clearance_tests::use_reference() {
                return boundary_clearance_tests::reference_is_on_boundary(
                    boundary_uv_ref,
                    hole_uvs_ref,
                    point,
                    boundary_clearance,
                );
            }
            prepared_boundary.is_on_boundary(point)
        };
        let has_ellipse_wire = ruled_wall.is_none() && has_ellipse_edge(topo, outer_edges);
        // Containment of the whole grid, one row of constant v at a time
        // (see `polygon_row_contains`): the same answers as testing every
        // grid point against every boundary segment, without the
        // grid-by-boundary product.
        let rows = n_v.saturating_sub(1);
        let mut grid_inside = vec![false; n_u.saturating_sub(1) * rows];
        let mut grid_us: Vec<f64> = Vec::with_capacity(n_u.saturating_sub(1));
        for iv in 1..n_v {
            let v = v_min + dv * (iv as f64 / n_v as f64);
            grid_us.clear();
            grid_us.extend((1..n_u).map(|iu| grid_u(iu, v)));
            let mut inside = polygon_row_contains(boundary_uv_ref, &grid_us, v);
            for hole in hole_uvs_ref {
                for (cell, in_hole) in inside
                    .iter_mut()
                    .zip(polygon_row_contains(hole, &grid_us, v))
                {
                    *cell &= !in_hole;
                }
            }
            for (iu, cell) in inside.into_iter().enumerate() {
                grid_inside[iu * rows + (iv - 1)] = cell;
            }
        }
        let mut interior_pts: Vec<Point2> = (1..n_u)
            .flat_map(|iu| {
                let grid_inside = &grid_inside;
                (1..n_v).filter_map(move |iv| {
                    let v = v_min + dv * (iv as f64 / n_v as f64);
                    let u = grid_u(iu, v);
                    let point = Point2::new(u, v);
                    (grid_inside[(iu - 1) * rows + (iv - 1)] && !on_boundary(point))
                        .then(|| to_cdt(u, v))
                })
            })
            .collect();

        // A boolean can step a cylinder/cone wall's outer rim through three
        // or more axial levels (e.g. a box top cutting a taller cylinder).
        // The rulings are straight and need no v-refinement of their own, so
        // the base grid above carries exactly one mid-v row — and the band
        // between the step and the next rim then triangulates from boundary
        // points alone, fanning long chord triangles from the step corners
        // across the free arc. Seed interior samples at every rim level and
        // between consecutive levels (see `stepped_rim_interior_points`) so
        // no band between two levels ever triangulates unsupported. Plain
        // two-level walls return `None` there, keeping their row count
        // unchanged.
        if ruled_wall.is_none()
            && matches!(
                face_data.surface(),
                FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
            )
            && chart_wires.holes.is_empty()
            && let Some(extra) = stepped_rim_interior_points(
                topo,
                face_data,
                outer_edges,
                (u_min, u_max, v_min, v_max),
                &boundary_uv,
                n_u,
            )?
        {
            validate_interior_grid_size(n_u, extra.len() / n_u.max(1) + 2)?;
            for (u, v) in extra {
                let point = Point2::new(u, v);
                if point_in_polygon_2d(boundary_uv_ref, point) && !on_boundary(point) {
                    interior_pts.push(to_cdt(u, v));
                }
            }
        }

        // A NURBS trim that bends across the rulings needs the v-band
        // densification below even when it merely grazes the wall's v
        // extremes: a cross-drilled saddle touches them at only four points
        // yet traverses the full v range in between, and the two-row ruling
        // grid bridges its valley with chords through the solid (B71). Level
        // rims and straight seams also arrive as NURBS but span a single
        // parameter direction, and densifying those only perturbs the CDT
        // (B49) — so the gate is the per-edge two-dimensional span, the same
        // test the densifier applies per edge below, not a count of samples
        // at the extremes. Blend acceptance no longer leans on this mesh
        // (B71's analytic material oracle), so opening the gate cannot flip a
        // wrong-side verdict.
        let has_nurbs_revolved_wire = ruled_wall.is_none()
            && matches!(
                face_data.surface(),
                FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
            )
            && nurbs_trim_climbs(topo, outer_edges, &boundary_uv, &boundary_3d, du, dv);
        if has_ellipse_wire || has_nurbs_revolved_wire {
            // A curved trim can bend through both parameter directions even on
            // a cylinder/cone with straight rulings. Two axial grid rows leave
            // the trim valley bridged by long chords through the solid.
            // Densify only the v-band occupied by ellipse or NURBS samples;
            // otherwise boundary-only triangles span the lens valley with
            // chords that cut through the solid.
            let mut curved_by_edge: DetHashMap<usize, bool> = DetHashMap::default();
            let mut curved_v_min = f64::INFINITY;
            let mut curved_v_max = f64::NEG_INFINITY;
            for (index, &(_, v)) in boundary_uv.iter().enumerate() {
                let edge_id = boundary_3d[index].2;
                let is_curved = *curved_by_edge.entry(edge_id.index()).or_insert_with(|| {
                    topo.edge(edge_id).is_ok_and(|edge| {
                        if matches!(edge.curve(), EdgeCurve::Ellipse(_)) {
                            return true;
                        }
                        if !has_nurbs_revolved_wire
                            || !matches!(edge.curve(), EdgeCurve::NurbsCurve(_))
                        {
                            return false;
                        }
                        // NURBS also represents level rims and straight seams.
                        // Those do not bend across the ruling grid: leave their
                        // existing sampling and measurements unchanged.
                        let mut span = (
                            f64::INFINITY,
                            f64::NEG_INFINITY,
                            f64::INFINITY,
                            f64::NEG_INFINITY,
                        );
                        for (&(u, v), sample) in boundary_uv.iter().zip(&boundary_3d) {
                            if sample.2 == edge_id {
                                span.0 = span.0.min(u);
                                span.1 = span.1.max(u);
                                span.2 = span.2.min(v);
                                span.3 = span.3.max(v);
                            }
                        }
                        span.1 - span.0 > 1e-9 * du && span.3 - span.2 > 1e-9 * dv
                    })
                });
                if is_curved {
                    curved_v_min = curved_v_min.min(v);
                    curved_v_max = curved_v_max.max(v);
                }
            }

            // On an unrolled wide cylinder (see `unrolled_radius`) the chart
            // is the surface itself, so rows the columns' own arc apart are
            // isotropic there, as `dv / n_u` rows are in the squared box.
            let dense_dv = unrolled_radius.map_or(dv / n_u as f64, |radius| {
                (radius * du / n_u as f64).max(dv / n_u as f64)
            });
            if curved_v_max > curved_v_min && dense_dv > 1.0e-15 {
                let lo = (curved_v_min - dense_dv).max(v_min);
                let hi = (curved_v_max + dense_dv).min(v_max);
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let wanted = (((hi - lo) / dense_dv).ceil() as usize).max(1);
                // The band's rows include both end rows. Bound the
                // candidates by the grid limit before any allocation, then
                // classify coarse to fine under the boundary-test budget
                // (see `dense_trim_band_points`): a trim too finely sampled
                // for every row keeps a uniformly thinned band, never none.
                let rows = dense_trim_rows_within_grid(wanted, n_u);
                if rows > 0 {
                    let boundary_cdt: Vec<Point2> =
                        boundary_uv_ref.iter().map(|&(u, v)| to_cdt(u, v)).collect();
                    let clearance = 0.4 * du / n_u as f64;
                    interior_pts.extend(dense_trim_band_points(
                        rows,
                        MAX_INTERIOR_POLYGON_TESTS,
                        // Leave room for the ellipse pass below, which adds
                        // at most one support point per boundary segment.
                        MAX_INTERIOR_GRID_POINTS
                            .saturating_sub(interior_pts.len())
                            .saturating_sub(if has_ellipse_wire {
                                boundary_pts.len()
                            } else {
                                0
                            }),
                        |row, scan, kept| {
                            let v = lo + (hi - lo) * (row as f64 / rows as f64);
                            let row_points: Vec<(f64, Point2)> = (1..n_u)
                                .map(|column| {
                                    let u = u_min + du * (column as f64 / n_u as f64);
                                    (u, to_cdt(u, v))
                                })
                                .collect();
                            scan.classify(
                                boundary_uv_ref,
                                &boundary_cdt,
                                v,
                                &row_points,
                                clearance,
                                kept,
                            )
                        },
                    ));
                }
            }
        }

        if has_ellipse_wire {
            // Shared ellipse arcs give adjacent cylinder faces identical chord
            // vertices.  Without a face-own interior point near each segment,
            // both CDTs can emit the same opposite-winding boundary-only
            // triangle, producing a non-manifold duplicate patch.
            let orientation: f64 = (0..boundary_pts.len())
                .map(|index| {
                    let a = boundary_pts[index];
                    let b = boundary_pts[(index + 1) % boundary_pts.len()];
                    a.x().mul_add(b.y(), -(b.x() * a.y()))
                })
                .sum();
            let mut ellipse_by_edge: DetHashMap<usize, bool> = DetHashMap::default();
            for index in 0..boundary_pts.len() {
                let next = (index + 1) % boundary_pts.len();
                let is_ellipse =
                    |sample_index: usize, memo: &mut DetHashMap<usize, bool>| -> bool {
                        let edge_id = boundary_3d[sample_index].2;
                        *memo.entry(edge_id.index()).or_insert_with(|| {
                            topo.edge(edge_id)
                                .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Ellipse(_)))
                        })
                    };
                if !is_ellipse(index, &mut ellipse_by_edge)
                    || !is_ellipse(next, &mut ellipse_by_edge)
                {
                    continue;
                }

                let a = boundary_pts[index];
                let b = boundary_pts[next];
                let segment = b - a;
                let length = segment.length();
                if length < 1.0e-12 {
                    continue;
                }
                let (normal_x, normal_y) = if orientation >= 0.0 {
                    (-segment.y() / length, segment.x() / length)
                } else {
                    (segment.y() / length, -segment.x() / length)
                };
                let offset = (0.35 * length).min(du / n_u as f64);
                let candidate = Point2::new(
                    f64::midpoint(a.x(), b.x()) + normal_x * offset,
                    f64::midpoint(a.y(), b.y()) + normal_y * offset,
                );
                let (u, v) = from_cdt(candidate);
                if point_in_polygon_2d(boundary_uv_ref, Point2::new(u, v)) {
                    interior_pts.push(candidate);
                }
            }
        }

        if let Some(wall) = ruled_wall {
            let columns: Vec<f64> = (1..wall.columns)
                .map(|column| u_min + du * (column as f64 / wall.columns as f64))
                .collect();
            interior_pts = dense_trim_band_points(
                wall.rows,
                MAX_INTERIOR_POLYGON_TESTS,
                MAX_INTERIOR_GRID_POINTS,
                |row, scan, kept| {
                    let v = v_min + dv * (row as f64 / wall.rows as f64);
                    let row: Vec<(f64, Point2)> =
                        columns.iter().map(|&u| (u, to_cdt(u, v))).collect();
                    scan.classify(
                        boundary_uv_ref,
                        &boundary_pts,
                        v,
                        &row,
                        wall.clearance,
                        kept,
                    )
                },
            );
        }

        if interior_pts.len() > MAX_INTERIOR_GRID_POINTS {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "non-planar face tessellation grid exceeds the {MAX_INTERIOR_GRID_POINTS}-point work limit"
                ),
            });
        }
        // One sample per vertex-merge cell (B53). Emission welds every CDT
        // vertex by `point_merge_key`, but the CDT triangulates the samples it
        // was given: two samples in one cell become one mesh vertex, and the
        // triangles between them repeat edges, so the face mesh goes
        // non-manifold without a single duplicate triangle. The base grid and
        // the dense trim rows share their columns, so at some deflections a
        // dense row lands within the merge cell of a base row (the finding-17
        // box-cone cut wall, 87 non-manifold edges at a bbox·1e-5 deflection).
        // Keep the first sample of each cell, boundary samples first; dropping
        // an interior sample never invalidates the triangulation.
        let mut taken: DetHashSet<(i64, i64, i64)> = boundary_3d
            .iter()
            .chain(hole_boundaries_3d.iter().flatten())
            .map(|&(point, _, _, _)| point_merge_key(point, MERGE_GRID))
            .collect();
        let mut kept_samples = Vec::with_capacity(interior_pts.len());
        interior_pts.retain(|&point| {
            let sample = interior_point_3d(point);
            let kept = taken.insert(point_merge_key(sample.0, MERGE_GRID));
            if kept {
                kept_samples.push(sample);
            }
            kept
        });
        if !interior_pts.is_empty() {
            insert_interior_samples(
                &mut cdt,
                &interior_pts,
                &kept_samples,
                &mut cdt_to_global,
                &mut interior_samples,
            )?;
            if matches!(face_data.surface(), FaceSurface::Cone(_)) {
                cone_interior = Some((
                    std::mem::take(&mut interior_pts),
                    std::mem::take(&mut kept_samples),
                ));
            }
        }
        if watched_wall.is_some() {
            wall_interior = Some(((interior_pts, kept_samples), taken));
        }
    }

    let boundary_pairs: Vec<(usize, usize)> = (0..n_boundary)
        .map(|i| (boundary_cdt_ids[i], boundary_cdt_ids[(i + 1) % n_boundary]))
        .collect();
    cdt.remove_exterior(&boundary_pairs);

    let mut triangles = cdt.triangles();

    if let (Some(wall), Some(((mut points, mut samples), mut taken))) =
        (watched_wall, wall_interior)
    {
        let mut on_walk = vec![None; cdt.vertices().len()];
        for (index, &id) in boundary_cdt_ids.iter().enumerate() {
            // The walk arrives at a sample along the edge that sample is
            // stored with; the first closes the walk along the last one's.
            let arrives = boundary_3d[if index == 0 { n_boundary - 1 } else { index }].2;
            let curved = !matches!(topo.edge(arrives)?.curve(), EdgeCurve::Line);
            if let Some(slot) = on_walk.get_mut(id) {
                *slot = Some((index, curved));
            }
        }
        let area: f64 = (0..n_boundary)
            .map(|i| {
                let (a, b) = (boundary_pts[i], boundary_pts[(i + 1) % n_boundary]);
                a.x() * b.y() - b.x() * a.y()
            })
            .sum();
        for _ in 0..ruled_wall::MAX_ROUNDS {
            let mut wanted = Vec::new();
            for &(i0, i1, i2) in triangles
                .iter()
                .filter(|t| t.0 >= 3 && t.1 >= 3 && t.2 >= 3)
            {
                let corners = [i0, i1, i2].map(|id| ruled_wall::Corner {
                    point: cdt.vertices()[id],
                    boundary: on_walk.get(id).copied().flatten(),
                });
                wall.supports(corners, n_boundary, area > 0.0, &mut wanted);
            }
            if layout != WallLayout::Ruled && !wall.laid_out && !wanted.is_empty() {
                return Ok(false);
            }
            let before = points.len();
            for point in wanted {
                let (u, v) = from_cdt(point);
                if points.len() >= MAX_INTERIOR_GRID_POINTS
                    || !wall.is_clear(point, &boundary_pts)
                    || !point_in_polygon_2d(&boundary_uv, Point2::new(u, v))
                {
                    continue;
                }
                let sample = interior_point_3d(point);
                if taken.insert(point_merge_key(sample.0, MERGE_GRID)) {
                    points.push(point);
                    samples.push(sample);
                }
            }
            if points.len() == before {
                break;
            }
            // A rebuild that fails leaves the face the mesh it has.
            let Ok((mut next, mut next_ids, ..)) = build_constrained() else {
                break;
            };
            let mut next_reuse = Vec::new();
            if insert_interior_samples(&mut next, &points, &samples, &mut next_ids, &mut next_reuse)
                .is_err()
            {
                break;
            }
            next.remove_exterior(&boundary_pairs);
            triangles = next.triangles();
            (cdt, cdt_to_global, interior_samples) = (next, next_ids, next_reuse);
        }
    }

    // B289: the `(u, v)` chart of a cone is no development, so a chart chord's
    // image runs beside its 3D chord and an interior point the CDT joins to
    // a boundary chord can lie past it in space: the triangle turns over.
    // Every triangle of a cone face is checked against the cone's normal on
    // the triangle list emission reads anyway; a face with none turned over
    // (and every other carrier) is emitted exactly as triangulated. Otherwise
    // the CDT is rebuilt from scratch without the interior vertex each
    // turned-over triangle is squashed onto, round by round, and a rebuilt
    // mesh replaces the first only when it turns strictly fewer triangles
    // over and every triangle it does not share with the first stays within
    // the deflection of the cone, bounded densely with a curvature term (see
    // `cone_fold_repair`).
    // Otherwise the face keeps the CDT's first triangulation.
    if let (FaceSurface::Cone(cone), Some((mut points, mut samples))) =
        (face_data.surface(), cone_interior)
    {
        type Reuse = [Option<(Point2, (Point3, Vec3))>];
        let same_point = |a: Point2, b: Point2| {
            a.x().to_bits() == b.x().to_bits() && a.y().to_bits() == b.y().to_bits()
        };
        let position = |cdt: &Cdt, ids: &[Option<u32>], reuse: &Reuse, id: usize| -> Point3 {
            if let Some(point) = ids
                .get(id)
                .copied()
                .flatten()
                .and_then(|gid| merged.positions.get(gid as usize).copied())
            {
                point
            } else if let Some((point, sample)) = reuse.get(id).copied().flatten()
                && same_point(point, cdt.vertices()[id])
            {
                sample.0
            } else {
                interior_point_3d(cdt.vertices()[id]).0
            }
        };
        // Only the interior points this face was given; boundary, hole and
        // constraint-recovery (Steiner) vertices always stay.
        let removable = |cdt: &Cdt, ids: &[Option<u32>], reuse: &Reuse, id: usize| {
            if ids.get(id).copied().flatten().is_some() {
                return None;
            }
            let (point, _) = reuse.get(id).copied().flatten()?;
            same_point(point, cdt.vertices()[id]).then_some(id)
        };
        // Whether emission keeps a triangle (super-triangle vertices are
        // skipped by `check` itself): not inside a hole.
        let emitted = |cdt: &Cdt, ids: &[Option<u32>], (i0, i1, i2): (usize, usize, usize)| {
            let verts = cdt.vertices();
            let centroid = Point2::new(
                (verts[i0].x() + verts[i1].x() + verts[i2].x()) / 3.0,
                (verts[i0].y() + verts[i1].y() + verts[i2].y()) / 3.0,
            );
            let (u, v) = from_cdt(centroid);
            // Interior points carry no shared id, and none repeats.
            let [a, b, c] = [i0, i1, i2].map(|id| ids.get(id).copied().flatten().ok_or(id));
            let collapsed = sector_apex.is_some() && repeats_vertex([a, b, c]);
            let in_hole = |hole: &Vec<_>| point_in_polygon_2d(hole, Point2::new(u, v));
            !collapsed && !hole_uvs.iter().any(in_hole)
        };
        let check =
            |cdt: &Cdt, ids: &[Option<u32>], reuse: &Reuse, tris: &[(usize, usize, usize)]| {
                cone_fold_repair::check(
                    cone,
                    tris,
                    cdt.vertices(),
                    |id| position(cdt, ids, reuse, id),
                    |id| removable(cdt, ids, reuse, id),
                    |tri| emitted(cdt, ids, tri),
                )
            };
        let (first, first_drop) = check(&cdt, &cdt_to_global, &interior_samples, &triangles);
        if first > 0 && !first_drop.is_empty() && cone_fold_repair::enabled() {
            let keys = |cdt: &Cdt, drop: &[usize]| -> DetHashSet<(u64, u64)> {
                drop.iter()
                    .map(|&id| {
                        let point = cdt.vertices()[id];
                        (point.x().to_bits(), point.y().to_bits())
                    })
                    .collect()
            };
            let mut dropped = keys(&cdt, &first_drop);
            // The first mesh's triangles, by their vertices' positions.
            let plain: DetHashSet<[[u64; 3]; 3]> = triangles
                .iter()
                .filter(|&&(i0, i1, i2)| i0 >= 3 && i1 >= 3 && i2 >= 3)
                .map(|&(i0, i1, i2)| {
                    cone_fold_repair::triangle_key(
                        [i0, i1, i2]
                            .map(|id| position(&cdt, &cdt_to_global, &interior_samples, id)),
                    )
                })
                .collect();
            let mut previous = first;
            let mut best: Option<RepairedCdt> = None;
            for _ in 0..cone_fold_repair::MAX_ROUNDS {
                let (kept, kept_samples): (Vec<_>, Vec<_>) = points
                    .iter()
                    .zip(&samples)
                    .filter(|(point, _)| {
                        !dropped.contains(&(point.x().to_bits(), point.y().to_bits()))
                    })
                    .map(|(&point, &sample)| (point, sample))
                    .unzip();
                (points, samples) = (kept, kept_samples);
                // A rebuild that fails leaves the face its first mesh.
                let Ok((mut next, mut next_ids, ..)) = build_constrained() else {
                    break;
                };
                let mut next_reuse = Vec::new();
                if !points.is_empty()
                    && insert_interior_samples(
                        &mut next,
                        &points,
                        &samples,
                        &mut next_ids,
                        &mut next_reuse,
                    )
                    .is_err()
                {
                    break;
                }
                next.remove_exterior(&boundary_pairs);
                let next_triangles = next.triangles();
                let (count, drop) = check(&next, &next_ids, &next_reuse, &next_triangles);
                if count > previous {
                    break;
                }
                previous = count;
                // The gate: strictly fewer turned over than the best so far
                // (the first mesh to start with), and every triangle the
                // first mesh does not have within the deflection. Triangles
                // the rebuild shares with the first mesh are the CDT's own.
                let to_beat = best.as_ref().map_or(first, |kept| kept.0);
                let accepted = count < to_beat
                    && next_triangles
                        .iter()
                        .filter(|&&(i0, i1, i2)| i0 >= 3 && i1 >= 3 && i2 >= 3)
                        .filter(|&&tri| emitted(&next, &next_ids, tri))
                        .map(|&(i0, i1, i2)| {
                            [i0, i1, i2].map(|id| position(&next, &next_ids, &next_reuse, id))
                        })
                        .filter(|&p| !plain.contains(&cone_fold_repair::triangle_key(p)))
                        .all(|p| cone_fold_repair::deviation_bound(cone, p) <= deflection);
                let done = count == 0 || drop.is_empty();
                dropped = keys(&next, &drop);
                if accepted {
                    best = Some((count, next, next_ids, next_reuse, next_triangles));
                }
                if done {
                    break;
                }
            }
            if let Some((_, kept, kept_ids, kept_reuse, kept_triangles)) = best {
                (cdt, cdt_to_global, interior_samples, triangles) =
                    (kept, kept_ids, kept_reuse, kept_triangles);
            }
        }
    }

    let cdt_verts = cdt.vertices();

    // Size by the FINAL vertex count, not the insert-time id map: constraint
    // recovery can grow the triangulation past what insert_points_hilbert
    // returned, because recover_edge Steiner-splits a constraint when flip
    // recovery stalls (a near-degenerate corridor, or a constraint crossing
    // another constraint). A Steiner vertex has no recorded boundary id, so
    // it falls through to the projection branch like any interior vertex.
    // Sizing by the insert-time map instead panicked with an out-of-bounds
    // index on exactly those faces (issue #262).
    let mut final_global_ids: Vec<u32> = vec![0; cdt_verts.len()];

    for i in 0..cdt_verts.len() {
        if let Some(gid) = cdt_to_global.get(i).copied().flatten() {
            final_global_ids[i] = gid;
        } else if i >= 3 {
            let reused = interior_samples
                .get(i)
                .copied()
                .flatten()
                .filter(|(point, _)| {
                    point.x().to_bits() == cdt_verts[i].x().to_bits()
                        && point.y().to_bits() == cdt_verts[i].y().to_bits()
                });
            #[cfg(test)]
            let reused = interior_sample_tests::observe(reused);
            let (pt3, nrm) =
                reused.map_or_else(|| interior_point_3d(cdt_verts[i]), |(_, sample)| sample);
            let key = point_merge_key(pt3, MERGE_GRID);
            let gid = *point_to_global.entry(key).or_insert_with(|| {
                let idx = merged.positions.len() as u32;
                merged.positions.push(pt3);
                merged.normals.push(nrm);
                idx
            });
            final_global_ids[i] = gid;
        }
    }

    let mut emitted_triangles = Vec::new();
    for (i0, i1, i2) in triangles {
        if i0 < 3 || i1 < 3 || i2 < 3 {
            continue; // Skip super-triangle vertices
        }
        // Defence in depth: a library caller cannot catch a panic (WASM
        // aborts), so an index bookkeeping failure must be an Err, never
        // an out-of-bounds access.
        let (Some(&g0), Some(&g1), Some(&g2)) = (
            final_global_ids.get(i0),
            final_global_ids.get(i1),
            final_global_ids.get(i2),
        ) else {
            return Err(crate::OperationsError::InvalidInput {
                reason: "non-planar CDT emitted a triangle outside its vertex array".into(),
            });
        };
        let cdt_centroid = Point2::new(
            (cdt_verts[i0].x() + cdt_verts[i1].x() + cdt_verts[i2].x()) / 3.0,
            (cdt_verts[i0].y() + cdt_verts[i1].y() + cdt_verts[i2].y()) / 3.0,
        );
        let (centroid_u, centroid_v) = from_cdt(cdt_centroid);
        let centroid = Point2::new(centroid_u, centroid_v);
        if hole_uvs
            .iter()
            .any(|hole| point_in_polygon_2d(hole, centroid))
        {
            continue;
        }
        // The triangle over a sector's apex segment is that point's own.
        if sector_apex.is_some() && repeats_vertex([g0, g1, g2]) {
            continue;
        }
        emitted_triangles.push([g0, g1, g2]);
    }

    if !hole_pairs.is_empty() {
        let mut incidence: DetHashMap<(u32, u32), usize> = DetHashMap::default();
        for triangle in &emitted_triangles {
            for (a, b) in [
                (triangle[0], triangle[1]),
                (triangle[1], triangle[2]),
                (triangle[2], triangle[0]),
            ] {
                let key = if a < b { (a, b) } else { (b, a) };
                *incidence.entry(key).or_default() += 1;
            }
        }
        for ids in &hole_cdt_ids {
            for index in 0..ids.len() {
                let a = final_global_ids[ids[index]];
                let b = final_global_ids[ids[(index + 1) % ids.len()]];
                let key = if a < b { (a, b) } else { (b, a) };
                if incidence.get(&key) != Some(&1) {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "non-planar cap tessellation could not preserve a hole boundary"
                            .into(),
                    });
                }
            }
        }
    }

    for triangle in emitted_triangles {
        merged.indices.extend_from_slice(&triangle);
    }

    Ok(true)
}

/// Whether two corners of a triangle are one mesh vertex.
fn repeats_vertex<T: PartialEq>([a, b, c]: [T; 3]) -> bool {
    a == b || b == c || c == a
}

/// One boundary sample of a chart mesh: its point, its shared mesh vertex,
/// its edge, and whether the wire runs that edge forward.
type BoundarySample = (Point3, u32, remus_topology::edge::EdgeId, bool);

/// Take the apex out of a cone sector's sampled boundary, which is left
/// running from the ruling that leaves the apex round to the one that arrives
/// there. `None`, and the boundary untouched, for every other face and for a
/// boundary whose samples do not visit the apex exactly once.
fn take_sector_apex(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    samples: &mut Vec<BoundarySample>,
    uvs: &mut Vec<(f64, f64)>,
) -> Result<Option<BoundarySample>, crate::OperationsError> {
    let FaceSurface::Cone(cone) = face_data.surface() else {
        return Ok(None);
    };
    let Some(walk) = remus_check::util::cone_sector_walk(topo, face_data)? else {
        return Ok(None);
    };
    let from_apex = |point: Point3| (point - cone.apex()).length();
    let leaving = topo.edge(walk[0].edge())?;
    let apex = topo.vertex(walk[0].oriented_start(leaving))?.point();
    let near = from_apex(apex) + remus_math::tolerance::Tolerance::new().linear;
    let at_apex: Vec<bool> = samples
        .iter()
        .map(|sample| from_apex(sample.0) <= near)
        .collect();
    let n = samples.len();
    let mut starts = (0..n).filter(|&i| !at_apex[i] && at_apex[(i + n - 1) % n]);
    let (Some(start), None) = (starts.next(), starts.next()) else {
        return Ok(None);
    };
    samples.rotate_left(start);
    uvs.rotate_left(start);
    let kept = at_apex.iter().filter(|&&apex| !apex).count();
    let apex = samples[kept];
    samples.truncate(kept);
    uvs.truncate(kept);
    Ok(Some(apex))
}

/// A cone face's interior CDT points and their surface samples (B289).
type ConeInterior = (Vec<remus_math::vec::Point2>, Vec<(Point3, Vec3)>);

/// Cells of the merge grid that hold a point (see [`point_merge_key`]).
type MergeCells = DetHashSet<(i64, i64, i64)>;

/// The constrained CDT of a face before its interior points: the CDT, its
/// id-to-mesh map, and the outer and hole boundary ids and hole pairs.
type ConstrainedCdt = (
    remus_math::cdt::Cdt,
    Vec<Option<u32>>,
    Vec<usize>,
    Vec<Vec<usize>>,
    Vec<(usize, usize)>,
);

/// A cone face's CDT rebuilt by its fold repair (B289): how many triangles
/// it turns over, the CDT, its id-to-mesh map, its interior samples by CDT
/// id, and its triangles.
type RepairedCdt = (
    usize,
    remus_math::cdt::Cdt,
    Vec<Option<u32>>,
    Vec<Option<(remus_math::vec::Point2, (Point3, Vec3))>>,
    Vec<(usize, usize, usize)>,
);

/// Insert a CDT's interior points, recording each one's surface sample by
/// CDT id (the first point at an id keeps it).
fn insert_interior_samples(
    cdt: &mut remus_math::cdt::Cdt,
    points: &[remus_math::vec::Point2],
    samples: &[(Point3, Vec3)],
    cdt_to_global: &mut Vec<Option<u32>>,
    interior_samples: &mut Vec<Option<(remus_math::vec::Point2, (Point3, Vec3))>>,
) -> Result<(), crate::OperationsError> {
    let interior_cdt_ids = cdt
        .insert_points_hilbert(points)
        .map_err(crate::OperationsError::Math)?;
    let max_interior = interior_cdt_ids.iter().copied().max().unwrap_or(0);
    if cdt_to_global.len() <= max_interior {
        cdt_to_global.resize(max_interior + 1, None);
    }
    interior_samples.resize(max_interior + 1, None);
    for ((&id, &point), &sample) in interior_cdt_ids.iter().zip(points).zip(samples) {
        if let Some(slot) = interior_samples.get_mut(id) {
            slot.get_or_insert((point, sample));
        }
    }
    Ok(())
}

/// Maximum number of candidates in the non-planar CDT interior grid.
///
/// The grid is a quality aid rather than part of the constrained boundary.
/// Bounding it prevents attacker-controlled surface scale and deflection from
/// causing an unbounded Cartesian-product allocation.
pub(super) const MAX_INTERIOR_GRID_POINTS: usize = 1_000_000;

/// Maximum boundary-segment tests performed while classifying an interior
/// grid. Unlike the point limit, this also bounds work when a finely sampled
/// trim is tested against every grid candidate.
const MAX_INTERIOR_POLYGON_TESTS: usize = 10_000_000;

pub(super) fn validate_interior_grid_size(
    n_u: usize,
    n_v: usize,
) -> Result<(), crate::OperationsError> {
    let candidates = n_u.saturating_sub(1).checked_mul(n_v.saturating_sub(1));
    validate_interior_point_count(candidates.unwrap_or(usize::MAX))
}

fn validate_interior_point_count(count: usize) -> Result<(), crate::OperationsError> {
    if count > MAX_INTERIOR_GRID_POINTS {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "non-planar face tessellation grid exceeds the {MAX_INTERIOR_GRID_POINTS}-point work limit"
            ),
        });
    }
    Ok(())
}

fn torus_band_within_grid_limit(n_u: usize, n_v_cols: usize) -> bool {
    // Each of the n_u - 1 interior rows emits n_v_cols fresh vertices.
    n_v_cols
        .checked_add(1)
        .is_some_and(|columns| validate_interior_grid_size(n_u, columns).is_ok())
}

fn validate_stepped_rim_level_count(
    level_count: usize,
    n_u: usize,
) -> Result<(), crate::OperationsError> {
    // Each level contributes at most itself, two flanks, and six subdivision
    // rows in the following band.
    let columns = n_u.saturating_sub(1).max(1);
    let max_rows = MAX_INTERIOR_GRID_POINTS / columns;
    if level_count
        .checked_mul(9)
        .is_none_or(|rows| rows > max_rows)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "non-planar face tessellation grid exceeds the {MAX_INTERIOR_GRID_POINTS}-point work limit"
            ),
        });
    }
    Ok(())
}

/// Project a 3D point onto a face surface, returning (u, v) parameters.
fn project_to_surface_uv(
    surface: &FaceSurface,
    pt: Point3,
) -> Result<(f64, f64), crate::OperationsError> {
    match surface {
        FaceSurface::Cylinder(cyl) => Ok(cyl.project_point(pt)),
        FaceSurface::Cone(cone) => Ok(cone.project_point(pt)),
        FaceSurface::Sphere(sphere) => Ok(sphere.project_point(pt)),
        FaceSurface::Torus(torus) => Ok(torus.project_point(pt)),
        FaceSurface::Nurbs(surface) => {
            remus_math::nurbs::projection::project_point_to_surface(surface, pt, 1e-6)
                .map(|proj| (proj.u, proj.v))
                .map_err(crate::OperationsError::Math)
        }
        FaceSurface::Plane { .. } => Err(crate::OperationsError::InvalidInput {
            reason: "planar faces should not use CDT tessellation".to_string(),
        }),
    }
}

/// A NURBS carrier re-expressed relative to its first control point, with
/// the projection seed grid built once (PERF-D01).
///
/// The CDT mesher charts a NURBS face by Newton projection of its boundary
/// samples, sizes its interior grid from the control net and takes interior
/// normals from surface derivatives. In world coordinates each of those sums
/// control points of the body's magnitude, so a rigidly translated copy of a
/// face charts differently in the last bits and its CDT can resolve
/// cocircular grid quads the other way. Here every one of them works on
/// `control point − anchor` and `sample − anchor`: when the face and its
/// boundary samples are exact translates (what the face cache's
/// `TranslationRule::NurbsFrame` verifies), those differences are
/// bit-identical, so the chart, the grid and the normals are too. Interior
/// positions are still evaluated on the world surface.
///
/// The seed grid is the one `project_point_to_surface` rebuilds on every
/// call (81 surface evaluations); building it once per face returns the same
/// projection bit for bit. A projection that fails to converge from it is
/// retried from a node in every knot span (built on first need): on a
/// carrier of many spans, such as a swept strip that winds many times round
/// a worm, the nearest coarse node can lie a radian or more along the strip
/// from the answer.
pub(super) struct NurbsFrame {
    anchor: Point3,
    surface: FaceSurface,
    grid: remus_math::nurbs::projection::SurfaceSeedGrid,
    span_grid: std::cell::OnceCell<remus_math::nurbs::projection::SurfaceSeedGrid>,
}

impl NurbsFrame {
    pub(super) fn new(surface: &remus_math::nurbs::surface::NurbsSurface) -> Option<Self> {
        let anchor = *surface.control_points().first()?.first()?;
        let net: Vec<Vec<Point3>> = surface
            .control_points()
            .iter()
            .map(|row| row.iter().map(|&p| self_relative(p, anchor)).collect())
            .collect();
        // The surface's own knots and weights, shared rather than copied:
        // every interior sample asks whether the pair has the same bases
        // (`point_and_normal_in`), and copies answer by comparing both knot
        // vectors, which grow with a sweep's turns.
        #[cfg(not(test))]
        let rel = surface.with_control_points(net);
        #[cfg(test)]
        let rel = if frame_storage_oracle_tests::copy_storage() {
            remus_math::nurbs::surface::NurbsSurface::new(
                surface.degree_u(),
                surface.degree_v(),
                surface.knots_u().to_vec(),
                surface.knots_v().to_vec(),
                net,
                surface.weights().to_vec(),
            )
        } else {
            surface.with_control_points(net)
        };
        let rel = rel.ok()?;
        let grid = remus_math::nurbs::projection::SurfaceSeedGrid::for_surface(&rel);
        Some(Self {
            anchor,
            surface: FaceSurface::Nurbs(rel),
            grid,
            span_grid: std::cell::OnceCell::new(),
        })
    }

    /// The carrier in this frame (same parameterization as the face's).
    pub(super) const fn surface(&self) -> &FaceSurface {
        &self.surface
    }

    /// `(u, v)` of a world point, re-projected from `seed`, with the
    /// distance from the point to the surface there.
    fn project_seeded(&self, point: Point3, seed: (f64, f64)) -> Option<((f64, f64), f64)> {
        let FaceSurface::Nurbs(rel) = &self.surface else {
            return None;
        };
        remus_math::nurbs::projection::project_point_to_surface_seeded(
            rel,
            self_relative(point, self.anchor),
            1e-6,
            seed,
        )
        .ok()
        .map(|proj| ((proj.u, proj.v), proj.distance))
    }

    /// `(u, v)` of a world point, Newton-refined from the nearest node of the
    /// per-knot-span seed grid, with the distance from the point to the
    /// surface there. The coarse grid's nine nodes per axis can all miss a
    /// short span, so a seed lands a span or more away; on a patch whose
    /// boundary row collapses onto a point that seed can be the collapsed
    /// row itself, where Newton has no gradient along the row and stops.
    fn project_spans(&self, point: Point3) -> Option<((f64, f64), f64)> {
        let FaceSurface::Nurbs(rel) = &self.surface else {
            return None;
        };
        remus_math::nurbs::projection::project_point_to_surface_with_grid(
            rel,
            self_relative(point, self.anchor),
            1e-6,
            self.span_grid.get_or_init(|| {
                remus_math::nurbs::projection::SurfaceSeedGrid::for_surface_spans(rel)
            }),
        )
        .ok()
        .map(|proj| ((proj.u, proj.v), proj.distance))
    }

    /// Distance from a world point to the surface at `(u, v)`.
    fn residual(&self, point: Point3, uv: (f64, f64)) -> f64 {
        let FaceSurface::Nurbs(rel) = &self.surface else {
            return f64::INFINITY;
        };
        (rel.evaluate(uv.0, uv.1) - self_relative(point, self.anchor)).length()
    }

    /// `(u, v)` of a world point, projected in this frame.
    fn project(&self, point: Point3) -> Result<(f64, f64), crate::OperationsError> {
        let FaceSurface::Nurbs(rel) = &self.surface else {
            return Err(crate::OperationsError::InvalidInput {
                reason: "NURBS frame without a NURBS carrier".into(),
            });
        };
        let relative = self_relative(point, self.anchor);
        let project = |grid| {
            remus_math::nurbs::projection::project_point_to_surface_with_grid(
                rel, relative, 1e-6, grid,
            )
            .map(|proj| (proj.u, proj.v))
        };
        project(&self.grid)
            .or_else(|_| {
                project(self.span_grid.get_or_init(|| {
                    remus_math::nurbs::projection::SurfaceSeedGrid::for_surface_spans(rel)
                }))
            })
            .map_err(crate::OperationsError::Math)
    }
}

/// `p − anchor` as a point (componentwise, one rounding each).
fn self_relative(p: Point3, anchor: Point3) -> Point3 {
    Point3::new(p.x() - anchor.x(), p.y() - anchor.y(), p.z() - anchor.z())
}

/// [`project_via_pcurve`], in the NURBS frame when there is one (the search
/// only compares surface points with `point`, so it runs unchanged on the
/// frame's carrier and `point − anchor`).
fn pcurve_uv(
    pcurve: &remus_topology::pcurve::PCurve,
    point: Point3,
    surface: &FaceSurface,
    frame: Option<&NurbsFrame>,
) -> Option<(f64, f64)> {
    match frame {
        Some(frame) => {
            project_via_pcurve(pcurve, self_relative(point, frame.anchor), frame.surface())
        }
        None => project_via_pcurve(pcurve, point, surface),
    }
}

/// Chart coordinates of a boundary point: in the NURBS frame when there is
/// one, otherwise [`project_to_surface_uv`].
fn chart_uv(
    surface: &FaceSurface,
    frame: Option<&NurbsFrame>,
    point: Point3,
) -> Result<(f64, f64), crate::OperationsError> {
    match frame {
        Some(frame) => frame.project(point),
        None => project_to_surface_uv(surface, point),
    }
}

/// Try to find (u,v) coordinates for a 3D point using a PCurve.
pub(super) fn project_via_pcurve(
    pcurve: &remus_topology::pcurve::PCurve,
    pt: Point3,
    surface: &FaceSurface,
) -> Option<(f64, f64)> {
    let t_start = pcurve.t_start();
    let t_end = pcurve.t_end();
    let n_samples = 16;

    let mut best_t = t_start;
    let mut best_dist = f64::MAX;

    for i in 0..=n_samples {
        let t = t_start + (t_end - t_start) * (i as f64) / (n_samples as f64);
        let uv = pcurve.evaluate(t);
        let p_surf = eval_surface_point(surface, uv.x(), uv.y());
        let d = (p_surf - pt).length();
        if d < best_dist {
            best_dist = d;
            best_t = t;
        }
    }

    // Refine with bisection around best_t.
    let dt = (t_end - t_start) / (n_samples as f64);
    let mut lo = (best_t - dt).max(t_start);
    let mut hi = (best_t + dt).min(t_end);
    for _ in 0..10 {
        let mid = 0.5 * (lo + hi);
        let uv_lo = pcurve.evaluate(lo);
        let uv_hi = pcurve.evaluate(hi);
        let d_lo = (eval_surface_point(surface, uv_lo.x(), uv_lo.y()) - pt).length();
        let d_hi = (eval_surface_point(surface, uv_hi.x(), uv_hi.y()) - pt).length();
        if d_lo < d_hi {
            hi = mid;
        } else {
            lo = mid;
        }
    }

    let t_final = 0.5 * (lo + hi);
    let uv = pcurve.evaluate(t_final);
    let p_final = eval_surface_point(surface, uv.x(), uv.y());

    if (p_final - pt).length() < remus_math::tolerance::Tolerance::default().linear {
        // Past an open side of its domain a NURBS surface evaluates to the
        // point on that side, so along a pcurve that runs on past it the
        // point at the side is found anywhere beyond. Taken as found, the
        // chart stuck out over the side, and the interior points laid out
        // there all landed on the edge along it.
        Some(match surface {
            FaceSurface::Nurbs(s) => {
                let held = |x: f64, (lo, hi): (f64, f64), closed: bool| {
                    if closed { x } else { x.max(lo).min(hi) }
                };
                (
                    held(uv.x(), s.domain_u(), s.is_periodic_u()),
                    held(uv.y(), s.domain_v(), s.is_periodic_v()),
                )
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => (uv.x(), uv.y()),
        })
    } else {
        None
    }
}

/// Evaluate a non-planar surface at `(u, v)` and return a 3D point.
fn eval_surface_point(surface: &FaceSurface, u: f64, v: f64) -> Point3 {
    // GFA band faces on a recognized wall evaluate through the EXACT chart
    // (see the interior-grid arm above): raw NURBS evaluation clamps
    // out-of-chart u onto the seam meridian, collapsing straddling
    // vertices. This shared helper keeps raw evaluation — the band-only
    // wrap lives at the CDT call sites, and `project_via_pcurve` (used by
    // every surface, including converted primitives) must agree with the
    // surface the pcurves were fitted against.
    surface.evaluate(u, v).unwrap_or(Point3::new(0.0, 0.0, 0.0))
}

/// The distinct axial levels of the outer walk of a cylinder or cone wall
/// whose rim is stepped: `None` with fewer than three, or for any other
/// carrier.
fn stepped_rim_levels(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    outer: &[remus_topology::wire::OrientedEdge],
) -> Option<Vec<f64>> {
    let tolerance = remus_math::tolerance::Tolerance::default().linear;
    let level_of = |point: Point3| -> Option<f64> {
        match face_data.surface() {
            FaceSurface::Cylinder(cyl) => Some((point - cyl.origin()).dot(cyl.axis())),
            FaceSurface::Cone(cone) => Some(cone.project_point(point).1),
            // B24: exhaustive over `FaceSurface` — only
            // cylinder/cone walls carry axial rim levels; planes,
            // spheres, tori, and NURBS have none.
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => None,
        }
    };
    // On a wall bounded only by rim circles and axial lines (planar caps,
    // seams, step corners) every outer-wire VERTEX is a level, not only the
    // rim circles. A seam line split by an earlier edit (a cap offset leaves
    // its former height as a vertex on the seam) puts a boundary vertex
    // between two rim levels with only its two line endpoints sampled around
    // it; with no row at its own height it fans to the nearest supported row
    // across the arc exactly like a step corner does. A rim circle's level is
    // reached through its vertices too, so on that family this is a superset
    // of the circle rule. A wall carrying any other boundary curve (a
    // boolean's marched intersection pieces, an ellipse) keeps the circle
    // rule: its vertices are wherever the intersection happened to end, and
    // seeding rows there changes meshes that blend and classification checks
    // on cross-drilled bores depend on (`pclass_curved_blend`).
    let rim_and_axial_only = outer.iter().all(|oriented| {
        topo.edge(oriented.edge())
            .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)))
    });
    let mut levels = Vec::<f64>::new();
    for oriented in outer {
        let edge = topo.edge(oriented.edge()).ok()?;
        if rim_and_axial_only {
            for vertex in [edge.start(), edge.end()] {
                levels.push(level_of(topo.vertex(vertex).ok()?.point())?);
            }
        } else if let EdgeCurve::Circle(circle) = edge.curve() {
            levels.push(level_of(circle.center())?);
        }
    }
    levels.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    levels.dedup_by(|a, b| (*a - *b).abs() <= tolerance);
    if levels.len() < 3 {
        return None;
    }
    let span = levels[levels.len() - 1] - levels[0];
    if !span.is_finite() || span <= tolerance {
        return None;
    }
    Some(levels)
}

/// Interior `(u, v)` samples supporting the bands around a rim step on a
/// cylinder/cone wall.
///
/// `outer` is the outer boundary walk the chart triangulates: the stored
/// outer wire, or with touching cycles spliced in (a unified wall's upper
/// ring carries the top level, see `remus_topology::touching_cycles`).
///
/// Returns `None` when the face is not a stepped-rim wall (fewer than three
/// distinct axial rim-circle levels on the outer walk), so plain two-level
/// walls keep exactly their existing mid-v row. Otherwise returns samples on
/// full-width subdivision rows between consecutive rim levels — each band no
/// taller than the base grid's u-column spacing — plus, under every boundary
/// sample, the samples where its two neighboring grid columns meet those
/// rows, so no step corner can fan across the arc. All samples stay strictly
/// inside the face's own parameter box, so they never touch the boundary
/// itself (the caller's `on_boundary` filter then keeps shared-edge
/// watertightness unchanged).
fn stepped_rim_interior_points(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    outer: &[remus_topology::wire::OrientedEdge],
    uv_range: (f64, f64, f64, f64),
    boundary_uv: &[(f64, f64)],
    n_u: usize,
) -> Result<Option<Vec<(f64, f64)>>, crate::OperationsError> {
    let (u_min, u_max, v_min, v_max) = uv_range;
    let du = u_max - u_min;
    let tolerance = remus_math::tolerance::Tolerance::default().linear;
    let Some(levels) = stepped_rim_levels(topo, face_data, outer) else {
        return Ok(None);
    };
    let span = levels[levels.len() - 1] - levels[0];
    // Subdivide every inter-level band to the base grid's u density: no band
    // may be taller than one u-column spacing, so no triangle spanning a
    // band can be longer across the arc than it is tall.
    #[allow(clippy::cast_precision_loss)]
    let row_pitch = if n_u > 0 && du > 0.0 {
        du / n_u as f64
    } else {
        span
    };
    // Reject before constructing rows or points; imported topology can
    // otherwise supply arbitrarily many seam levels.
    let columns = n_u.saturating_sub(1).max(1);
    validate_stepped_rim_level_count(levels.len(), n_u)?;
    let mut rows = Vec::with_capacity(9 * levels.len());
    // Include each interior level's own line: the constrained boundary
    // already carries vertices at the rim arcs, so coincident samples are
    // dropped by the caller's `on_boundary` filter — but along a PARTIAL
    // rim arc the same row supplies off-rim supports at that exact height,
    // so the band below a step corner triangulates between two nearby
    // supported lines instead of fanning from the corner alone. Flank each
    // interior level just above and below it as well, so the rows hugging a
    // step sit a fraction of the neighboring gap away; a level flush with
    // the box face contributes its inside flank only.
    for (k, &level) in levels.iter().enumerate() {
        if level > v_min + tolerance && level < v_max - tolerance {
            rows.push(level);
        }
        let gap_below = if k > 0 {
            level - levels[k - 1]
        } else {
            f64::INFINITY
        };
        let gap_above = if k + 1 < levels.len() {
            levels[k + 1] - level
        } else {
            f64::INFINITY
        };
        let flank = gap_below.min(gap_above) / 8.0;
        if !flank.is_finite() || flank <= tolerance {
            continue;
        }
        for v in [level - flank, level + flank] {
            if v > v_min + tolerance && v < v_max - tolerance {
                rows.push(v);
            }
        }
    }
    // Hard cap: at most a handful of subdivision rows per inter-level band.
    // Level rows and their flanks are inserted separately above, so thinning
    // cannot drop the supports that pin boundary vertices.
    for pair in levels.windows(2) {
        let (lo, hi) = (pair[0], pair[1]);
        let width = hi - lo;
        if !width.is_finite() || width <= tolerance {
            continue;
        }
        #[allow(clippy::cast_precision_loss)]
        let want = ((width / row_pitch).ceil().max(2.0) as usize).max(2);
        let candidate_count = want - 1;
        let stride = candidate_count.div_ceil(6).max(1);
        for j in (1..want).step_by(stride).take(6) {
            #[allow(clippy::cast_precision_loss)]
            let v = lo + width * (j as f64 / want as f64);
            if v > v_min + tolerance && v < v_max - tolerance {
                rows.push(v);
            }
        }
    }
    rows.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    rows.dedup_by(|a, b| (*a - *b).abs() <= tolerance);
    if rows.is_empty() {
        return Ok(None);
    }
    // Pin each step corner's neighborhood columns: at every outer-wire
    // vertex, take the samples where the two NEIGHBORING base-grid columns
    // meet the rows (not the corner's own half-snapped column — the corner
    // sits between columns, and its own rounded column may fall outside the
    // polygon). Without them a step corner fans to the nearest supported
    // ROW — several columns away — and that diagonal cuts the arc.
    //
    // Columns are read off the wire's boundary samples (`boundary_uv`,
    // parallel to `boundary_3d`), NOT re-projected: re-projection wraps to
    // [0, TAU) while the chart continues a full turn past the seam, so a
    // corner at the chart's far edge would pin columns a turn away from the
    // boundary the CDT actually walks through.
    let boundary_us: Vec<f64> = boundary_uv.iter().map(|&(u, _)| u).collect();
    let mut corner_us = Vec::new();
    // Every boundary sample is a potential fan apex: pin its two
    // neighboring grid columns (floor/ceil), not just wire vertices — a
    // step corner is one sample among hundreds, and any of them can anchor
    // a long fan when the rows above are sparse.
    for &u_corner in &boundary_us {
        if !u_corner.is_finite() || du <= 0.0 {
            continue;
        }
        #[allow(clippy::cast_precision_loss)]
        let col_f = (u_corner - u_min) / du * n_u as f64;
        for col in [col_f.floor(), col_f.ceil()] {
            #[allow(clippy::cast_precision_loss)]
            let u = u_min + du * col / n_u as f64;
            if u > u_min && u < u_max {
                corner_us.push(u);
            }
        }
    }
    corner_us.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    corner_us.dedup_by(|a, b| (*a - *b).abs() <= tolerance);

    let emitted_columns = if n_u > 1 { columns } else { corner_us.len() };
    let point_count = rows.len().checked_mul(emitted_columns);
    if point_count.is_none_or(|count| count > MAX_INTERIOR_GRID_POINTS) {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "non-planar face tessellation grid exceeds the {MAX_INTERIOR_GRID_POINTS}-point work limit"
            ),
        });
    }
    let mut points = Vec::with_capacity(point_count.unwrap_or(0));
    if n_u > 1 {
        // Full rows already visit every base-grid column, and the pinned
        // corner columns ARE base-grid columns (floor/ceil of the sample's
        // column index), so emitting them again only handed the CDT one
        // duplicate per corner column per row: at a 1e-6 deflection that
        // was another rows x n_u points to locate and reject, and it is
        // what pushed the macOS test job past its 30-minute limit.
        for &v in &rows {
            for iu in 1..n_u {
                #[allow(clippy::cast_precision_loss)]
                let u = u_min + du * (iu as f64 / n_u as f64);
                points.push((u, v));
            }
        }
    } else {
        for &u in &corner_us {
            for &v in &rows {
                points.push((u, v));
            }
        }
    }
    Ok((!points.is_empty()).then_some(points))
}

/// Dense trim-band rows, capped so the band's `rows + 1` lines of `n_u - 1`
/// columns stay within [`MAX_INTERIOR_GRID_POINTS`] candidates; zero only
/// when not even one row (two lines) fits.
fn dense_trim_rows_within_grid(wanted: usize, n_u: usize) -> usize {
    MAX_INTERIOR_GRID_POINTS
        .checked_div(n_u.saturating_sub(1))
        .map_or(wanted, |fit| wanted.min(fit.saturating_sub(1)))
}

/// Order in which [`dense_trim_band_points`] classifies the band's lines
/// `0..=rows`, as levels of halving stride: level 0 is every multiple of the
/// largest power of two `S <= rows` plus the end line `rows`, and level `k`
/// adds the odd multiples of `S / 2^k`. After any whole level the lines
/// classified are uniformly spaced (the last gap no wider than the stride),
/// and every level halves the spacing.
fn dense_trim_row_levels(rows: usize) -> Vec<Vec<usize>> {
    if rows == 0 {
        return vec![vec![0]];
    }
    let mut stride = 1_usize << (usize::BITS - 1 - rows.leading_zeros());
    let mut first: Vec<usize> = (0..=rows).step_by(stride).collect();
    if first.last() != Some(&rows) {
        first.push(rows);
    }
    let mut levels = vec![first];
    while stride > 1 {
        let half = stride / 2;
        levels.push((half..rows).step_by(stride).collect());
        stride = half;
    }
    levels
}

/// Interior points of the dense trim band, classified coarse to fine under
/// `budget` boundary-segment tests and at most `allowance` kept points.
///
/// `classify(line, scan, kept)` classifies band line `line` with `scan`,
/// which charges its work to the budget, pushing the points it keeps; it
/// returns `false`, keeping nothing, when its line would overdraw the
/// budget. Lines run in [`dense_trim_row_levels`] order and the band keeps
/// the lines of every level that completed within both limits, in line
/// order, so a trim too finely sampled for every line, or a face whose base
/// grid leaves too little of the interior point limit, still keeps a
/// uniformly spaced band at a coarser stride.
///
/// This used to be decided up front, charging every candidate a scan of the
/// whole boundary: past `(n_u - 1)·boundary·(rows + 1)` tests the band kept
/// fewer rows, and the row count fell as the deflection shrank because both
/// factors grow with it. On B53's single-lump tangent cut the cone wall kept
/// 139 rows at d = 7e-5, 74 at 2e-5, 7 at 2e-6 and 3 at 1e-6 — a finer
/// deflection returned a coarser band (B271). The row scan reads only the
/// segments that straddle or come near a line (a handful), so charging its
/// actual work admits every row there, and the budget still bounds the work
/// of any trim. The point allowance keeps the face under the interior grid
/// limit it is checked against afterwards: at 1e-6 every wanted row there
/// would take the face past it and send it to a fallback mesher.
fn dense_trim_band_points(
    rows: usize,
    budget: usize,
    allowance: usize,
    mut classify: impl FnMut(usize, &mut DenseRowScan, &mut Vec<remus_math::vec::Point2>) -> bool,
) -> Vec<remus_math::vec::Point2> {
    let mut scan = DenseRowScan::new(budget);
    let mut kept_by_line: Vec<Option<Vec<remus_math::vec::Point2>>> = vec![None; rows + 1];
    let mut kept_points = 0_usize;
    'levels: for level in dense_trim_row_levels(rows) {
        let mut level_points = Vec::with_capacity(level.len());
        let mut level_count = kept_points;
        for &line in &level {
            let mut kept = Vec::new();
            if !classify(line, &mut scan, &mut kept) {
                break 'levels;
            }
            level_count = level_count.saturating_add(kept.len());
            if level_count > allowance {
                break 'levels;
            }
            level_points.push((line, kept));
        }
        kept_points = level_count;
        for (line, kept) in level_points {
            kept_by_line[line] = Some(kept);
        }
    }
    kept_by_line.into_iter().flatten().flatten().collect()
}

/// Estimate the effective radius of a surface for sample density calculation.
fn estimate_surface_radius(surface: &FaceSurface) -> f64 {
    match surface {
        FaceSurface::Cylinder(cyl) => cyl.radius(),
        FaceSurface::Cone(_) => 1.0,
        FaceSurface::Sphere(sphere) => sphere.radius(),
        FaceSurface::Torus(torus) => torus.major_radius() + torus.minor_radius(),
        FaceSurface::Nurbs(_) | FaceSurface::Plane { .. } => 1.0,
    }
}

/// How many times wider (around) than tall (along) a cylinder band must be
/// to triangulate in its unrolled chart; see `unrolled_radius` in
/// [`tessellate_nonplanar_cdt`]. Thread lands run about 40:1, ordinary
/// trimmed walls and cross-drilled bores near 1:1.
const UNROLLED_BAND_ASPECT: f64 = 8.0;

/// The smallest chart distance two distinct boundary samples may
/// have in an unrolled chart: a hundred times the CDT's duplicate-point
/// tolerance (1e-8), so no two boundary samples merge.
const UNROLLED_MIN_SAMPLE_GAP: f64 = 1e-6;

/// Whether every two distinct boundary samples, across all of a face's
/// rings, stay at least [`UNROLLED_MIN_SAMPLE_GAP`] apart in the unrolled
/// chart `(u, v / radius)` of a cylinder of `radius`. Not only neighbours:
/// opposite rims of a band only a sliver high meet in that chart too.
/// Samples are bucketed by gap-sized cells, so each is compared with the few
/// in its own and the adjacent cells.
fn unrolled_samples_stay_apart(rings: &[&[(f64, f64)]], radius: f64) -> bool {
    if !(radius.is_finite() && radius > 0.0) {
        return false;
    }
    let gap = UNROLLED_MIN_SAMPLE_GAP;
    let mut cells: DetHashMap<(i64, i64), Vec<(f64, f64)>> = DetHashMap::default();
    for ring in rings {
        for &(u, v) in *ring {
            let point = (u, v / radius);
            if !(point.0.is_finite() && point.1.is_finite()) {
                return false;
            }
            #[allow(clippy::cast_possible_truncation)]
            let cell = (
                (point.0 / gap).floor() as i64,
                (point.1 / gap).floor() as i64,
            );
            for du in -1..=1 {
                for dv in -1..=1 {
                    let Some(near) = cells.get(&(cell.0 + du, cell.1 + dv)) else {
                        continue;
                    };
                    // Exact repeats (a closing sample, a shared corner) are
                    // one point in any chart.
                    if near.iter().any(|&other| {
                        other != point && (other.0 - point.0).hypot(other.1 - point.1) < gap
                    }) {
                        return false;
                    }
                }
            }
            cells.entry(cell).or_default().push(point);
        }
    }
    true
}

/// Whether a cylinder face's outer wire has a NURBS edge that climbs across
/// the rulings ([`nurbs_trim_climbs`]), and no ellipse edge, whose seeding
/// reads the raw parameter box.
fn climbing_nurbs_trim(
    topo: &Topology,
    outer_edges: &[remus_topology::wire::OrientedEdge],
    boundary_uv: &[(f64, f64)],
    boundary_3d: &[(Point3, u32, remus_topology::edge::EdgeId, bool)],
    du: f64,
    dv: f64,
) -> bool {
    !has_ellipse_edge(topo, outer_edges)
        && nurbs_trim_climbs(topo, outer_edges, boundary_uv, boundary_3d, du, dv)
}

fn has_ellipse_edge(topo: &Topology, edges: &[remus_topology::wire::OrientedEdge]) -> bool {
    edges.iter().any(|oriented| {
        topo.edge(oriented.edge())
            .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Ellipse(_)))
    })
}

/// Whether a wire has a NURBS edge whose samples move through both `u` and
/// `v`: a trim that climbs across the rulings rather than following a rim or
/// a seam.
fn nurbs_trim_climbs(
    topo: &Topology,
    outer_edges: &[remus_topology::wire::OrientedEdge],
    boundary_uv: &[(f64, f64)],
    boundary_3d: &[(Point3, u32, remus_topology::edge::EdgeId, bool)],
    du: f64,
    dv: f64,
) -> bool {
    outer_edges.iter().any(|oriented| {
        if !topo
            .edge(oriented.edge())
            .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::NurbsCurve(_)))
        {
            return false;
        }
        let mut span = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for (&(u, v), sample) in boundary_uv.iter().zip(boundary_3d) {
            if sample.2 == oriented.edge() {
                span.0 = span.0.min(u);
                span.1 = span.1.max(u);
                span.2 = span.2.min(v);
                span.3 = span.3.max(v);
            }
        }
        span.1 - span.0 > 1e-9 * du && span.3 - span.2 > 1e-9 * dv
    })
}

/// Rows for a cylinder or cone whose boundary runs along its rims and also
/// carries a run strictly between them (a notch rim, a section curve, a
/// stepped rim).
///
/// With the two-row default, such a run is bridged to the single interior
/// row by triangles that are long in `u`, and those cut chords through the
/// solid: the B37 cone–cylinder fuse wall measured 5 % too much area and the
/// body 2 % low in volume with every mesh edge twinned, so no watertightness
/// oracle noticed. Size the rows isotropically against the column spacing
/// (the NURBS arm's rule) when the boundary leaves railed rims; a band
/// bounded only at its rims keeps `n_v` unchanged.
///
/// Rails, not grazes: the isotropic rows register the mid-wall run against
/// rim rails. When the boundary merely touches its `v` extremes — a section
/// loop spanning the chart, whose only rim samples are extremal grazes —
/// there is nothing to register against, and the extra Steiner points only
/// perturb the CDT. Measured: a bore wall whose 294 of 298 samples are a
/// full-span NURBS contact loop (4 rim grazes) lost 0.6 of volume under 216
/// uniform rows, enough to flip the blend volume oracle from a correct
/// "convex edges added" refusal to an acceptance of a wrong-side blend; with
/// two rows the refusal fires. A generic loop touches each extremum a couple
/// of times, while genuine rails contribute a run of samples — observed gap
/// is 4 grazes (harm) versus 8 on the shortest helping arc to thousands on
/// full rims — so require at least 8 rim samples.
///
/// A constant-`v` run is itself a rail: the two-row grid already hugs rails,
/// and uniform rows across it only multiply work. Measured: a mid-wall
/// section circle sampled 3634 times at 1e-6 deflection drove 15391 columns
/// by 512 rows past the interior-grid work limit (hard error); with two rows
/// the tab/ring area reads to 1e-5. Require the interior run to actually
/// traverse `v`.
///
/// Mid-size runs stay at two rows: tens of samples at a coarse export-tier
/// deflection are already resolved (the render-measure bundle pins its
/// cross-drilled shaft at exactly 12290 triangles; 103 interior samples
/// drove 105 columns by 84 rows to 41490), while tiny runs get bounded
/// support and dense runs get full isotropic support. Observed gaps: 15
/// below, 103 inside, 154 above — the 32/128 bounds sit inside them.
///
/// No oversampling the run: the rows register the boundary run, so more rows
/// than the run has samples is pure cost. Measured: a hex-cut corner cylinder
/// whose 8-sample notch run drove 15 columns by 72 rows gained 0.06 of volume
/// accuracy against the exact 19772.95 (5.6 % of the meshing error) at 2.1x
/// the triangles, breaking the export-tier density bound; 8 rows keep the
/// bound with the same accuracy. Cap the grown rows at the run's sample
/// count.
pub(super) fn interior_rows_for_boundary(
    surface: &FaceSurface,
    boundary_uv: &[(f64, f64)],
    v_range: (f64, f64),
    du: f64,
    n_u: usize,
    n_v: usize,
) -> usize {
    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) {
        return n_v;
    }
    let dv = v_range.1 - v_range.0;
    let tol = 1e-9 * dv.abs().max(1e-12);
    let interior_count = boundary_uv
        .iter()
        .filter(|&&(_, v)| v > v_range.0 + tol && v < v_range.1 - tol)
        .count();
    if interior_count == 0 {
        return n_v;
    }
    let rim_count = boundary_uv.len() - interior_count;
    if rim_count < 8 {
        return n_v;
    }
    // Mid-size runs stay: tens of samples at a coarse export-tier deflection
    // are already resolved at two rows (the render-measure bundle pins its
    // cross-drilled shaft at exactly 12290 triangles), while tiny runs get
    // bounded support and dense runs get full isotropic support. Observed
    // gaps: 15 below, 103 inside, 154 above — the bounds sit inside them.
    if interior_count > 32 && interior_count < 128 {
        return n_v;
    }
    let interior_span = boundary_uv
        .iter()
        .filter(|&&(_, v)| v > v_range.0 + tol && v < v_range.1 - tol)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(_, v)| {
            (lo.min(v), hi.max(v))
        });
    if interior_span.1 - interior_span.0 <= tol {
        return n_v;
    }
    let r = estimate_surface_radius(surface);
    let grown = isotropic_rows(dv, Some(n_u), r * du)
        .max(n_v)
        .min(interior_count)
        .max(n_v);
    // Respect the interior-grid work budget (`MAX_INTERIOR_GRID_POINTS`
    // candidates): on huge faces at fine deflection the isotropic count can
    // exceed it, which the caller reports as a hard error. Cap the grown rows
    // so the grid fits; the cap stays far above the two-row default, and when
    // even the default does not fit the caller still errors as before.
    let row_cap = if n_u > 1 {
        1 + MAX_INTERIOR_GRID_POINTS / (n_u - 1)
    } else {
        grown
    };
    grown.min(row_cap).max(n_v)
}

/// Compute interior grid resolution for `tessellate_nonplanar_cdt`.
pub(super) fn interior_grid_resolution(
    surface: &FaceSurface,
    du: f64,
    dv: f64,
    deflection: f64,
    angular_tol: f64,
) -> (usize, usize) {
    // This is the non-standard-boundary CDT fallback (boolean-result faces).
    // Watertightness comes from the explicit boundary samples, not from these
    // interior grid counts, and one radius drives both directions; keep the
    // curvature floor on for all surfaces here as the conservative default.
    match surface {
        FaceSurface::Sphere(sphere) => {
            let r = sphere.radius();
            let n_u = segments_for_chord_deviation_a(r, du, deflection, angular_tol, true).max(2);
            let n_v = segments_for_chord_deviation_a(r, dv, deflection, angular_tol, true).max(2);
            (n_u, n_v)
        }
        FaceSurface::Torus(torus) => {
            let n_u = segments_for_chord_deviation_a(
                torus.major_radius(),
                du,
                deflection,
                angular_tol,
                true,
            )
            .max(2);
            let n_v = segments_for_chord_deviation_a(
                torus.minor_radius(),
                dv,
                deflection,
                angular_tol,
                true,
            )
            .max(2);
            (n_u, n_v)
        }
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
            // u is the periodic direction (radians): curvature-driven. v runs
            // along the straight rulings (a length, not an angle): zero chord
            // sag, so feeding it to the chord formula would treat millimeters
            // as radians and emit hundreds of interior rows on a tall wall.
            // Two rows suffice for a band whose boundary sits on its two rims
            // (issue #259 pins a filleted box at that density); a mid-wall
            // run between railed rims needs isotropic rows instead — see
            // `interior_rows_for_boundary` in `tessellate_nonplanar_cdt`.
            let r = estimate_surface_radius(surface);
            let n_u = segments_for_chord_deviation_a(r, du, deflection, angular_tol, true).max(2);
            (n_u, 2)
        }
        FaceSurface::Nurbs(s) => {
            // A NURBS parameter span is in knot units, not radians. On a
            // closed (periodic) direction — a converted or imported
            // cylinder/cone wall — feeding the raw knot span to the chord
            // formula undersamples by the turn count: du = 1 knot unit can be
            // a full 2π turn, and 3 interior columns leave wall triangles
            // whose planes cut deep through the solid (full mesh area, ~13%
            // volume deficit on a unit B-spline cylinder). Convert the span
            // to its angular equivalent and size against the control net's
            // radius, at the edge sampler's halved angular tolerance so the
            // interior matches the boundary's density.
            //
            // An OPEN (non-periodic) direction has no turn count to convert
            // through, and its knot span is not an angle either: a plane
            // converted to a bilinear patch spans its face's own millimetres
            // in knot units, and feeding 120 of them to the chord formula as
            // radians against the control net's radius demanded thousands of
            // columns for a flat face — over the interior-grid work limit, so
            // the whole face fell to the untrimmed rectangular fallback and a
            // converted 100×10×10 box measured 29% too much volume. Size open
            // directions by the bending the surface actually shows along its
            // iso-curves instead (see [`nurbs_open_axis_segments`]).
            let r = nurbs_estimated_radius(s);
            let periodic = |axis_u: bool| {
                let (d0, d1) = if axis_u { s.domain_u() } else { s.domain_v() };
                let is_periodic = if axis_u {
                    s.is_periodic_u()
                } else {
                    s.is_periodic_v()
                };
                is_periodic && d1 > d0
            };
            let bending_u = nurbs_axis_bending(s, true);
            let bending_v = nurbs_axis_bending(s, false);
            // A direction's own count: the periodic rule for a closed
            // direction, the measured-bending rule for an open one that
            // bends, and none at all for an open one that is flat.
            let own = |axis_u: bool| -> Option<usize> {
                let span = if axis_u { du } else { dv };
                let (d0, d1) = if axis_u { s.domain_u() } else { s.domain_v() };
                if periodic(axis_u) {
                    let angular = span / (d1 - d0) * std::f64::consts::TAU;
                    // The closed direction bends with its own iso-curves'
                    // radius, not the whole net's: a coil's tube turns about
                    // its profile radius, while its net spans the coil.
                    let (turn, len) = if axis_u { bending_u } else { bending_v };
                    let iso = len / turn;
                    let radius = if iso.is_finite() && iso > 0.0 {
                        r.min(iso)
                    } else {
                        r
                    };
                    return Some(
                        segments_for_chord_deviation_a(
                            radius,
                            angular,
                            deflection,
                            angular_tol * 0.5,
                            true,
                        )
                        .max(2),
                    );
                }
                let (turn, len) = if axis_u { bending_u } else { bending_v };
                nurbs_open_axis_segments(turn, len, deflection, angular_tol)
            };
            let (own_u, own_v) = (own(true), own(false));
            let n_u = own_u.unwrap_or_else(|| isotropic_rows(bending_u.1, own_v, bending_v.1));
            let n_v = own_v.unwrap_or_else(|| isotropic_rows(bending_v.1, own_u, bending_u.1));
            (n_u, n_v)
        }
        FaceSurface::Plane { .. } => {
            let r = estimate_surface_radius(surface);
            let n_u = segments_for_chord_deviation_a(r, du, deflection, angular_tol, true).max(2);
            let n_v = segments_for_chord_deviation_a(r, dv, deflection, angular_tol, true).max(2);
            (n_u, n_v)
        }
    }
}

/// Total tangent turning and arc length along the direction `along_u` of a
/// NURBS surface, read off the iso-curve that bends most.
///
/// Walks a few interior iso-curves across the other direction and chords
/// each into `STEPS` segments; the turning is the sum of the angles between
/// successive chords. Both come back in model units, so anything sized from
/// them is invariant when the model and `deflection` scale together and never
/// depends on how the knot vector happens to be scaled.
fn nurbs_axis_bending(s: &remus_math::nurbs::surface::NurbsSurface, along_u: bool) -> (f64, f64) {
    const ISO_LINES: usize = 5;
    const STEPS: usize = 32;
    let (a0, a1) = if along_u { s.domain_u() } else { s.domain_v() };
    let (b0, b1) = if along_u { s.domain_v() } else { s.domain_u() };
    let mut worst_turn = 0.0_f64;
    let mut worst_len = 0.0_f64;
    for j in 0..ISO_LINES {
        // Interior iso-lines only: a degenerate boundary row (a pole) has no
        // tangent direction to measure.
        #[allow(clippy::cast_precision_loss)]
        let b = (b1 - b0).mul_add((j as f64 + 0.5) / ISO_LINES as f64, b0);
        let mut prev_pt: Option<Point3> = None;
        let mut prev_dir: Option<Vec3> = None;
        let mut turn = 0.0_f64;
        let mut len = 0.0_f64;
        for i in 0..=STEPS {
            #[allow(clippy::cast_precision_loss)]
            let a = (a1 - a0).mul_add(i as f64 / STEPS as f64, a0);
            let p = if along_u {
                s.evaluate(a, b)
            } else {
                s.evaluate(b, a)
            };
            if let Some(q) = prev_pt {
                let chord = p - q;
                let l = chord.length();
                if l.is_finite() && l > 0.0 {
                    len += l;
                    let dir = chord * (1.0 / l);
                    if let Some(pd) = prev_dir {
                        turn += pd.dot(dir).clamp(-1.0, 1.0).acos();
                    }
                    prev_dir = Some(dir);
                }
            }
            prev_pt = Some(p);
        }
        // Ties (every iso-curve straight) still record a length, or a flat
        // direction would report no extent for the isotropic rule to use.
        if turn > worst_turn || (turn >= worst_turn && len > worst_len) {
            worst_turn = turn;
            worst_len = len;
        }
    }
    (worst_turn, worst_len)
}

/// Interior grid count for one OPEN (non-periodic) direction that bends,
/// from its measured `turn` and `len`; `None` when the direction is flat.
///
/// An open direction has no turn count to convert through, and its knot span
/// is not an angle either: a plane converted to a bilinear patch spans its
/// face's own millimetres in knot units, and feeding 120 of them to the chord
/// formula as radians against the control net's radius demanded thousands of
/// columns for a flat face — over the interior-grid work limit, so the whole
/// face fell to the untrimmed rectangular fallback and a converted 100×10×10
/// box measured 29 % too much volume. The measured turning is the arc range
/// the chord formula wants and `len / turn` the mean radius over it; a fillet
/// stripe spanning a quarter turn in one knot unit gets the columns a quarter
/// turn needs rather than the one radian its knot span pretends to be.
///
/// Flat means a single chord across the whole span — sagging by about
/// `len × turn / 8` — stays within the deflection; a rounding-noise turn of
/// 1e-7 rad on a flat patch lands here rather than in the chord formula,
/// whose floor is four. The caller then sizes the flat direction against the
/// other one (see [`isotropic_rows`]).
fn nurbs_open_axis_segments(
    turn: f64,
    len: f64,
    deflection: f64,
    angular_tol: f64,
) -> Option<usize> {
    if !turn.is_finite() || !len.is_finite() || len <= 0.0 || len * turn / 8.0 <= deflection {
        return None;
    }
    let radius = len / turn;
    Some(segments_for_chord_deviation_a(radius, turn, deflection, angular_tol, true).max(2))
}

/// Ceiling on the rows a flat direction takes to match the other's spacing.
const ISOTROPIC_ROWS_MAX: usize = 512;

/// Rows for a FLAT direction of length `len`: enough to keep the interior
/// grid roughly isotropic in model units with the other direction's `other_n`
/// cells over `other_len`, and the two-row minimum when the other direction is
/// flat too.
///
/// The CDT triangles span the grid in both directions, so the rows along a
/// straight ruling are what keep each triangle short along the curved one:
/// two rows on a B-spline cylinder wall leave triangles that cut through the
/// solid (a unit B-spline cylinder measured 13 % low, a curved smooth sweep
/// 15 % low). A flat patch bounded by a flat patch needs nothing.
fn isotropic_rows(len: f64, other_n: Option<usize>, other_len: f64) -> usize {
    let Some(other_n) = other_n else {
        return 2;
    };
    if !len.is_finite() || !other_len.is_finite() || other_len <= 0.0 || other_n == 0 {
        return 2;
    }
    #[allow(clippy::cast_precision_loss)]
    let spacing = other_len / other_n as f64;
    if spacing <= 0.0 {
        return 2;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let rows = (len / spacing).ceil().max(2.0) as usize;
    rows.min(ISOTROPIC_ROWS_MAX)
}

/// Rows [`rows_between_level_rims`] keeps where the surface needs none. Their
/// points stand on the surface, where the rims' chords cut inside it: with
/// fewer the volume the mesh encloses falls short by the rims' whole sag.
const LEVEL_RIM_ROWS: usize = 8;

/// Share by which fewer rows may leave a triangle beside a rim farther off the
/// surface than all of them, where that is past the deflection already.
const RIM_SLACK: f64 = 1e-2;

/// The grid `(n_u, n_v)` of a NURBS face with the rows along its straight
/// direction cut down to what its twist needs, where the boundary's samples
/// all lie on the two rims at that direction's ends.
///
/// [`isotropic_rows`] matches the rows to the columns, so their number grows
/// with the square of the columns: 65 000 triangles on the shank of a bolt
/// that 300 describe. Between two such rims the triangulation joins samples
/// at like places along them, as it does on a cylinder's own wall, and a row
/// more changes nothing the surface shows. Only a surface that twists between
/// its straight lines (a screw flank) leaves the flat triangles across them,
/// by its middle's distance from their diagonals, which halves with the rows.
///
/// At a rim the triangles join its own samples instead. A rim with few of them
/// (a chord across from an arc) gets the rows that hold its fans.
pub(super) fn rows_between_level_rims(
    surface: &FaceSurface,
    boundary_uv: &[(f64, f64)],
    (u_range, v_range): ((f64, f64), (f64, f64)),
    (n_u, n_v): (usize, usize),
    deflection: f64,
    angular_tol: f64,
) -> (usize, usize) {
    let FaceSurface::Nurbs(s) = surface else {
        return (n_u, n_v);
    };
    let straight = |along_u: bool| {
        let (turn, len) = nurbs_axis_bending(s, along_u);
        let closed = if along_u {
            s.is_periodic_u()
        } else {
            s.is_periodic_v()
        };
        !closed && nurbs_open_axis_segments(turn, len, deflection, angular_tol).is_none()
    };
    let along_u = match (straight(true), straight(false)) {
        (true, false) => true,
        (false, true) => false,
        _ => return (n_u, n_v),
    };
    let (rows, columns, (from, to), (left, right)) = if along_u {
        (n_u, n_v, u_range, v_range)
    } else {
        (n_v, n_u, v_range, u_range)
    };
    let level = 1e-6 * (to - from);
    let between = |&(u, v): &(f64, f64)| {
        let along = if along_u { u } else { v };
        along > from + level && along < to - level
    };
    if rows <= LEVEL_RIM_ROWS || columns < 2 || boundary_uv.iter().any(between) {
        return (n_u, n_v);
    }
    let at = |along: f64, across: f64| {
        let along = (to - from).mul_add(along, from);
        let across = (right - left).mul_add(across, left);
        if along_u {
            (along, across)
        } else {
            (across, along)
        }
    };
    // How far the point `part` of the way along a straight side between two
    // places lies off the surface at that place.
    let off = |ends: [(f64, f64); 2], part: f64| -> Option<f64> {
        let [p, q] = ends.map(|(along, across)| {
            let (u, v) = at(along, across);
            s.evaluate(u, v)
        });
        let [(a, near), (b, far)] = ends;
        let (u, v) = at((b - a).mul_add(part, a), (far - near).mul_add(part, near));
        let normal = s.normal(u, v).ok()?;
        Some((s.evaluate(u, v) - (p + (q - p) * part)).dot(normal).abs())
    };
    #[allow(clippy::cast_precision_loss)]
    let flat_enough = |rows: usize| {
        let (high, wide) = (1.0 / rows as f64, 1.0 / columns as f64);
        (0..rows).all(|i| {
            let (a, b) = (i as f64 * high, (i + 1) as f64 * high);
            (0..columns).all(|j| {
                let (l, r) = (j as f64 * wide, (j + 1) as f64 * wide);
                [(l, r), (r, l)].into_iter().all(|(near, far)| {
                    off([(a, near), (b, far)], 0.5).is_some_and(|off| off <= deflection)
                })
            })
        })
    };
    // Beside a rim the triangles join its own samples, however few, to the
    // columns of the first row: a straight rim across from an arc has two, and
    // each fans over half the columns.
    let rims = [0.0, 1.0].map(|rim| {
        let mut samples: Vec<f64> = boundary_uv
            .iter()
            .map(|&(u, v)| if along_u { (u, v) } else { (v, u) })
            .filter(|&(along, _)| (along - from > level) == (rim > 0.5))
            .map(|(_, across)| (across - left) / (right - left))
            .collect();
        samples.compact_sort_by(f64::total_cmp);
        (rim, samples)
    });
    let beside_rims = |rows: usize| -> Option<Vec<f64>> {
        let mut spans = Vec::new();
        for (rim, samples) in &rims {
            #[allow(clippy::cast_precision_loss)]
            let row = (rim - 1.0 / rows as f64).abs();
            let mut reached = 1;
            for (i, &sample) in samples.iter().enumerate() {
                // Delaunay gives a rim's chord the column next to its middle,
                // and a sample the columns between those of its two chords.
                #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
                #[allow(clippy::cast_sign_loss)]
                let last = samples.get(i + 1).map_or(columns - 1, |next| {
                    ((f64::midpoint(sample, *next) * columns as f64).round() as usize)
                        .clamp(reached, columns - 1)
                });
                let mut farthest = 0.0_f64;
                for column in reached..=last {
                    #[allow(clippy::cast_precision_loss)]
                    let ends = [(*rim, sample), (row, column as f64 / columns as f64)];
                    for part in [0.25, 0.5, 0.75] {
                        farthest = farthest.max(off(ends, part)?);
                    }
                }
                spans.push(farthest);
                reached = last;
            }
        }
        Some(spans)
    };
    let Some(at_most) = beside_rims(rows) else {
        return (n_u, n_v);
    };
    let no_worse_beside_rims = |rows: usize| {
        beside_rims(rows).is_some_and(|spans| {
            spans
                .iter()
                .zip(&at_most)
                .all(|(&off, &full)| off <= deflection.max(full * (1.0 + RIM_SLACK)))
        })
    };
    let mut needed = LEVEL_RIM_ROWS;
    while needed < rows && !(no_worse_beside_rims(needed) && flat_enough(needed)) {
        needed *= 2;
    }
    let needed = needed.min(rows);
    if along_u {
        (needed, n_v)
    } else {
        (n_u, needed)
    }
}

/// Estimate a curvature radius for a NURBS surface from its control net: the
/// maximum control-point distance from the net centroid. For a converted
/// revolution surface this overestimates the true radius (the off-surface
/// mid-arc control points sit at r/cos(Δ/2)), which errs toward denser
/// interior sampling — the safe direction.
fn nurbs_estimated_radius(s: &remus_math::nurbs::surface::NurbsSurface) -> f64 {
    let mut n = 0.0_f64;
    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut cz = 0.0;
    for row in s.control_points() {
        for p in row {
            cx += p.x();
            cy += p.y();
            cz += p.z();
            n += 1.0;
        }
    }
    if n < 1.0 {
        return 1.0;
    }
    let centroid = Point3::new(cx / n, cy / n, cz / n);
    let mut r: f64 = 0.0;
    for row in s.control_points() {
        for p in row {
            r = r.max((*p - centroid).length());
        }
    }
    r.max(1e-9)
}

/// Fill a spherical polar cap from a shared constant-latitude boundary.
///
/// A primitive sphere's hemispheres meet on one faceted equatorial wire. After
/// a box removes part of only one hemisphere, the retained band is tessellated
/// from that shared wire while the untouched hemisphere used to fall back to an
/// independent analytic grid. Its different longitude count cracked the
/// equator. This path keeps the boundary IDs verbatim, inserts latitude rows for
/// the requested deflection, and closes them with one pole vertex.
///
/// Returns false without emitting anything unless boundary is a
/// full-revolution loop at one constant sphere latitude.
#[allow(clippy::too_many_lines)]
fn fill_sphere_latitude_cap(
    sphere: &remus_math::surfaces::SphericalSurface,
    boundary: &[u32],
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> bool {
    let n = boundary.len();
    let radius = sphere.radius();
    if n < 3 || radius <= 0.0 {
        return false;
    }

    let mut seen: DetHashSet<u32> = DetHashSet::default();
    let mut ring: LatRing = Vec::with_capacity(n);
    let mut v_sum = 0.0;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    let mut winding = 0.0;

    for i in 0..n {
        let gid = boundary[i];
        let next_gid = boundary[(i + 1) % n];
        let p = merged.positions[gid as usize];
        let next = merged.positions[next_gid as usize];
        let radial = p - sphere.center();
        if (radial.length() - radius).abs() > radius * 1e-6 {
            return false;
        }
        winding += radial.cross(next - sphere.center()).dot(sphere.z_axis());

        if seen.insert(gid) {
            let (u, v) = sphere.project_point(p);
            v_sum += v;
            v_min = v_min.min(v);
            v_max = v_max.max(v);
            ring.push((u, gid));
        }
    }
    if ring.len() < 3 || v_max - v_min > 1e-6 {
        return false;
    }
    ring.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    let max_gap = ring
        .windows(2)
        .map(|w| w[1].0 - w[0].0)
        .chain(std::iter::once(
            ring[0].0 + std::f64::consts::TAU - ring[ring.len() - 1].0,
        ))
        .fold(0.0_f64, f64::max);
    if max_gap > std::f64::consts::PI {
        return false;
    }

    let winding_tol = radius * radius * 1e-10;
    let pole_v = if winding > winding_tol {
        std::f64::consts::FRAC_PI_2
    } else if winding < -winding_tol {
        -std::f64::consts::FRAC_PI_2
    } else {
        return false;
    };
    let boundary_v = v_sum / ring.len() as f64;
    let v_span = (pole_v - boundary_v).abs();
    if v_span < 1e-9 {
        return false;
    }

    let n_v = segments_for_chord_deviation_a(radius, v_span, deflection, angular_tol, true).max(1);
    let n_u = ring.len().max(segments_for_chord_deviation_a(
        radius,
        std::f64::consts::TAU,
        deflection,
        angular_tol,
        true,
    ));

    // Same work bound the CDT interior path applies. A band mesher declines
    // rather than erroring: the caller then routes the face to a path that
    // carries the bound itself, instead of the whole tessellation failing.
    if validate_interior_grid_size(n_u, n_v).is_err() {
        return false;
    }
    let surf_eval = |u, v| sphere.evaluate(u, v);
    let surf_normal = |u, v| sphere.normal(u, v);
    let project = |p| sphere.project_point(p);
    let emit = make_band_emit(&project, &surf_normal);

    // The rows add up to `(n_v - 1) * n_u` vertices plus the pole; growing the
    // merge map to that one rehash at a time cost more than filling it.
    let added = (n_v - 1) * n_u + 1;
    point_to_global.reserve(added);
    merged.positions.reserve(added);
    merged.normals.reserve(added);
    let mut prev = ring;
    for iv in 1..n_v {
        let t = iv as f64 / n_v as f64;
        let v = boundary_v + (pole_v - boundary_v) * t;
        let row = build_interior_row(v, n_u, &surf_eval, &surf_normal, merged, point_to_global);
        stitch_rings(merged, &prev, &row, &emit);
        prev = row;
    }

    let pole = sphere.evaluate(0.0, pole_v);
    let pole_key = point_merge_key(pole, MERGE_GRID);
    let pole_gid = *point_to_global.entry(pole_key).or_insert_with(|| {
        let idx = merged.positions.len() as u32;
        merged.positions.push(pole);
        merged.normals.push(sphere.normal(0.0, pole_v));
        idx
    });
    for i in 0..prev.len() {
        emit(merged, prev[i].1, prev[(i + 1) % prev.len()].1, pole_gid);
    }
    true
}

/// The rim of a cap [`fill_sphere_cap_web`] can fill, read from its samples.
struct CapRim {
    /// Unit directions of the rim's samples from the sphere's centre, and
    /// their angles from the centroid, the largest apart.
    dirs: Vec<Vec3>,
    centroid: Vec3,
    thetas: Vec<f64>,
    theta_max: f64,
}

/// Read a cap's rim, whichever way it runs; `None` where the web declines.
fn sphere_cap_rim(
    center: Point3,
    radius: f64,
    boundary: &[u32],
    positions: &[Point3],
) -> Option<CapRim> {
    let n = boundary.len();
    if n < 3 || radius <= 0.0 {
        return None;
    }

    let mut dirs: Vec<Vec3> = Vec::with_capacity(n);
    for &gid in boundary {
        let d = positions[gid as usize] - center;
        if (d.length() - radius).abs() > radius * 1e-6 {
            return None;
        }
        let Ok(unit) = d.normalize() else {
            return None;
        };
        dirs.push(unit);
    }

    let mut centroid_raw = Vec3::new(0.0, 0.0, 0.0);
    for d in &dirs {
        centroid_raw += *d;
    }
    let Ok(centroid) = centroid_raw.normalize() else {
        return None;
    };

    // Angle from the centroid per rim vertex; keep the cap comfortably inside
    // a hemisphere so every slerp is well-defined and injective.
    let mut theta_max = 0.0_f64;
    let mut thetas = Vec::with_capacity(n);
    for d in &dirs {
        let cos = d.dot(centroid).clamp(-1.0, 1.0);
        if cos < 0.17 {
            return None; // beyond ~80 degrees
        }
        let theta = cos.acos();
        theta_max = theta_max.max(theta);
        thetas.push(theta);
    }

    // The web fills by slerping every rim vertex toward the centroid, which
    // stays inside the patch only when the rim is star-shaped about the
    // centroid: each rim edge's great-circle plane must keep the centroid on
    // a consistent side. Reject rims that fail this (a concave boolean
    // fragment) so they fall back to the CDT.
    let mut orientation = 0_i8;
    for i in 0..n {
        let j = (i + 1) % n;
        let edge_normal = dirs[i].cross(dirs[j]);
        let len = edge_normal.length();
        if len < 1e-14 {
            continue; // duplicate or antipodal samples: no constraint
        }
        let side = edge_normal.dot(centroid) / len;
        if side.abs() < 1e-9 {
            continue; // centroid on the edge's great circle: degenerate rim
        }
        let sign: i8 = if side > 0.0 { 1 } else { -1 };
        if orientation == 0 {
            orientation = sign;
        } else if sign != orientation {
            return None;
        }
    }
    if orientation == 0 {
        return None;
    }
    Some(CapRim {
        dirs,
        centroid,
        thetas,
        theta_max,
    })
}

/// Fill a spherical cap as a structured "web": concentric rings slerped from
/// the boundary loop toward the patch's spherical centroid, closed by a fan to
/// the centroid vertex.
///
/// `boundary` holds the cap's rim as ordered global vertex ids (an open list —
/// no closing duplicate) whose positions already sit on the sphere of the
/// given `center`/`radius`. Every generated vertex is evaluated exactly on the
/// sphere, so no parameterization (and none of the UV pitfalls of the CDT
/// path) is involved; triangles wind against the outward radial.
///
/// Returns `false` without emitting anything when the cap is unsuitable: rim
/// off the sphere, a degenerate centroid, or a rim spreading beyond ~80° from
/// its centroid (the slerp toward the centroid is no longer a bijection there).
fn fill_sphere_cap_web(
    center: Point3,
    radius: f64,
    boundary: &[u32],
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> bool {
    let n = boundary.len();
    let Some(CapRim {
        dirs,
        centroid,
        thetas,
        theta_max,
    }) = sphere_cap_rim(center, radius, boundary, &merged.positions)
    else {
        return false;
    };

    let rings =
        segments_for_chord_deviation_a(radius, theta_max, deflection, angular_tol, true).max(1);

    // Same work bound the CDT interior path and the other band meshers carry.
    // This one was missed when that sweep went through: it is the FALLBACK the
    // sphere cap takes when the latitude path declines, so guarding only the
    // paths that decline left the path they decline TO unbounded. Declines
    // rather than erroring, matching its siblings — the caller then routes the
    // face somewhere that carries the bound itself.
    if validate_interior_grid_size(boundary.len().max(2), rings).is_err() {
        return false;
    }

    let emit = |merged: &mut TriangleMesh, a: u32, b: u32, c: u32| {
        if a == b || b == c || a == c {
            return;
        }
        let (pa, pb, pc) = (
            merged.positions[a as usize],
            merged.positions[b as usize],
            merged.positions[c as usize],
        );
        let geo = (pb - pa).cross(pc - pa);
        if geo.length() < 1e-20 {
            return;
        }
        let mid = Point3::new(
            (pa.x() + pb.x() + pc.x()) / 3.0,
            (pa.y() + pb.y() + pc.y()) / 3.0,
            (pa.z() + pb.z() + pc.z()) / 3.0,
        );
        let mut tri = [a, b, c];
        if geo.dot(mid - center) < 0.0 {
            tri.swap(1, 2);
        }
        merged.indices.extend_from_slice(&tri);
    };

    let intern = |merged: &mut TriangleMesh, point_to_global: &mut PointMergeMap, dir: Vec3| {
        let pt = center + dir * radius;
        let key = point_merge_key(pt, MERGE_GRID);
        *point_to_global.entry(key).or_insert_with(|| {
            let idx = merged.positions.len() as u32;
            merged.positions.push(pt);
            merged.normals.push(dir);
            idx
        })
    };

    let mut prev: Vec<u32> = boundary.to_vec();
    for k in 1..rings {
        let t = k as f64 / rings as f64;
        let mut ring = Vec::with_capacity(n);
        for (d, &theta) in dirs.iter().zip(&thetas) {
            let dir = if theta < 1e-12 {
                centroid
            } else {
                let s = theta.sin();
                let blended =
                    *d * (((1.0 - t) * theta).sin() / s) + centroid * ((t * theta).sin() / s);
                blended.normalize().unwrap_or(centroid)
            };
            ring.push(intern(merged, point_to_global, dir));
        }
        for i in 0..n {
            let j = (i + 1) % n;
            emit(merged, prev[i], prev[j], ring[j]);
            emit(merged, prev[i], ring[j], ring[i]);
        }
        prev = ring;
    }

    let apex = intern(merged, point_to_global, centroid);
    for i in 0..n {
        let j = (i + 1) % n;
        emit(merged, prev[i], prev[j], apex);
    }
    true
}

/// Select a hemisphere only after every shared boundary sample qualifies.
/// This is a pure chart check: candidate selection must not intern vertices
/// or partially emit a mesh before another frame is considered.
fn sphere_boundary_hemisphere(
    sphere: &remus_math::surfaces::SphericalSurface,
    boundary: &[u32],
    positions: &[Point3],
) -> Option<f64> {
    let radius = sphere.radius();
    if boundary.len() < 3 || !radius.is_finite() || radius <= 0.0 {
        return None;
    }
    let surface_tol = radius.mul_add(1e-8, 1e-10);
    let hemisphere_tol = radius * 1e-8;
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    for &gid in boundary {
        let offset = *positions.get(gid as usize)? - sphere.center();
        let x = offset.dot(sphere.x_axis()) / radius;
        let y = offset.dot(sphere.y_axis()) / radius;
        let z = offset.dot(sphere.z_axis());
        if !x.is_finite()
            || !y.is_finite()
            || !z.is_finite()
            || (offset.length() - radius).abs() > surface_tol
        {
            return None;
        }
        z_min = z_min.min(z);
        z_max = z_max.max(z);
    }
    // A full latitude cap remains on its structured path. A boundary that
    // crosses both hemispheres needs another chart, even if one of its arcs
    // happens to be a great circle through the sphere centre.
    if z_min >= -hemisphere_tol && z_max > hemisphere_tol {
        Some(1.0)
    } else if z_max <= hemisphere_tol && z_min < -hemisphere_tol {
        Some(-1.0)
    } else {
        None
    }
}

struct SphereBoundaryConic {
    center: Point3,
    normal: Vec3,
    u: Vec3,
    v: Vec3,
    a: f64,
    b: f64,
}

fn sphere_boundary_conic(curve: &EdgeCurve) -> Option<SphereBoundaryConic> {
    match curve {
        EdgeCurve::Circle(c) => Some(SphereBoundaryConic {
            center: c.center(),
            normal: c.normal(),
            u: c.u_axis(),
            v: c.v_axis(),
            a: c.radius(),
            b: c.radius(),
        }),
        EdgeCurve::Ellipse(c) => Some(SphereBoundaryConic {
            center: c.center(),
            normal: c.normal(),
            u: c.u_axis(),
            v: c.v_axis(),
            a: c.semi_major(),
            b: c.semi_minor(),
        }),
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => None,
    }
}

/// A complete native equator in the carrier's own chart can use the analytic
/// hemisphere grid. Partial, tilted, holed and sampled trims must keep the
/// shared-boundary mesher. Check native spans, not just sampled endpoints.
/// The returned sign selects the north (+1) or south (-1) bounded hemisphere.
pub(super) fn analytic_sphere_equator_direction(
    topo: &Topology,
    face: &remus_topology::face::Face,
) -> Result<Option<f64>, crate::OperationsError> {
    let FaceSurface::Sphere(sphere) = face.surface() else {
        return Ok(None);
    };
    let wire = topo.wire(face.outer_wire())?;
    let edges = wire.edges();
    // STEP healing can coalesce the equator into one closed native circle.
    // Its authoritative full turn (checked below) has the same hemisphere
    // reading as a partitioned equator. Other one/two-edge trims keep dispatch.
    let single_closed_circle = if let [oriented] = edges {
        let edge = topo.edge(oriented.edge())?;
        if let EdgeCurve::Circle(circle) = edge.curve()
            && wire.is_closed()
            && edge.start() == edge.end()
            && let Ok((a, b)) = edge.strict_domain()
        {
            let point = topo.vertex(edge.start())?.point();
            [a, b].into_iter().all(|t| {
                (circle.evaluate(t) - point).length()
                    <= remus_math::tolerance::Tolerance::new().linear
            })
        } else {
            false
        }
    } else {
        false
    };
    if !face.inner_wires().is_empty()
        || (edges.len() < 3 && !single_closed_circle)
        || !sphere_great_circle_loop(topo, sphere, edges)?
    {
        return Ok(None);
    }
    let mut turn = 0.0;
    let mut direction = 0.0_f64;
    for oriented in edges {
        let edge = topo.edge(oriented.edge())?;
        let Some(conic) = sphere_boundary_conic(edge.curve()) else {
            return Ok(None);
        };
        if conic.normal.cross(sphere.z_axis()).length() > 1e-10 {
            return Ok(None);
        }
        let Ok((a, b)) = edge.strict_domain() else {
            return Ok(None);
        };
        let delta = (b - a)
            * conic.u.cross(conic.v).dot(sphere.z_axis())
            * if oriented.is_forward() { 1.0 } else { -1.0 };
        if delta == 0.0 || !delta.is_finite() || direction * delta < 0.0 {
            return Ok(None);
        }
        direction = delta;
        turn += delta;
    }
    Ok(((turn.abs() - std::f64::consts::TAU).abs() <= 1e-10).then_some(turn.signum()))
}

/// Whether a face's only wire runs once round the equator of its carrier's own
/// chart in straight edges between points of it, as offsetting a ball leaves
/// its halves and older STEP exports store them.
///
/// The edges miss the equator they stand for, so this says nothing of what
/// lies across them: only another half of the same ball may be meshed along
/// the equator instead. The analytic sweep reads the hemisphere off the order
/// of the edges' stored starts, so they must be stored one way round, and its
/// turn off the corners, which it must read as the full one.
pub(super) fn has_straight_sphere_equator(
    topo: &Topology,
    face: &remus_topology::face::Face,
) -> Result<bool, crate::OperationsError> {
    use std::f64::consts::TAU;

    let FaceSurface::Sphere(sphere) = face.surface() else {
        return Ok(false);
    };
    let edges = topo.wire(face.outer_wire())?.edges();
    if !face.inner_wires().is_empty() || edges.len() < 3 {
        return Ok(false);
    }
    let tol = remus_math::tolerance::Tolerance::new().linear;
    let forward = edges[0].is_forward();
    let mut ends = Vec::with_capacity(edges.len());
    let mut corners = Vec::with_capacity(edges.len());
    for oriented in edges {
        let edge = topo.edge(oriented.edge())?;
        if !matches!(edge.curve(), EdgeCurve::Line) || oriented.is_forward() != forward {
            return Ok(false);
        }
        let (start, end) = if forward {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        let corner = topo.vertex(start)?.point() - sphere.center();
        if corner.dot(sphere.z_axis()).abs() > tol
            || (corner.length() - sphere.radius()).abs() > tol
        {
            return Ok(false);
        }
        ends.push((start, end));
        corners.push(corner);
    }
    let mut turn = 0.0;
    for i in 0..corners.len() {
        let next = (i + 1) % corners.len();
        let (a, b) = (corners[i], corners[next]);
        let step = a.cross(b).dot(sphere.z_axis()).atan2(a.dot(b));
        if ends[i].1 != ends[next].0 || step == 0.0 || step * turn < 0.0 {
            return Ok(false);
        }
        turn += step;
    }
    let (from, to) = super::nurbs::compute_angular_range(topo, face, |p| sphere.project_point(p))?;
    Ok((turn.abs() - TAU).abs() <= 1e-9 && to - from >= TAU - 1e-9)
}

/// The new chart selection is confined to native great-circle partitions.
/// This checks the complete conic support, its authoritative span and the
/// exact vertex-ID chain; sampled NURBS or general curved loops keep their
/// established dispatcher.
fn sphere_great_circle_loop(
    topo: &Topology,
    sphere: &remus_math::surfaces::SphericalSurface,
    edges: &[remus_topology::wire::OrientedEdge],
) -> Result<bool, crate::OperationsError> {
    if edges.is_empty() {
        return Ok(false);
    }
    let l1 = |v: Vec3| v.x().abs() + v.y().abs() + v.z().abs();
    let origin = Point3::new(0.0, 0.0, 0.0);
    for (index, oriented) in edges.iter().enumerate() {
        let edge = topo.edge(oriented.edge())?;
        let next = topo.edge(edges[(index + 1) % edges.len()].edge())?;
        let end = if oriented.is_forward() {
            edge.end()
        } else {
            edge.start()
        };
        let next_start = if edges[(index + 1) % edges.len()].is_forward() {
            next.start()
        } else {
            next.end()
        };
        if end != next_start || edge.strict_domain().is_err() {
            return Ok(false);
        }
        let Some(c) = sphere_boundary_conic(edge.curve()) else {
            return Ok(false);
        };
        let gram =
            (c.u.dot(c.u) - 1.0).abs() + 2.0 * c.u.dot(c.v).abs() + (c.v.dot(c.v) - 1.0).abs();
        // For every cos/sin pair, the Gram defect bounds radial deviation
        // from the intended unit frame. The radius differences and centre
        // offset then bound the entire carrier's distance from the sphere.
        // Reserve physical tolerance for the computed bound's roundoff.
        let rounding = 64.0
            * f64::EPSILON
            * (l1(c.center - origin)
                + l1(sphere.center() - origin)
                + c.a.abs().max(c.b.abs()) * (l1(c.u) + l1(c.v)));
        let residual = (c.center - sphere.center()).length()
            + (c.a - sphere.radius()).abs()
            + (c.b - sphere.radius()).abs()
            + c.a.abs().max(c.b.abs()) * gram
            + rounding;
        if !residual.is_finite()
            || gram >= 0.1
            || residual.next_up() > remus_math::tolerance::Tolerance::new().linear / 8.0
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Bound the actual native arcs in the selected hemisphere, rather than
/// inferring their interiors from the sampled boundary. Each projected
/// coordinate is a sinusoid; the geometry layer includes its span extrema.
fn sphere_native_arcs_in_hemisphere(
    topo: &Topology,
    sphere: &remus_math::surfaces::SphericalSurface,
    edges: &[remus_topology::wire::OrientedEdge],
    side: f64,
) -> Result<bool, crate::OperationsError> {
    let project = |v: Vec3| {
        Vec3::new(
            v.dot(sphere.x_axis()),
            v.dot(sphere.y_axis()),
            v.dot(sphere.z_axis()),
        )
    };
    let l1 = |v: Vec3| v.x().abs() + v.y().abs() + v.z().abs();
    let origin = Point3::new(0.0, 0.0, 0.0);
    for oriented in edges {
        let edge = topo.edge(oriented.edge())?;
        let Some(c) = sphere_boundary_conic(edge.curve()) else {
            return Ok(false);
        };
        let (a, b) = crate::authoritative_edge_domain(edge, "spherical hemisphere chart")?;
        let center = project(c.center - sphere.center());
        let center = Point3::new(center.x(), center.y(), center.z());
        let u = project(c.u);
        let v = project(c.v);
        // with_axes retains the supplied coefficients. Also account for
        // their actual reconstruction so a future constructor change cannot
        // silently turn this into a bound of another curve.
        let projected =
            remus_math::curves::Ellipse3D::with_axes(center, project(c.normal), c.a, c.b, u, v)?;
        let reconstruction = (projected.center() - center).length()
            + (projected.u_axis() * projected.semi_major() - u * c.a).length()
            + (projected.v_axis() * projected.semi_minor() - v * c.b).length();
        let rounding = 64.0
            * f64::EPSILON
            * (l1(c.center - origin)
                + l1(sphere.center() - origin)
                + c.a.abs() * l1(c.u)
                + c.b.abs() * l1(c.v))
            * l1(sphere.z_axis());
        let margin = (rounding + reconstruction).next_up();
        let bounds = remus_geometry::bounds::curve::ellipse_arc_bounds(&projected, a, b);
        if !bounds.is_prunable() || !margin.is_finite() {
            return Ok(false);
        }
        let bounds = bounds.aabb();
        let lower = (bounds.min.z() - margin).next_down();
        let upper = (bounds.max.z() + margin).next_up();
        let tolerance = sphere.radius() * 1e-8;
        if !lower.is_finite()
            || !upper.is_finite()
            || (side > 0.0 && lower < -tolerance)
            || (side < 0.0 && upper > tolerance)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

mod collapsed_boundary;
pub(super) mod cone_fold_repair;
mod cylinder_strip;
mod narrow_band;
mod ruled_wall;
mod sheared_chart;
mod torus_folded_band;

pub(super) use narrow_band::tessellate_narrow_ruled_band_shared;
#[cfg(test)]
pub use narrow_band::{BENDS, LADDERS, REFINED_SPANS};

/// Prefer the carrier's own chart, then test great-circle frames against the
/// entire sampled boundary. A meridian's normal alone does not identify the
/// hemisphere containing a trimmed patch, and wire start order is arbitrary.
mod sphere_chart_orientation;

fn sphere_hemisphere_chart(
    topo: &Topology,
    sphere: &remus_math::surfaces::SphericalSurface,
    edges: &[remus_topology::wire::OrientedEdge],
    boundary: &[u32],
    positions: &[Point3],
) -> Result<Option<remus_math::surfaces::SphericalSurface>, crate::OperationsError> {
    let qualified = sphere_great_circle_loop(topo, sphere, edges)?;
    if qualified
        && let Some(side) = sphere_boundary_hemisphere(sphere, boundary, positions)
        && sphere_native_arcs_in_hemisphere(topo, sphere, edges, side)?
        && sphere_chart_orientation::qualifies(topo, sphere, edges, side)?
    {
        return Ok(Some(sphere.clone()));
    }
    let mut seen_axes: Vec<Vec3> = Vec::new();
    for oriented in edges {
        let (center, axis, radius) = match topo.edge(oriented.edge())?.curve() {
            EdgeCurve::Circle(c) => (c.center(), c.normal(), c.radius()),
            EdgeCurve::Ellipse(c)
                if (c.semi_major() - c.semi_minor()).abs() <= sphere.radius() * 1e-10 =>
            {
                (c.center(), c.normal(), c.semi_major())
            }
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => continue,
        };
        if (center - sphere.center()).length() <= sphere.radius() * 1e-10
            && (radius - sphere.radius()).abs() <= sphere.radius() * 1e-10
        {
            let candidate = remus_math::surfaces::SphericalSurface::with_axis(
                sphere.center(),
                sphere.radius(),
                axis,
            )?;
            if !qualified {
                // Preserve the old first-great-circle frame for unsupported
                // sampled carriers. The mesher still checks that frame.
                return Ok(Some(candidate));
            }
            let axis = candidate.z_axis();
            if seen_axes
                .iter()
                .any(|seen| seen.0.map(f64::to_bits) == axis.0.map(f64::to_bits))
            {
                continue;
            }
            seen_axes.push(axis);
            if let Some(side) = sphere_boundary_hemisphere(&candidate, boundary, positions)
                && sphere_native_arcs_in_hemisphere(topo, &candidate, edges, side)?
                && sphere_chart_orientation::qualifies(topo, &candidate, edges, side)?
            {
                return Ok(Some(candidate));
            }
        }
    }
    Ok((!qualified).then(|| sphere.clone()))
}

/// Fill a spherical patch that lies wholly in one hemisphere by constrained
/// triangulation in a stereographic equatorial chart.
///
/// Projection from the opposite pole is one-to-one on either closed
/// hemisphere and conformal at the equator.  It therefore avoids both the
/// longitude seam and the false boundary crossings that orthographic chords
/// can create where two spherical arcs meet at a shallow angle.  Shared
/// boundary vertices remain verbatim; only face-local interior points are
/// reconstructed through the inverse chart.
#[allow(clippy::too_many_arguments)]
fn fill_sphere_hemisphere_patch(
    sphere: &remus_math::surfaces::SphericalSurface,
    boundary: &[u32],
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let positions_save = merged.positions.len();
    let normals_save = merged.normals.len();
    let indices_save = merged.indices.len();
    let result = fill_sphere_hemisphere_patch_impl(
        sphere,
        boundary,
        &[],
        None,
        deflection,
        angular_tol,
        merged,
        point_to_global,
    );
    if !matches!(result, Ok(true)) {
        // The implementation only appends vertices and inserts their new
        // IDs into the map. A late incidence decline must restore both, or
        // the following mesher can reuse orphaned face-local vertices.
        let added_vertices = merged.positions.len() > positions_save;
        merged.positions.truncate(positions_save);
        merged.normals.truncate(normals_save);
        merged.indices.truncate(indices_save);
        if added_vertices {
            point_to_global.retain(|_, id| (*id as usize) < positions_save);
        }
    }
    result
}

#[allow(clippy::too_many_arguments)]
fn fill_sphere_hemisphere_patch_impl(
    sphere: &remus_math::surfaces::SphericalSurface,
    boundary: &[u32],
    holes: &[Vec<u32>],
    selected_hemisphere: Option<f64>,
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    use remus_math::cdt::Cdt;
    use remus_math::vec::Point2;

    let Some(hemisphere) = selected_hemisphere
        .or_else(|| sphere_boundary_hemisphere(sphere, boundary, &merged.positions))
    else {
        return Ok(false);
    };
    let mut loop_ranges = vec![(0, boundary.len())];
    let mut all_boundary = boundary.to_vec();
    for hole in holes {
        let start = all_boundary.len();
        all_boundary.extend_from_slice(hole);
        loop_ranges.push((start, all_boundary.len()));
    }

    let center = sphere.center();
    let radius = sphere.radius();
    let hemisphere_tol = radius * 1e-8;
    let mut projected = Vec::with_capacity(all_boundary.len());
    let mut projected_z = Vec::with_capacity(all_boundary.len());
    for &gid in &all_boundary {
        let point = merged.positions[gid as usize];
        let offset = point - center;
        let x = offset.dot(sphere.x_axis()) / radius;
        let y = offset.dot(sphere.y_axis()) / radius;
        let z = offset.dot(sphere.z_axis());
        projected.push(Point2::new(x, y));
        projected_z.push(z / radius);
    }

    for (point, z) in projected.iter_mut().zip(projected_z) {
        let denominator = hemisphere.mul_add(z, 1.0);
        if !denominator.is_finite() || denominator <= 1e-12 {
            return Ok(false);
        }
        *point = Point2::new(point.x() / denominator, point.y() / denominator);
    }

    let (x_min, x_max, y_min, y_max) = projected.iter().fold(
        (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ),
        |(x_lo, x_hi, y_lo, y_hi), point| {
            (
                x_lo.min(point.x()),
                x_hi.max(point.x()),
                y_lo.min(point.y()),
                y_hi.max(point.y()),
            )
        },
    );
    if x_max - x_min <= 1e-12 || y_max - y_min <= 1e-12 {
        return Ok(false);
    }

    let margin = 0.05;
    let bounds = (
        Point2::new(x_min - margin, y_min - margin),
        Point2::new(x_max + margin, y_max + margin),
    );
    let mut cdt = Cdt::with_capacity(bounds, all_boundary.len());
    let boundary_ids = cdt
        .insert_points_hilbert(&projected)
        .map_err(crate::OperationsError::Math)?;
    if boundary_ids.windows(2).any(|pair| pair[0] == pair[1])
        || boundary_ids.first() == boundary_ids.last()
    {
        return Ok(false);
    }

    let max_boundary_id = boundary_ids.iter().copied().max().unwrap_or(2);
    let mut cdt_to_global = vec![None; max_boundary_id + 1];
    for (&cdt_id, &global_id) in boundary_ids.iter().zip(&all_boundary) {
        if cdt_to_global[cdt_id].replace(global_id).is_some() {
            return Ok(false);
        }
    }
    let boundary_pairs: Vec<(usize, usize)> = loop_ranges
        .iter()
        .flat_map(|&(start, end)| {
            (start..end).map(move |i| (i, start + (i + 1 - start) % (end - start)))
        })
        .map(|(a, b)| (boundary_ids[a], boundary_ids[b]))
        .collect();
    for &(a, b) in &boundary_pairs {
        cdt.insert_constraint(a, b)
            .map_err(crate::OperationsError::Math)?;
    }

    let angular_segments =
        segments_for_chord_deviation_a(radius, std::f64::consts::PI, deflection, angular_tol, true)
            .max(2);
    // Size the interior grid on the sphere, not in the chart. Along a chart
    // axis a stereographic coordinate is `tan(alpha / 2)` of the arc angle
    // `alpha` from the chart pole, so uniform `alpha` steps of
    // `pi / angular_segments` give exactly the deflection step on the axes
    // and never a coarser one off them (the chart's scale factor
    // `2 / (1 + x^2 + y^2)` is at most `2 / (1 + x^2)`). Only the patch's own
    // angular extent is covered. A fixed `2 * angular_segments` uniform grid
    // over the chart bounding box oversampled a full hemisphere about
    // fivefold and a narrower patch further still.
    let step = std::f64::consts::PI / angular_segments as f64;
    let axis_span = |lo: f64, hi: f64| {
        let (alpha_lo, alpha_hi) = (2.0 * lo.atan(), 2.0 * hi.atan());
        let count = ((alpha_hi - alpha_lo) / step).ceil().max(2.0) as usize;
        (alpha_lo, alpha_hi, count)
    };
    let x_span = axis_span(x_min, x_max);
    let y_span = axis_span(y_min, y_max);
    validate_interior_grid_size(x_span.2, y_span.2)?;
    let axis_samples = |(alpha_lo, alpha_hi, count): (f64, f64, usize)| {
        (1..count)
            .map(|i| (0.5 * (alpha_lo + (alpha_hi - alpha_lo) * (i as f64 / count as f64))).tan())
            .collect::<Vec<f64>>()
    };
    let xs = axis_samples(x_span);
    let ys = axis_samples(y_span);

    let polygons: Vec<Vec<(f64, f64)>> = loop_ranges
        .iter()
        .map(|&(start, end)| {
            projected[start..end]
                .iter()
                .map(|p| (p.x(), p.y()))
                .collect()
        })
        .collect();
    let in_patch = |point: Point2| {
        point_in_polygon_2d(&polygons[0], point)
            && !polygons[1..]
                .iter()
                .any(|hole| point_in_polygon_2d(hole, point))
    };
    if projected[boundary.len()..]
        .iter()
        .any(|&point| !point_in_polygon_2d(&polygons[0], point))
    {
        return Ok(false);
    }
    // The chart chord is an approximation to a native small-circle arc.
    // A grid point almost on its retained side can still inverse-project
    // into the removed patch and fold the boundary stitch. Leave one quarter
    // of the grid cell around the point clear, as in the pole chart, without
    // adding samples. A hole-free patch can have the same small-circle trim.
    // Apply the same clearance to every loop; the complete run must still
    // pass the strict radial-orientation and incidence guards below.
    let on_boundary_chord = |point: Point2| {
        // Chart cell widths at this point: `d tan(alpha / 2)` for one step.
        let cell_x = 0.5 * step * point.x().mul_add(point.x(), 1.0);
        let cell_y = 0.5 * step * point.y().mul_add(point.y(), 1.0);
        let clearance_sq = (0.25 * cell_x.min(cell_y)).powi(2);
        loop_ranges.iter().any(|&(first, last)| {
            (first..last).any(|index| {
                let start = projected[index];
                let end = projected[first + (index + 1 - first) % (last - first)];
                let chord = end - start;
                let length_sq = chord.dot(chord);
                if length_sq <= 1e-24 {
                    return (point - start).dot(point - start) <= clearance_sq;
                }
                let fraction = ((point - start).dot(chord) / length_sq).clamp(0.0, 1.0);
                let nearest = start + chord * fraction;
                (point - nearest).dot(point - nearest) <= clearance_sq
            })
        })
    };
    let mut interior = Vec::new();
    for &x in &xs {
        for &y in &ys {
            if x.mul_add(x, y * y) >= 1.0 - 1e-12 {
                continue;
            }
            let point = Point2::new(x, y);
            // A point inserted on a constraint splits the boundary chord
            // with an unshared face-local vertex. Every loop also leaves
            // clearance for curved native trims, as described above.
            if in_patch(point) && !on_boundary_chord(point) {
                interior.push(point);
            }
        }
    }
    if !interior.is_empty() {
        let interior_ids = cdt
            .insert_points_hilbert(&interior)
            .map_err(crate::OperationsError::Math)?;
        let max_interior_id = interior_ids.iter().copied().max().unwrap_or(0);
        if cdt_to_global.len() <= max_interior_id {
            cdt_to_global.resize(max_interior_id + 1, None);
        }
    }

    cdt.remove_exterior(&boundary_pairs[..boundary.len()]);
    let cdt_vertices = cdt.vertices();
    let mut global_ids = vec![0_u32; cdt_vertices.len()];
    for i in 3..cdt_vertices.len() {
        if let Some(global_id) = cdt_to_global.get(i).and_then(|entry| *entry) {
            global_ids[i] = global_id;
            continue;
        }
        let point = cdt_vertices[i];
        let radial_sq = point.x().mul_add(point.x(), point.y() * point.y());
        if !radial_sq.is_finite() || radial_sq >= 1.0 {
            return Ok(false);
        }
        let denominator = 1.0 + radial_sq;
        let x = 2.0 * point.x() / denominator;
        let y = 2.0 * point.y() / denominator;
        let z = hemisphere * (1.0 - radial_sq) / denominator;
        let normal = sphere.x_axis() * x + sphere.y_axis() * y + sphere.z_axis() * z;
        let point3 = center + normal * radius;
        let key = point_merge_key(point3, MERGE_GRID);
        global_ids[i] = *point_to_global.entry(key).or_insert_with(|| {
            let id = merged.positions.len() as u32;
            merged.positions.push(point3);
            merged.normals.push(normal);
            id
        });
    }

    let mut triangles = Vec::new();
    for (a, b, c) in cdt.triangles() {
        let projected_centroid = Point2::new(
            (cdt_vertices[a].x() + cdt_vertices[b].x() + cdt_vertices[c].x()) / 3.0,
            (cdt_vertices[a].y() + cdt_vertices[b].y() + cdt_vertices[c].y()) / 3.0,
        );
        // `remove_exterior` can retain an ear across a concave run of
        // boundary samples when constraints are nearly cocircular.  Such an
        // ear is disconnected from the patch and becomes a one-sided mesh
        // triangle.  The hemisphere chart is bijective, so the projected
        // centroid is an exact final inside/outside guard.
        if !in_patch(projected_centroid) {
            continue;
        }
        let mut triangle = [global_ids[a], global_ids[b], global_ids[c]];
        if triangle[0] == triangle[1] || triangle[1] == triangle[2] || triangle[0] == triangle[2] {
            continue;
        }
        let pa = merged.positions[triangle[0] as usize];
        let pb = merged.positions[triangle[1] as usize];
        let pc = merged.positions[triangle[2] as usize];
        let geometric = (pb - pa).cross(pc - pa);
        if geometric.length() <= 1e-20 {
            continue;
        }
        let radial_sq = projected_centroid
            .x()
            .mul_add(projected_centroid.x(), projected_centroid.y().powi(2));
        let denominator = 1.0 + radial_sq;
        let projected_x = 2.0 * projected_centroid.x() / denominator;
        let projected_y = 2.0 * projected_centroid.y() / denominator;
        let projected_z = hemisphere * (1.0 - radial_sq) / denominator;
        let outward = sphere.x_axis() * projected_x
            + sphere.y_axis() * projected_y
            + sphere.z_axis() * projected_z;
        // Preserve the CDT's coherent chart winding. Opposite hemisphere
        // charts have opposite orientation; decide the final outward sense
        // once for the whole run below. Independently flipping a folded
        // boundary facet would leave equal-directed internal edge uses.
        if hemisphere < 0.0 {
            triangle.swap(1, 2);
        }
        // Opposite hemispheres must not share a flat ear across their
        // equator: coincident-triangle removal would turn it into a hole.
        // Lift an interior sample through this hemisphere's chart instead.
        if [pa, pb, pc]
            .iter()
            .all(|p| (*p - center).dot(sphere.z_axis()).abs() <= hemisphere_tol)
        {
            let point3 = center + outward * radius;
            let key = point_merge_key(point3, MERGE_GRID);
            let interior_id = *point_to_global.entry(key).or_insert_with(|| {
                let id = merged.positions.len() as u32;
                merged.positions.push(point3);
                merged.normals.push(outward);
                id
            });
            for (a, b) in [
                (triangle[0], triangle[1]),
                (triangle[1], triangle[2]),
                (triangle[2], triangle[0]),
            ] {
                triangles.push([a, b, interior_id]);
            }
            continue;
        }
        triangles.push(triangle);
    }
    if triangles.is_empty() {
        return Ok(false);
    }

    let mut boundary_incidence: DetHashMap<(u32, u32), usize> = DetHashMap::default();
    for triangle in &triangles {
        for (a, b) in [
            (triangle[0], triangle[1]),
            (triangle[1], triangle[2]),
            (triangle[2], triangle[0]),
        ] {
            let key = if a < b { (a, b) } else { (b, a) };
            *boundary_incidence.entry(key).or_default() += 1;
        }
    }
    let boundary_keys: DetHashSet<(u32, u32)> = loop_ranges
        .iter()
        .flat_map(|&(start, end)| {
            (start..end).map(move |i| (i, start + (i + 1 - start) % (end - start)))
        })
        .map(|(a, b)| {
            let a = all_boundary[a];
            let b = all_boundary[b];
            if a < b { (a, b) } else { (b, a) }
        })
        .collect();
    if boundary_keys
        .iter()
        .any(|key| boundary_incidence.get(key) != Some(&1))
    {
        return Ok(false);
    }
    if boundary_incidence.iter().any(|(edge, &count)| {
        if boundary_keys.contains(edge) {
            count != 1
        } else {
            count != 2
        }
    }) {
        return Ok(false);
    }

    let index_start = merged.indices.len();
    for triangle in triangles {
        merged.indices.extend_from_slice(&triangle);
    }
    {
        // The CDT is coherently oriented in its bijective chart. Decide the
        // outward orientation once for the entire new face run.
        orient_triangle_run(
            merged,
            index_start,
            &|point| sphere.project_point(point),
            &|u, v| sphere.normal(u, v),
        );
        // A stereographic CDT has coherent chart winding, but its straight
        // 3D facets need not preserve that orientation near a curved trim.
        // The plane normal has constant dot product with radial offsets
        // over a facet, so a strict positive sign proves that entire facet
        // faces outward. Defer the whole attempt on any folded/flat facet;
        // never repair its winding independently of neighboring facets.
        for triangle in merged.indices[index_start..].chunks_exact(3) {
            let [a, b, c] =
                [triangle[0], triangle[1], triangle[2]].map(|id| merged.positions[id as usize]);
            let sense = remus_math::filtered::filtered_orient3d(a, b, c, center);
            if !sense.is_finite() || sense <= 0.0 {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Collect a face's outer-wire boundary as an ordered open loop of global
/// vertex ids, drawing samples from the shared edge pool when available and
/// sampling the edge geometry directly otherwise. Consecutive duplicates and
/// the closing duplicate are removed.
fn collect_boundary_loop(
    topo: &Topology,
    edges: &[remus_topology::wire::OrientedEdge],
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<Vec<u32>, crate::OperationsError> {
    let tol_dup = 1e-10;
    let mut boundary: Vec<u32> = Vec::new();

    let push_gid = |boundary: &mut Vec<u32>, merged: &TriangleMesh, gid: u32| {
        if let Some(&last) = boundary.last()
            && (last == gid
                || (merged.positions[last as usize] - merged.positions[gid as usize]).length()
                    < tol_dup)
        {
            return;
        }
        boundary.push(gid);
    };

    for oe in edges {
        let is_fwd = oe.is_forward();
        if let Some(global_ids) = edge_global_indices.get(&oe.edge().index()) {
            let ordered: Vec<u32> = if is_fwd {
                global_ids.clone()
            } else {
                global_ids.iter().rev().copied().collect()
            };
            for gid in ordered {
                push_gid(&mut boundary, merged, gid);
            }
        } else {
            let edge_data = topo.edge(oe.edge())?;
            let points = sample_edge(topo, edge_data, deflection, angular_tol, false)?;
            let ordered: Vec<Point3> = if is_fwd {
                points
            } else {
                points.into_iter().rev().collect()
            };
            for pt in ordered {
                let key = point_merge_key(pt, MERGE_GRID);
                let gid = *point_to_global.entry(key).or_insert_with(|| {
                    let idx = merged.positions.len() as u32;
                    merged.positions.push(pt);
                    merged.normals.push(Vec3::new(0.0, 0.0, 0.0));
                    idx
                });
                push_gid(&mut boundary, merged, gid);
            }
        }
    }

    if boundary.len() > 2
        && let (Some(&first), Some(&last)) = (boundary.first(), boundary.last())
        && (first == last
            || (merged.positions[first as usize] - merged.positions[last as usize]).length()
                < tol_dup)
    {
        boundary.pop();
    }
    Ok(boundary)
}

/// Tessellate a periodic NURBS polar cap from its shared rim.
///
/// Exact rational sphere patches, and their affine ellipsoid images, collapse
/// one end of the v-domain to a pole. Their single rim projects to a zero-area
/// UV loop, so generic CDT emits no triangles; the standalone NURBS grid then
/// re-samples that rim independently and cracks it. This path reuses every
/// shared rim vertex and closes structured interior rings at the pole.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn tessellate_nurbs_pole_cap_shared(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Nurbs(surface) = face_data.surface() else {
        return Ok(false);
    };
    if !face_data.inner_wires().is_empty() || !surface.is_periodic_u() {
        return Ok(false);
    }

    let ((u_min, u_max), (v_min, v_max)) = (surface.domain_u(), surface.domain_v());
    if u_max <= u_min || v_max <= v_min {
        return Ok(false);
    }
    let radius = nurbs_estimated_radius(surface);
    let pole_tol = radius.mul_add(1e-8, 1e-12);
    let endpoint_spread = |v: f64| {
        let first = surface.evaluate(u_min, v);
        (1..=4)
            .map(|i| {
                let u = (f64::from(i) / 4.0).mul_add(u_max - u_min, u_min);
                (surface.evaluate(u, v) - first).length()
            })
            .fold(0.0_f64, f64::max)
    };
    let low_is_pole = endpoint_spread(v_min) <= pole_tol;
    let high_is_pole = endpoint_spread(v_max) <= pole_tol;
    let (pole_v, boundary_v) = match (low_is_pole, high_is_pole) {
        (true, false) => (v_min, v_max),
        (false, true) => (v_max, v_min),
        _ => return Ok(false),
    };

    let pos_save = merged.positions.len();
    let nrm_save = merged.normals.len();
    let idx_save = merged.indices.len();
    let boundary = collect_boundary_loop(
        topo,
        topo.wire(face_data.outer_wire())?.edges(),
        deflection,
        angular_tol,
        edge_global_indices,
        merged,
        point_to_global,
    )?;
    let decline = |merged: &mut TriangleMesh, point_to_global: &mut PointMergeMap| {
        merged.positions.truncate(pos_save);
        merged.normals.truncate(nrm_save);
        merged.indices.truncate(idx_save);
        point_to_global.retain(|_, gid| (*gid as usize) < pos_save);
        Ok(false)
    };
    if boundary.len() < 3 {
        return decline(merged, point_to_global);
    }

    let projection_tol = radius.mul_add(1e-8, 1e-12);
    let v_tol = (v_max - v_min) * 1e-6;
    let mut seen = DetHashSet::default();
    let mut ring = Vec::with_capacity(boundary.len());
    let mut boundary_normals = Vec::with_capacity(boundary.len());
    for gid in boundary {
        if !seen.insert(gid) {
            continue;
        }
        let point = merged.positions[gid as usize];
        let Ok(projected) =
            remus_math::nurbs::projection::project_point_to_surface(surface, point, projection_tol)
        else {
            return decline(merged, point_to_global);
        };
        if projected.distance > projection_tol || (projected.v - boundary_v).abs() > v_tol {
            return decline(merged, point_to_global);
        }
        let angle = (std::f64::consts::TAU * (projected.u - u_min) / (u_max - u_min))
            .rem_euclid(std::f64::consts::TAU);
        ring.push((angle, gid));
        let Ok(normal) = surface.normal(projected.u, projected.v) else {
            return decline(merged, point_to_global);
        };
        boundary_normals.push((gid, normal));
    }
    if ring.len() < 3 {
        return decline(merged, point_to_global);
    }
    ring.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let max_gap = ring
        .windows(2)
        .map(|pair| pair[1].0 - pair[0].0)
        .chain(std::iter::once(
            ring[0].0 + std::f64::consts::TAU - ring[ring.len() - 1].0,
        ))
        .fold(0.0_f64, f64::max);
    if max_gap > std::f64::consts::PI {
        return decline(merged, point_to_global);
    }

    let n_v = segments_for_chord_deviation_a(
        radius,
        std::f64::consts::FRAC_PI_2,
        deflection,
        angular_tol,
        true,
    )
    .max(1);
    let n_u = ring.len().max(segments_for_chord_deviation_a(
        radius,
        std::f64::consts::TAU,
        deflection,
        angular_tol,
        true,
    ));
    if validate_interior_grid_size(n_u, n_v).is_err() {
        return decline(merged, point_to_global);
    }
    for (gid, normal) in boundary_normals {
        merged.normals[gid as usize] = normal;
    }

    let emit = |merged: &mut TriangleMesh, a: u32, b: u32, c: u32| {
        if a == b || b == c || a == c {
            return;
        }
        let (pa, pb, pc) = (
            merged.positions[a as usize],
            merged.positions[b as usize],
            merged.positions[c as usize],
        );
        let geometric = (pb - pa).cross(pc - pa);
        if geometric.length() < 1e-20 {
            return;
        }
        let outward =
            merged.normals[a as usize] + merged.normals[b as usize] + merged.normals[c as usize];
        let mut triangle = [a, b, c];
        if geometric.dot(outward) < 0.0 {
            triangle.swap(1, 2);
        }
        merged.indices.extend_from_slice(&triangle);
    };

    let mut previous = ring;
    for iv in 1..n_v {
        let t = iv as f64 / n_v as f64;
        let v = boundary_v + (pole_v - boundary_v) * t;
        let mut row = Vec::with_capacity(n_u);
        for iu in 0..n_u {
            let fraction = iu as f64 / n_u as f64;
            let u = fraction.mul_add(u_max - u_min, u_min);
            let (point, normal) = surface.point_and_normal(u, v);
            let normal = normal?;
            let key = point_merge_key(point, MERGE_GRID);
            let gid = *point_to_global.entry(key).or_insert_with(|| {
                let index = merged.positions.len() as u32;
                merged.positions.push(point);
                merged.normals.push(normal);
                index
            });
            row.push((std::f64::consts::TAU * fraction, gid));
        }
        stitch_rings(merged, &previous, &row, &emit);
        previous = row;
    }

    let pole = surface.evaluate(u_min, pole_v);
    let near_pole_v = boundary_v + (pole_v - boundary_v) * (1.0 - 1e-6);
    let fallback_normal = (pole
        - Point3::new(
            previous
                .iter()
                .map(|entry| merged.positions[entry.1 as usize].x())
                .sum::<f64>()
                / previous.len() as f64,
            previous
                .iter()
                .map(|entry| merged.positions[entry.1 as usize].y())
                .sum::<f64>()
                / previous.len() as f64,
            previous
                .iter()
                .map(|entry| merged.positions[entry.1 as usize].z())
                .sum::<f64>()
                / previous.len() as f64,
        ))
    .normalize()
    .unwrap_or(Vec3::new(0.0, 0.0, 1.0));
    let pole_normal = surface
        .normal(f64::midpoint(u_min, u_max), near_pole_v)
        .unwrap_or(fallback_normal);
    let pole_key = point_merge_key(pole, MERGE_GRID);
    let pole_gid = *point_to_global.entry(pole_key).or_insert_with(|| {
        let index = merged.positions.len() as u32;
        merged.positions.push(pole);
        merged.normals.push(pole_normal);
        index
    });
    for index in 0..previous.len() {
        emit(
            merged,
            previous[index].1,
            previous[(index + 1) % previous.len()].1,
            pole_gid,
        );
    }
    Ok(merged.indices.len() > idx_save)
}

/// A native conic loop must close by vertex identity and lie on the sphere
/// over its whole support. The quadratic coefficient residual bounds every
/// parameter value, including extrema between shared samples.
fn sphere_conic_loop_on_sphere(
    topo: &Topology,
    sphere: &remus_math::surfaces::SphericalSurface,
    edges: &[remus_topology::wire::OrientedEdge],
) -> Result<bool, crate::OperationsError> {
    if edges.is_empty() {
        return Ok(false);
    }
    for (i, oriented) in edges.iter().enumerate() {
        let edge = topo.edge(oriented.edge())?;
        let next_use = edges[(i + 1) % edges.len()];
        let next = topo.edge(next_use.edge())?;
        let end = if oriented.is_forward() {
            edge.end()
        } else {
            edge.start()
        };
        let next_start = if next_use.is_forward() {
            next.start()
        } else {
            next.end()
        };
        let Some(c) = sphere_boundary_conic(edge.curve()) else {
            return Ok(false);
        };
        // strict_domain limits open arcs to one turn and checks numerical
        // closure for anchored full turns, whose span can round above TAU.
        if end != next_start || edge.strict_domain().is_err() {
            return Ok(false);
        }
        let d = c.center - sphere.center();
        let u = c.u * c.a;
        let v = c.v * c.b;
        let radius_sq = sphere.radius().powi(2);
        let residual = (d.dot(d) + (u.dot(u) + v.dot(v)) * 0.5 - radius_sq).abs()
            + 2.0 * (d.dot(u).abs() + d.dot(v).abs())
            + (u.dot(u) - v.dot(v)).abs() * 0.5
            + u.dot(v).abs();
        let roundoff = 128.0 * f64::EPSILON * (d.dot(d) + u.dot(u) + v.dot(v) + radius_sq);
        if !(residual + roundoff).is_finite()
            || (residual + roundoff).next_up()
                > sphere.radius() * remus_math::tolerance::Tolerance::new().linear / 8.0
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Certify `R - tolerance <= |C(t) - center| <= R + tolerance` over a whole
/// positive-weight NURBS piece. On each Bezier segment with homogeneous
/// coefficients `w_i (P_i - center)`, the degree-`2p` polynomial
/// `|A(t) - center w(t)|^2 - rho^2 w(t)^2` equals
/// `(|C(t) - center|^2 - rho^2) w(t)^2`; with `w > 0` its sign is the radial
/// sign, and its Bernstein coefficients enclose it. Both bands must hold
/// with a forward rounding reserve on every coefficient; anything else
/// returns `false` (the caller subdivides or declines).
fn sphere_nurbs_radial_band_certified(
    piece: &remus_math::nurbs::curve::NurbsCurve,
    sphere: &remus_math::surfaces::SphericalSurface,
    tolerance: f64,
) -> bool {
    let Ok(segments) = remus_math::nurbs::decompose::curve_to_bezier_segments(piece) else {
        return false;
    };
    let center = sphere.center();
    let center_size = center.x().abs() + center.y().abs() + center.z().abs();
    let inner = (sphere.radius() - tolerance).max(0.0).powi(2);
    let outer = (sphere.radius() + tolerance).powi(2);
    let binomial = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    for segment in &segments {
        let points = segment.control_points();
        let weights = segment.weights();
        let degree = points.len().saturating_sub(1);
        if degree == 0 || weights.len() != points.len() || weights.iter().any(|&w| w <= 0.0) {
            return false;
        }
        let offsets: Vec<_> = points.iter().map(|&p| p - center).collect();
        let sizes: Vec<f64> = points
            .iter()
            .map(|p| p.x().abs() + p.y().abs() + p.z().abs() + center_size)
            .collect();
        for k in 0..=2 * degree {
            let scale = binomial(2 * degree, k);
            let (mut low, mut high, mut error) = (0.0_f64, 0.0_f64, 0.0_f64);
            for i in k.saturating_sub(degree)..=k.min(degree) {
                let j = k - i;
                let factor =
                    binomial(degree, i) * binomial(degree, j) / scale * weights[i] * weights[j];
                let dot = offsets[i].dot(offsets[j]);
                low += factor * (dot - inner);
                high += factor * (dot - outer);
                // Differences, products and the short sum: a generous
                // forward bound on each term's absolute rounding.
                error += factor * (sizes[i] * sizes[j] + outer);
            }
            let reserve = 256.0 * f64::EPSILON * error;
            if !low.is_finite() || !high.is_finite() || !reserve.is_finite() {
                return false;
            }
            if low - reserve < 0.0 || high + reserve > 0.0 {
                return false;
            }
        }
    }
    true
}

/// Certify a positive-weight NURBS loop inside one spherical hemisphere.
/// Subdivision tightens convex-hull radial bounds without changing the curve;
/// unresolved, off-sphere, or out-of-hemisphere carriers decline.
fn sphere_nurbs_loop_in_hemisphere(
    topo: &Topology,
    sphere: &remus_math::surfaces::SphericalSurface,
    edges: &[remus_topology::wire::OrientedEdge],
    side: f64,
) -> Result<bool, crate::OperationsError> {
    if edges.is_empty() {
        return Ok(false);
    }
    for (index, oriented) in edges.iter().enumerate() {
        let edge = topo.edge(oriented.edge())?;
        let next_use = edges[(index + 1) % edges.len()];
        let next = topo.edge(next_use.edge())?;
        if oriented.oriented_end(edge) != next_use.oriented_start(next) {
            return Ok(false);
        }
        let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
            return Ok(false);
        };
        if curve.validate().is_err() || curve.degree() > 12 || edge.strict_domain().is_err() {
            return Ok(false);
        }
        let tolerance = edge
            .tolerance()
            .unwrap_or(remus_math::tolerance::Tolerance::new().linear);
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return Ok(false);
        }
        let minimum_weight = curve
            .weights()
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        let maximum_weight = curve.weights().iter().copied().fold(0.0_f64, f64::max);
        if minimum_weight < maximum_weight * 0.5 {
            return Ok(false);
        }
        let mut pending = vec![(curve.clone(), 0)];
        let mut work = 0;
        while let Some((piece, depth)) = pending.pop() {
            work += 1;
            if work > 16_384 {
                return Ok(false);
            }
            let (a, b) = piece.domain();
            let Some(axis) = (piece.evaluate(f64::midpoint(a, b)) - sphere.center())
                .normalize()
                .ok()
            else {
                return Ok(false);
            };
            let mut lower = f64::INFINITY;
            let mut upper = 0.0_f64;
            let mut magnitude = sphere.radius();
            for &point in piece.control_points() {
                let offset = point - sphere.center();
                if side * offset.dot(sphere.z_axis()) < -sphere.radius() * 1e-8 {
                    return Ok(false);
                }
                lower = lower.min(offset.dot(axis));
                upper = upper.max(offset.length());
                magnitude = magnitude.max(point.x().abs() + point.y().abs() + point.z().abs());
            }
            // Reserve roundoff for the bounded degree, weight ratio and
            // subdivision depth; difficult weight conditioning declines.
            let rounding = 4096.0
                * f64::EPSILON
                * (magnitude
                    + sphere.center().x().abs()
                    + sphere.center().y().abs()
                    + sphere.center().z().abs());
            if !rounding.is_finite() || rounding >= tolerance {
                return Ok(false);
            }
            if ((piece.evaluate(f64::midpoint(a, b)) - sphere.center()).length() - sphere.radius())
                .abs()
                > tolerance + rounding
            {
                return Ok(false);
            }
            if lower - rounding >= sphere.radius() - tolerance
                && upper + rounding <= sphere.radius() + tolerance
            {
                continue;
            }
            // A hull cannot beat the chord sagitta, so its piece count grows
            // with the square root of radius over tolerance. The rational
            // radial residual's Bernstein coefficients bound the curve
            // itself; try them before subdividing further.
            if sphere_nurbs_radial_band_certified(&piece, sphere, tolerance) {
                continue;
            }
            if depth >= 16 {
                return Ok(false);
            }
            let Ok((left, right)) =
                remus_math::nurbs::knot_ops::curve_split(&piece, f64::midpoint(a, b))
            else {
                return Ok(false);
            };
            pending.push((right, depth + 1));
            pending.push((left, depth + 1));
        }
    }
    Ok(true)
}

/// Several inner loops of one hemisphere must bound disjoint holes: no
/// sample of one loop may lie inside, or coincide with a sample of, another
/// in the hemisphere's stereographic chart (bijective there). Crossing
/// chords without such a sample still fail the patch's strict incidence
/// guard; this check declines nested and overlapping loops before the CDT.
fn sphere_holes_separated(
    sphere: &remus_math::surfaces::SphericalSurface,
    side: f64,
    holes: &[Vec<u32>],
    positions: &[remus_math::vec::Point3],
) -> bool {
    if holes.len() < 2 {
        return true;
    }
    let chart = |gid: u32| {
        let offset = positions[gid as usize] - sphere.center();
        let radius = sphere.radius();
        let denominator = side.mul_add(offset.dot(sphere.z_axis()) / radius, 1.0);
        (denominator.is_finite() && denominator > 1e-12).then(|| {
            remus_math::vec::Point2::new(
                offset.dot(sphere.x_axis()) / radius / denominator,
                offset.dot(sphere.y_axis()) / radius / denominator,
            )
        })
    };
    let mut polygons = Vec::with_capacity(holes.len());
    for hole in holes {
        let Some(points) = hole
            .iter()
            .map(|&gid| chart(gid))
            .collect::<Option<Vec<_>>>()
        else {
            return false;
        };
        polygons.push(points);
    }
    let rings: Vec<Vec<(f64, f64)>> = polygons
        .iter()
        .map(|points| points.iter().map(|p| (p.x(), p.y())).collect())
        .collect();
    for (i, hole) in holes.iter().enumerate() {
        for (j, other) in holes.iter().enumerate() {
            if i == j {
                continue;
            }
            if hole.iter().any(|gid| other.contains(gid))
                || polygons[i]
                    .iter()
                    .any(|&point| point_in_polygon_2d(&rings[j], point))
            {
                return false;
            }
        }
    }
    true
}

/// A plane clipping a hemisphere leaves an equatorial arc and a small
/// circle arc (either may be partitioned). Along the equator the bounded
/// region lies to the left of the directed arc, so its sense selects the
/// pole even when the clipping arc cuts off that pole. Check the *whole*
/// outer loop against that hemisphere before using its stereographic chart.
fn clipped_equator_side(
    topo: &Topology,
    sphere: &remus_math::surfaces::SphericalSurface,
    outer: &[OrientedEdge],
) -> Result<Option<f64>, crate::OperationsError> {
    if !sphere_conic_loop_on_sphere(topo, sphere, outer)? {
        return Ok(None);
    }
    let mut side = None;
    let mut clipped = false;
    for oriented in outer {
        let edge = topo.edge(oriented.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(None);
        };
        if (circle.center() - sphere.center()).length() > sphere.radius() * 1e-10
            || circle.normal().cross(sphere.z_axis()).length() > 1e-10
        {
            clipped = true;
            continue;
        }
        let (a, b) = crate::authoritative_edge_domain(edge, "clipped equator")?;
        let turn = (b - a)
            * circle.u_axis().cross(circle.v_axis()).dot(sphere.z_axis())
            * if oriented.is_forward() { 1.0 } else { -1.0 };
        if !turn.is_finite() || turn == 0.0 || side.is_some_and(|s| s * turn < 0.0) {
            return Ok(None);
        }
        side = Some(turn.signum());
    }
    if clipped
        && let Some(sign) = side
        && sphere_native_arcs_in_hemisphere(topo, sphere, outer, sign)?
    {
        return Ok(side);
    }
    Ok(None)
}

/// A complete or clipped native equator and qualified holes bound a
/// hemisphere patch. Each inner loop must be a native conic or certified NURBS
/// loop on the same hemisphere, sampled strictly inside the equator and
/// outside every other inner loop. Project from the excluded pole, constrain
/// all shared loops, and accept only a triangulation with every boundary
/// segment once, every interior segment twice, and one coherent outward
/// facet orientation. Other holed spherical faces keep dispatch.
#[allow(clippy::too_many_arguments)]
fn tessellate_sphere_holed_hemisphere_shared(
    topo: &Topology,
    face: &remus_topology::face::Face,
    sphere: &remus_math::surfaces::SphericalSurface,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    if face.inner_wires().is_empty() {
        return Ok(false);
    }
    let equator = remus_topology::face::Face::new(
        face.outer_wire(),
        Vec::new(),
        FaceSurface::Sphere(sphere.clone()),
    );
    let outer = topo.wire(face.outer_wire())?;
    let equator_side = analytic_sphere_equator_direction(topo, &equator)?;
    let side = if let Some(side) = equator_side {
        side
    } else if outer.is_closed()
        && let Some(side) = clipped_equator_side(topo, sphere, outer.edges())?
    {
        side
    } else {
        return Ok(false);
    };
    let mut hole_wires = Vec::with_capacity(face.inner_wires().len());
    for &wire in face.inner_wires() {
        let hole_edges = topo.wire(wire)?.edges();
        let native_conic = sphere_conic_loop_on_sphere(topo, sphere, hole_edges)?
            && sphere_native_arcs_in_hemisphere(topo, sphere, hole_edges, side)?;
        if !native_conic && !sphere_nurbs_loop_in_hemisphere(topo, sphere, hole_edges, side)? {
            return Ok(false);
        }
        hole_wires.push(hole_edges);
    }
    let pos_save = merged.positions.len();
    let nrm_save = merged.normals.len();
    let idx_save = merged.indices.len();
    let result = (|| {
        let boundary = collect_boundary_loop(
            topo,
            outer.edges(),
            deflection,
            angular_tol,
            edge_global_indices,
            merged,
            point_to_global,
        )?;
        if equator_side.is_none()
            && sphere_boundary_hemisphere(sphere, &boundary, &merged.positions) != Some(side)
        {
            return Ok(false);
        }
        let mut holes = Vec::with_capacity(hole_wires.len());
        for hole_edges in &hole_wires {
            let hole = collect_boundary_loop(
                topo,
                hole_edges,
                deflection,
                angular_tol,
                edge_global_indices,
                merged,
                point_to_global,
            )?;
            if sphere_boundary_hemisphere(sphere, &hole, &merged.positions) != Some(side) {
                return Ok(false);
            }
            holes.push(hole);
        }
        if !sphere_holes_separated(sphere, side, &holes, &merged.positions) {
            return Ok(false);
        }
        fill_sphere_hemisphere_patch_impl(
            sphere,
            &boundary,
            &holes,
            Some(side),
            deflection,
            angular_tol,
            merged,
            point_to_global,
        )
    })();
    if !matches!(result, Ok(true)) {
        merged.positions.truncate(pos_save);
        merged.normals.truncate(nrm_save);
        merged.indices.truncate(idx_save);
        point_to_global.retain(|_, gid| (*gid as usize) < pos_save);
    }
    // The old generic holed-face dispatch also deferred failed CDT math
    // attempts to its established fallback. Keep that behavior, while
    // topology and resource-policy errors remain visible to the caller.
    match result {
        Err(crate::OperationsError::Math(_)) => Ok(false),
        result => result,
    }
}

/// Tessellate a sphere face with inner wires from a point off the face,
/// whatever poles of the stored frame it holds or its loops go round (see
/// `sphere_region_patch`). Returns `Ok(false)`, leaving the mesh and the
/// merge map as they were, for a face it cannot fill.
#[allow(clippy::too_many_arguments)]
fn tessellate_sphere_region_shared(
    topo: &Topology,
    (face_id, body): (FaceId, &BodyShells),
    face: &remus_topology::face::Face,
    sphere: &remus_math::surfaces::SphericalSurface,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let pos_save = merged.positions.len();
    let result = (|| {
        let mut loops = Vec::with_capacity(1 + face.inner_wires().len());
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            loops.push(collect_boundary_loop(
                topo,
                topo.wire(wire)?.edges(),
                deflection,
                angular_tol,
                edge_global_indices,
                merged,
                point_to_global,
            )?);
        }
        if is_stored_turned(topo, face_id, sphere, &loops, &merged.positions, body) {
            for ring in &mut loops {
                ring.reverse();
            }
        }
        Ok(fill_sphere_region_patch(
            sphere,
            &loops,
            deflection,
            angular_tol,
            merged,
            point_to_global,
        ))
    })();
    if !matches!(result, Ok(true)) && merged.positions.len() > pos_save {
        merged.positions.truncate(pos_save);
        merged.normals.truncate(pos_save);
        point_to_global.retain(|_, gid| (*gid as usize) < pos_save);
    }
    result
}

/// Tessellate qualified spherical caps and holed native hemispheres.
///
/// Constant-latitude polar caps use structured latitude rows. Other suitable
/// caps (for example, the corner ball patch a fillet leaves at a box corner)
/// use a structured web. The CDT path degrades on these caps: their boundary
/// arcs project to (near-)collinear UV polylines, and collinear constraint
/// chains drive the planar CDT into zero-UV-area triangles that carry real 3D
/// area (rendered as flaps across the cap) and, at unlucky deflections, cracks.
/// Both structured paths reuse the shared edge-pool vertices verbatim, so seams
/// stay watertight by construction. The latitude-cap path accepts exact circular
/// rims, or faces whose solid-level adjacency finds a trimmed face on the same
/// sphere. Primitive spheres with polygonal equators retain their existing
/// dispatch and triangle semantics.
///
/// A complete or clipped equator with qualified disjoint inner loops uses the
/// bounded hemisphere chart above. Other inner-wire faces defer unchanged.
///
/// `region` names the face and the body it is meshed for, when the general fill
/// over its own loops may take it: a face meshed alone has no neighbours to read
/// its side off. A mesh whose rims are sampled apart from the solid's shared
/// samples must not come from that fill either: it would close over a face the
/// shared samples left open, with nothing to tell the caller.
///
/// Returns `Ok(true)` when the face was tessellated here;
/// `Ok(false)` defers to the CDT/snap path.
#[allow(clippy::too_many_arguments)]
pub(super) fn tessellate_sphere_cap_shared(
    topo: &Topology,
    region: Option<(FaceId, &BodyShells)>,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    allow_latitude_cap: bool,
    allow_analytic_hemisphere: bool,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Sphere(sphere) = face_data.surface() else {
        return Ok(false);
    };
    if !face_data.inner_wires().is_empty() {
        return Ok(tessellate_sphere_holed_hemisphere_shared(
            topo,
            face_data,
            sphere,
            deflection,
            angular_tol,
            edge_global_indices,
            merged,
            point_to_global,
        )? || match region {
            Some(face) => tessellate_sphere_region_shared(
                topo,
                face,
                face_data,
                sphere,
                deflection,
                angular_tol,
                edge_global_indices,
                merged,
                point_to_global,
            )?,
            None => false,
        });
    }

    let wire = topo.wire(face_data.outer_wire())?;
    let mut cap_edges = wire.edges().to_vec();
    // A circular rim plus a doubled pole seam bounds the same geometric
    // patch as the rim alone. The seam contributes no physical boundary.
    if cap_edges.len() == 3 {
        for i in 0..3 {
            let rim = topo.edge(cap_edges[i].edge())?;
            let a = cap_edges[(i + 1) % 3];
            let b = cap_edges[(i + 2) % 3];
            if rim.start() == rim.end()
                && matches!(rim.curve(), EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_))
                && a.edge() == b.edge()
                && a.is_forward() != b.is_forward()
            {
                cap_edges = vec![cap_edges[i]];
                break;
            }
        }
    }

    if allow_analytic_hemisphere && analytic_sphere_equator_direction(topo, face_data)?.is_some() {
        return Ok(false);
    }

    let pos_save = merged.positions.len();
    let idx_save = merged.indices.len();
    let boundary = collect_boundary_loop(
        topo,
        &cap_edges,
        deflection,
        angular_tol,
        edge_global_indices,
        merged,
        point_to_global,
    )?;
    // An exact circular rim can bound the larger cap, whose interior is on
    // the opposite side from its boundary centroid. Its traversal selects
    // the pole; the latitude filler verifies the full constant-latitude ring.
    let mut circular_rim = true;
    let mut rim_axis = None;
    for oriented in &cap_edges {
        let axis = match topo.edge(oriented.edge())?.curve() {
            EdgeCurve::Circle(circle) => circle.normal(),
            // Rigid transforms can retain circular conics as equal-axis
            // ellipses through floating-point roundoff. The latitude filler
            // still verifies every boundary sample against the sphere.
            EdgeCurve::Ellipse(ellipse)
                if remus_math::tolerance::Tolerance::new()
                    .approx_eq(ellipse.semi_major(), ellipse.semi_minor()) =>
            {
                ellipse.normal()
            }
            // B24: exhaustive over `EdgeCurve` — circles and
            // equal-axis ellipses supply the rim axis above; lines,
            // NURBS, genuine ellipses, and open conics end the rim.
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => {
                circular_rim = false;
                break;
            }
        };
        rim_axis.get_or_insert(axis);
    }
    // Sphere frames need not follow rigid rotations; an exact rim supplies
    // its own pole axis without changing the sphere's geometric carrier.
    if !circular_rim {
        rim_axis = None;
    }
    let hemisphere_sphere =
        sphere_hemisphere_chart(topo, sphere, &cap_edges, &boundary, &merged.positions)?;
    let latitude_sphere = rim_axis
        .map(|axis| {
            remus_math::surfaces::SphericalSurface::with_axis(
                sphere.center(),
                sphere.radius(),
                axis,
            )
        })
        .transpose()?;
    // The web and the hemisphere patch fill the side of the loop that fits a
    // hemisphere, whichever way the wire runs: a face on the other side goes
    // to the fillers that follow the wire first.
    let mut rings = [boundary.clone()];
    if region.is_some_and(|(face, body)| {
        is_stored_turned(topo, face, sphere, &rings, &merged.positions, body)
    }) {
        rings[0].reverse();
    }
    let ring = &rings[0];
    let wide = region.is_some() && bounds_wide_side(sphere, ring, &merged.positions);
    // The same for a face that holds both poles, or meets one.
    let pole = region.map(|_| holds_a_pole(sphere, ring, &merged.positions));
    let holds_pole = pole.is_some_and(|held| held.unwrap_or(wide));
    // A loop through a pole is no loop of the chart either: a wedge between
    // two meridians has both poles for corners, and the chart cannot tell on
    // which side of it either lies.
    let meets_pole = pole == Some(None);
    let past_a_cap = wide
        && sphere_cap_rim(
            sphere.center(),
            sphere.radius(),
            &boundary,
            &merged.positions,
        )
        .is_some();
    let fill_region = |merged: &mut TriangleMesh, map: &mut PointMergeMap| {
        fill_sphere_region_patch(sphere, &rings, deflection, angular_tol, merged, map)
    };
    // A patch whose loop winds once around the carrier's polar axis
    // holds a pole: the parametric CDT below closes its unwrapped loop
    // with a chord and meshes the complementary lens instead (B40).
    let fill_pole = |merged: &mut TriangleMesh, map: &mut PointMergeMap| {
        super::sphere_pole_patch::fill_sphere_pole_winding_patch(
            sphere,
            ring,
            deflection,
            angular_tol,
            merged,
            map,
        )
    };
    if ((allow_latitude_cap || circular_rim)
        && fill_sphere_latitude_cap(
            latitude_sphere.as_ref().unwrap_or(sphere),
            ring,
            deflection,
            angular_tol,
            merged,
            point_to_global,
        ))
        || (wide
            && ((!past_a_cap && fill_pole(merged, point_to_global))
                || ((past_a_cap || holds_pole) && fill_region(merged, point_to_global))))
        || fill_sphere_cap_web(
            sphere.center(),
            sphere.radius(),
            &boundary,
            deflection,
            angular_tol,
            merged,
            point_to_global,
        )
        || match hemisphere_sphere.as_ref() {
            Some(chart) => fill_sphere_hemisphere_patch(
                chart,
                &boundary,
                deflection,
                angular_tol,
                merged,
                point_to_global,
            )?,
            None => false,
        }
        || fill_pole(merged, point_to_global)
        || (!wide && (holds_pole || meets_pole) && fill_region(merged, point_to_global))
    {
        Ok(true)
    } else {
        // Roll back any boundary vertices this attempt interned so the CDT
        // path starts from the same state it would have seen.
        merged.positions.truncate(pos_save);
        merged.normals.truncate(pos_save);
        merged.indices.truncate(idx_save);
        point_to_global.retain(|_, v| (*v as usize) < pos_save);
        Ok(false)
    }
}

/// Tessellate a trimmed sphere face standalone (single-face path), returning
/// per-vertex UVs.
///
/// The rectangular UV sweep in `tessellate_with_uvs_a` covers the boundary's
/// UV bounding box, which over-covers any sphere face whose boundary is not
/// iso-parametric — e.g. the spherical vertex-blend cap a fillet leaves at a
/// box corner (three arcs, none at constant `u` or `v`). This path samples the
/// wire itself and fills the cap with the structured web (falling back to the
/// boundary-constrained CDT for boundaries the web declines), then rebuilds
/// every vertex normal exactly from the surface.
///
/// Returns `None` when neither path produces triangles; the caller falls back
/// to the rectangular sweep so behavior never degrades.
#[allow(clippy::too_many_arguments)]
pub(super) fn tessellate_trimmed_sphere_uvs(
    topo: &Topology,
    face_id: FaceId,
    face_data: &remus_topology::face::Face,
    sphere: &remus_math::surfaces::SphericalSurface,
    deflection: f64,
    angular_tol: f64,
    try_cdt: bool,
    allow_analytic_hemisphere: bool,
    body: Option<&BodyShells>,
) -> Option<super::TriangleMeshUV> {
    let empty_pool: DetHashMap<usize, Vec<u32>> = DetHashMap::default();
    let mut merged = TriangleMesh::default();
    let mut point_to_global = PointMergeMap::default();

    let web_ok = tessellate_sphere_cap_shared(
        topo,
        body.map(|body| (face_id, body)),
        face_data,
        deflection,
        angular_tol,
        false,
        allow_analytic_hemisphere,
        &empty_pool,
        &mut merged,
        &mut point_to_global,
    )
    .unwrap_or(false);

    if !web_ok {
        if !try_cdt {
            return None;
        }
        let result = tessellate_nonplanar_cdt(
            topo,
            face_id,
            face_data,
            deflection,
            angular_tol,
            false,
            false,
            &empty_pool,
            &mut merged,
            &mut point_to_global,
        );
        if result.is_err() {
            return None;
        }
    }
    if merged.indices.is_empty() {
        return None;
    }

    let mut uvs = Vec::with_capacity(merged.positions.len());
    for i in 0..merged.positions.len() {
        let (u, v) = sphere.project_point(merged.positions[i]);
        uvs.push([u, v]);
        merged.normals[i] = sphere.normal(u, v);
    }
    Some(super::TriangleMeshUV { mesh: merged, uvs })
}

/// Check if a 2D point is inside a polygon defined by (u, v) coordinates.
/// Uses the winding number algorithm for robustness.
pub(super) fn point_in_polygon_2d(polygon: &[(f64, f64)], pt: remus_math::vec::Point2) -> bool {
    let mut winding = 0i32;
    let mut segment = |(xi, yi): (f64, f64), (xj, yj): (f64, f64)| {
        if yi <= pt.y() {
            if yj > pt.y() {
                let cross = (xj - xi) * (pt.y() - yi) - (pt.x() - xi) * (yj - yi);
                if cross > 0.0 {
                    winding += 1;
                }
            }
        } else if yj <= pt.y() {
            let cross = (xj - xi) * (pt.y() - yi) - (pt.x() - xi) * (yj - yi);
            if cross < 0.0 {
                winding -= 1;
            }
        }
    };
    // Segment k runs from vertex k to vertex k + 1, the last one back to the
    // first: the same segments in the same order as indexing `(k + 1) % n`.
    for pair in polygon.windows(2) {
        segment(pair[0], pair[1]);
    }
    if let (Some(&last), Some(&first)) = (polygon.last(), polygon.first()) {
        segment(last, first);
    }
    winding != 0
}

/// [`point_in_polygon_2d`] for every point `(x, y)` of one row, `xs`
/// non-decreasing.
///
/// Each segment the row crosses adds its winding step to a prefix of the
/// row: its crossing test `cross > 0` (upward) or `cross < 0` (downward)
/// evaluates the same rounded expression as [`point_in_polygon_2d`], and that
/// expression is monotone in `x` (IEEE subtraction and multiplication by a
/// fixed operand are monotone), so the points that pass are a prefix found by
/// bisection. The answers are exactly the per-point test's, at
/// `O(segments * log(row))` per row instead of `O(segments * row)`.
pub(super) fn polygon_row_contains(polygon: &[(f64, f64)], xs: &[f64], y: f64) -> Vec<bool> {
    let n = polygon.len();
    // `steps[k]` is the winding change between point k - 1 and point k.
    let mut steps = vec![0_i32; xs.len() + 1];
    for i in 0..n {
        let j = (i + 1) % n;
        let (xi, yi) = polygon[i];
        let (xj, yj) = polygon[j];
        let cross = |x: f64| (xj - xi) * (y - yi) - (x - xi) * (yj - yi);
        let (passes, step): (usize, i32) = if yi <= y {
            if yj > y {
                (xs.partition_point(|&x| cross(x) > 0.0), 1)
            } else {
                continue;
            }
        } else if yj <= y {
            (xs.partition_point(|&x| cross(x) < 0.0), -1)
        } else {
            continue;
        };
        steps[0] += step;
        steps[passes] -= step;
    }
    let mut winding = 0;
    xs.iter()
        .zip(&steps)
        .map(|(_, &step)| {
            winding += step;
            winding != 0
        })
        .collect()
}

/// [`classify_dense_candidate`] for every candidate of one dense-band row
/// (one `v`), from two per-row segment lists instead of a whole-boundary scan
/// per candidate.
///
/// Only a segment straddling `v` (the winding loop's two branches, read on
/// `v` alone) can change a row candidate's winding number, so each candidate
/// sums its signed crossings over those segments; the sum is the same in any
/// order. A segment whose box every candidate of the row is certainly clear
/// of — `segment_surely_clear`'s `y` test, read with the largest margin any
/// row candidate's own test uses (the margin only grows with the candidate's
/// coordinates) — is skipped by each candidate's own test too, so the
/// clearance runs over the others, in boundary order, with the same
/// arithmetic. The verdicts are `classify_dense_candidate`'s exactly (see the
/// tests).
///
/// `classify` charges its own work to the scan's `budget` in boundary-segment
/// tests:
/// one per segment for the segment pass, then one per candidate per
/// straddling or near segment, and pushes the candidates it keeps onto
/// `kept`. A row whose pass would overdraw the budget is not classified
/// (nothing is pushed and `false` is returned), so the
/// caller's bound holds whatever the trim looks like.
struct DenseRowScan {
    straddling: Vec<usize>,
    near: Vec<usize>,
    budget: usize,
}

impl DenseRowScan {
    const fn new(budget: usize) -> Self {
        Self {
            straddling: Vec::new(),
            near: Vec::new(),
            budget,
        }
    }

    fn classify(
        &mut self,
        boundary_uv: &[(f64, f64)],
        boundary_cdt: &[remus_math::vec::Point2],
        v: f64,
        row: &[(f64, remus_math::vec::Point2)],
        clearance: f64,
        kept: &mut Vec<remus_math::vec::Point2>,
    ) -> bool {
        // `boundary_cdt` is mapped from `boundary_uv` one-to-one at the call
        // site, so both walk the same segments, in `point_in_polygon_2d`'s
        // order (closing segment last).
        debug_assert_eq!(boundary_uv.len(), boundary_cdt.len());
        let n = boundary_uv.len().min(boundary_cdt.len());
        let next = |i: usize| if i + 1 == n { 0 } else { i + 1 };
        self.straddling.clear();
        self.near.clear();
        if n == 0 || row.is_empty() {
            return true;
        }
        // The segment pass below tests each boundary segment once.
        let Some(left) = self.budget.checked_sub(n) else {
            return false;
        };
        self.budget = left;
        // The row's extent and the largest coordinate magnitude any of its
        // candidates contributes to its own margin.
        let (mut y_lo, mut y_hi, mut point_scale) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
        let mut finite = true;
        for &(_, point) in row {
            finite &= point.x().is_finite() && point.y().is_finite();
            y_lo = y_lo.min(point.y());
            y_hi = y_hi.max(point.y());
            point_scale = point_scale.max(point.x().abs()).max(point.y().abs());
        }
        for i in 0..n {
            let ((_, yi), (_, yj)) = (boundary_uv[i], boundary_uv[next(i)]);
            if (yi <= v && yj > v) || (yi > v && yj <= v) {
                self.straddling.push(i);
            }
            let (a, b) = (boundary_cdt[i], boundary_cdt[next(i)]);
            let scale = a
                .x()
                .abs()
                .max(a.y().abs())
                .max(b.x().abs())
                .max(b.y().abs())
                .max(point_scale);
            // `segment_surely_clear`'s margin at the largest candidate scale.
            #[allow(clippy::suboptimal_flops)]
            let margin = clearance.abs() * (1.0 + 1e-9) + 1e-12 * scale;
            let row_clear =
                finite && (y_hi < a.y().min(b.y()) - margin || y_lo > a.y().max(b.y()) + margin);
            if !row_clear {
                self.near.push(i);
            }
        }
        // Each candidate then reads at most every straddling and every near
        // segment once.
        let Some(left) = self
            .straddling
            .len()
            .checked_add(self.near.len())
            .and_then(|per_candidate| per_candidate.checked_mul(row.len()))
            .and_then(|work| self.budget.checked_sub(work))
        else {
            return false;
        };
        self.budget = left;
        for &(u, point) in row {
            let mut winding = 0i32;
            for &i in &self.straddling {
                let ((xi, yi), (xj, yj)) = (boundary_uv[i], boundary_uv[next(i)]);
                let cross = (xj - xi) * (v - yi) - (u - xi) * (yj - yi);
                if yi <= v {
                    if cross > 0.0 {
                        winding += 1;
                    }
                } else if cross < 0.0 {
                    winding -= 1;
                }
            }
            if winding == 0 {
                continue;
            }
            let clear = self.near.iter().all(|&i| {
                let (a, b) = (boundary_cdt[i], boundary_cdt[next(i)]);
                segment_surely_clear(a, b, point, clearance) || {
                    let ab = b - a;
                    let length_squared = ab.dot(ab);
                    let t = if length_squared > 1.0e-30 {
                        ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let foot = remus_math::vec::Point2::new(a.x() + ab.x() * t, a.y() + ab.y() * t);
                    (point - foot).length() > clearance
                }
            });
            if clear {
                kept.push(point);
            }
        }
        true
    }
}

/// Containment and trim clearance of one dense-band candidate in a single
/// boundary scan.
///
/// The band used to classify each candidate twice against the same boundary:
/// once for containment ([`point_in_polygon_2d`]) and, when inside, once more
/// for clearance from the trim. Fusing the two scans halves the polygon work
/// the [`MAX_INTERIOR_POLYGON_TESTS`] budget must cover, so the unchanged cap
/// admits roughly twice the rows. The verdicts are exactly the sequential
/// ones: the winding accumulation is [`point_in_polygon_2d`]'s loop verbatim
/// in raw `(u, v)` space, and the distance test is the old `clear_of_boundary`
/// body verbatim in CDT space; only the segment loop is shared. A failed
/// clearance cannot short-circuit the scan because the winding verdict still
/// needs every segment, but it ends the distance work, and a segment whose
/// box the candidate is certainly clear of ([`segment_surely_clear`]) skips
/// it: the verdicts are the full test's either way.
///
/// Kept as the oracle of [`DenseRowScan`], which the band now runs.
#[cfg(test)]
fn classify_dense_candidate(
    boundary_uv: &[(f64, f64)],
    boundary_cdt: &[remus_math::vec::Point2],
    u: f64,
    v: f64,
    point: remus_math::vec::Point2,
    clearance: f64,
) -> (bool, bool) {
    let mut winding = 0i32;
    let mut clear = true;
    let mut segment = |(xi, yi): (f64, f64),
                       (xj, yj): (f64, f64),
                       a: remus_math::vec::Point2,
                       b: remus_math::vec::Point2| {
        if yi <= v {
            if yj > v {
                let cross = (xj - xi) * (v - yi) - (u - xi) * (yj - yi);
                if cross > 0.0 {
                    winding += 1;
                }
            }
        } else if yj <= v {
            let cross = (xj - xi) * (v - yi) - (u - xi) * (yj - yi);
            if cross < 0.0 {
                winding -= 1;
            }
        }
        if !clear || segment_surely_clear(a, b, point, clearance) {
            return;
        }
        let ab = b - a;
        let length_squared = ab.dot(ab);
        let t = if length_squared > 1.0e-30 {
            ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let foot = remus_math::vec::Point2::new(a.x() + ab.x() * t, a.y() + ab.y() * t);
        clear = (point - foot).length() > clearance;
    };
    // `boundary_cdt` is mapped from `boundary_uv` one-to-one at the call
    // site, so both walk the same segments, in `point_in_polygon_2d`'s order.
    debug_assert_eq!(boundary_uv.len(), boundary_cdt.len());
    for (uv, cdt) in boundary_uv.windows(2).zip(boundary_cdt.windows(2)) {
        segment(uv[0], uv[1], cdt[0], cdt[1]);
    }
    if let (Some(&last), Some(&first), Some(&a), Some(&b)) = (
        boundary_uv.last(),
        boundary_uv.first(),
        boundary_cdt.get(boundary_uv.len().wrapping_sub(1)),
        boundary_cdt.first(),
    ) {
        segment(last, first, a, b);
    }
    (winding != 0, clear)
}

/// Whether the clearance test of [`classify_dense_candidate`] certainly
/// passes for segment `a`-`b`, read off the segment's bounding box alone.
///
/// The test's foot point lies in the segment's box up to a few ulps of its
/// coordinates (`t` is clamped to `[0, 1]`), and its distance is within a
/// few ulps of the coordinate gap it contains. A candidate beyond the box
/// grown by the clearance, a part in a billion of it and a part in a
/// trillion of the coordinates' magnitude is therefore a distance the test
/// reads as greater than `clearance`, and skipping it leaves `clear` as the
/// full test leaves it. Non-finite input is never certain.
#[inline]
fn segment_surely_clear(
    a: remus_math::vec::Point2,
    b: remus_math::vec::Point2,
    point: remus_math::vec::Point2,
    clearance: f64,
) -> bool {
    let scale = a
        .x()
        .abs()
        .max(a.y().abs())
        .max(b.x().abs())
        .max(b.y().abs())
        .max(point.x().abs())
        .max(point.y().abs());
    // Plain on purpose: a fused multiply-add is emulated on wasm32.
    #[allow(clippy::suboptimal_flops)]
    let margin = clearance.abs() * (1.0 + 1e-9) + 1e-12 * scale;
    point.x() < a.x().min(b.x()) - margin
        || point.x() > a.x().max(b.x()) + margin
        || point.y() < a.y().min(b.y()) - margin
        || point.y() > a.y().max(b.y()) + margin
}

/// The `shared_revolved` guard admits only cylinders and cones; any other
/// surface reaching that match yields an empty face mesh (never a panic).
fn unreachable_default_mesh() -> TriangleMesh {
    TriangleMesh::default()
}

/// Projection of the snap grid onto one axis, modulo 4096 cells. A clear
/// bit proves the whole plane is empty. Aliases only cost an extra probe
/// of the original grid, including for negative cell coordinates.
#[cfg(not(target_arch = "wasm32"))]
struct SnapAxis([u64; 64]);

#[cfg(not(target_arch = "wasm32"))]
impl SnapAxis {
    fn mark(&mut self, cell: i64) {
        self.0[((cell >> 6) & 63) as usize] |= 1 << (cell & 63);
    }

    fn may_contain(&self, cell: i64) -> bool {
        self.0[((cell >> 6) & 63) as usize] & (1 << (cell & 63)) != 0
    }
}

/// Snap-based fallback tessellation for non-planar faces.
#[allow(clippy::too_many_arguments)]
pub(super) fn tessellate_nonplanar_snap(
    topo: &Topology,
    face_id: FaceId,
    face_data: &remus_topology::face::Face,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<(), crate::OperationsError> {
    let shared_revolved = matches!(
        face_data.surface(),
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
    ) && !face_data.inner_wires().is_empty();
    let mut face_mesh = if shared_revolved {
        // Preserve seam splits from the shared pool instead of independently
        // interpolating an off-curve crossing in the wall's UV chart, and
        // keep every rim sample identical to the pool so the neighbouring
        // faces close against this wall by construction.
        let points: DetHashMap<usize, Vec<Point3>> =
            remus_topology::explorer::face_edges(topo, face_id)?
                .into_iter()
                .filter_map(|edge| {
                    edge_global_indices
                        .get(&edge.index())
                        .map(|ids| (edge.index(), ids))
                })
                .map(|(edge, ids)| {
                    (
                        edge,
                        ids.iter()
                            .map(|&id| merged.positions[id as usize])
                            .collect(),
                    )
                })
                .collect();
        match face_data.surface() {
            FaceSurface::Cylinder(cylinder) => {
                super::planar::tessellate_revolved_with_holes(
                    topo,
                    face_data,
                    cylinder,
                    cylinder.radius(),
                    deflection,
                    angular_tol,
                    Some(&points),
                    None,
                )?
                .mesh
            }
            FaceSurface::Cone(cone) => {
                let radius = super::nurbs::cone_chart_radius(topo, face_data, cone);
                super::planar::tessellate_revolved_with_holes(
                    topo,
                    face_data,
                    cone,
                    radius,
                    deflection,
                    angular_tol,
                    Some(&points),
                    Some((0.0, cone.apex())),
                )?
                .mesh
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => unreachable_default_mesh(),
        }
    } else {
        super::face::tessellate_with_uvs_floor(
            topo,
            face_id,
            deflection,
            angular_tol,
            circle_floor,
            None,
        )?
        .mesh
    };

    // The standalone face path applies reversal; the shared revolved path
    // and our caller leave that flip to tessellate_face_with_shared_edges.
    if face_data.is_reversed() && !shared_revolved {
        for triangle in face_mesh.indices.chunks_exact_mut(3) {
            triangle.swap(1, 2);
        }
        for normal in &mut face_mesh.normals {
            *normal = -*normal;
        }
    }

    let mut local_to_global: Vec<u32> = Vec::with_capacity(face_mesh.positions.len());

    let wire = topo.wire(face_data.outer_wire())?;
    let mut snap_targets: Vec<(Point3, u32)> = Vec::new();
    for oe in wire.edges() {
        if let Some(global_ids) = edge_global_indices.get(&oe.edge().index()) {
            for &gid in global_ids {
                if (gid as usize) < merged.positions.len() {
                    snap_targets.push((merged.positions[gid as usize], gid));
                }
            }
        }
    }
    for &inner_wire_id in face_data.inner_wires() {
        if let Ok(inner_wire) = topo.wire(inner_wire_id) {
            for oe in inner_wire.edges() {
                if let Some(global_ids) = edge_global_indices.get(&oe.edge().index()) {
                    for &gid in global_ids {
                        if (gid as usize) < merged.positions.len() {
                            snap_targets.push((merged.positions[gid as usize], gid));
                        }
                    }
                }
            }
        }
    }

    // Build spatial hash for O(1) snap lookups.
    let snap_tol = 1e-6;
    let inv_cell = 1.0 / snap_tol;
    let mut snap_grid: DetHashMap<(i64, i64, i64), Vec<u32>> =
        DetHashMap::with_capacity_and_hasher(snap_targets.len(), remus_math::det_hash::DetState);
    #[cfg(not(target_arch = "wasm32"))]
    let mut axes = [const { SnapAxis([0; 64]) }; 3];
    for &(target_pos, gid) in &snap_targets {
        let cx = (target_pos.x() * inv_cell).round() as i64;
        let cy = (target_pos.y() * inv_cell).round() as i64;
        let cz = (target_pos.z() * inv_cell).round() as i64;
        #[cfg(not(target_arch = "wasm32"))]
        {
            axes[0].mark(cx);
            axes[1].mark(cy);
            axes[2].mark(cz);
        }
        snap_grid.entry((cx, cy, cz)).or_default().push(gid);
    }

    #[cfg(target_arch = "wasm32")]
    let full_scan = true;
    #[cfg(all(test, not(target_arch = "wasm32")))]
    let full_scan = super::tests::mesh_passes::FULL_SNAP.get();
    #[cfg(all(not(test), not(target_arch = "wasm32")))]
    let full_scan = false;

    for (i, &pos) in face_mesh.positions.iter().enumerate() {
        let cx = (pos.x() * inv_cell).round() as i64;
        let cy = (pos.y() * inv_cell).round() as i64;
        let cz = (pos.z() * inv_cell).round() as i64;
        let mut best_gid = None;
        let mut best_dist = snap_tol;
        let mut visit = |x, y, z| {
            if let Some(gids) = snap_grid.get(&(x, y, z)) {
                for &gid in gids {
                    let target_pos = merged.positions[gid as usize];
                    let dist = (pos - target_pos).length();
                    if dist < best_dist {
                        best_dist = dist;
                        best_gid = Some(gid);
                    }
                }
            }
        };
        // The original traversal remains the browser path and the
        // independent native test reference for equal-distance ties.
        if full_scan {
            for dx in -1_i64..=1 {
                for dy in -1_i64..=1 {
                    for dz in -1_i64..=1 {
                        visit(cx + dx, cy + dy, cz + dz);
                    }
                }
            }
        }
        #[cfg(not(target_arch = "wasm32"))]
        if !full_scan {
            // Most grid vertices are far from every boundary sample. Prune
            // empty planes but retain the exact cell and gid order for ties.
            let xs = [cx - 1, cx, cx + 1];
            let ys = [cy - 1, cy, cy + 1];
            let zs = [cz - 1, cz, cz + 1];
            for x in xs {
                if !axes[0].may_contain(x) {
                    continue;
                }
                for y in ys {
                    if !axes[1].may_contain(y) {
                        continue;
                    }
                    for z in zs {
                        if !axes[2].may_contain(z) {
                            continue;
                        }
                        visit(x, y, z);
                    }
                }
            }
        }
        if let Some(gid) = best_gid {
            local_to_global.push(gid);
        } else {
            let key = point_merge_key(pos, MERGE_GRID);
            let gid = point_to_global.entry(key).or_insert_with(|| {
                let idx = merged.positions.len() as u32;
                merged.positions.push(pos);
                merged.normals.push(
                    face_mesh
                        .normals
                        .get(i)
                        .copied()
                        .unwrap_or(Vec3::new(0.0, 0.0, 1.0)),
                );
                idx
            });
            local_to_global.push(*gid);
        }
    }

    for &li in &face_mesh.indices {
        merged.indices.push(local_to_global[li as usize]);
    }

    Ok(())
}

#[cfg(test)]
mod frame_projection_tests;

#[cfg(test)]
mod interior_sample_tests;

#[cfg(test)]
mod polygon_scan_oracle_tests;

#[test]
#[allow(clippy::unwrap_used)]
fn ruled_stations_require_one_forward_turn_on_the_carrier() {
    let z = Vec3::new(0., 0., 1.);
    let circle = remus_math::curves::Circle3D::new(Point3::new(0., 0., 0.), z, 1.).unwrap();
    let rim = remus_geometry::convert::circle_to_nurbs(&circle, 0., TAU).unwrap();
    let surface = remus_math::nurbs::NurbsSurface::new(
        1,
        rim.degree(),
        vec![0., 0., 1., 1.],
        rim.knots().to_vec(),
        vec![
            rim.control_points().to_vec(),
            rim.control_points().iter().map(|&p| p + z).collect(),
        ],
        vec![rim.weights().to_vec(), rim.weights().to_vec()],
    )
    .unwrap();
    let samples = (0..8)
        .map(|i| circle.evaluate(TAU * f64::from(i) / 8.))
        .collect::<Vec<_>>();
    let mut rims = [0., 1.].map(|u| BandRim {
        circle: Some(&circle),
        u,
        ring: (0..8).map(|i| (TAU * f64::from(i) / 8., i)).collect(),
        edge_tolerance: 1e-7,
        vertex_tolerance: 1e-6,
    });
    let accepts = |points: &[Point3], deflection| {
        ruled_band_stations(&surface, &rims, points, 8, deflection).is_some()
    };
    let mut points = samples.clone();
    points.rotate_left(3);
    assert!(accepts(&points, 0.002));
    points.swap(2, 3);
    assert!(!accepts(&points, 0.002));
    points[2] = points[3];
    assert!(!accepts(&points, 0.002));

    // The vertex budget applies only at the seam, and never overrides
    // deflection. Even a perfect nearest foot can be too far from the sample.
    let mut points = samples.clone();
    points[0] = samples[0] + z * 5e-7;
    assert!(accepts(&points, 0.002));
    assert!(!accepts(&points, 1e-7));
    points[1] = samples[1] + z * 5e-7;
    assert!(!accepts(&points, 0.002));
    points[1] = samples[1];
    points[0] = samples[0] + z * 2e-6;
    assert!(!accepts(&points, 0.002));

    // A genuinely different radius can lie inside the evaluation error
    // bound. It still needs to meet the model tolerance on its own.
    let nearby = remus_math::curves::Circle3D::new(circle.center(), z, 1. + 3e-15).unwrap();
    let displaced = (0..8)
        .map(|i| nearby.evaluate(TAU * f64::from(i) / 8.))
        .collect::<Vec<_>>();
    rims[0].edge_tolerance = 5e-16;
    rims[0].circle = Some(&nearby);
    assert!(ruled_band_stations(&surface, &rims, &displaced, 8, 0.002).is_none());
    rims[0].edge_tolerance = 1e-14;
    assert!(ruled_band_stations(&surface, &rims, &displaced, 8, 0.002).is_some());
}

#[cfg(test)]
mod rim_angle_tests {
    use super::rim_angles_match;
    use std::f64::consts::TAU;

    #[test]
    fn accepts_matching_angles_across_surface_seam() {
        let a = [0.0, 1.0, TAU - 5e-7];
        let b = [TAU, 1.0 + 5e-7, 0.0];
        assert!(rim_angles_match(&a, &b, 1e-6));
    }

    #[test]
    fn rejects_equal_count_phase_mismatch() {
        let a = [0.0, 1.0, 2.0];
        let b = [0.25, 1.25, 2.25];
        assert!(!rim_angles_match(&a, &b, 1e-6));
    }
}

#[cfg(test)]
mod torus_winding_tests {
    use super::has_single_period_winding;

    #[test]
    fn partial_torus_rim_is_not_a_full_period_winding() {
        let partial_rim = [0.0, 1.0, 2.0, 3.0, 3.8, 3.0, 2.0, 1.0, 0.0];
        assert!(!has_single_period_winding(&partial_rim));
    }

    #[test]
    fn complete_torus_rim_has_a_single_period_winding() {
        let full_rim = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 0.0];
        assert!(has_single_period_winding(&full_rim));
    }
}

#[cfg(test)]
mod interior_grid_limit_tests {
    #![allow(clippy::unwrap_used)]

    use super::{
        MAX_INTERIOR_GRID_POINTS, torus_band_within_grid_limit, validate_interior_grid_size,
        validate_stepped_rim_level_count,
    };

    #[test]
    fn accepts_grid_at_work_limit() {
        validate_interior_grid_size(1_001, 1_001).unwrap();
    }

    #[test]
    fn rejects_grid_above_work_limit() {
        let error = validate_interior_grid_size(1_002, 1_001).unwrap_err();
        assert!(
            error
                .to_string()
                .contains(&format!("{MAX_INTERIOR_GRID_POINTS}-point work limit"))
        );
    }

    #[test]
    fn rejects_grid_size_overflow() {
        assert!(validate_interior_grid_size(usize::MAX, usize::MAX).is_err());
    }

    #[test]
    fn torus_band_caps_emitted_vertices_after_fold_columns() {
        assert!(torus_band_within_grid_limit(1_001, 1_000));
        assert!(!torus_band_within_grid_limit(1_001, 1_001));
        assert!(!torus_band_within_grid_limit(2, usize::MAX));
    }

    #[test]
    fn rejects_excessive_stepped_rim_levels_before_row_allocation() {
        let excessive_levels = MAX_INTERIOR_GRID_POINTS / 9 + 1;
        assert!(validate_stepped_rim_level_count(excessive_levels, 2).is_err());
    }

    #[test]
    fn rejects_stepped_rim_level_count_overflow() {
        assert!(validate_stepped_rim_level_count(usize::MAX, 2).is_err());
    }

    /// The fused dense-band scan must return exactly the sequential verdicts:
    /// [`point_in_polygon_2d`] containment plus the old `clear_of_boundary`
    /// clearance, over concave and convex trims, raw and CDT-scaled frames,
    /// on both sides of the clearance threshold — including a degenerate
    /// zero-length boundary segment.
    #[test]
    fn fused_dense_classification_matches_sequential_scans() {
        use remus_math::vec::Point2;

        use super::{classify_dense_candidate, point_in_polygon_2d};

        fn sequential_clear(boundary_cdt: &[Point2], point: Point2, clearance: f64) -> bool {
            (0..boundary_cdt.len()).all(|index| {
                let a = boundary_cdt[index];
                let b = boundary_cdt[(index + 1) % boundary_cdt.len()];
                let ab = b - a;
                let length_squared = ab.dot(ab);
                let t = if length_squared > 1.0e-30 {
                    ((point - a).dot(ab) / length_squared).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let foot = Point2::new(a.x() + ab.x() * t, a.y() + ab.y() * t);
                (point - foot).length() > clearance
            })
        }

        // Concave slot mouth with a duplicated vertex (degenerate segment).
        let notch: Vec<(f64, f64)> = vec![
            (0.0, 0.0),
            (4.0, 0.0),
            (4.0, 3.0),
            (2.5, 3.0),
            (2.0, 1.2),
            (2.0, 1.2),
            (1.5, 3.0),
            (0.0, 3.0),
        ];
        // Convex 64-gon approximating a circular trim.
        let disc: Vec<(f64, f64)> = (0..64)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let a = k as f64 / 64.0 * std::f64::consts::TAU;
                (5.0 + 2.0 * a.cos(), 5.0 + 2.0 * a.sin())
            })
            .collect();
        for polygon in [&notch, &disc] {
            let (lo_u, hi_u) = polygon
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(u, _)| {
                    (lo.min(u), hi.max(u))
                });
            let (lo_v, hi_v) = polygon
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(_, v)| {
                    (lo.min(v), hi.max(v))
                });
            for v_scale in [1.0, std::f64::consts::TAU / 6.0] {
                let boundary_cdt: Vec<Point2> = polygon
                    .iter()
                    .map(|&(u, v)| Point2::new(u, v * v_scale))
                    .collect();
                for clearance in [0.0073, 0.05] {
                    for iu in 0..=40 {
                        for iv in 0..=40 {
                            #[allow(clippy::cast_precision_loss)]
                            let u = lo_u + (hi_u - lo_u) * iu as f64 / 40.0;
                            #[allow(clippy::cast_precision_loss)]
                            let v = lo_v + (hi_v - lo_v) * iv as f64 / 40.0;
                            let point = Point2::new(u, v * v_scale);
                            let (inside, clear) = classify_dense_candidate(
                                polygon,
                                &boundary_cdt,
                                u,
                                v,
                                point,
                                clearance,
                            );
                            assert_eq!(
                                inside,
                                point_in_polygon_2d(polygon, Point2::new(u, v)),
                                "containment differs at ({u}, {v})"
                            );
                            assert_eq!(
                                clear,
                                sequential_clear(&boundary_cdt, point, clearance),
                                "clearance differs at ({u}, {v})"
                            );
                        }
                    }
                }
            }
        }
    }

    /// The per-row scan keeps exactly the candidates the per-candidate scan
    /// keeps, in the same order: concave, convex, self-touching and
    /// degenerate trims, rows on vertex levels, straight and sheared CDT
    /// charts, clearances from far below to far above the row spacing, at
    /// scales 1e-6 to 1e6 and far from the origin.
    #[test]
    fn row_scan_matches_the_per_candidate_scan() {
        use remus_math::vec::Point2;

        use super::{DenseRowScan, classify_dense_candidate};

        let notch: Vec<(f64, f64)> = vec![
            (0.0, 0.0),
            (4.0, 0.0),
            (4.0, 3.0),
            (2.5, 3.0),
            (2.0, 1.2),
            (2.0, 1.2),
            (1.5, 3.0),
            (0.0, 3.0),
        ];
        let disc: Vec<(f64, f64)> = (0..97)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let a = k as f64 / 97.0 * std::f64::consts::TAU;
                (5.0 + 2.0 * a.cos(), 5.0 + 1.5 * a.sin())
            })
            .collect();
        // A figure-eight touching itself, and a two-point sliver.
        let bow: Vec<(f64, f64)> = vec![(0.0, 0.0), (2.0, 2.0), (2.0, 0.0), (0.0, 2.0)];
        let sliver: Vec<(f64, f64)> = vec![(0.0, 0.0), (3.0, 1.0)];
        let (mut kept_total, mut candidates) = (0usize, 0usize);
        for polygon in [&notch, &disc, &bow, &sliver] {
            for (scale, offset) in [(1.0, 0.0), (1e-6, 0.0), (1e6, 0.0), (1.0, 1e6), (1e-3, 1e3)] {
                let uv: Vec<(f64, f64)> = polygon
                    .iter()
                    .map(|&(u, v)| (u * scale + offset, v * scale - offset))
                    .collect();
                let (lo_u, hi_u) = uv
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(u, _)| {
                        (lo.min(u), hi.max(u))
                    });
                let (lo_v, hi_v) = uv
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(_, v)| {
                        (lo.min(v), hi.max(v))
                    });
                let charts: [&dyn Fn(f64, f64) -> Point2; 3] = [
                    &|u, v| Point2::new(u, v),
                    &|u, v| Point2::new(u, v * std::f64::consts::TAU / 6.0),
                    &|u, v| Point2::new(u + 0.3 * (v - lo_v), v - 0.2 * (u - lo_u)),
                ];
                for to_cdt in charts {
                    let boundary_cdt: Vec<Point2> = uv.iter().map(|&(u, v)| to_cdt(u, v)).collect();
                    let mut scan = DenseRowScan::new(usize::MAX);
                    for clearance in [0.0, 1e-4, 0.0073, 0.05, 0.6].map(|c| c * scale) {
                        // Rows through the vertex levels and between them.
                        let mut vs: Vec<f64> = uv.iter().map(|&(_, v)| v).collect();
                        #[allow(clippy::cast_precision_loss)]
                        vs.extend((0..=37).map(|iv| lo_v + (hi_v - lo_v) * iv as f64 / 37.0));
                        for v in vs {
                            #[allow(clippy::cast_precision_loss)]
                            let row: Vec<(f64, Point2)> = (0..=41)
                                .map(|iu| {
                                    let u = lo_u + (hi_u - lo_u) * iu as f64 / 41.0;
                                    (u, to_cdt(u, v))
                                })
                                .collect();
                            let expected: Vec<Point2> = row
                                .iter()
                                .filter(|&&(u, point)| {
                                    let (inside, clear) = classify_dense_candidate(
                                        &uv,
                                        &boundary_cdt,
                                        u,
                                        v,
                                        point,
                                        clearance,
                                    );
                                    inside && clear
                                })
                                .map(|&(_, point)| point)
                                .collect();
                            let mut kept = Vec::new();
                            assert!(scan.classify(
                                &uv,
                                &boundary_cdt,
                                v,
                                &row,
                                clearance,
                                &mut kept,
                            ));
                            assert_eq!(kept, expected, "row v = {v}, clearance {clearance}");
                            kept_total += kept.len();
                            candidates += row.len();
                        }
                    }
                }
            }
        }
        assert!(
            kept_total > 10_000 && kept_total < candidates,
            "{kept_total} of {candidates}"
        );
    }

    /// A debug build stops a dense scan whose CDT boundary does not map the
    /// UV boundary one-to-one, which the pairwise walk would truncate.
    #[cfg(debug_assertions)]
    #[test]
    #[should_panic(expected = "assertion `left == right` failed")]
    fn dense_classification_asserts_matching_boundaries() {
        use remus_math::vec::Point2;

        let boundary_uv = [(0.0, 0.0), (2.0, 0.0), (0.0, 2.0)];
        let boundary_cdt = [Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)];
        let _ = super::classify_dense_candidate(
            &boundary_uv,
            &boundary_cdt,
            0.5,
            0.5,
            Point2::new(0.5, 0.5),
            0.01,
        );
    }
}

/// B19 mutation oracles for the interior-grid budget gates, at exactly
/// their documented limits (the limit itself is accepted; "exceeds" is
/// strictly greater).
#[cfg(test)]
mod interior_grid_limit_edge_tests {
    #![allow(clippy::unwrap_used)]

    use super::{MAX_INTERIOR_GRID_POINTS, validate_stepped_rim_level_count};

    /// Nine rows per level over `n_u - 1` columns must fit the grid budget:
    /// the gate accepts exactly the level counts whose rows fit.
    #[test]
    fn stepped_rim_levels_are_budgeted_against_the_column_count() {
        for n_u in [11_usize, 1_112, 40_001] {
            let columns = n_u - 1;
            let max_rows = MAX_INTERIOR_GRID_POINTS / columns;
            let fits = max_rows / 9;
            validate_stepped_rim_level_count(fits, n_u).unwrap();
            assert!(
                validate_stepped_rim_level_count(fits + 1, n_u).is_err(),
                "{} levels over {columns} columns exceed the grid budget",
                fits + 1
            );
        }
        // 1111 columns leave exactly 900 = 9 × 100 rows: 100 levels fit.
        validate_stepped_rim_level_count(100, 1_112).unwrap();
    }
}

/// B19 mutation oracles for [`interior_rows_for_boundary`]. The row count is
/// a sampling density, so it must not depend on where the face sits along
/// its axis or on the model's scale (radius, height and the rim noise all
/// scaling together); the documented sample-count bounds (8 rim samples, the
/// 32/128 run sizes) decide whether rows grow; grown rows never exceed the
/// run's own samples or the isotropic spacing; and the grid always fits the
/// caller's own budget gate, [`validate_interior_grid_size`].
#[cfg(test)]
mod interior_rows_oracle_tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::face::FaceSurface;
    use std::f64::consts::TAU;

    use super::{interior_rows_for_boundary, validate_interior_grid_size};

    fn cylinder(radius: f64) -> FaceSurface {
        FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius)
                .unwrap(),
        )
    }

    /// `per_rim` samples on each rim (the bottom rim `noise` above `v0`),
    /// then `run` samples strictly inside: spanning `v0 + 0.2 dv .. v0 +
    /// 0.8 dv`, or all at mid-height when `flat`.
    fn boundary(
        v0: f64,
        dv: f64,
        per_rim: usize,
        run: usize,
        flat: bool,
        noise: f64,
    ) -> Vec<(f64, f64)> {
        let mut uv = Vec::new();
        for i in 0..per_rim {
            #[allow(clippy::cast_precision_loss)]
            let u = TAU * i as f64 / per_rim as f64;
            uv.push((u, v0 + noise));
            uv.push((u, v0 + dv));
        }
        for i in 0..run {
            #[allow(clippy::cast_precision_loss)]
            let s = i as f64 / (run - 1).max(1) as f64;
            let v = if flat { 0.5 } else { 0.6f64.mul_add(s, 0.2) };
            uv.push((TAU * s, dv.mul_add(v, v0)));
        }
        uv
    }

    /// Rows for a radius-`r`, height-`dv` wall at `v0`, 64 columns, with
    /// rim noise `1e-10 dv` (inside the documented `1e-9 dv` rim band).
    fn rows(r: f64, v0: f64, dv: f64, per_rim: usize, run: usize, flat: bool) -> usize {
        let uv = boundary(v0, dv, per_rim, run, flat, 1e-10 * dv);
        interior_rows_for_boundary(&cylinder(r), &uv, (v0, v0 + dv), TAU, 64, 2)
    }

    #[test]
    fn rows_are_translation_and_scale_invariant() {
        // A dense run between rails: isotropic rows, ceil(10 / (2π/64)) = 102.
        let reference = rows(1.0, 0.0, 10.0, 4, 200, false);
        assert_eq!(reference, 102);
        let spacing = TAU / 64.0;
        #[allow(clippy::cast_precision_loss)]
        let rows_f = reference as f64;
        assert!(10.0 / rows_f <= spacing && 10.0 / (rows_f - 1.0) > spacing);
        for v0 in [1_000.0, -250.5, 0.125] {
            for k in [1e-3, 1.0, 1e3] {
                assert_eq!(
                    rows(k, v0 * k, 10.0 * k, 4, 200, false),
                    reference,
                    "wall moved to v0 = {} at scale {k}",
                    v0 * k
                );
            }
        }
    }

    /// A constant-`v` run (a mid-wall section circle) is a rail itself and
    /// keeps the two-row default wherever the wall sits.
    #[test]
    fn a_constant_v_run_keeps_two_rows_anywhere_on_the_axis() {
        for v0 in [0.0, 1_000.0, -250.5] {
            assert_eq!(rows(1.0, v0, 10.0, 4, 200, true), 2, "v0 = {v0}");
        }
    }

    /// Rows grow only against at least 8 rim samples, and only for tiny
    /// (≤ 32) or dense (≥ 128) runs; a grown count never exceeds the run.
    #[test]
    fn documented_sample_count_bounds_decide_growth() {
        assert_eq!(rows(1.0, 0.0, 10.0, 4, 200, false), 102);
        // Seven rim samples: one short of a rail.
        let mut uv = boundary(0.0, 10.0, 4, 200, false, 0.0);
        uv.remove(0);
        assert_eq!(
            interior_rows_for_boundary(&cylinder(1.0), &uv, (0.0, 10.0), TAU, 64, 2),
            2
        );

        for (run, expected) in [(31, 31), (32, 32), (33, 2), (127, 2), (128, 102)] {
            assert_eq!(
                rows(1.0, 0.0, 10.0, 4, run, false),
                expected,
                "run of {run}"
            );
        }
    }

    /// On a huge face the grown rows are capped to exactly what the caller's
    /// grid budget admits, and a single column never divides by zero.
    #[test]
    fn grown_rows_fill_but_never_exceed_the_grid_budget() {
        let uv = boundary(0.0, 10.0, 4, 600, false, 0.0);
        for n_u in [2_001, 10_001, 250_001] {
            let rows = interior_rows_for_boundary(&cylinder(1.0), &uv, (0.0, 10.0), TAU, n_u, 2);
            validate_interior_grid_size(n_u, rows).unwrap();
            assert!(
                validate_interior_grid_size(n_u, rows + 1).is_err(),
                "{rows} rows over {n_u} columns leave budget unused"
            );
        }
        let rows = interior_rows_for_boundary(&cylinder(1.0), &uv, (0.0, 10.0), TAU, 1, 2);
        assert!((2..=600).contains(&rows));
    }
}

/// B271: the dense trim band is classified coarse to fine under the
/// boundary-test budget, so a finely sampled trim thins the band uniformly
/// instead of dropping it, and the work stays bounded.
#[cfg(test)]
mod dense_band_budget_tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::vec::Point2;

    use super::{
        DenseRowScan, MAX_INTERIOR_GRID_POINTS, dense_trim_band_points, dense_trim_row_levels,
        dense_trim_rows_within_grid,
    };

    /// Every line `0..=rows` appears in exactly one level; after each whole
    /// level the lines classified so far are uniformly spaced (the last gap
    /// no wider than the others) and always include both end lines; each
    /// level halves the spacing.
    #[test]
    fn levels_cover_every_line_once_and_stay_uniform() {
        for rows in 0..=300 {
            let levels = dense_trim_row_levels(rows);
            let mut seen = vec![0_u32; rows + 1];
            let mut done: Vec<usize> = Vec::new();
            let mut previous_gap = usize::MAX;
            for level in &levels {
                for &line in level {
                    seen[line] += 1;
                }
                done.extend(level);
                let mut lines = done.clone();
                remus_math::compact_sort::CompactSort::compact_sort_unstable(lines.as_mut_slice());
                assert_eq!(lines.first(), Some(&0), "rows {rows}");
                assert_eq!(lines.last(), Some(&rows), "rows {rows}");
                let gaps: Vec<usize> = lines.windows(2).map(|w| w[1] - w[0]).collect();
                if let Some((&last, inner)) = gaps.split_last() {
                    let gap = inner.first().copied().unwrap_or(last);
                    assert!(inner.iter().all(|&g| g == gap), "rows {rows}: {gaps:?}");
                    assert!(last <= gap, "rows {rows}: {gaps:?}");
                    assert!(gap < previous_gap, "rows {rows}: spacing did not shrink");
                    if previous_gap != usize::MAX {
                        assert_eq!(gap * 2, previous_gap, "rows {rows}");
                    }
                    previous_gap = gap;
                }
            }
            assert!(
                seen.iter().all(|&count| count == 1),
                "rows {rows}: {seen:?}"
            );
        }
    }

    /// The candidate cap admits exactly the rows whose lines fit the grid
    /// limit, and keeps at least one row whenever two lines fit.
    #[test]
    fn rows_fill_but_never_exceed_the_grid_limit() {
        for n_u in [2_usize, 1_001, 1_168, 500_001, 500_002] {
            let rows = dense_trim_rows_within_grid(usize::MAX, n_u);
            let columns = n_u - 1;
            assert!(
                columns * (rows + 1) <= MAX_INTERIOR_GRID_POINTS,
                "n_u {n_u}"
            );
            assert!(columns * (rows + 2) > MAX_INTERIOR_GRID_POINTS, "n_u {n_u}");
        }
        assert_eq!(dense_trim_rows_within_grid(37, 100), 37);
        assert_eq!(dense_trim_rows_within_grid(37, 1), 37);
    }

    /// A line charging `cost` tests keeps the point `(line, 0)`.
    fn band(rows: usize, budget: usize, cost: usize) -> (Vec<usize>, usize) {
        let mut spent = 0;
        let points = dense_trim_band_points(rows, budget, usize::MAX, |line, scan, kept| {
            let Some(rest) = scan.budget.checked_sub(cost) else {
                return false;
            };
            scan.budget = rest;
            spent += cost;
            #[allow(clippy::cast_precision_loss)]
            kept.push(Point2::new(line as f64, 0.0));
            true
        });
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let lines = points.iter().map(|p| p.x() as usize).collect();
        (lines, spent)
    }

    /// With room for every line the band is every line in order (the
    /// unchanged result whenever the budget admits the whole band); with
    /// less, it keeps the whole levels that fit — never a partial level, and
    /// never nothing while the first level fits — and spends no more than
    /// the budget.
    #[test]
    fn a_short_budget_thins_the_band_by_whole_levels() {
        let (all, spent) = band(100, usize::MAX, 7);
        assert_eq!(all, (0..=100).collect::<Vec<_>>());
        assert_eq!(spent, 7 * 101);
        // Level 0 of 100 rows is 0, 64 and 100; level 1 adds 32 and 96.
        assert_eq!(band(100, 7 * 3, 7).0, vec![0, 64, 100]);
        assert_eq!(band(100, 7 * 4, 7).0, vec![0, 64, 100]);
        assert_eq!(band(100, 7 * 5, 7).0, vec![0, 32, 64, 96, 100]);
        assert_eq!(band(100, 7 * 3 - 1, 7).0, Vec::<usize>::new());
        for budget in [0, 50, 333, 700, 706, 707, 5_000] {
            let (lines, spent) = band(100, budget, 7);
            assert!(spent <= budget, "budget {budget}: spent {spent}");
            let levels = dense_trim_row_levels(100);
            let mut whole = 0;
            let mut expected: Vec<usize> = Vec::new();
            for level in &levels {
                if (whole + level.len()) * 7 > budget {
                    break;
                }
                whole += level.len();
                expected.extend(level);
            }
            remus_math::compact_sort::CompactSort::compact_sort_unstable(expected.as_mut_slice());
            assert_eq!(lines, expected, "budget {budget}");
        }
    }

    /// The point allowance also stops the band at a whole level: each line
    /// here keeps one point, so an allowance of four keeps level 0 (three
    /// lines) and not the two of level 1, and an allowance below level 0
    /// keeps nothing.
    #[test]
    fn the_point_allowance_thins_the_band_by_whole_levels() {
        let thinned = |allowance: usize| {
            let points = dense_trim_band_points(100, usize::MAX, allowance, |line, _, kept| {
                #[allow(clippy::cast_precision_loss)]
                kept.push(Point2::new(line as f64, 0.0));
                true
            });
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            points.iter().map(|p| p.x() as usize).collect::<Vec<_>>()
        };
        assert_eq!(thinned(101), (0..=100).collect::<Vec<_>>());
        assert_eq!(thinned(100).len(), 51);
        assert_eq!(thinned(4), vec![0, 64, 100]);
        assert_eq!(thinned(5), vec![0, 32, 64, 96, 100]);
        assert!(thinned(2).is_empty());
    }

    /// The row scan charges one test per boundary segment for its segment
    /// pass and one per candidate per straddling or near segment, refuses a
    /// row it cannot afford without keeping anything, and keeps what an
    /// unbounded scan keeps when it can.
    #[test]
    fn row_scan_charges_its_actual_work() {
        // A 400-sample circle: a row through its middle straddles two
        // segments and comes near a handful.
        let uv: Vec<(f64, f64)> = (0..400)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let a = k as f64 / 400.0 * std::f64::consts::TAU;
                (5.0 + 2.0 * a.cos(), 5.0 + 2.0 * a.sin())
            })
            .collect();
        let cdt: Vec<Point2> = uv.iter().map(|&(u, v)| Point2::new(u, v)).collect();
        #[allow(clippy::cast_precision_loss)]
        let row: Vec<(f64, Point2)> = (0..=60)
            .map(|k| {
                let u = 2.0 + 6.0 * k as f64 / 60.0;
                (u, Point2::new(u, 5.3))
            })
            .collect();
        let mut scan = DenseRowScan::new(usize::MAX);
        let mut unbounded = Vec::new();
        assert!(scan.classify(&uv, &cdt, 5.3, &row, 0.01, &mut unbounded));
        let charged = usize::MAX - scan.budget;
        let per_candidate = scan.straddling.len() + scan.near.len();
        assert_eq!(scan.straddling.len(), 2);
        assert!(per_candidate < 10, "{per_candidate} segments per candidate");
        assert_eq!(charged, uv.len() + row.len() * per_candidate);
        // Far less than the whole-boundary scan per candidate it replaced.
        assert!(charged * 20 < row.len() * uv.len());
        assert!(!unbounded.is_empty() && unbounded.len() < row.len());

        let mut exact = DenseRowScan::new(charged);
        let mut kept = Vec::new();
        assert!(exact.classify(&uv, &cdt, 5.3, &row, 0.01, &mut kept));
        assert_eq!((exact.budget, &kept), (0, &unbounded));
        for short in [0, uv.len() - 1, uv.len(), charged - 1] {
            let mut scan = DenseRowScan::new(short);
            let mut kept = Vec::new();
            assert!(!scan.classify(&uv, &cdt, 5.3, &row, 0.01, &mut kept));
            assert!(kept.is_empty(), "budget {short}");
        }
    }
}
