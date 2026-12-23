// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Populate [`FaceInfo`] with classified pave blocks.
//!
//! For each face involved in the boolean, collects:
//! - `pave_blocks_on`: boundary edges that were split (from the face's wires)
//! - `pave_blocks_sc`: section edges from FF intersection curves
//! - `pave_blocks_in`: edges from the opposing solid that lie inside this face
//!
//! [`FaceInfo`]: crate::ds::FaceInfo

use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::VertexId;

use crate::conic_bounds::reach_along;
use crate::ds::{GfaArena, Interference, PaveBlockId};
use crate::error::AlgoError;

/// Relative slack on a leaf pave block's parameter span when matching the
/// EF crossing parameter. The crossing `t` and the block endpoints are
/// computed by independent paths, so a few ULPs of rounding can push `t`
/// just outside an adjacent block; this widens each interval by that much.
const LEAF_PARAM_REL_EPS: f64 = 1e-9;

/// Weld-band multiple of the arena tolerance for the EF-IN on-surface test
/// (marched/fitted geometry sits up to ~100x linear tolerance off exact).
pub(super) const ON_SURFACE_BAND_FACTOR: f64 = 100.0;

/// Maximum surface deviation of an EF-IN leaf as a fraction of its chord —
/// a dimensionless crossing-angle gate. A grazing (near-tangential) contact
/// hugs the surface (socket-loft corner arcs on box walls: 2-18% measured);
/// a transversal crossing's adjacent leaves swing away linearly (corner-pad
/// cap rims on the walls: 24-58% measured). Scale-free by design: absolute
/// bands cannot separate the two classes.
pub(super) const IN_FACE_MAX_DEVIATION_RATIO: f64 = 0.2;

/// Absolute ceiling on the ratio band. A LONG leaf crossing at a shallow
/// angle keeps a small deviation/chord ratio while sitting a macroscopic
/// distance off the face — the kumiko band's slope-bottom edge crosses a
/// wall plane 0.05 away at 2.7% of its 1.8 chord, and admitting it feeds
/// the wall's splitter an off-plane section that warps the partition. A
/// genuinely grazing contact hugs the surface in absolute terms as well;
/// beyond this the leaf is transversal regardless of ratio.
pub(super) const IN_FACE_MAX_DEVIATION_ABS: f64 = 1e-2;

/// Tolerances a stretch of an edge must lie past a cylinder wall's end to be
/// no part of the wall: the margin phase EF gives other outlines.
const PAST_END_BAND: f64 = 10.0;

/// Populate [`FaceInfo`] for all faces with their classified pave blocks.
///
/// - `pave_blocks_on`: split boundary edges of each face
/// - `pave_blocks_sc`: section edges from FF intersections
/// - `pave_blocks_in`: edges from the other solid inside this face
///
/// # Errors
///
/// Returns [`AlgoError`] if a topology lookup fails.
#[allow(dead_code)]
pub fn perform(topo: &Topology, arena: &mut GfaArena) -> Result<(), AlgoError> {
    perform_with_tolerance(topo, arena, Tolerance::default())
}

/// Populate [`FaceInfo`] using the caller's geometric tolerance.
///
/// # Errors
///
/// Returns [`AlgoError`] if a topology lookup fails.
pub fn perform_with_tolerance(
    topo: &Topology,
    arena: &mut GfaArena,
    tolerance: Tolerance,
) -> Result<(), AlgoError> {
    fill_boundary_on(topo, arena)?;
    fill_section_sc(arena);
    fill_ef_in(topo, arena, tolerance);
    Ok(())
}

/// For each face, find its boundary edges and map their leaf pave blocks
/// into `pave_blocks_on`.
fn fill_boundary_on(topo: &Topology, arena: &mut GfaArena) -> Result<(), AlgoError> {
    let mut all_faces: DetHashSet<FaceId> = arena.face_info.keys().copied().collect();
    for interf in &arena.interference.ff {
        if let Interference::FF { f1, f2, .. } = interf {
            all_faces.insert(*f1);
            all_faces.insert(*f2);
        }
    }

    for fid in all_faces {
        let face = topo.face(fid)?;

        let mut boundary_edges: DetHashSet<EdgeId> = DetHashSet::default();

        let outer_wire = topo.wire(face.outer_wire())?;
        for oe in outer_wire.edges() {
            boundary_edges.insert(oe.edge());
        }
        for &inner_wid in face.inner_wires() {
            if let Ok(inner_wire) = topo.wire(inner_wid) {
                for oe in inner_wire.edges() {
                    boundary_edges.insert(oe.edge());
                }
            }
        }

        // Snapshot pave block data first to avoid aliasing arena borrows.
        let mut on_entries: Vec<(PaveBlockId, VertexId, VertexId)> = Vec::new();
        for eid in boundary_edges {
            if let Some(pb_ids) = arena.edge_pave_blocks.get(&eid).cloned() {
                let leaves = arena.collect_leaf_pave_blocks(&pb_ids);
                for leaf_id in leaves {
                    if let Some(pb) = arena.pave_blocks.get(leaf_id) {
                        let sv = arena.resolve_vertex(pb.start.vertex);
                        let ev = arena.resolve_vertex(pb.end.vertex);
                        on_entries.push((leaf_id, sv, ev));
                    }
                }
            }
        }
        let fi = arena.face_info_mut(fid);
        for (leaf_id, sv, ev) in on_entries {
            fi.pave_blocks_on.insert(leaf_id);
            fi.vertices_on.insert(sv);
            fi.vertices_on.insert(ev);
        }
    }

    Ok(())
}

/// Section edges from FF intersection curves go into `pave_blocks_sc`.
fn fill_section_sc(arena: &mut GfaArena) {
    // Snapshot curve data to avoid aliasing
    let curve_data: Vec<_> = arena
        .curves
        .iter()
        .map(|c| (c.face_a, c.face_b, c.pave_blocks.clone()))
        .collect();

    for (face_a, face_b, pb_ids) in curve_data {
        for &pb_id in &pb_ids {
            // Snapshot vertex IDs before borrowing face_info mutably
            let Some(pb) = arena.pave_blocks.get(pb_id) else {
                continue;
            };
            let sv = arena.resolve_vertex(pb.start.vertex);
            let ev = arena.resolve_vertex(pb.end.vertex);

            let fi_a = arena.face_info_mut(face_a);
            fi_a.pave_blocks_sc.insert(pb_id);
            fi_a.vertices_sc.insert(sv);
            fi_a.vertices_sc.insert(ev);

            let fi_b = arena.face_info_mut(face_b);
            fi_b.pave_blocks_sc.insert(pb_id);
            fi_b.vertices_sc.insert(sv);
            fi_b.vertices_sc.insert(ev);
        }
    }
}

/// Distance from `p` to the face's underlying surface (infinite extent).
///
/// Returns `None` when the measurement is not trustworthy: NURBS
/// projection can silently fall back to a domain-midpoint guess on
/// convergence failure, which would read as a huge distance and falsely
/// reject a leaf that genuinely hugs the surface. A NURBS carrier that is a
/// plane in disguise (a coplanar control net) is measured against that plane
/// exactly; without any measurement every leaf next to a crossing was kept,
/// and a peg's rim circle crossing a converted bar wall transversally handed
/// the wall its whole rim as "in-face" section edges.
fn dist_to_surface(surface: &FaceSurface, p: Point3) -> Option<f64> {
    match surface {
        FaceSurface::Plane { normal, d } => {
            Some((normal.dot(Vec3::new(p.x(), p.y(), p.z())) - d).abs())
        }
        FaceSurface::Nurbs(_) => match super::helpers::planar_nurbs_as_plane(
            surface,
            remus_math::tolerance::Tolerance::new(),
        ) {
            Some(FaceSurface::Plane { normal, d }) => {
                Some((normal.dot(Vec3::new(p.x(), p.y(), p.z())) - d).abs())
            }
            _ => None,
        },
        other => other
            .project_point(p)
            .and_then(|(u, v)| other.evaluate(u, v))
            .map(|q| (q - p).length()),
    }
}

/// A point on an axis and the axis's direction.
type Axis = (Point3, Vec3);

/// A wall's axis, and the least and greatest height its boundary reaches along it.
type WallReach = (Axis, (f64, f64));

/// A cylinder face's axis, and how far along it the face's boundary reaches.
/// `None` for another carrier, and for a boundary without a bound.
fn wall_reach(topo: &Topology, face_id: FaceId) -> Option<WallReach> {
    let face = topo.face(face_id).ok()?;
    let FaceSurface::Cylinder(cylinder) = face.surface() else {
        return None;
    };
    let axis = (cylinder.origin(), cylinder.axis());
    let mut reach: Option<(f64, f64)> = None;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire).ok()?.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            let start = topo.vertex(edge.start()).ok()?.point();
            let end = topo.vertex(edge.end()).ok()?.point();
            let trim = edge.strict_domain().ok()?;
            let (lo, hi) = reach_along(edge.curve(), trim, (start, end), axis)?;
            let so_far = reach.unwrap_or((lo, hi));
            reach = Some((so_far.0.min(lo), so_far.1.max(hi)));
        }
    }
    Some((axis, reach?))
}

/// Edges from EF interference go into the face's `pave_blocks_in`.
///
/// Only the leaf pave blocks adjacent to the crossing parameter are
/// inserted — the rest of the edge lies outside the face and would feed
/// out-of-face fragments into the splitter as degenerate inner wires.
fn fill_ef_in(topo: &Topology, arena: &mut GfaArena, tolerance: Tolerance) {
    // Snapshot EF data
    let ef_data: Vec<_> = arena
        .interference
        .ef
        .iter()
        .filter_map(|interf| {
            if let Interference::EF {
                edge,
                face,
                parameter,
                ..
            } = interf
            {
                Some((*edge, *face, *parameter))
            } else {
                None
            }
        })
        .collect();

    let mut walls: DetHashMap<FaceId, Option<WallReach>> = DetHashMap::default();
    for (edge_id, face_id, parameter) in ef_data {
        if let Some(pb_ids) = arena.edge_pave_blocks.get(&edge_id).cloned() {
            let leaves = arena.collect_leaf_pave_blocks(&pb_ids);
            let selected: Vec<PaveBlockId> = match parameter {
                Some(t) => {
                    let filtered: Vec<PaveBlockId> = leaves
                        .iter()
                        .copied()
                        .filter(|&leaf_id| {
                            arena.pave_blocks.get(leaf_id).is_some_and(|pb| {
                                let (a, b) = pb.parameter_range();
                                let lo = a.min(b);
                                let hi = a.max(b);
                                let eps = (hi - lo).abs().max(1.0) * LEAF_PARAM_REL_EPS;
                                (lo - eps..=hi + eps).contains(&t)
                            })
                        })
                        .collect();
                    // If rounding pushed `t` outside every leaf interval,
                    // keep all leaves rather than silently dropping the
                    // interference (pre-PR behavior).
                    if filtered.is_empty() {
                        leaves
                    } else {
                        filtered
                    }
                }
                None => leaves,
            };
            // A leaf adjacent to a TRANSVERSAL crossing only touches the
            // face at the crossing point — it does not "lie in" the face,
            // and feeding it to the splitter plants off-surface section
            // edges whose pcurves collapse onto the boundary (the corner-
            // poking pad's cap-rim arcs on the wall planes). Keep a leaf
            // only when it actually hugs the face's surface: the pave
            // endpoints and interior curve samples must all sit within
            // max(weld band, deviation-ratio × chord).
            let on_band = ON_SURFACE_BAND_FACTOR * tolerance.linear;
            let surface = match topo.face(face_id) {
                Ok(f) => f.surface(),
                Err(_) => continue,
            };
            let fi_selected: Vec<PaveBlockId> = selected
                .into_iter()
                .filter(|&leaf_id| {
                    let Some(pb) = arena.pave_blocks.get(leaf_id) else {
                        return false;
                    };
                    let Ok(edge) = topo.edge(pb.original_edge) else {
                        return false;
                    };
                    let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end()))
                    else {
                        return false;
                    };
                    let (osp, oep) = (sv.point(), ev.point());
                    let (Ok(psv), Ok(pev)) =
                        (topo.vertex(pb.start.vertex), topo.vertex(pb.end.vertex))
                    else {
                        return false;
                    };
                    let (t0, t1) = pb.parameter_range();
                    let span = t1 - t0;
                    let interior = [0.25_f64, 0.5, 0.75].map(|f| {
                        edge.curve()
                            .evaluate_with_endpoints(f.mul_add(span, t0), osp, oep)
                    });
                    let mut dev: f64 = 0.0;
                    for p in std::iter::once(psv.point())
                        .chain(std::iter::once(pev.point()))
                        .chain(interior)
                    {
                        match dist_to_surface(surface, p) {
                            Some(d) => dev = dev.max(d),
                            // Untrustworthy measurement (NURBS projection can
                            // silently return a wrong foot): keep the leaf —
                            // the pre-gate behavior — rather than risk a
                            // false drop.
                            None => return true,
                        }
                    }
                    let chord = (pev.point() - psv.point()).length();
                    // The absolute ceiling applies to STRAIGHT leaves only: a
                    // line's deviation from a crossed plane grows linearly, so
                    // ratio-small + absolute-large means a long transversal
                    // crossing, never a graze. A curved contact (the
                    // calibrated socket-loft corner arcs) hugs via curvature
                    // and legitimately reaches larger absolute deviations at
                    // its span ends; it keeps the pure ratio gate.
                    let band = if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                        (IN_FACE_MAX_DEVIATION_RATIO * chord).min(IN_FACE_MAX_DEVIATION_ABS)
                    } else {
                        IN_FACE_MAX_DEVIATION_RATIO * chord
                    };
                    if dev > on_band.max(band) {
                        return false;
                    }
                    // The crossings of an edge with a cylinder wall are found
                    // on its endless carrier, also past the wall's ends.
                    let Some((carrier, reach)) = walls
                        .entry(face_id)
                        .or_insert_with(|| wall_reach(topo, face_id))
                    else {
                        return true;
                    };
                    let along = reach_along(edge.curve(), (t0, t1), (osp, oep), *carrier);
                    !along.is_some_and(|(lo, hi)| {
                        let size = [lo, hi, reach.0, reach.1]
                            .into_iter()
                            .fold(0.0_f64, |s, h| s.max(h.abs()));
                        let clear = PAST_END_BAND * tolerance.linear + 1e-14 * size;
                        lo > reach.1 + clear || hi < reach.0 - clear
                    })
                })
                .collect();
            let fi = arena.face_info_mut(face_id);
            for leaf_id in fi_selected {
                fi.pave_blocks_in.insert(leaf_id);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use std::f64::consts::TAU;

    use remus_math::curves::{Circle3D, Ellipse3D};
    use remus_math::surfaces::CylindricalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::*;

    const TOL: f64 = 1e-7;
    const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// Whether an edge that phase EF saw cross the carrier of the unit wall
    /// `0 <= z <= 2` is read as lying in the wall, over a window of its
    /// parameter.
    fn lies_in_the_wall(curve: EdgeCurve, (t0, t1): (f64, f64)) -> bool {
        let mut topo = Topology::new();
        let mut arena = GfaArena::new();
        let middle = |z: f64| Point3::new(0.0, 0.0, z);
        let rims = [0.0, 2.0].map(|z| {
            let circle = Circle3D::new(middle(z), UP, 1.0).unwrap();
            let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), TOL));
            let mut rim = Edge::new(seam, seam, EdgeCurve::Circle(circle));
            rim.set_trim(Some((0.0, TAU)));
            (seam, topo.add_edge(rim))
        });
        let seam = topo.add_edge(Edge::new(rims[0].0, rims[1].0, EdgeCurve::Line));
        let around = [
            (rims[0].1, true),
            (seam, true),
            (rims[1].1, false),
            (seam, false),
        ]
        .map(|(edge, forward)| OrientedEdge::new(edge, forward));
        let outer = topo.add_wire(Wire::new(around.to_vec(), true).unwrap());
        let carrier = CylindricalSurface::new(middle(0.0), UP, 1.0).unwrap();
        let wall = topo.add_face(Face::new(outer, vec![], FaceSurface::Cylinder(carrier)));

        let unused = Point3::new(0.0, 0.0, 0.0);
        let [a, b] = [t0, t1].map(|t| {
            let at = curve.evaluate_with_endpoints(t, unused, unused);
            topo.add_vertex(Vertex::new(at, TOL))
        });
        let mut edge = Edge::new(a, b, curve);
        edge.set_trim(Some((t0, t1)));
        let edge = topo.add_edge(edge);
        arena.init_edge_pave_block(edge, a, t0, b, t1);
        arena.interference.ef.push(Interference::EF {
            edge,
            face: wall,
            new_vertex: Some(a),
            parameter: Some(t0),
        });
        fill_ef_in(&topo, &mut arena, Tolerance::new());
        !arena.face_info_mut(wall).pave_blocks_in.is_empty()
    }

    /// Every arc here runs along the wall's endless carrier. Only what reaches
    /// between the wall's rims, or ends within ten tolerances of one, may be
    /// an edge in it.
    #[test]
    fn an_edge_past_a_walls_end_is_not_in_the_wall() {
        for (z, kept) in [
            (1.0, true),
            (2.0 + 5e-7, true),
            (2.0 + 5e-6, false),
            (3.0, false),
            (-5e-7, true),
            (-5e-6, false),
        ] {
            let ring = Circle3D::new(Point3::new(0.0, 0.0, z), UP, 1.0).unwrap();
            let kept_now = lies_in_the_wall(EdgeCurve::Circle(ring), (0.3, 1.3));
            assert_eq!(kept_now, kept, "a ring at {z}");
        }
        // The section of the plane `z = 2.5 + x`: over the wall's upper rim
        // for `x > -0.5`, down in the wall past that.
        let slanted = Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 2.5),
            Vec3::new(-1.0, 0.0, 1.0),
            2.0_f64.sqrt(),
            1.0,
            Vec3::new(1.0, 0.0, 1.0),
        )
        .unwrap();
        for (window, kept) in [
            ((-1.5, 1.5), false),
            ((1.0, 2.0), false),
            ((1.0, 2.5), true),
        ] {
            let kept_now = lies_in_the_wall(EdgeCurve::Ellipse(slanted.clone()), window);
            assert_eq!(kept_now, kept, "the slanted section over {window:?}");
        }
    }
}
