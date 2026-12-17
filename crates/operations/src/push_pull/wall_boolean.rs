//! The second verify-after rung of a partial boss-wall resize: the boolean
//! construction of the resized wall, for edits whose result does not have
//! the source's topology, accepted only when it matches the edit's reading
//! point by point.
//!
//! The first rung ([`super::wall_witness`]) rebuilds the wall keeping every
//! face, edge and vertex, so it cannot express a resize that changes the
//! topology: a boss wall tangent to a block side, which pinches the block's
//! top into two faces and pokes through or leaves the side as it grows or
//! shrinks; a growing wall that swallows an exposed block corner; a boss
//! centred on a side plane that grows past a second one. Those edits have a
//! result (a part built fresh at the new radius has one), so the refusal is
//! a capability gap, not a limit.
//!
//! This rung takes the witness's boolean construction as the candidate:
//! strip the old boss, fuse the cylinder at the new radius, unify. It
//! states the edit's reading as a set, `E = (S \ X) ∪ N`: the source `S`,
//! less the old boss `X` (the cylinder of the old radius over the wall's
//! levels, outside the prism behind the wall's side planes), with the
//! cylinder `N` of the new radius over the same levels. The candidate is
//! accepted only when it agrees with `E` on every sampled point, read
//! without the boolean engine: membership in `S` by the source's exact
//! classifier and point-to-solid distance, membership in `X` and `N` in
//! closed form. The checks:
//!
//! - **Soundness.** The candidate is strictly valid, meshes closed and
//!   manifold, and has as many shells as the source, each connected (a
//!   shrink that leaves the boss detached from its block has two lumps).
//! - **Its surface lies on `E`'s.** Every surface point of the candidate
//!   (B-rep vertices, three points per edge, strided mesh vertices) lies
//!   within the band of the boundary of `S`, `X` or `N`, and is not
//!   decidedly inside or outside `E`.
//! - **`E`'s surface lies on it.** Every source surface point decidedly
//!   clear of `X` and `N`, and points sampled on `N`'s wall and caps and on
//!   the prism's planes and caps inside the old boss wherever those bound
//!   `E`, lie within the band of the candidate's boundary.
//! - **Material.** Points offset to either side of both bodies' meshes and
//!   of `N`'s wall are in the candidate exactly when they are in `E`,
//!   wherever both readings are decided.
//!
//! The reading is the witness's own (the first rung's argument): material
//! behind the side planes stays, the rest within the old wall is the boss.
//! It holds for a boss whose wall meets only sharp planes along or across
//! its axis. A wall neighbour that is any other surface, or a blend (a seam
//! chamfer, the end cap of a chamfer run into the wall), would be re-solved
//! by a fresh part where the boolean keeps it, so the rung declines it. Any
//! source material the strip's slightly wider reach takes that is not the
//! boss leaves source points off the candidate.
//!
//! The rung runs only on the plain resize: the journaled one reports a
//! one-to-one face map, which a topology change does not have.

use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::wall_witness::{BuiltWitness, Reading, construct_witness, plan_witness};
use crate::tessellate::{TriangleMesh, tessellate_solid};
use crate::verify_after::{
    BoundaryGauge, DEFLECTION_REL, Disagreement, SURFACE_ABS, SURFACE_REL, diagonal, disagree,
    sound, surface_points,
};

/// A point is decidedly inside or outside a region only when it stands this
/// many bands from its boundary.
const DECIDE_BANDS: f64 = 16.0;
/// Probes stand this many mesh deflections off a surface.
const PROBE_DEFLECTIONS: f64 = 10.0;
/// At most this many mesh vertices of each body are probed.
const PROBES_PER_BODY: usize = 300;
/// Every this many samples of the new cylinder's wall is probed.
const PROBE_WALL_STRIDE: usize = 4;
/// Samples of the new cylinder's wall: angles and levels.
const WALL_ANGLES: usize = 64;
const WALL_LEVELS: usize = 9;
/// Samples of each of the new cylinder's caps, and of the prism's caps
/// inside the old wall: rings and angles.
const CAP_RINGS: usize = 6;
const CAP_ANGLES: usize = 32;
/// Samples of each prism plane inside the old wall: along it, and levels.
const PLANE_STEPS: usize = 24;
const PLANE_LEVELS: usize = 8;

/// Build the resize of the outward partial wall `face` of `solid` to
/// `new_radius` with the boolean engine, on a private arena, and accept it
/// only when it matches the edit's reading. See the module docs.
///
/// `built` is the witness the rebuild rung already built for this edit, if
/// it got that far: the same construction, taken instead of a second build.
/// The checks that read only the source and the plan run first, so a part
/// they decline never reaches the boolean engine.
pub(super) fn boolean_rung(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
    seed: u64,
    built: Option<BuiltWitness>,
) -> Result<(Topology, SolidId), Disagreement> {
    sharp_sides_and_caps(source, solid, face, cylinder)?;
    let plan = plan_witness(source, solid, face, cylinder, new_radius)?;
    let reading = &plan.reading;
    old_boss_is_solid(source, solid, face, reading)?;
    let (topo, result) = if let Some(built) = built {
        built?
    } else {
        let _span = crate::performance::span("resize_cylinder.partial_wall.witness");
        construct_witness(source, solid, &plan)?
    };
    // The allow-list gate reads the concavity of every edge near the new
    // wall, and declines few of the parts the checks above pass, so it runs
    // on a built witness only.
    construction_understands(source, solid, face, reading)?;
    connected_like_source(source, solid, &topo, result)?;
    matches_reading(source, solid, &topo, result, reading, seed)?;
    Ok((topo, result))
}

/// Every face across an edge of the wall is a sharp plane along the axis (a
/// side) or across it (a cap).
fn sharp_sides_and_caps(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
) -> Result<(), Disagreement> {
    let angular = Tolerance::new().angular;
    let axis = super::unit(cylinder.axis())?;
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let mut checked = std::collections::BTreeSet::new();
    for edge in face_edges(topo, face)? {
        for &neighbour in adjacency.faces_for_edge(edge) {
            if neighbour == face || !checked.insert(neighbour.index()) {
                continue;
            }
            let data = topo.face(neighbour)?;
            let (FaceSurface::Plane { .. }, Some(normal)) =
                (data.surface(), data.effective_plane_normal())
            else {
                return disagree("a wall neighbour is not planar");
            };
            let along = super::unit(normal)?.dot(axis).abs();
            if along > angular && along < 1.0 - angular {
                return disagree("a wall neighbour plane is neither along nor across the axis");
            }
            if super::blend_support::is_blend_support(topo, solid, &adjacency, neighbour) {
                return disagree("a wall neighbour is a blend");
            }
        }
    }
    Ok(())
}

/// Every source face that meets a region the construction strips or fuses
/// is one it understands, decided from conservative face boxes and exact
/// topology, never from surface samples (review of #2076: a pocket or a
/// 1e-4 pad on the boss cap was filled or stripped, and a sampled check
/// passed over it).
///
/// - The wall's neighbours across its rims (caps at the wall's own end
///   levels) may have inner loops only around the wall itself.
/// - A wall with side planes bounds a prism with them (the strip spares
///   it); sides that bound none (a slot through the wall) decline.
/// - Every other face, neighbours included, lies clear of the strip's
///   region: its box misses the strip's levels or its reach about the axis,
///   or lies wholly behind the side planes over those levels.
/// - Every face that is not a neighbour and whose box meets the new
///   cylinder's region (which the fuse fills) is a plane along or across the
///   axis with no inner loop and only convex or tangent edges, as a block's
///   faces are (a tangent edge meets a blend elsewhere on the block, held to
///   this rule itself where the wall reaches it): a pocket, a pad or any
///   other feature there has a concave edge and declines.
fn construction_understands(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    reading: &Reading,
) -> Result<(), Disagreement> {
    let angular = Tolerance::new().angular;
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let wall_edge_ids = face_edges(topo, face)?;
    let wall_edges: std::collections::BTreeSet<usize> =
        wall_edge_ids.iter().map(|edge| edge.index()).collect();
    let neighbours: std::collections::BTreeSet<usize> = wall_edge_ids
        .iter()
        .flat_map(|&edge| {
            adjacency
                .faces_for_edge(edge)
                .iter()
                .map(|face| face.index())
        })
        .filter(|&index| index != face.index())
        .collect();
    let regions = Regions { reading };
    let [lo, hi] = reading.levels;
    // Margins: the regions grow by them, so a face near a region counts as
    // meeting it; a face on a prism plane counts as behind it within `on`.
    let scale = reading.reach.max(reading.new_radius);
    let margin = scale.mul_add(1e-4, 1e-6);
    let origin_scale = reading.origin.0.iter().fold(scale, |a, b| a.max(b.abs()));
    let on = origin_scale.mul_add(1e-12, 1e-7);
    let strip_levels = [lo - reading.over - margin, hi + reading.over + margin];
    let fill_levels = [lo - margin, hi + margin];
    let level_on = |level: f64, at: f64| (level - at).abs() <= on;

    let mut sides = 0_usize;
    for source_face in solid_faces(topo, solid)? {
        if source_face == face {
            continue;
        }
        let data = topo.face(source_face)?;
        let neighbour = neighbours.contains(&source_face.index());
        let normal = if matches!(data.surface(), FaceSurface::Plane { .. }) {
            data.effective_plane_normal()
        } else {
            None
        };
        let plane = if let Some(normal) = normal {
            let along = super::unit(normal)?.dot(reading.axis).abs();
            if along <= angular {
                Some(Plane::Along)
            } else if along >= 1.0 - angular {
                Some(Plane::Across)
            } else {
                None
            }
        } else {
            None
        };
        let bounds = crate::measure::face_bounding_box(topo, source_face)?;
        let corners: Vec<[f64; 3]> = (0..8)
            .map(|corner| {
                let pick = |bit: usize, low: f64, high: f64| {
                    if corner & bit == 0 { low } else { high }
                };
                regions.local(Point3::new(
                    pick(1, bounds.min.x(), bounds.max.x()),
                    pick(2, bounds.min.y(), bounds.max.y()),
                    pick(4, bounds.min.z(), bounds.max.z()),
                ))
            })
            .collect();
        let (w_min, w_max) = corners
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), c| {
                (a.min(c[2]), b.max(c[2]))
            });
        let radial = hull_distance_from_axis(&corners);
        let rim_cap = neighbour
            && plane == Some(Plane::Across)
            && (level_on(w_min, lo) && level_on(w_max, lo)
                || level_on(w_min, hi) && level_on(w_max, hi));
        if neighbour {
            // Inner loops only around the wall.
            for &wire in data.inner_wires() {
                let around_wall = topo
                    .wire(wire)?
                    .edges()
                    .iter()
                    .any(|oriented| wall_edges.contains(&oriented.edge().index()));
                if !around_wall {
                    return disagree("a wall neighbour has a loop the construction does not read");
                }
            }
            if plane == Some(Plane::Along)
                && face_edges(topo, source_face)?.iter().any(|edge| {
                    wall_edges.contains(&edge.index())
                        && topo.edge(*edge).is_ok_and(|data| {
                            matches!(data.curve(), remus_topology::edge::EdgeCurve::Line)
                        })
                })
            {
                sides += 1;
            }
        }
        if rim_cap {
            continue;
        }
        // Clear of the strip's region.
        let misses_levels = w_max < strip_levels[0] || w_min > strip_levels[1];
        let beyond_reach = radial >= reading.reach + margin;
        let behind_sides = reading.prism.as_ref().is_some_and(|prism| {
            let (clip_lo, clip_hi) = (w_min.max(strip_levels[0]), w_max.min(strip_levels[1]));
            clip_lo >= prism.levels[0] - on
                && clip_hi <= prism.levels[1] + on
                && corners.iter().all(|&[x, y, _]| {
                    prism
                        .planes
                        .iter()
                        .all(|&[nu, nv, offset]| nu.mul_add(x, nv * y) - offset <= on)
                })
        });
        if !(misses_levels || beyond_reach || behind_sides) {
            return disagree("a source face meets the region the strip cuts");
        }
        // Fused over only by the new cylinder: a block's face.
        let meets_fill = !(w_max < fill_levels[0] || w_min > fill_levels[1])
            && radial < reading.new_radius + margin;
        if meets_fill && !neighbour {
            if plane.is_none() || !data.inner_wires().is_empty() {
                return disagree("a face the new wall reaches is not a block face");
            }
            let probe = 1e-4 * scale;
            for edge in face_edges(topo, source_face)? {
                if wall_edges.contains(&edge.index()) {
                    continue;
                }
                // A concave edge anywhere on the face is a recess or a raised
                // feature. Near the new wall every edge must also be read: a
                // tangent edge joins the face to a blend elsewhere on the
                // block (a rounded top edge above the boss), which is held to
                // this rule itself wherever the new wall reaches it.
                let relation = crate::query::edge_concavity(topo, solid, edge, probe)?;
                let read = matches!(
                    relation,
                    crate::query::EdgeConcavity::Convex | crate::query::EdgeConcavity::Tangent
                );
                if relation == crate::query::EdgeConcavity::Concave
                    || (!read
                        && edge_meets(
                            topo,
                            edge,
                            &regions,
                            fill_levels,
                            reading.new_radius + margin,
                        )?)
                {
                    return disagree("a face the new wall reaches has an edge that is not convex");
                }
            }
        }
    }
    if sides > 0 && reading.prism.is_none() {
        return disagree("the wall's sides bound no prism");
    }
    Ok(())
}

/// Whether a conservative box of `edge` (a line's endpoints, a circle's
/// whole disc; any other curve counts as meeting) meets the region within
/// `radius` of the axis between `levels`.
fn edge_meets(
    topo: &Topology,
    edge: remus_topology::edge::EdgeId,
    regions: &Regions<'_>,
    levels: [f64; 2],
    radius: f64,
) -> Result<bool, Disagreement> {
    use remus_topology::edge::EdgeCurve;
    let data = topo.edge(edge)?;
    let (start, end) = (
        topo.vertex(data.start())?.point(),
        topo.vertex(data.end())?.point(),
    );
    let (min, max) = match data.curve() {
        EdgeCurve::Line => (
            Point3::new(
                start.x().min(end.x()),
                start.y().min(end.y()),
                start.z().min(end.z()),
            ),
            Point3::new(
                start.x().max(end.x()),
                start.y().max(end.y()),
                start.z().max(end.z()),
            ),
        ),
        EdgeCurve::Circle(circle) => {
            let r = circle.radius();
            let c = circle.center();
            (
                Point3::new(c.x() - r, c.y() - r, c.z() - r),
                Point3::new(c.x() + r, c.y() + r, c.z() + r),
            )
        }
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => return Ok(true),
    };
    let corners: Vec<[f64; 3]> = (0..8)
        .map(|corner| {
            let pick = |bit: usize, low: f64, high: f64| if corner & bit == 0 { low } else { high };
            regions.local(Point3::new(
                pick(1, min.x(), max.x()),
                pick(2, min.y(), max.y()),
                pick(4, min.z(), max.z()),
            ))
        })
        .collect();
    let (w_min, w_max) = corners
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), c| {
            (a.min(c[2]), b.max(c[2]))
        });
    Ok(!(w_max < levels[0] || w_min > levels[1]) && hull_distance_from_axis(&corners) < radius)
}

/// The old boss is a full cylinder of material over the wall's levels, so
/// the cylinder the fuse puts back at the new radius is the part's own
/// (re-check of #2076: a half-cylinder boss standing above its block, whose
/// flat was the wall's only side plane, came back as a full cylinder).
///
/// Read from the topology and conservative bounds, not from sampled
/// surface points. Let `R` be the open region within the old radius, less a
/// margin, between the wall's levels, less a margin. No edge of the source
/// other than the wall's enters `R`: lines in closed form, circles across
/// the axis (to rounding) over their whole circle, other circles by their
/// exact box over their own angles, and any other curve by the boxes of the
/// faces it bounds. Every plane cuts `R` in a convex section whose boundary
/// no edge then reaches, so a face on that plane holds all of it or none: the
/// source's boundary test at one point of the section decides it; a plane
/// not along the axis that misses the axis between the levels, and any
/// curved face, declines when its box meets `R`. Those face boxes come from
/// [`crate::measure::face_bounding_box`], which starts from vertices and
/// grows them for curvature; the check is sound only as far as those boxes
/// hold their faces. With no boundary inside `R`, one point of `R`
/// classified inside the source puts all of `R` inside it.
fn old_boss_is_solid(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    reading: &Reading,
) -> Result<(), Disagreement> {
    use remus_topology::edge::EdgeCurve;
    let regions = Regions { reading };
    let radius = reading.radius;
    let origin_scale = reading.origin.0.iter().fold(radius, |a, b| a.max(b.abs()));
    let margin = radius.mul_add(1e-6, 10.0 * origin_scale.mul_add(1e-12, 1e-7));
    let inner = radius - margin;
    let [lo, hi] = reading.levels;
    let levels = [lo + margin, hi - margin];
    if inner <= 0.0 || levels[1] <= levels[0] {
        return disagree("the old boss has no interior to read");
    }
    let mid = 0.5 * (levels[0] + levels[1]);
    let wall_edges: std::collections::BTreeSet<usize> = face_edges(topo, face)?
        .iter()
        .map(|edge| edge.index())
        .collect();
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let box_meets = |min: Point3, max: Point3| {
        let corners: Vec<[f64; 3]> = (0..8)
            .map(|corner| {
                let pick = |bit: usize, low: f64, high: f64| {
                    if corner & bit == 0 { low } else { high }
                };
                regions.local(Point3::new(
                    pick(1, min.x(), max.x()),
                    pick(2, min.y(), max.y()),
                    pick(4, min.z(), max.z()),
                ))
            })
            .collect();
        let (w_min, w_max) = corners
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), c| {
                (a.min(c[2]), b.max(c[2]))
            });
        w_max > levels[0] && w_min < levels[1] && hull_distance_from_axis(&corners) < inner
    };
    let inside = || disagree::<()>("the old boss is not a full cylinder of material");

    for edge in remus_topology::explorer::solid_edges(topo, solid)? {
        if wall_edges.contains(&edge.index()) {
            continue;
        }
        let data = topo.edge(edge)?;
        let start = topo.vertex(data.start())?.point();
        let end = topo.vertex(data.end())?.point();
        let enters = match data.curve() {
            EdgeCurve::Line => {
                let (a, b) = (regions.local(start), regions.local(end));
                // The part of the segment between the levels, then its
                // distance from the axis.
                let dw = b[2] - a[2];
                let (t0, t1) = if dw.abs() <= f64::EPSILON * (a[2].abs() + b[2].abs() + 1.0) {
                    if a[2] > levels[0] && a[2] < levels[1] {
                        (0.0, 1.0)
                    } else {
                        (1.0, 0.0)
                    }
                } else {
                    let (ta, tb) = ((levels[0] - a[2]) / dw, (levels[1] - a[2]) / dw);
                    (ta.min(tb).max(0.0), ta.max(tb).min(1.0))
                };
                t0 <= t1 && {
                    let at = |t: f64| [t.mul_add(b[0] - a[0], a[0]), t.mul_add(b[1] - a[1], a[1])];
                    let (p, q) = (at(t0), at(t1));
                    let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
                    let length = dx.mul_add(dx, dy * dy);
                    let t = if length > 0.0 {
                        (-(p[0].mul_add(dx, p[1] * dy)) / length).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    t.mul_add(dx, p[0]).hypot(t.mul_add(dy, p[1])) < inner
                }
            }
            EdgeCurve::Circle(circle) => {
                let centre = regions.local(circle.center());
                let along = super::unit(circle.normal())?.dot(reading.axis).abs();
                // The closed form only for a circle across the axis to
                // rounding: a tilted one reaches above and below its centre.
                if along >= 1.0 - 4.0 * f64::EPSILON {
                    centre[2] > levels[0]
                        && centre[2] < levels[1]
                        && (centre[0].hypot(centre[1]) - circle.radius()).abs() < inner
                } else {
                    let (min, max) = arc_box(circle, data.strict_domain().ok());
                    box_meets(min, max)
                }
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::PerpendicularCylinderSection(_) => {
                // A box of the faces the edge bounds holds it.
                let mut meets = false;
                for &bounded in adjacency.faces_for_edge(edge) {
                    let bounds = crate::measure::face_bounding_box(topo, bounded)?;
                    meets |= box_meets(bounds.min, bounds.max);
                }
                meets
            }
        };
        if enters {
            return inside();
        }
    }

    let classifier = PreparedSolid::prepare(topo, solid)
        .map_err(|error| Disagreement(format!("classifier preparation failed: {error}")))?;
    let part = diagonal(topo, solid)?;
    let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
    for source_face in solid_faces(topo, solid)? {
        if source_face == face {
            continue;
        }
        let data = topo.face(source_face)?;
        let normal = if matches!(data.surface(), FaceSurface::Plane { .. }) {
            data.effective_plane_normal()
        } else {
            None
        };
        let Some(normal) = normal else {
            let bounds = crate::measure::face_bounding_box(topo, source_face)?;
            if box_meets(bounds.min, bounds.max) {
                return inside();
            }
            continue;
        };
        let normal = super::unit(normal)?;
        let Some(&first) = face_edges(topo, source_face)?.first() else {
            continue;
        };
        let on_plane = regions.local(topo.vertex(topo.edge(first)?.start())?.point());
        let (nu, nv, nw) = (
            normal.dot(reading.u),
            normal.dot(reading.v),
            normal.dot(reading.axis),
        );
        let offset = nu.mul_add(on_plane[0], nv.mul_add(on_plane[1], nw * on_plane[2]));
        // A point of the plane's section of R: on the axis where the plane
        // crosses it between the levels, or, for a plane along the axis,
        // its point nearest the axis at mid-level.
        let section = if nw.abs() > 1e-9 {
            let level = offset / nw;
            (level > levels[0] && level < levels[1]).then_some([0.0, 0.0, level])
        } else {
            let across = nu.hypot(nv);
            (offset.abs() < inner * across).then(|| {
                [
                    nu * offset / (across * across),
                    nv * offset / (across * across),
                    mid,
                ]
            })
        };
        let Some(section) = section else {
            if nw.abs() > 1e-9 {
                // A plane that is not along the axis and misses it between
                // the levels may still cut R off the axis (a cap tilted by
                // a hair, crossing the axis just past the wall's level).
                let bounds = crate::measure::face_bounding_box(topo, source_face)?;
                if box_meets(bounds.min, bounds.max) {
                    return inside();
                }
            }
            continue;
        };
        if classifier
            .is_point_on_boundary(regions.world(section), band)
            .map_err(|error| Disagreement(format!("boundary test failed: {error}")))?
        {
            return inside();
        }
    }
    let options = ClassifyOptions {
        tolerance: band,
        ..ClassifyOptions::default()
    };
    if classifier
        .classify_point(regions.world([0.0, 0.0, mid]), &options)
        .map_err(|error| Disagreement(format!("classification failed: {error}")))?
        != PointClassification::Inside
    {
        return inside();
    }
    Ok(())
}

/// The axis-aligned box of a circle's arc over `domain` (its angles; the
/// whole circle without one): each coordinate is a sinusoid in the angle,
/// so its extremes over the arc are at the arc's ends or where the
/// sinusoid turns inside it. Grown by a rounding margin.
fn arc_box(circle: &remus_math::curves::Circle3D, domain: Option<(f64, f64)>) -> (Point3, Point3) {
    let (c, r, u, v) = (
        circle.center(),
        circle.radius(),
        circle.u_axis(),
        circle.v_axis(),
    );
    let (t0, t1) = domain
        .filter(|(t0, t1)| {
            t0.is_finite() && t1.is_finite() && t1 > t0 && t1 - t0 < std::f64::consts::TAU
        })
        .unwrap_or((0.0, std::f64::consts::TAU));
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for k in 0..3 {
        let (a, b) = (u.0[k], v.0[k]);
        let value = |t: f64| r.mul_add(a.mul_add(t.cos(), b * t.sin()), c.0[k]);
        let mut take = |t: f64| {
            let w = value(t);
            min[k] = min[k].min(w);
            max[k] = max[k].max(w);
        };
        take(t0);
        take(t1);
        let turn = b.atan2(a);
        // Every turning angle `turn + n π` inside the arc.
        let first = ((t0 - turn) / std::f64::consts::PI).ceil();
        // A span of at most a full turn holds at most three of them.
        for step in 0..3 {
            let t = (first + f64::from(step)).mul_add(std::f64::consts::PI, turn);
            if t <= t1 {
                take(t);
            }
        }
        let slack = 1e-12f64.mul_add(r + c.0[k].abs(), 1e-12);
        min[k] -= slack;
        max[k] += slack;
    }
    (
        Point3::new(min[0], min[1], min[2]),
        Point3::new(max[0], max[1], max[2]),
    )
}

/// How a planar source face lies to the wall's axis.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Plane {
    /// Parallel to the axis: a side.
    Along,
    /// Normal to it: a cap.
    Across,
}

/// A lower bound on the distance from the axis to a box with these corners
/// (in the wall's frame): the distance from the origin to the convex hull of
/// their projections across the axis, zero when the hull holds it.
pub(super) fn hull_distance_from_axis(corners: &[[f64; 3]]) -> f64 {
    let points: Vec<[f64; 2]> = corners.iter().map(|&[x, y, _]| [x, y]).collect();
    // Gift wrapping: at most eight points.
    let Some(start) = (0..points.len()).min_by(|&a, &b| {
        points[a][0]
            .total_cmp(&points[b][0])
            .then(points[a][1].total_cmp(&points[b][1]))
    }) else {
        return 0.0;
    };
    let cross = |o: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        (a[0] - o[0]).mul_add(b[1] - o[1], -((a[1] - o[1]) * (b[0] - o[0])))
    };
    let mut hull = vec![start];
    let mut current = start;
    for _ in 0..=points.len() {
        let mut next = (current + 1) % points.len();
        for candidate in 0..points.len() {
            let turn = cross(points[current], points[next], points[candidate]);
            let farther = {
                let d = |i: usize| {
                    (points[i][0] - points[current][0]).hypot(points[i][1] - points[current][1])
                };
                d(candidate) > d(next)
            };
            if turn < 0.0 || (turn == 0.0 && farther) {
                next = candidate;
            }
        }
        if next == start {
            break;
        }
        hull.push(next);
        current = next;
    }
    let segment = |a: [f64; 2], b: [f64; 2]| {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let length = dx.mul_add(dx, dy * dy);
        let t = if length > 0.0 {
            (-(a[0].mul_add(dx, a[1] * dy)) / length).clamp(0.0, 1.0)
        } else {
            0.0
        };
        t.mul_add(dx, a[0]).hypot(t.mul_add(dy, a[1]))
    };
    let ring: Vec<[f64; 2]> = hull.iter().map(|&index| points[index]).collect();
    if ring.len() >= 3
        && (0..ring.len()).all(|i| cross(ring[i], ring[(i + 1) % ring.len()], [0.0, 0.0]) >= 0.0)
    {
        return 0.0;
    }
    (0..ring.len())
        .map(|i| segment(ring[i], ring[(i + 1) % ring.len()]))
        .fold(f64::INFINITY, f64::min)
}

/// The candidate has as many shells as the source, and each is one
/// edge-connected piece.
pub(super) fn connected_like_source(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    result: SolidId,
) -> Result<(), Disagreement> {
    let shells = |topo: &Topology, solid: SolidId| -> Result<Vec<_>, Disagreement> {
        let data = topo.solid(solid)?;
        Ok(std::iter::once(data.outer_shell())
            .chain(data.inner_shells().iter().copied())
            .collect())
    };
    let result_shells = shells(topo, result)?;
    if result_shells.len() != shells(source, solid)?.len() {
        return disagree("the result has a different number of shells");
    }
    for shell in result_shells {
        let faces = topo.shell(shell)?.faces().to_vec();
        if faces.is_empty() {
            return disagree("the result has an empty shell");
        }
        // Union-find over faces sharing an edge.
        let mut parent: Vec<usize> = (0..faces.len()).collect();
        let mut owner = std::collections::BTreeMap::<usize, usize>::new();
        for (index, &face) in faces.iter().enumerate() {
            for edge in face_edges(topo, face)? {
                if let Some(&other) = owner.get(&edge.index()) {
                    let (a, b) = (root(&mut parent, index), root(&mut parent, other));
                    parent[a] = b;
                } else {
                    owner.insert(edge.index(), index);
                }
            }
        }
        let first = root(&mut parent, 0);
        if (1..faces.len()).any(|index| root(&mut parent, index) != first) {
            return disagree("a shell of the result is in pieces");
        }
    }
    Ok(())
}

/// The root of `index` in a union-find forest, halving paths on the way.
fn root(parent: &mut [usize], mut index: usize) -> usize {
    while parent[index] != index {
        parent[index] = parent[parent[index]];
        index = parent[index];
    }
    index
}

/// Which side of a region a point is on, when that is decided.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Side {
    In,
    Out,
    Near,
}

/// The side of a region from a signed-distance bound (negative inside) whose
/// magnitude never exceeds the true distance to the region's boundary.
pub(super) fn side(signed: f64, decide: f64) -> Side {
    if signed < -decide {
        Side::In
    } else if signed > decide {
        Side::Out
    } else {
        Side::Near
    }
}

/// The side of `E = (S \ X) ∪ N` from the sides of `S`, `X` and `N`.
const fn reading_side(s: Side, x: Side, n: Side) -> Side {
    match (s, x, n) {
        (_, _, Side::In) | (Side::In, Side::Out, _) => Side::In,
        (Side::Out, _, Side::Out) | (_, Side::In, Side::Out) => Side::Out,
        _ => Side::Near,
    }
}

/// The reading's closed-form regions.
struct Regions<'a> {
    reading: &'a Reading,
}

impl Regions<'_> {
    /// `(x, y, w)` in the wall's frame.
    fn local(&self, point: Point3) -> [f64; 3] {
        let d = point - self.reading.origin;
        [
            d.dot(self.reading.u),
            d.dot(self.reading.v),
            d.dot(self.reading.axis),
        ]
    }

    fn world(&self, [x, y, w]: [f64; 3]) -> Point3 {
        self.reading.origin + self.reading.u * x + self.reading.v * y + self.reading.axis * w
    }

    /// Signed distance to a capped cylinder about the axis, exact.
    fn capped(&self, [x, y, w]: [f64; 3], radius: f64) -> f64 {
        let [lo, hi] = self.reading.levels;
        let radial = x.hypot(y) - radius;
        let axial = (lo - w).max(w - hi);
        if radial <= 0.0 && axial <= 0.0 {
            radial.max(axial)
        } else {
            radial.max(0.0).hypot(axial.max(0.0))
        }
    }

    /// `N`: exact.
    fn new_cylinder(&self, local: [f64; 3]) -> f64 {
        self.capped(local, self.reading.new_radius)
    }

    /// The prism: exact inside, at most the distance outside. `None` when
    /// the wall has no sides.
    fn prism(&self, [x, y, w]: [f64; 3]) -> Option<f64> {
        let prism = self.reading.prism.as_ref()?;
        let [lo, hi] = prism.levels;
        Some(
            prism
                .planes
                .iter()
                .map(|&[nu, nv, offset]| nu.mul_add(x, nv * y) - offset)
                .fold((lo - w).max(w - hi), f64::max),
        )
    }

    /// `X`, the old boss less the prism: a signed bound whose magnitude is at
    /// most the distance to its boundary.
    fn old_boss(&self, local: [f64; 3]) -> f64 {
        let cylinder = self.capped(local, self.reading.radius);
        self.prism(local)
            .map_or(cylinder, |prism| cylinder.max(-prism))
    }
}

/// Reads of the source: an upper bound on the distance to its boundary, and
/// its side where decided.
pub(super) struct SourceReader<'a> {
    gauge: BoundaryGauge<'a>,
    classifier: PreparedSolid<'a>,
    options: ClassifyOptions,
    band: f64,
    decide: f64,
}

impl<'a> SourceReader<'a> {
    /// A reader over `gauge` and `classifier`, deciding sides `decide`
    /// from the boundary within `band`.
    pub(super) const fn new(
        gauge: BoundaryGauge<'a>,
        classifier: PreparedSolid<'a>,
        options: ClassifyOptions,
        band: f64,
        decide: f64,
    ) -> Self {
        Self {
            gauge,
            classifier,
            options,
            band,
            decide,
        }
    }

    /// An upper bound on the distance from `point` to the boundary.
    pub(super) fn gauge_distance(&mut self, point: Point3) -> Result<f64, Disagreement> {
        self.gauge.distance(point)
    }

    pub(super) fn side(&mut self, point: Point3) -> Result<Side, Disagreement> {
        let distance = self.gauge.distance(point)?;
        self.side_at(point, distance)
    }

    /// [`Self::side`], with the gauge's `distance` for `point` already read.
    pub(super) fn side_at(&self, point: Point3, distance: f64) -> Result<Side, Disagreement> {
        // The gauge's reading may stand a nudge (a tenth of the band) above
        // the distance; take it off twice over before deciding.
        if distance - 0.2 * self.band <= self.decide {
            return Ok(Side::Near);
        }
        Ok(
            match self
                .classifier
                .classify_point(point, &self.options)
                .map_err(|error| Disagreement(format!("classification failed: {error}")))?
            {
                PointClassification::Inside => Side::In,
                PointClassification::Outside => Side::Out,
                PointClassification::OnBoundary => Side::Near,
            },
        )
    }
}

/// The candidate's surface is the boundary of `E`, and its material is
/// `E`'s, at every sampled point. See the module docs.
#[allow(clippy::too_many_lines)]
fn matches_reading(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    result: SolidId,
    reading: &Reading,
    seed: u64,
) -> Result<(), Disagreement> {
    let part = diagonal(topo, result)?.max(diagonal(source, solid)?);
    let deflection = part * DEFLECTION_REL;
    let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
    let decide = DECIDE_BANDS * band;
    let result_mesh = sound(topo, result, deflection, "the result")?;
    let source_mesh = tessellate_solid(source, solid, deflection)?;
    let regions = Regions { reading };
    let options = ClassifyOptions {
        tolerance: band,
        ..ClassifyOptions::default()
    };
    let mut source_reader = SourceReader {
        gauge: BoundaryGauge::new(source, solid, band)?,
        classifier: PreparedSolid::prepare(source, solid)
            .map_err(|error| Disagreement(format!("classifier preparation failed: {error}")))?,
        options: options.clone(),
        band,
        decide,
    };
    let mut result_reader = SourceReader {
        gauge: BoundaryGauge::new(topo, result, band)?,
        classifier: PreparedSolid::prepare(topo, result)
            .map_err(|error| Disagreement(format!("classifier preparation failed: {error}")))?,
        options,
        band,
        decide,
    };

    // The candidate's surface lies on E's.
    for point in surface_points(topo, result, &result_mesh, seed)? {
        let local = regions.local(point);
        let (n, x) = (regions.new_cylinder(local), regions.old_boss(local));
        let to_source = source_reader.gauge.distance(point)?;
        if to_source > band && n.abs() > band && x.abs() > band {
            return disagree(format!(
                "a result surface point lies off the edit's boundary ({:e})",
                to_source.min(n.abs()).min(x.abs())
            ));
        }
        let s = source_reader.side_at(point, to_source)?;
        match reading_side(s, side(x, decide), side(n, decide)) {
            Side::In => return disagree("a result surface point lies inside the edit's body"),
            Side::Out => return disagree("a result surface point lies outside the edit's body"),
            Side::Near => {}
        }
    }

    // E's surface lies on the candidate's.
    let mut covered = |point: Point3, what: &str| -> Result<(), Disagreement> {
        let distance = result_reader.gauge.distance(point)?;
        if distance > band {
            return disagree(format!(
                "a point of the edit's boundary on {what} lies off the result ({distance:e})"
            ));
        }
        Ok(())
    };
    for point in surface_points(source, solid, &source_mesh, seed ^ 0x5EED)? {
        let local = regions.local(point);
        if regions.old_boss(local) > decide && regions.new_cylinder(local) > decide {
            covered(point, "the source")?;
        }
    }
    let [lo, hi] = reading.levels;
    #[allow(clippy::cast_precision_loss)]
    let phase = (seed % 997) as f64 / 997.0;
    #[allow(clippy::cast_precision_loss)]
    let fraction = |index: usize, count: usize| (index as f64 + 0.5) / count as f64;
    let at_angle = |radius: f64, angle: f64, w: f64| {
        let (sin, cos) = angle.sin_cos();
        [radius * cos, radius * sin, w]
    };
    let mut new_boundary: Vec<[f64; 3]> = Vec::new();
    for angle in 0..WALL_ANGLES {
        #[allow(clippy::cast_precision_loss)]
        let theta = std::f64::consts::TAU * (angle as f64 + phase) / WALL_ANGLES as f64;
        for level in 0..WALL_LEVELS {
            let w = (hi - lo).mul_add(fraction(level, WALL_LEVELS), lo);
            new_boundary.push(at_angle(reading.new_radius, theta, w));
        }
    }
    let disc = |radius: f64, w: f64, out: &mut Vec<[f64; 3]>| {
        for ring in 0..CAP_RINGS {
            for angle in 0..CAP_ANGLES {
                #[allow(clippy::cast_precision_loss)]
                let theta = std::f64::consts::TAU * (angle as f64 + phase) / CAP_ANGLES as f64;
                out.push(at_angle(radius * fraction(ring, CAP_RINGS), theta, w));
            }
        }
    };
    disc(reading.new_radius, lo, &mut new_boundary);
    disc(reading.new_radius, hi, &mut new_boundary);
    for &local in &new_boundary {
        // On N's boundary; on E's unless S \ X fills the other side.
        let point = regions.world(local);
        let s = source_reader.side(point)?;
        let x = side(regions.old_boss(local), decide);
        if s == Side::Out || x == Side::In {
            covered(point, "the new wall")?;
        }
    }
    if let Some(prism) = &reading.prism {
        let mut prism_boundary: Vec<[f64; 3]> = Vec::new();
        let [p_lo, p_hi] = prism.levels;
        let (w0, w1) = (p_lo.max(lo), p_hi.min(hi));
        for &[nu, nv, offset] in &prism.planes {
            if offset.abs() >= reading.radius || w1 <= w0 {
                continue;
            }
            let half = reading
                .radius
                .mul_add(reading.radius, -offset * offset)
                .sqrt();
            for step in 0..PLANE_STEPS {
                let t = half * fraction(step, PLANE_STEPS).mul_add(2.0, -1.0);
                for level in 0..PLANE_LEVELS {
                    let w = (w1 - w0).mul_add(fraction(level, PLANE_LEVELS), w0);
                    prism_boundary.push([
                        nu.mul_add(offset, -nv * t),
                        nv.mul_add(offset, nu * t),
                        w,
                    ]);
                }
            }
        }
        for level in [p_lo, p_hi] {
            if level > lo + decide && level < hi - decide {
                disc(reading.radius, level, &mut prism_boundary);
            }
        }
        for &local in &prism_boundary {
            // On the prism's boundary inside the old wall: on X's, and on
            // E's where the source fills the prism's side and N does not
            // reach.
            let Some(inside) = regions.prism(local) else {
                continue;
            };
            if inside.abs() > band
                || regions.capped(local, reading.radius) > -decide
                || side(regions.new_cylinder(local), decide) != Side::Out
            {
                continue;
            }
            let point = regions.world(local);
            if source_reader.side(point)? == Side::In {
                covered(point, "the old boss's sides")?;
            }
        }
    }

    // Material agrees on both sides of both surfaces.
    let step = PROBE_DEFLECTIONS * deflection;
    let mut probes: Vec<Point3> = Vec::new();
    let mut offsets = |mesh: &TriangleMesh, seed: u64| {
        let stride = mesh.positions.len().div_ceil(PROBES_PER_BODY).max(1);
        #[allow(clippy::cast_possible_truncation)]
        let first = (seed % stride as u64) as usize;
        for (point, normal) in mesh
            .positions
            .iter()
            .zip(&mesh.normals)
            .skip(first)
            .step_by(stride)
        {
            if let Ok(normal) = normal.normalize() {
                probes.push(*point + normal * step);
                probes.push(*point - normal * step);
            }
        }
    };
    offsets(&result_mesh, seed);
    offsets(&source_mesh, seed.rotate_left(17));
    for &[x, y, w] in new_boundary
        .iter()
        .take(WALL_ANGLES * WALL_LEVELS)
        .step_by(PROBE_WALL_STRIDE)
    {
        let radial = Vec3::new(x, y, 0.0)
            .normalize()
            .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
        for sign in [1.0, -1.0] {
            let [dx, dy, _] = [radial.x() * step * sign, radial.y() * step * sign, 0.0];
            probes.push(regions.world([x + dx, y + dy, w]));
        }
    }
    for point in probes {
        let local = regions.local(point);
        let x = side(regions.old_boss(local), decide);
        let n = side(regions.new_cylinder(local), decide);
        // The source is read only where X and N leave the side open.
        let expected = match reading_side(Side::Near, x, n) {
            Side::Near => reading_side(source_reader.side(point)?, x, n),
            decided => decided,
        };
        if expected == Side::Near {
            continue;
        }
        let actual = result_reader.side(point)?;
        if actual != Side::Near && actual != expected {
            return disagree(format!(
                "the result has {} material at a probe where the edit's reading has {}",
                if actual == Side::In { "" } else { "no" },
                if expected == Side::In { "some" } else { "none" },
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::super::wall_witness::build_witness;
    use super::{
        Side, arc_box, boolean_rung, construction_understands, hull_distance_from_axis,
        matches_reading, old_boss_is_solid, reading_side, side,
    };
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cylinder};
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;
    use remus_topology::Topology;
    use remus_topology::explorer::solid_faces;
    use remus_topology::face::{FaceId, FaceSurface};
    use remus_topology::solid::SolidId;

    /// The generator's seed 77: a block at (−37, 25) of 66.5 × 42 × 30 and a
    /// boss of r5.25 at (−37.5, 30.25), just outside the block's corner.
    fn seed_77(topo: &mut Topology) -> (SolidId, FaceId) {
        let block = make_box(topo, 66.5, 42.0, 30.0).unwrap();
        transform_solid(topo, block, &Mat4::translation(-37.0, 25.0, 0.0)).unwrap();
        let boss = make_cylinder(topo, 5.25, 30.0).unwrap();
        transform_solid(topo, boss, &Mat4::translation(-37.5, 30.25, 0.0)).unwrap();
        let body = crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
        crate::heal::unify_faces_checked(topo, body).unwrap();
        let wall = solid_faces(topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        (body, wall)
    }

    /// The generator's seed 246 (a boss centred on the block's `x_max` side
    /// and tangent to its `y_min` side, lower than the block), with a 1 × 1
    /// box of `height` based at `base` cut from or fused onto it.
    fn seed_246_with(
        topo: &mut Topology,
        feature: Option<([f64; 3], f64, BooleanOp)>,
    ) -> (SolidId, FaceId) {
        let block = make_box(topo, 66.5, 35.0, 21.5).unwrap();
        transform_solid(topo, block, &Mat4::translation(-34.0, -8.5, 0.0)).unwrap();
        let boss = make_cylinder(topo, 4.25, 17.0).unwrap();
        transform_solid(topo, boss, &Mat4::translation(32.5, -4.25, 0.0)).unwrap();
        let mut body = crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
        crate::heal::unify_faces_checked(topo, body).unwrap();
        if let Some(([x, y, z], height, op)) = feature {
            let tool = make_box(topo, 1.0, 1.0, height).unwrap();
            transform_solid(topo, tool, &Mat4::translation(x - 0.5, y - 0.5, z)).unwrap();
            body = boolean(topo, op, body, tool).unwrap();
            crate::heal::unify_faces_checked(topo, body).unwrap();
        }
        let wall = solid_faces(topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        (body, wall)
    }

    /// The gate alone stops the review's repros of #2076 (a 0.5 deep pocket
    /// and a 1e-4 pad on the boss cap, which the construction filled or
    /// stripped while a sampled check passed), before any comparison, and
    /// lets the plain part and the same features clear of the boss through.
    #[test]
    fn the_gate_stops_features_on_the_cap_by_itself() {
        let gate = |feature| {
            let mut topo = Topology::new();
            let (body, wall) = seed_246_with(&mut topo, feature);
            let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
                unreachable!()
            };
            let (_, _, reading) = build_witness(&topo, body, wall, &cylinder, 5.0).unwrap();
            construction_understands(&topo, body, wall, &reading)
        };
        let pocket = gate(Some(([34.5, -4.25, 16.5], 0.5, BooleanOp::Cut)));
        let pad = gate(Some(([34.5, -4.25, 17.0], 1e-4, BooleanOp::Fuse)));
        for declined in [pocket, pad] {
            let error = declined.expect_err("the gate declines");
            assert!(
                error.0.contains("loop") || error.0.contains("region"),
                "{error:?}"
            );
        }
        gate(None).unwrap();
        gate(Some(([0.0, 10.0, 21.0], 0.5, BooleanOp::Cut))).unwrap();
        gate(Some(([0.0, 10.0, 21.5], 1e-4, BooleanOp::Fuse))).unwrap();
    }

    /// Run `f` with the phase trace on, returning its value, how many
    /// witnesses it built and how many booleans it ran (every route the
    /// boolean engine records).
    fn boolean_work<T>(f: impl FnOnce() -> T) -> (T, usize, usize) {
        crate::performance::configure(Some(|| 0.0));
        let value = f();
        let phases = crate::performance::drain();
        crate::performance::configure(None);
        let count =
            |keep: &dyn Fn(&str) -> bool| phases.iter().filter(|phase| keep(phase.name)).count();
        (
            value,
            count(&|name| name == "resize_cylinder.partial_wall.witness"),
            count(&|name| name.starts_with("boolean.route.")),
        )
    }

    /// Through the whole rung, the half-cylinder boss standing above its
    /// block (re-check of #2076) is refused by the old-boss check, before
    /// any later check: its flat is the wall's only side plane, which every
    /// earlier gate accepts as a block side. Without the check the rung
    /// declines here only because the witness comes out in two shells. The
    /// check reads only the source, so the refusal builds no witness and
    /// runs no boolean.
    #[test]
    fn the_rung_refuses_a_half_cylinder_boss_by_the_old_boss_check() {
        let mut topo = Topology::new();
        let (body, wall) = milled(
            &mut topo,
            ([0.0, 0.0], [40.0, 30.0, 10.0]),
            ([20.0, 15.0], 6.0, 20.0),
            Some(([20.0, 5.0, -1.0], [30.0, 25.0, 21.0])),
        );
        let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        for radius in [5.0, 6.5, 7.0] {
            let (outcome, witnesses, booleans) =
                boolean_work(|| boolean_rung(&topo, body, wall, &cylinder, radius, 7, None));
            let error = outcome
                .err()
                .unwrap_or_else(|| panic!("r{radius}: the rung built the half cylinder"));
            assert!(
                error.0.contains("not a full cylinder of material"),
                "r{radius}: {error:?}"
            );
            assert_eq!((witnesses, booleans), (0, 0), "r{radius}: boolean work");
        }
    }

    /// The rung takes the witness the rebuild rung built for the same edit
    /// instead of building it again: handed seed 77's witness at r5.5 it
    /// accepts it with no boolean of its own, and handed a failed witness it
    /// declines with that failure, again with no boolean. Left to itself it
    /// builds the witness once.
    #[test]
    fn the_rung_takes_a_witness_already_built() {
        let mut topo = Topology::new();
        let (body, wall) = seed_77(&mut topo);
        let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let rung =
            |built| boolean_work(|| boolean_rung(&topo, body, wall, &cylinder, 5.5, 7, built));

        let (fresh, witnesses, booleans) = rung(None);
        let (fresh_topo, fresh_body) = fresh.unwrap();
        assert_eq!(witnesses, 1);
        assert!(booleans >= 2, "the witness strips and fuses: {booleans}");

        let built =
            super::super::wall_witness::partial_wall_witness(&topo, body, wall, &cylinder, 5.5);
        let (taken, witnesses, booleans) = rung(Some(built));
        let (taken_topo, taken_body) = taken.unwrap();
        assert_eq!((witnesses, booleans), (0, 0));
        assert_eq!(
            remus_topology::explorer::solid_entity_counts(&taken_topo, taken_body).unwrap(),
            remus_topology::explorer::solid_entity_counts(&fresh_topo, fresh_body).unwrap(),
        );

        let failed = Err(super::Disagreement(
            "witness strip: the engine refused".into(),
        ));
        let (declined, witnesses, booleans) = rung(Some(failed));
        assert_eq!(
            declined.err().unwrap().0,
            "witness strip: the engine refused"
        );
        assert_eq!((witnesses, booleans), (0, 0));
    }

    /// An arc's box holds every point of the arc and is tight at its
    /// extremes: a tilted circle over a quarter turn, a span crossing angle
    /// zero, and the whole circle.
    #[test]
    fn arc_box_holds_the_arc_and_no_more() {
        use remus_math::vec::{Point3, Vec3};
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, -0.4, 0.8),
            2.5,
        )
        .unwrap();
        for (t0, t1) in [
            (0.2, 1.8),
            (-0.7, 0.9),
            (5.5, 7.0),
            (0.0, std::f64::consts::TAU),
        ] {
            let (min, max) = arc_box(&circle, Some((t0, t1)));
            let mut seen_min = [f64::INFINITY; 3];
            let mut seen_max = [f64::NEG_INFINITY; 3];
            for i in 0..=100_000 {
                let t = (t1 - t0).mul_add(f64::from(i) / 100_000.0, t0);
                let p = circle.evaluate(t);
                for k in 0..3 {
                    assert!(
                        p.0[k] >= min.0[k] && p.0[k] <= max.0[k],
                        "{t0}..{t1}: {p:?}"
                    );
                    seen_min[k] = seen_min[k].min(p.0[k]);
                    seen_max[k] = seen_max[k].max(p.0[k]);
                }
            }
            for k in 0..3 {
                assert!(seen_min[k] - min.0[k] < 1e-8 && max.0[k] - seen_max[k] < 1e-8);
            }
        }
    }

    /// The box's distance from the axis: zero when its projection holds the
    /// axis, the distance to its nearest side or corner otherwise.
    #[test]
    fn hull_distance_from_axis_is_the_distance_to_the_projection() {
        let boxed = |[x0, y0]: [f64; 2], [x1, y1]: [f64; 2]| -> Vec<[f64; 3]> {
            (0..8)
                .map(|c| {
                    [
                        if c & 1 == 0 { x0 } else { x1 },
                        if c & 2 == 0 { y0 } else { y1 },
                        if c & 4 == 0 { 0.0 } else { 1.0 },
                    ]
                })
                .collect()
        };
        assert!(
            hull_distance_from_axis(&boxed([-1.0, -1.0], [1.0, 1.0])).abs() < f64::MIN_POSITIVE
        );
        assert!((hull_distance_from_axis(&boxed([2.0, -1.0], [3.0, 1.0])) - 2.0).abs() < 1e-15);
        let corner = hull_distance_from_axis(&boxed([3.0, 4.0], [5.0, 6.0]));
        assert!((corner - 5.0).abs() < 1e-15, "{corner}");
    }

    /// A block of `size` at `corner` with a boss of `radius` and `height`
    /// about `centre` less the box `[min, max]` (none for a plain boss), cut
    /// from the boss alone and fused on; and its wall of `radius`.
    fn milled(
        topo: &mut Topology,
        (corner, size): ([f64; 2], [f64; 3]),
        (centre, radius, height): ([f64; 2], f64, f64),
        cut: Option<([f64; 3], [f64; 3])>,
    ) -> (SolidId, FaceId) {
        let block = make_box(topo, size[0], size[1], size[2]).unwrap();
        transform_solid(topo, block, &Mat4::translation(corner[0], corner[1], 0.0)).unwrap();
        let boss = make_cylinder(topo, radius, height).unwrap();
        transform_solid(topo, boss, &Mat4::translation(centre[0], centre[1], 0.0)).unwrap();
        let tool = cut.map(|(min, max)| {
            let tool = make_box(topo, max[0] - min[0], max[1] - min[1], max[2] - min[2]).unwrap();
            transform_solid(topo, tool, &Mat4::translation(min[0], min[1], min[2])).unwrap();
            tool
        });
        // Cut from the boss alone, or (where the engine cannot fuse that)
        // from the fused part.
        let milled_first = tool.and_then(|tool| {
            let copy = crate::copy::copy_solid(topo, boss).ok()?;
            let boss = boolean(topo, BooleanOp::Cut, copy, tool).ok()?;
            crate::compound_ops::fuse_solids(topo, &[block, boss]).ok()
        });
        let body = match (milled_first, tool) {
            (Some(body), _) => body,
            (None, Some(tool)) => {
                let fused = crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
                crate::heal::unify_faces_checked(topo, fused).unwrap();
                boolean(topo, BooleanOp::Cut, fused, tool).unwrap()
            }
            (None, None) => crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap(),
        };
        crate::heal::unify_faces_checked(topo, body).unwrap();
        let walls: Vec<FaceId> = solid_faces(topo, body)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Cylinder(c) if (c.radius() - radius).abs() < 1e-9)
            })
            .collect();
        assert_eq!(walls.len(), 1);
        (body, walls[0])
    }

    /// The edit's reading of growing `wall` by one, from the wall alone (the
    /// old-boss check reads only its frame, radius and levels).
    fn reading_of(topo: &Topology, wall: FaceId) -> super::Reading {
        let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let axis = cylinder.axis().normalize().unwrap();
        let u = (cylinder.x_axis() - axis * cylinder.x_axis().dot(axis))
            .normalize()
            .unwrap();
        let (base, height) = super::super::axial_extent(topo, wall, &cylinder).unwrap();
        let low = (base - cylinder.origin()).dot(axis);
        super::Reading {
            origin: cylinder.origin(),
            axis,
            u,
            v: axis.cross(u),
            radius: cylinder.radius(),
            new_radius: cylinder.radius() + 1.0,
            levels: [low, low + height],
            reach: cylinder.radius() * 1.02,
            over: height * 0.05,
            prism: None,
        }
    }

    /// The old-boss check alone declines every milled boss of the re-check
    /// of #2076 (a half cylinder and a boss short of a half turn standing
    /// above the block, seed 246's boss with a flat over its whole height or
    /// its upper half, a keyway, a flat in the block's side plane), and
    /// passes the generator's plain parts (seed 246, seed 77's corner, seed
    /// 232's tangent boss, seed 31's pinch).
    #[test]
    fn the_old_boss_check_declines_milled_bosses() {
        let seed_246 = ([-34.0, -8.5], [66.5, 35.0, 21.5]);
        let boss_246 = ([32.5, -4.25], 4.25, 17.0);
        let tall = ([0.0, 0.0], [40.0, 30.0, 10.0]);
        let milled_cases = [
            (
                tall,
                ([20.0, 15.0], 6.0, 20.0),
                ([20.0, 5.0, -1.0], [30.0, 25.0, 21.0]),
                "half cylinder",
            ),
            (
                tall,
                ([20.0, 15.0], 6.0, 20.0),
                ([18.0, 5.0, -1.0], [30.0, 25.0, 21.0]),
                "short of half",
            ),
            (
                seed_246,
                boss_246,
                ([32.5, -1.5, -1.0], [40.0, 2.0, 18.0]),
                "full-height flat",
            ),
            (
                seed_246,
                boss_246,
                ([32.5, -1.5, 8.0], [40.0, 2.0, 18.0]),
                "part-height flat",
            ),
            (
                tall,
                ([20.0, 32.0], 6.0, 20.0),
                ([12.0, 31.5, -1.0], [15.0, 32.5, 21.0]),
                "keyway",
            ),
            (
                ([0.0, 0.0], [40.0, 30.0, 20.0]),
                ([40.0, 30.0], 6.0, 20.0),
                ([40.0, 24.0, -1.0], [50.0, 40.0, 21.0]),
                "flat in a block side",
            ),
        ];
        for (block, boss, cut, label) in milled_cases {
            let mut topo = Topology::new();
            let (body, wall) = milled(&mut topo, block, boss, Some(cut));
            let error =
                old_boss_is_solid(&topo, body, wall, &reading_of(&topo, wall)).expect_err(label);
            assert!(error.0.contains("full cylinder"), "{label}: {error:?}");
        }
        let plain_cases = [
            (seed_246, boss_246),
            (
                ([-37.0, 25.0], [66.5, 42.0, 30.0]),
                ([-37.5, 30.25], 5.25, 30.0),
            ),
            (
                ([25.5, -8.0], [63.5, 79.5, 16.5]),
                ([89.0, 64.25], 7.25, 16.5),
            ),
            (
                ([31.0, 25.0], [35.5, 45.5, 28.0]),
                ([32.25, 61.5], 9.0, 40.0),
            ),
        ];
        for (block, boss) in plain_cases {
            let mut topo = Topology::new();
            let (body, wall) = milled(&mut topo, block, boss, None);
            old_boss_is_solid(&topo, body, wall, &reading_of(&topo, wall)).unwrap();
        }
    }

    /// The check accepts the boolean construction of the edit it reads, and
    /// declines a candidate that differs from the reading: the construction
    /// at a radius 0.05 off, the unchanged source, and the construction less
    /// a 1 × 1 × 1 block corner far from the boss.
    #[test]
    fn the_check_declines_candidates_off_the_reading() {
        let mut source = Topology::new();
        let (body, wall) = seed_77(&mut source);
        let FaceSurface::Cylinder(cylinder) = source.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let (topo, built, reading) = build_witness(&source, body, wall, &cylinder, 5.5).unwrap();
        matches_reading(&source, body, &topo, built, &reading, 7).unwrap();

        let (off, off_built, _) = build_witness(&source, body, wall, &cylinder, 5.55).unwrap();
        // A decline names the check that failed, never a reading that could
        // not run.
        let declined = |error: super::Disagreement| {
            assert!(
                error.0.contains("point") || error.0.contains("probe"),
                "{error:?}"
            );
        };
        declined(matches_reading(&source, body, &off, off_built, &reading, 7).unwrap_err());
        declined(matches_reading(&source, body, &source, body, &reading, 7).unwrap_err());

        let mut notched = Topology::new();
        let copy = crate::copy::copy_solid_between(&topo, &mut notched, built).unwrap();
        let corner = make_box(&mut notched, 1.0, 1.0, 1.0).unwrap();
        transform_solid(&mut notched, corner, &Mat4::translation(28.5, 66.0, 29.0)).unwrap();
        let notched_body = boolean(&mut notched, BooleanOp::Cut, copy, corner).unwrap();
        declined(matches_reading(&source, body, &notched, notched_body, &reading, 7).unwrap_err());
    }

    /// The sides of `E = (S \ X) ∪ N` follow the set algebra, and stay
    /// undecided when a deciding part is.
    #[test]
    fn reading_side_follows_the_set_algebra() {
        use Side::{In, Near, Out};
        assert_eq!(reading_side(Near, Near, In), In);
        assert_eq!(reading_side(In, Out, Out), In);
        assert_eq!(reading_side(In, In, Out), Out);
        assert_eq!(reading_side(Out, Near, Out), Out);
        assert_eq!(reading_side(In, Near, Out), Near);
        assert_eq!(reading_side(Near, Out, Out), Near);
        assert_eq!(reading_side(Out, Out, Near), Near);
        assert_eq!(side(-2.0, 1.0), In);
        assert_eq!(side(2.0, 1.0), Out);
        assert_eq!(side(0.5, 1.0), Near);
    }

    /// Review of #2230: generator seed 441 (an r18.75 boss tangent to the
    /// block's `y_max` side, taller than the block) with a 0.1 × 0.1 pocket
    /// 2 deep in the block top, 18.85 from the boss axis inside the block:
    /// between the old wall and the witness detour's 1 % growth (18.9375),
    /// behind the wall's sides. Shrinking the boss to r11.25 keeps the pocket
    /// (it lies outside both walls); the detour's growth would fill it and
    /// its strip, which spares the block behind the sides, would keep the
    /// fill. The detour is declined rather than fill it.
    #[test]
    fn the_witness_detour_never_fills_a_pocket_its_growth_reaches() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 70.0, 71.0, 28.5).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(11.5, 35.0, 0.0)).unwrap();
        let boss = make_cylinder(&mut topo, 18.75, 43.5).unwrap();
        transform_solid(&mut topo, boss, &Mat4::translation(20.25, 87.25, 0.0)).unwrap();
        let fused = crate::compound_ops::fuse_solids(&mut topo, &[block, boss]).unwrap();
        crate::heal::unify_faces_checked(&mut topo, fused).unwrap();
        let pocket = make_box(&mut topo, 0.1, 0.1, 3.0).unwrap();
        transform_solid(&mut topo, pocket, &Mat4::translation(20.2, 68.35, 26.5)).unwrap();
        let body = boolean(&mut topo, BooleanOp::Cut, fused, pocket).unwrap();
        crate::heal::unify_faces_checked(&mut topo, body).unwrap();
        let wall = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let in_pocket = remus_math::vec::Point3::new(20.25, 68.4, 27.5);
        let classify = |topo: &Topology, solid: SolidId| {
            crate::classify::classify_point(topo, solid, in_pocket, 1e-7, 1e-9).unwrap()
        };
        assert_eq!(
            classify(&topo, body),
            crate::classify::PointClassification::Outside,
            "the source has the pocket"
        );
        let built = super::super::wall_witness::build_detour(&topo, body, wall, &cylinder, 11.25);
        if let Ok((witness_topo, witness)) = &built {
            assert_eq!(
                classify(witness_topo, *witness),
                crate::classify::PointClassification::Outside,
                "the witness filled the pocket"
            );
        }
        let declined = built.expect_err("the growth reaches a face the strip keeps");
        assert!(
            declined.0.contains("growth the strip keeps"),
            "{declined:?}"
        );
    }

    /// The witness detour on `body`'s cylindrical wall at `new_radius`, and
    /// how the source and the detour's body (when it builds) classify
    /// `point`.
    fn detour_reads(
        topo: &Topology,
        body: SolidId,
        new_radius: f64,
        point: remus_math::vec::Point3,
    ) -> (
        crate::classify::PointClassification,
        Result<crate::classify::PointClassification, String>,
    ) {
        let wall = solid_faces(topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let classify = |topo: &Topology, solid: SolidId| {
            crate::classify::classify_point(topo, solid, point, 1e-7, 1e-9).unwrap()
        };
        let built =
            super::super::wall_witness::build_detour(topo, body, wall, &cylinder, new_radius);
        (
            classify(topo, body),
            built
                .map(|(witness_topo, witness)| classify(&witness_topo, witness))
                .map_err(|declined| declined.0),
        )
    }

    /// A boss of radius 10 standing over a block narrower than it
    /// (`|x| ≤ 2`, `0 ≤ y ≤ 25`, below 12): the block's sides give the
    /// wall's prism, which also holds the old wall's front (`y = −10`),
    /// air outside it. Shrinking to r8, the detour's growth there would
    /// fill that air and its strip, which spares the prism, would keep it.
    /// The boolean engine refuses this part's detour fuse, so the guard is
    /// read by itself: it declines rather than let the detour build it.
    #[test]
    fn the_witness_detour_never_grows_a_wall_inside_its_prism() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 4.0, 25.0, 12.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(-2.0, 0.0, 0.0)).unwrap();
        let boss = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let body = crate::compound_ops::fuse_solids(&mut topo, &[block, boss]).unwrap();
        crate::heal::unify_faces_checked(&mut topo, body).unwrap();
        let wall = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let front = remus_math::vec::Point3::new(0.0, -10.05, 6.0);
        assert_eq!(
            crate::classify::classify_point(&topo, body, front, 1e-7, 1e-9).unwrap(),
            crate::classify::PointClassification::Outside,
            "air lies outside the old wall's front"
        );
        let declined =
            super::super::wall_witness::detour_guard(&topo, body, wall, &cylinder, 8.0, &[])
                .expect_err("the old wall runs inside the prism the growth keeps");
        assert!(
            declined.0.contains("not all source material"),
            "{declined:?}"
        );
    }

    /// The seed-441 part on a flange (`−20 ≤ x ≤ 100`, `20 ≤ y ≤ 130`,
    /// `−5 ≤ z ≤ 0`) whose top is the wall's lower level. The grown wall
    /// crosses the block's far side (`y = 106`), adding that plane, so the
    /// detour's strip would take the flange beyond it down to the strip's
    /// reach below the wall, which the reading keeps. The detour is declined
    /// rather than take it.
    #[test]
    fn the_witness_detour_never_strips_below_its_wall() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 70.0, 71.0, 28.5).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(11.5, 35.0, 0.0)).unwrap();
        let boss = make_cylinder(&mut topo, 18.75, 43.5).unwrap();
        transform_solid(&mut topo, boss, &Mat4::translation(20.25, 87.25, 0.0)).unwrap();
        let flange = make_box(&mut topo, 120.0, 110.0, 5.0).unwrap();
        transform_solid(&mut topo, flange, &Mat4::translation(-20.0, 20.0, -5.0)).unwrap();
        let body = crate::compound_ops::fuse_solids(&mut topo, &[block, boss, flange]).unwrap();
        crate::heal::unify_faces_checked(&mut topo, body).unwrap();
        let (source, detour) = detour_reads(
            &topo,
            body,
            11.25,
            remus_math::vec::Point3::new(20.25, 106.2, -1.0),
        );
        assert_eq!(source, crate::classify::PointClassification::Inside);
        let declined = detour.expect_err("the strip reaches the flange beyond the added side");
        assert!(
            declined.contains("what the grown wall's sides strip"),
            "{declined}"
        );
    }

    /// The seed-441 block and boss joined by `join` (which may add more),
    /// the part moved `out` along `x`, its wall and the wall's cylinder.
    fn seed_441_far_out(
        out: f64,
        join: impl FnOnce(&mut Topology, SolidId, SolidId) -> SolidId,
    ) -> (
        Topology,
        SolidId,
        FaceId,
        remus_math::surfaces::CylindricalSurface,
    ) {
        seed_441_placed(Mat4::translation(out, 0.0, 0.0), join)
    }

    /// The block's far side (`y = 106`), the side the grown seed-441 wall
    /// adds, placed by `place`.
    fn seed_441_far_side(place: Mat4) -> (remus_math::vec::Vec3, remus_math::vec::Point3) {
        let on = place.mul_point(remus_math::vec::Point3::new(20.25, 106.0, 0.0));
        let ahead = place.mul_point(remus_math::vec::Point3::new(20.25, 107.0, 0.0));
        (ahead - on, on)
    }

    /// [`seed_441_far_out`] with the part placed by `place`.
    fn seed_441_placed(
        place: Mat4,
        join: impl FnOnce(&mut Topology, SolidId, SolidId) -> SolidId,
    ) -> (
        Topology,
        SolidId,
        FaceId,
        remus_math::surfaces::CylindricalSurface,
    ) {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 70.0, 71.0, 28.5).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(11.5, 35.0, 0.0)).unwrap();
        let boss = make_cylinder(&mut topo, 18.75, 43.5).unwrap();
        transform_solid(&mut topo, boss, &Mat4::translation(20.25, 87.25, 0.0)).unwrap();
        let body = join(&mut topo, block, boss);
        crate::heal::unify_faces_checked(&mut topo, body).unwrap();
        transform_solid(&mut topo, body, &place).unwrap();
        // The boss's wall: the widest cylinder (a pad may add a smaller one).
        let wall = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(
                    topo.face(face).unwrap().surface(),
                    FaceSurface::Cylinder(c) if c.radius() > 18.0
                )
            })
            .unwrap();
        let FaceSurface::Cylinder(cylinder) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        (topo, body, wall, cylinder)
    }

    /// 4e5 from the origin, inside the placement envelope, the level band is
    /// 5e-7 wide. The seed-441 part on a flange under it reaching 3e-7
    /// past the block's far side (`y = 106`), the side the grown wall adds:
    /// that sliver is material the detour's strip would take below the wall.
    /// The guard reads its regions to the rounding, not the level band, and
    /// declines.
    #[test]
    fn the_witness_detour_reads_a_sliver_beyond_an_added_side_far_out() {
        let (topo, body, wall, cylinder) = seed_441_far_out(4e5, |topo, block, boss| {
            let flange = make_box(topo, 120.0, 86.000_000_3, 5.0).unwrap();
            transform_solid(topo, flange, &Mat4::translation(-20.0, 20.0, -5.0)).unwrap();
            crate::compound_ops::fuse_solids(topo, &[block, boss, flange]).unwrap()
        });
        let far_side = seed_441_far_side(Mat4::translation(4e5, 0.0, 0.0));
        let declined = super::super::wall_witness::detour_guard(
            &topo,
            body,
            wall,
            &cylinder,
            11.25,
            &[far_side],
        )
        .expect_err("the sliver lies beyond the added side");
        assert!(
            declined.0.contains("what the grown wall's sides strip"),
            "{declined:?}"
        );
    }

    /// 4e5 from the origin, a pocket 3e-7 deep in the block top within the
    /// growth ring lies within the 5e-7 level band of the top; the growth
    /// would fill it and the strip keep the fill. The guard reads it and
    /// declines.
    #[test]
    fn the_witness_detour_reads_a_shallow_pocket_far_out() {
        let (topo, body, wall, cylinder) = seed_441_far_out(4e5, |topo, block, boss| {
            let fused = crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
            crate::heal::unify_faces_checked(topo, fused).unwrap();
            let pocket = make_box(topo, 0.1, 0.1, 0.000_000_3).unwrap();
            transform_solid(topo, pocket, &Mat4::translation(20.2, 68.35, 28.499_999_7)).unwrap();
            boolean(topo, BooleanOp::Cut, fused, pocket).unwrap()
        });
        let far_side = seed_441_far_side(Mat4::translation(4e5, 0.0, 0.0));
        let declined = super::super::wall_witness::detour_guard(
            &topo,
            body,
            wall,
            &cylinder,
            11.25,
            &[far_side],
        )
        .expect_err("the pocket lies in the growth kept");
        assert!(
            declined.0.contains("growth the strip keeps"),
            "{declined:?}"
        );
    }

    /// The seed-441 part, read with the side its grown wall adds, at the
    /// origin and up to 4e5 out, and turned off the coordinate axes (its
    /// rulings leaning across them): the guard reads it the same, with no
    /// region a source face meets, wherever it lies within the placement
    /// envelope. From 1e6 out, where the rounding passes a sixteenth of the
    /// tolerance and a feature the band hides could be real material (6e6
    /// out, a pocket 1.8e-7 deep), it declines.
    #[test]
    fn the_witness_detour_guard_reads_seed_441_wherever_it_lies() {
        let turned = Mat4::rotation_z(0.4) * Mat4::rotation_x(0.3);
        let placements = [0.0, 1e3, 4e5]
            .map(|out| Mat4::translation(out, 0.0, 0.0))
            .into_iter()
            .chain([turned, Mat4::translation(1e3, -2e2, 3e2) * turned]);
        let guard = |place: Mat4| {
            let (topo, body, wall, cylinder) = seed_441_placed(place, |topo, block, boss| {
                crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap()
            });
            super::super::wall_witness::detour_guard(
                &topo,
                body,
                wall,
                &cylinder,
                11.25,
                &[seed_441_far_side(place)],
            )
        };
        for place in placements {
            guard(place).unwrap_or_else(|declined| panic!("{place:?}: {declined:?}"));
        }
        for out in [1e6, 6e6, 1e8, 1e10] {
            let declined = guard(Mat4::translation(out, 0.0, 0.0)).expect_err("past the envelope");
            assert!(
                declined.0.contains("too far from the origin"),
                "{declined:?}"
            );
        }
    }

    /// A planar face is read at its stored plane, not at a vertex: with the
    /// seed-441 block top's first vertex lifted 9e-8 (within the linear
    /// tolerance), the top is still read at `z = 28.5`, the level of the
    /// region the growth keeps.
    #[test]
    fn the_witness_detour_reads_a_planar_face_at_its_plane() {
        let (mut topo, body, wall, cylinder) = seed_441_far_out(0.0, |topo, block, boss| {
            crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap()
        });
        let top = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(
                    topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { normal, d }
                        if normal.z().abs() > 0.5 && (d.abs() - 28.5).abs() < 1e-9
                )
            })
            .unwrap();
        let first = topo
            .wire(topo.face(top).unwrap().outer_wire())
            .unwrap()
            .edges()[0]
            .edge();
        let vertex = topo.edge(first).unwrap().start();
        let point = topo.vertex(vertex).unwrap().point();
        topo.vertex_mut(vertex)
            .unwrap()
            .set_point(remus_math::vec::Point3::new(
                point.x(),
                point.y(),
                point.z() + 9e-8,
            ));
        let levels =
            super::super::wall_witness::detour_face_levels(&topo, body, wall, &cylinder, top)
                .unwrap();
        assert!(levels[0] <= 28.5 && levels[1] >= 28.5, "{levels:?}");
    }

    /// A planar face whose edges state a tolerance past the linear one is
    /// read over both its edges, with that slack, and its stored plane: the
    /// seed-441 boss cap moved 5e-6 up its plane while its rim stays at
    /// `z = 43.5`, the rim's stated tolerance 1e-5. Its levels hold the
    /// plane, so a region between the rim and the plane cannot read it as
    /// clear, and the rim's own levels hold its slack either side.
    #[test]
    fn the_witness_detour_reads_a_loose_rim_with_its_slack() {
        let (mut topo, body, wall, cylinder) = seed_441_far_out(0.0, |topo, block, boss| {
            crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap()
        });
        let cap = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(
                    topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { normal, d }
                        if normal.z().abs() > 0.5 && (d.abs() - 43.5).abs() < 1e-9
                )
            })
            .unwrap();
        let FaceSurface::Plane { normal, d } = topo.face(cap).unwrap().surface().clone() else {
            unreachable!()
        };
        let rims: Vec<_> = topo
            .wire(topo.face(cap).unwrap().outer_wire())
            .unwrap()
            .edges()
            .iter()
            .map(remus_topology::OrientedEdge::edge)
            .collect();
        assert!(
            rims.iter().all(|&edge| matches!(
                topo.edge(edge).unwrap().curve(),
                remus_topology::edge::EdgeCurve::Circle(_)
            )),
            "the boss cap is bounded by its rim circle"
        );
        for &edge in &rims {
            topo.edge_mut(edge)
                .unwrap()
                .set_tolerance(Some(1e-5))
                .unwrap();
        }
        topo.face_mut(cap).unwrap().set_surface(FaceSurface::Plane {
            normal,
            d: normal.z().mul_add(5e-6, d),
        });
        let levels =
            super::super::wall_witness::detour_face_levels(&topo, body, wall, &cylinder, cap)
                .unwrap();
        // Held over both the rim, with its slack below, and the plane, with
        // its slack above.
        assert!(
            levels[0] <= 43.5 - 9e-6 && levels[1] >= 43.500_005 + 9e-6,
            "{levels:?}"
        );
        // The rim itself is read with its slack, below and above its circle.
        for edge in rims {
            let levels =
                super::super::wall_witness::detour_edge_levels(&topo, body, wall, &cylinder, edge)
                    .unwrap();
            assert!(
                levels[0] <= 43.5 - 9e-6 && levels[1] >= 43.5 + 9e-6,
                "{levels:?}"
            );
        }
    }

    /// A half-disc pad under the seed-441 part, its arc on a circle of
    /// radius 1 about `(20.25, 105.5)` that would reach `y = 106.5`, the arc
    /// itself and its chord no further than `y = 105`: wholly behind the
    /// side the grown wall adds (`y = 106`). The guard reads the arc by its
    /// box as well as its disc, so the pad strips nothing and it passes.
    #[test]
    fn the_witness_detour_reads_an_arc_by_its_box() {
        let (topo, body, wall, cylinder) = seed_441_far_out(0.0, |topo, block, boss| {
            let pad = make_cylinder(topo, 1.0, 1.0).unwrap();
            transform_solid(topo, pad, &Mat4::translation(20.25, 105.5, -1.0)).unwrap();
            let half = make_box(topo, 4.0, 2.0, 3.0).unwrap();
            transform_solid(topo, half, &Mat4::translation(18.25, 105.0, -2.0)).unwrap();
            let pad = boolean(topo, BooleanOp::Cut, pad, half).unwrap();
            crate::compound_ops::fuse_solids(topo, &[block, boss, pad]).unwrap()
        });
        super::super::wall_witness::detour_guard(
            &topo,
            body,
            wall,
            &cylinder,
            11.25,
            &[seed_441_far_side(Mat4::identity())],
        )
        .unwrap();
    }
}
