// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Bounding box computation for B-rep solids.

use std::cell::OnceCell;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_check::classify::BodyShells;
use remus_math::aabb::Aabb3;
use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::knot_ops::{surface_knot_insert_u, surface_knot_insert_v};
use remus_math::nurbs::projection::{project_point_to_surface, project_point_to_surface_seeded};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{BodyClass, BodyId, Topology};

use super::helpers::collect_solid_vertex_points;

/// The box of a solid's vertices alone: the base [`solid_bounding_box`]
/// grows, so it always lies inside that box. `None` when the solid has no
/// vertices or a lookup fails.
pub fn solid_vertex_bounding_box(topo: &Topology, solid: SolidId) -> Option<Aabb3> {
    let points = collect_solid_vertex_points(topo, solid).ok()?;
    Aabb3::try_from_points(points.iter().copied())
}

/// Compute the axis-aligned bounding box of a solid.
///
/// Uses vertex positions as the base AABB, then expands for non-planar
/// surfaces by sampling edge midpoints on the surface. This captures
/// curvature over the region recovered from the face boundary. NURBS patches
/// use a refined control hull instead of sampled extrema; an unresolved patch
/// falls back to its whole carrier hull. NURBS trim domains are recovered
/// numerically; use the internal conservative bound for decisions that must
/// prove two solids disjoint.
///
/// # Errors
///
/// Returns an error if the solid has no vertices or a topology lookup fails.
pub fn solid_bounding_box(
    topo: &Topology,
    solid: SolidId,
) -> Result<Aabb3, crate::OperationsError> {
    let points = collect_solid_vertex_points(topo, solid)?;
    let mut aabb = Aabb3::try_from_points(points.iter().copied()).ok_or_else(|| {
        crate::OperationsError::InvalidInput {
            reason: "solid has no vertices".into(),
        }
    })?;

    // Expand AABB for non-planar faces by sampling edge midpoints on the
    // actual surface. This captures curvature (e.g., the arc midpoint of a
    // fillet cylinder) without over-expanding to the surface's full extent.
    let solid_data = topo.solid(solid)?;
    let shell = topo.shell(solid_data.outer_shell())?;
    crate::preflight_face_edge_domains(topo, shell.faces(), "solid bounding-box sampling")?;
    let body = BodyShells::of_solid(solid);
    for &fid in shell.faces() {
        if let Ok(face) = topo.face(fid) {
            expand_aabb_for_face(topo, &mut aabb, &body, fid, face.surface());
        }
    }

    Ok(aabb)
}

/// Bounds for rejection/partition decisions must not depend on numerically
/// recovered NURBS trim domains. Cover the whole positive-weight carrier and
/// every authoritative boundary span instead of sampled surface extrema.
pub fn conservative_solid_bounding_box(
    topo: &Topology,
    solid: SolidId,
) -> Result<Aabb3, crate::OperationsError> {
    conservative_bounding_box(
        topo,
        &remus_topology::explorer::solid_faces(topo, solid)?,
        &BodyShells::of_solid(solid),
    )
}

/// Conservative carrier/boundary bounds for a connected face component.
pub fn conservative_face_set_bounding_box(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<Aabb3, crate::OperationsError> {
    conservative_bounding_box(topo, faces, &BodyShells::of_faces(faces))
}

fn conservative_bounding_box(
    topo: &Topology,
    faces: &[FaceId],
    body: &BodyShells,
) -> Result<Aabb3, crate::OperationsError> {
    let mut bounds = face_set_vertex_bounding_box(topo, faces)?;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        if let FaceSurface::Nurbs(surface) = face.surface() {
            bounds = bounds.union(
                remus_geometry::bounds::surface::nurbs_surface_bounds(surface, None, None).aabb(),
            );
        } else {
            expand_aabb_for_face(topo, &mut bounds, body, face_id, face.surface());
        }
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in topo.wire(wire_id)?.edges() {
                let bound =
                    remus_check::distance::face_bounds::edge_span_bound(topo, oriented.edge())?;
                if bound.is_prunable() {
                    bounds = bounds.union(bound.aabb());
                } else {
                    // Unknown bounds cannot authorize rejection.
                    return Ok(remus_geometry::bounds::FiniteBound::infinite_unknown(
                        "unknown_boundary_span",
                    )
                    .aabb());
                }
            }
        }
    }
    Ok(bounds)
}

/// Compute the axis-aligned bounding box of a first-class sheet body.
///
/// # Errors
///
/// Returns a typed body-class mismatch for a shell that is not tagged as a
/// sheet, or an error if the sheet has no vertices or a topology lookup fails.
pub fn sheet_bounding_box(
    topo: &Topology,
    sheet: ShellId,
) -> Result<Aabb3, crate::OperationsError> {
    let actual = topo.body_class_of(BodyId::Shell(sheet))?;
    if actual != BodyClass::Sheet {
        return Err(crate::OperationsError::BodyClassMeasureMismatch {
            operation: "bounding box",
            expected: BodyClass::Sheet.as_str(),
            actual: actual.as_str(),
        });
    }
    face_set_bounding_box(topo, topo.shell(sheet)?.faces())
}

/// Compute a conservative axis-aligned bounding box over an arbitrary set of
/// faces (e.g. one connected component of a multi-region solid).
///
/// Like [`solid_bounding_box`], the box starts from the faces' vertex
/// positions and is then expanded for surface curvature, so the returned box
/// encloses each resolved patch; NURBS trim recovery is numerical. Used by the
/// disjoint-fuse fast path to test whether two operands' components are
/// spatially separated.
///
/// # Errors
///
/// Returns an error if the face set is empty (no vertices) or a topology
/// lookup fails.
pub fn face_set_bounding_box(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<Aabb3, crate::OperationsError> {
    // Any new input this box reads must also join `face_box_memo`'s key.
    let mut aabb = face_set_vertex_bounding_box(topo, faces)?;
    let body = BodyShells::of_faces(faces);
    for &fid in faces {
        expand_aabb_for_face(topo, &mut aabb, &body, fid, topo.face(fid)?.surface());
    }
    Ok(aabb)
}

/// The box of a face set's boundary vertices: the box
/// [`face_set_bounding_box`] starts from before its curvature expansion, so
/// always contained in it, with the same error conditions.
///
/// # Errors
///
/// Returns an error if the face set has no vertices, an edge domain fails the
/// sampling preflight, or a topology lookup fails.
pub fn face_set_vertex_bounding_box(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<Aabb3, crate::OperationsError> {
    crate::preflight_face_edge_domains(topo, faces, "face-set bounding-box sampling")?;
    let mut vertex_ids = Vec::new();
    for &fid in faces {
        let face = topo.face(fid)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            let wire = topo.wire(wire_id)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                vertex_ids.push(edge.start());
                vertex_ids.push(edge.end());
            }
        }
    }
    // hot: 1,326+ calls, ~3,484,000 n*log2(n) work, n up to 4,592 in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    vertex_ids.sort_unstable();
    vertex_ids.dedup();

    let mut points = Vec::with_capacity(vertex_ids.len());
    for vid in vertex_ids {
        points.push(topo.vertex(vid)?.point());
    }
    Aabb3::try_from_points(points.iter().copied()).ok_or_else(|| {
        crate::OperationsError::InvalidInput {
            reason: "face set has no vertices".into(),
        }
    })
}

/// Expand an AABB to include a point.
fn aabb_include(aabb: &mut Aabb3, p: Point3) {
    *aabb = aabb.union(Aabb3 { min: p, max: p });
}

/// Expand an AABB for a face, accounting for surface curvature.
///
/// Uses different strategies based on surface type:
/// - **Sphere/Torus**: analytic expansion over the face's *trimmed* parameter
///   region, recovered from its boundary (see [`ring_patch_box`])
/// - **Cylinder/Cone**: wire-bounded expansion (sample edge midpoints
///   to avoid over-expanding for partial arcs like fillets)
/// - **NURBS**: refined control hull over the recovered trim rectangle
///   (see [`nurbs_patch_domain`])
/// - **Plane**: no expansion needed
#[allow(clippy::too_many_lines)]
fn expand_aabb_for_face(
    topo: &Topology,
    aabb: &mut Aabb3,
    body: &BodyShells,
    face_id: remus_topology::face::FaceId,
    surface: &FaceSurface,
) {
    // Any new input read here must also join `face_box_memo`'s key.
    //
    // Always sample wire midpoints — captures curvature of curved boundary
    // edges (Circle, Ellipse, NurbsCurve) regardless of surface type.
    // Critical for: cone base discs (Plane face with circle edge), partial
    // arcs whose extremes lie between vertices, and any curved edge on a
    // planar face.
    sample_face_wire_midpoints(topo, aabb, face_id);

    match surface {
        FaceSurface::Plane { .. } => {}

        // Sphere and torus: analytic expansion, but only over the parameter
        // region the face actually occupies. Sampling the whole surface is
        // what made an imported part's box twice its true size — a 4 mm blend
        // riding a 270 mm ring reported the entire ring (issue: imported CATIA
        // part misframes Fit View). A face that genuinely wraps its surface
        // still gets the full extent, because the domain recovery below falls
        // back to the full period whenever the boundary does not bound.
        FaceSurface::Sphere(s) => {
            let (lo, hi) = ring_patch_box(
                s.center(),
                [s.x_axis(), s.y_axis(), s.z_axis()],
                0.0,
                s.radius(),
                sphere_patch_domain(topo, body, face_id, s),
            );
            aabb_include(aabb, lo);
            aabb_include(aabb, hi);
        }
        FaceSurface::Torus(t) => {
            let (lo, hi) = ring_patch_box(
                t.center(),
                [t.x_axis(), t.y_axis(), t.z_axis()],
                t.major_radius(),
                t.minor_radius(),
                torus_patch_domain(topo, body, face_id, t),
            );
            aabb_include(aabb, lo);
            aabb_include(aabb, hi);
        }

        // Cylinder and cone: analytic expansion over the arc the face spans,
        // like the sphere and torus above. A full circle at every vertex's
        // axial slice bounded the whole surface's ring, so a partial face — an
        // intersection, a D-flat, an arc a cut leaves — reported the cylinder
        // it was cut from (OpenZCAD production QA CAD-02: 30 × 30 × 12 mm for
        // a 4.14 × 6.18 × 12 mm intersection).
        FaceSurface::Cylinder(c) => {
            expand_cylinder_patch(topo, aabb, face_id, c);
        }
        FaceSurface::Cone(c) => {
            expand_cone_patch(topo, aabb, face_id, c);
        }

        // NURBS: bound the surface over the region the face is trimmed
        // to, not the whole knot domain — a face cut from the corner of a big
        // patch must not report the rest of the patch, same as the analytic
        // arms above.
        FaceSurface::Nurbs(nurbs) => {
            // The surface lies inside its control points' convex hull (the
            // weights are positive by construction), so if that hull is
            // already inside the box, no sample of this face can move it.
            // Skips the projection below outright — and the final box is the
            // same either way, since `aabb` only ever grows.
            if control_hull_within(nurbs, aabb) {
                return;
            }
            let dom = nurbs_patch_domain(topo, face_id, nurbs);
            *aabb = aabb.union(nurbs_patch_hull(nurbs, dom));
        }
    }
}

/// Knot insertion at the recovered trim rectangle restricts the active
/// control hull without losing extrema between samples. If refinement cannot
/// be represented safely, the whole carrier hull remains a sound fallback.
fn nurbs_patch_hull(nurbs: &NurbsSurface, domain: PatchDomain) -> Aabb3 {
    let refine = || -> Result<NurbsSurface, remus_math::MathError> {
        let mut refined = nurbs.clone();
        for u in [domain.u.0, domain.u.1] {
            let (lo, hi) = nurbs.domain_u();
            if u > lo + 1e-15 && u < hi - 1e-15 {
                refined = surface_knot_insert_u(&refined, u, nurbs.degree_u())?;
            }
        }
        for v in [domain.v.0, domain.v.1] {
            let (lo, hi) = nurbs.domain_v();
            if v > lo + 1e-15 && v < hi - 1e-15 {
                refined = surface_knot_insert_v(&refined, v, nurbs.degree_v())?;
            }
        }
        Ok(refined)
    };
    if let Ok(refined) = refine() {
        // The span finder selects the right span at a knot. At a continuous
        // upper trim, use its left span: its closed control hull already
        // contains the endpoint, without the next patch's unrelated points.
        // Keep both sides of a discontinuity (multiplicity degree + 1).
        let hull_span = |span: (f64, f64), knots: &[f64], degree: usize| {
            if span.0 < span.1
                && knots
                    .iter()
                    .filter(|&&k| k.partial_cmp(&span.1) == Some(std::cmp::Ordering::Equal))
                    .count()
                    <= degree
            {
                (span.0, span.1.next_down())
            } else {
                span
            }
        };
        let bound = remus_geometry::bounds::surface::nurbs_surface_bounds(
            &refined,
            Some(hull_span(domain.u, refined.knots_u(), refined.degree_u())),
            Some(hull_span(domain.v, refined.knots_v(), refined.degree_v())),
        );
        if bound.is_prunable() {
            return bound.aabb();
        }
    }
    remus_geometry::bounds::surface::nurbs_surface_bounds(nurbs, None, None).aabb()
}

/// Steps taken along each boundary edge when recovering a face's trimmed
/// parameter region. Sixteen keep a step round a whole rim well under the half
/// turn past which the short way round is the wrong one.
const TRIM_SAMPLES_PER_EDGE: usize = 16;

/// How far a parameter must bend over three samples for its turn between them
/// to be looked for: below this it runs straight up to rounding, and stopping
/// at a sample loses less than an eighth of it.
const TRIM_TURN_TOL: f64 = 1e-9;

/// How far into its first and last step an edge is looked at, as a share of
/// the step. A second probe closer to the end catches a turn before the first.
const TRIM_END_PEEK: f64 = 1.0 / 64.0;

/// The least angle that counts as a gap in a face's boundary: closing a smaller
/// one widens a box by a billionth of the radius at most.
const ARC_GAP_MIN: f64 = 1e-6;

/// The angle within which a boundary stays at one: a seam's own, to rounding.
/// A wider arc is one, however thin: on a radius of a kilometre in millimetres
/// it is a tenth of one across.
const ONE_ANGLE: f64 = 1e-7;

/// Samples per boundary edge when recovering a NURBS face's region. Lower than
/// [`TRIM_SAMPLES_PER_EDGE`] because a NURBS surface has no closed-form
/// inversion: each sample costs a coarse grid search plus Newton (~4.5 us,
/// against an `atan2` on the analytic surfaces). 8 resolves a trim curve's
/// parameter span well inside [`NURBS_DOMAIN_PAD`].
const NURBS_TRIM_SAMPLES_PER_EDGE: usize = 8;

/// Maximum number of boundary samples one NURBS face may spend on recovery.
///
/// Per-edge sampling alone makes the cost scale with edge count, and a face
/// carved up by neighbouring features can carry dozens of edges — the same
/// per-edge density that costs 36 projections on a four-sided face costs 432 on
/// a forty-eight-sided one. Spreading a budget instead keeps a face's recovery
/// bounded, and costs such a face nothing: its own edge endpoints already
/// resolve the boundary finely.
const NURBS_TRIM_SAMPLE_BUDGET: usize = 64;

/// Evenly reduce boundary samples to the fixed NURBS inversion budget.
///
/// Sampling first and then reducing keeps coverage spread over the outer and
/// inner wires while placing a hard bound on both the duplicate filtering and
/// surface inversion performed by [`nurbs_patch_domain`].
fn limit_nurbs_trim_samples(samples: Vec<Point3>) -> Vec<Point3> {
    if samples.len() <= NURBS_TRIM_SAMPLE_BUDGET {
        return samples;
    }

    let last = samples.len() - 1;
    (0..NURBS_TRIM_SAMPLE_BUDGET)
        .map(|i| samples[i * last / (NURBS_TRIM_SAMPLE_BUDGET - 1)])
        .collect()
}

/// Newton tolerance for inverting a boundary sample onto its NURBS surface.
///
/// The value [`ParametricSurface::project_point`](remus_math::traits::ParametricSurface::project_point)
/// hardcodes, which is the solve this replaced.
const NURBS_PROJECT_TOL: f64 = 1e-7;

/// Floor for the residual a seeded inversion may leave, as a fraction of the
/// surface's own size.
///
/// It cannot be [`NURBS_PROJECT_TOL`]: a boundary sample is a point of the
/// *edge* curve, which lies on the face's surface only to the tolerance the
/// edge was built or imported at, so demanding the Newton tolerance itself
/// would reject every healthy-but-inexact edge and fall back on all of them —
/// slower than never having seeded at all. Nor can it be an absolute slack,
/// which would mean different things on a part drawn in metres and one drawn
/// in millimetres.
///
/// This is only the floor. How far a face's edges actually sit off its surface
/// is a property of that face, not a constant, so the real budget is learned
/// per face — see [`SeedBudget`].
const NURBS_SEED_FLOOR_FRAC: f64 = 1e-5;

/// Margin over a face's own observed edge-to-surface gap within which a seeded
/// inversion is still believed.
///
/// The failure being screened out is a seed whose basin led somewhere else on
/// the patch, which lands a good fraction of the patch away — far outside a
/// few times the gap the face's own edges already show.
const NURBS_SEED_SLACK: f64 = 4.0;

/// Slack added to each side of a recovered NURBS parameter span, as a fraction
/// of that span.
///
/// A region bounded by a closed loop has exactly its boundary's parameter box,
/// so the only error is that a finite set of samples can miss where the trim
/// curve reaches furthest between them. This covers that, and the residue of
/// Newton's distance-space convergence.
const NURBS_DOMAIN_PAD: f64 = 0.1;

/// The `(u, v)` rectangle a face occupies on its surface.
///
/// A span equal to the surface's full extent in that direction — a period of
/// `TAU` on the analytic surfaces, the knot domain on a NURBS one — means "the
/// boundary does not bound the face here": it wraps, or it degenerates to a
/// seam. Recovery returns exactly that whenever it cannot prove otherwise.
struct PatchDomain {
    u: (f64, f64),
    v: (f64, f64),
}

/// Sample every boundary edge of a face — outer wire and inner wires — at
/// `per_edge` intervals, endpoints included.
fn face_boundary_samples(topo: &Topology, face_id: FaceId, per_edge: usize) -> Vec<Point3> {
    let mut pts = Vec::new();
    let Ok(face) = topo.face(face_id) else {
        return pts;
    };
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wid) else {
            continue;
        };
        for oe in wire.edges() {
            pts.extend(
                edge_samples(topo, oe.edge(), per_edge)
                    .into_iter()
                    .flatten(),
            );
        }
    }
    pts
}

/// The point a fraction of the way along an edge's parameter; `None` for an
/// edge that cannot be read.
fn edge_reader(topo: &Topology, edge: EdgeId) -> Option<impl Fn(f64) -> Point3> {
    let edge = topo.edge(edge).ok()?;
    let p_start = topo.vertex(edge.start()).ok()?.point();
    let p_end = topo.vertex(edge.end()).ok()?.point();
    let (t0, t1) = edge.strict_domain().ok()?;
    Some(move |frac: f64| {
        let t = (t1 - t0).mul_add(frac, t0);
        edge.curve().evaluate_with_endpoints(t, p_start, p_end)
    })
}

/// Points of an edge at `count` even steps of its parameter, both ends
/// included; `None` for an edge that cannot be read.
fn edge_samples(topo: &Topology, edge: EdgeId, count: usize) -> Option<Vec<Point3>> {
    let at = edge_reader(topo, edge)?;
    #[allow(clippy::cast_precision_loss)]
    Some((0..=count).map(|i| at(i as f64 / count as f64)).collect())
}

/// A stretch of one parameter: where it begins and where it ends.
type Stretch = (f64, f64);

/// Inner ends of the two endpoint knot spans, in fractions of the trimmed
/// edge. Clip each search to one sampling step, even for a single-span curve.
/// Fractions increase along the edge even when its trim runs backwards.
fn spline_end_spans(topo: &Topology, id: EdgeId, step: f64) -> Option<[f64; 2]> {
    let edge = topo.edge(id).ok()?;
    let remus_topology::edge::EdgeCurve::NurbsCurve(curve) = edge.curve() else {
        return None;
    };
    let (start, end) = edge.strict_domain().ok()?;
    let mut first = step;
    let mut last = 1.0 - step;
    for &knot in curve.knots() {
        let fraction = (knot - start) / (end - start);
        if fraction > 0.0 && fraction < 1.0 {
            first = first.min(fraction);
            last = last.max(fraction);
        }
    }
    Some([first, last])
}

/// The stretches of `u` and of `v` an analytic face's boundary runs through on
/// its carrier: one for each edge, as far as [`TRIM_SAMPLES_PER_EDGE`] steps
/// along it reach, and where it turns back within a step, as far as it goes.
/// An opening longer than wide turns at its ends within one step, and samples
/// alone stop short of it.
///
/// `u` closes after a turn on every carrier; `v_closes` says the same of `v`.
/// A step along a parameter that closes goes the short way round. A sample
/// without a value (`NaN`: a longitude at a pole) parts its edge's stretch.
fn trim_stretches(
    topo: &Topology,
    face_id: FaceId,
    v_closes: bool,
    project: &dyn Fn(Point3) -> (f64, f64),
) -> [Vec<Stretch>; 2] {
    const STEPS: usize = TRIM_SAMPLES_PER_EDGE;
    let mut stretches = [Vec::new(), Vec::new()];
    let Ok(face) = topo.face(face_id) else {
        return stretches;
    };
    #[allow(clippy::cast_precision_loss)]
    let along = |i: usize| i as f64 / STEPS as f64;
    let step = along(1);
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire).map_or(&[][..], Wire::edges) {
            let Some(point_at) = edge_reader(topo, oe.edge()) else {
                continue;
            };
            let at = |frac: f64| <[f64; 2]>::from(project(point_at(frac)));
            let seen: [_; STEPS + 1] = std::array::from_fn(|i| at(along(i)));
            let spans = spline_end_spans(topo, oe.edge(), step);
            // Share each endpoint probe between both parameters.
            let peeks: [[OnceCell<[f64; 2]>; 2]; 2] = Default::default();
            for (axis, closes) in [true, v_closes].into_iter().enumerate() {
                let ahead = |from: [f64; 2], to: [f64; 2]| {
                    let d = to[axis] - from[axis];
                    if closes && d.abs() > PI {
                        d - TAU.copysign(d)
                    } else {
                        d
                    }
                };
                let steps: [f64; STEPS] = std::array::from_fn(|i| ahead(seen[i], seen[i + 1]));
                // Where the edge is at a sample, and how far it has been.
                let mut here = seen[0][axis];
                let mut run = (here, here);
                for i in 0..=STEPS {
                    if i > 0 {
                        here = if closes {
                            here + steps[i - 1]
                        } else {
                            seen[i][axis]
                        };
                        if here.is_nan() {
                            if !run.0.is_nan() {
                                stretches[axis].push(run);
                            }
                            here = seen[i][axis];
                            run = (here, here);
                        }
                        run = (run.0.min(here), run.1.max(here));
                    }
                    // A short knot span can turn before any fixed probe or
                    // even leave the three regular samples collinear. Search
                    // it directly in both directions, including the knot.
                    if let Some(ends) = spans
                        && (i == 0 || i == STEPS)
                    {
                        let end = ends[usize::from(i != 0)];
                        let at_end = along(i);
                        let offset = |frac| ahead(seen[i], at(frac));
                        let knot = here + offset(end);
                        run = (run.0.min(knot), run.1.max(knot));
                        for sign in [-1.0, 1.0] {
                            let peak = furthest(at_end.min(end), at_end.max(end), &|frac| {
                                sign * offset(frac)
                            });
                            let value = here + offset(peak);
                            run = (run.0.min(value), run.1.max(value));
                        }
                    }
                    // The parabola through three samples, and where it turns,
                    // in steps from the middle one, which is the next to an
                    // edge's own end.
                    let middle = i.clamp(1, STEPS - 1);
                    let bend = steps[middle] - steps[middle - 1];
                    if bend.is_nan() || bend.abs() <= TRIM_TURN_TOL {
                        continue;
                    }
                    let turn = -0.5 * (steps[middle] + steps[middle - 1]) / bend;
                    let (from, to, way) = if i == middle {
                        if turn.abs() > 0.75 {
                            continue;
                        }
                        (along(i - 1), along(i + 1), -bend.signum())
                    } else {
                        // Beyond an end is no sample to show a turn beside it,
                        // as where a closed rim begins short of its furthest
                        // point. The edge then leaves its end the other way
                        // than its first step goes. The parabola does not tell:
                        // a spline may run at another pace in each step.
                        let (inward, goes, peek) = if i == 0 {
                            (step, steps[0], &peeks[0])
                        } else {
                            (-step, -steps[STEPS - 1], &peeks[1])
                        };
                        // A shallow peak can lie between the end and the first
                        // probe even when both samples appear to fall away.
                        let turn_at_end = [TRIM_END_PEEK, TRIM_END_PEEK.powi(3)]
                            .into_iter()
                            .zip(peek)
                            .any(|(offset, sample)| {
                                let value =
                                    sample.get_or_init(|| at(inward.mul_add(offset, along(i))));
                                let leaves = ahead(seen[i], *value);
                                leaves.abs() > TRIM_TURN_TOL * offset && leaves * goes < 0.0
                            });
                        if !turn_at_end {
                            continue;
                        }
                        let next = along(i) + inward;
                        (next.min(along(i)), next.max(along(i)), -goes.signum())
                    };
                    let far = furthest(from, to, &|frac| way * ahead(seen[i], at(frac)));
                    let far = here + ahead(seen[i], at(far));
                    run = (run.0.min(far), run.1.max(far));
                }
                if !run.0.is_nan() {
                    stretches[axis].push(run);
                }
            }
        }
    }
    stretches
}

/// The least and the greatest value of some stretches; `None` without any.
fn extent(stretches: &[Stretch]) -> Option<Stretch> {
    (!stretches.is_empty()).then(|| {
        stretches
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(a, b)| {
                (lo.min(a).min(b), hi.max(a).max(b))
            })
    })
}

/// The part of a turn some stretches run through, read as one arc: all but the
/// widest gap they leave. The full turn when they leave none, and when they
/// stay at one angle, which bounds nothing.
///
/// A gap between two samples of one edge is none: a rim sampled every
/// sixteenth of a turn goes round however densely other edges are sampled.
fn arc_covered(stretches: &[Stretch]) -> Stretch {
    let mut arcs: Vec<_> = stretches
        .iter()
        .map(|&(a, b)| {
            let from = a.rem_euclid(TAU);
            (from, from + (b - a))
        })
        .collect();
    arcs.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    // How far the arcs have reached, begun a turn back.
    let mut reached = arcs.iter().map(|arc| arc.1).fold(0.0, f64::max) - TAU;
    let (mut start, mut gap) = (0.0, 0.0);
    for (from, to) in arcs {
        if from - reached > gap {
            (start, gap) = (from, from - reached);
        }
        reached = reached.max(to);
    }
    if gap > ARC_GAP_MIN && TAU - gap > ONE_ANGLE {
        (start, start + TAU - gap)
    } else {
        (0.0, TAU)
    }
}

/// [`arc_covered`] on a carrier closed on itself, a ball or a ring, for a face
/// whose side of its boundary is not known.
///
/// Beside a gap in the boundary of a cylinder or a cone there is no face, or
/// it would run on for ever. Here the gap may be all face, where the boundary
/// goes round what is cut out of it, and which way a loop runs tells nothing
/// where its shell does not say how it winds its loops. A gap no wider than a
/// few steps of the boundary counts for none, then. `angle` reads the
/// parameter off a point.
fn arc_covered_closed(
    topo: &Topology,
    face_id: FaceId,
    stretches: &[Stretch],
    angle: &dyn Fn(Point3) -> f64,
) -> Stretch {
    let arc = arc_covered(stretches);
    let gap = TAU - (arc.1 - arc.0);
    if gap <= ARC_GAP_MIN || gap >= TAU / 3.0 {
        return arc;
    }
    let mut angles: Vec<_> = face_boundary_samples(topo, face_id, TRIM_SAMPLES_PER_EDGE)
        .into_iter()
        .map(angle)
        .filter(|angle| !angle.is_nan())
        .collect();
    angles.compact_sort_by(f64::total_cmp);
    angles.dedup_by(|a, b| (*a - *b).abs() < ONE_ANGLE);
    #[allow(clippy::cast_precision_loss)]
    if gap * (angles.len() as f64) < 2.5 * TAU {
        (0.0, TAU)
    } else {
        arc
    }
}

/// Whether a wire of a face on a ball or a ring goes round the face in its
/// `(u, v)` chart; `false` where it goes round what is cut out of the rest of
/// the carrier. The face is on the wire's `left`, or on its right.
///
/// `height` is what a step along `u` counts for at `v`: the area it adds is the
/// carrier's, or its sign at least. `None` where the wire closes only after a
/// turn, where an edge cannot be read or two samples lie too far apart to tell
/// which way round is short, as beside a pole, and where the area is too small
/// to tell its sign.
fn goes_round_the_face(
    topo: &Topology,
    wire: &Wire,
    left: bool,
    v_closes: bool,
    height: fn(f64) -> f64,
    project: &dyn Fn(Point3) -> (f64, f64),
) -> Option<bool> {
    // A sliver may be thinner than its rims bow between two samples.
    [1, 4, 16].into_iter().find_map(|finer| {
        let count = TRIM_SAMPLES_PER_EDGE * finer;
        loop_area(topo, wire, count, v_closes, height, project).map(|area| (area > 0.0) == left)
    })
}

/// The area on the left of a wire that closes in the chart without a turn, by
/// `count` steps of each edge; `None` where half as many give another one.
fn loop_area(
    topo: &Topology,
    wire: &Wire,
    count: usize,
    v_closes: bool,
    height: fn(f64) -> f64,
    project: &dyn Fn(Point3) -> (f64, f64),
) -> Option<f64> {
    // The short way round, where it is plain which one that is.
    let ahead = |closes: bool, from: f64, to: f64| {
        if closes {
            let step = (to - from + PI).rem_euclid(TAU) - PI;
            (step.abs() <= FRAC_PI_2).then_some(step)
        } else {
            Some(to - from)
        }
    };
    let below = |path: &[(f64, f64)], every: usize| -> f64 {
        path.iter()
            .step_by(every)
            .zip(path.iter().skip(every).step_by(every))
            .map(|(a, b)| (b.0 - a.0) * f64::midpoint(height(a.1), height(b.1)))
            .sum()
    };
    let mut first = None;
    // Where the wire is as the samples read, and as it runs on without a jump.
    let (mut read, mut here) = ((0.0, 0.0), (0.0, 0.0));
    let (mut area, mut coarse) = (0.0, 0.0);
    for oe in wire.edges() {
        let mut points = edge_samples(topo, oe.edge(), count)?;
        if !oe.is_forward() {
            points.reverse();
        }
        let mut path = Vec::with_capacity(points.len());
        for at in points.into_iter().map(project) {
            if first.is_none() {
                (first, here) = (Some(at), at);
            } else {
                here.0 += ahead(true, read.0, at.0)?;
                here.1 += ahead(v_closes, read.1, at.1)?;
            }
            read = at;
            path.push(here);
        }
        area -= below(&path, 1);
        coarse -= below(&path, 2);
    }
    let first = first?;
    let turned = [here.0 - first.0, here.1 - first.1];
    let closes = turned.iter().all(|turn| turn.abs() < PI);
    (closes && (area - coarse).abs() < 0.5 * area.abs()).then_some(area)
}

/// Where `f` is largest between `lo` and `hi`, by golden section. Twenty
/// steps leave a ten-thousandth of the way, and a value at a smooth maximum
/// closer by the square of that.
fn furthest(mut lo: f64, mut hi: f64, f: &dyn Fn(f64) -> f64) -> f64 {
    const KEEP: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (hi - KEEP * (hi - lo), lo + KEEP * (hi - lo));
    let (mut fa, mut fb) = (f(a), f(b));
    for _ in 0..20 {
        if fa < fb {
            (lo, a, fa) = (a, b, fb);
            b = lo + KEEP * (hi - lo);
            fb = f(b);
        } else {
            (hi, b, fb) = (b, a, fa);
            a = hi - KEEP * (hi - lo);
            fa = f(a);
        }
    }
    0.5 * (lo + hi)
}

/// Total edges across a face's outer and inner wires.
fn face_boundary_edge_count(topo: &Topology, face_id: FaceId) -> usize {
    let Ok(face) = topo.face(face_id) else {
        return 0;
    };
    std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .filter_map(|wid| topo.wire(wid).ok())
        .map(|wire| wire.edges().len())
        .sum()
}

/// Choose a boundary sampling density without letting attacker-controlled
/// topology exceed the fixed trim-recovery budget.
fn nurbs_trim_samples_per_edge(edge_count: usize) -> Option<usize> {
    if edge_count > NURBS_TRIM_SAMPLE_BUDGET {
        return None;
    }
    Some(
        NURBS_TRIM_SAMPLE_BUDGET
            .checked_div(edge_count)
            .unwrap_or(NURBS_TRIM_SAMPLES_PER_EDGE)
            .clamp(1, NURBS_TRIM_SAMPLES_PER_EDGE),
    )
}

/// Recover the `(u, v)` rectangle a toroidal face occupies.
///
/// Both torus directions are periodic and free of degeneracies, so a face is
/// bounded in a direction exactly when its boundary leaves a gap there —
/// which is what [`arc_covered`] tests, returning the full period
/// when it finds none.
fn torus_patch_domain(
    topo: &Topology,
    body: &BodyShells,
    face_id: FaceId,
    t: &ToroidalSurface,
) -> PatchDomain {
    // Inner wires bound holes, not the occupied patch. Their angular samples
    // can therefore describe the complement of the face and must never be
    // used to shrink a conservative box. Until domain recovery can classify
    // periodic complements, retain the full analytic extent for holed faces.
    let whole = PatchDomain {
        u: (0.0, TAU),
        v: (0.0, TAU),
    };
    let Ok(face) = topo.face(face_id) else {
        return whole;
    };
    if !face.inner_wires().is_empty() {
        return whole;
    }
    let project = |p| t.project_point(p);
    let [us, vs] = trim_stretches(topo, face_id, true, &project);
    let (u, v) = (arc_covered(&us), arc_covered(&vs));
    if [u, v].iter().all(|arc| arc.1 - arc.0 >= TAU) {
        return whole;
    }
    // Beside a gap lies no boundary, so all of it is in the face or none.
    let round_the_face = topo.wire(face.outer_wire()).ok().and_then(|wire| {
        // A band closed by its seam lies on both sides of that.
        if uses_an_edge_twice(wire) {
            return Some(true);
        }
        let left = body.told_left(topo, face_id).ok()??;
        goes_round_the_face(topo, wire, left, true, |v| v, &project)
    });
    match round_the_face {
        Some(true) => PatchDomain { u, v },
        Some(false) => whole,
        None => PatchDomain {
            u: arc_covered_closed(topo, face_id, &us, &|p| project(p).0),
            v: arc_covered_closed(topo, face_id, &vs, &|p| project(p).1),
        },
    }
}

/// Recover the `(u, v)` rectangle a spherical face occupies.
///
/// Longitude is periodic and handled like the torus. Latitude is not: a polar
/// cap's only boundary is one latitude circle, so its sampled latitude range
/// collapses to that circle while the face runs on to the pole. Check
/// pole ownership before using a bounded longitude range, since a gap in
/// the rim samples need not be a gap in the face.
fn sphere_patch_domain(
    topo: &Topology,
    body: &BodyShells,
    face_id: FaceId,
    s: &SphericalSurface,
) -> PatchDomain {
    // As for a torus, an inner loop encloses excluded geometry. Falling back
    // to the whole surface is conservative and prevents a hole near one side
    // of the sphere from hiding the occupied face on the opposite side.
    let whole = PatchDomain {
        u: (0.0, TAU),
        v: (-FRAC_PI_2, FRAC_PI_2),
    };
    let Ok(face) = topo.face(face_id) else {
        return whole;
    };
    if !face.inner_wires().is_empty() {
        return whole;
    }
    let project = |p| {
        let (u, v) = s.project_point(p);
        // At a pole the longitude is whatever rounding makes it.
        let at_pole = FRAC_PI_2 - v.abs() < 1e-7;
        (if at_pole { f64::NAN } else { u }, v)
    };
    let [us, vs] = trim_stretches(topo, face_id, false, &project);
    let mut u = arc_covered(&us);
    let mut left = true;
    if u.1 - u.0 < TAU - 1e-12 {
        if let Ok(Some(told)) = body.told_left(topo, face_id) {
            left = told;
        } else {
            // Other bodies of the shell that wind the other way are no proof
            // that this one does, but leave its side open.
            if !matches!(body.winds_left(topo, face_id), Ok(true)) {
                return whole;
            }
            u = arc_covered_closed(topo, face_id, &us, &|p| project(p).0);
        }
    }
    if u.1 - u.0 >= TAU - 1e-12 {
        return whole;
    }
    // A sphere union can leave almost the whole equator as one arc and
    // divide a tiny section among several more. The largest sample gap
    // then lies on the equator. If the circular trim separates the poles,
    // every meridian crosses it, whatever the sampling density.
    let pole = s.z_axis() * s.radius();
    if let Ok(wire) = topo.wire(face.outer_wire())
        && remus_topology::validation::validate_wire_closed(wire, topo).is_ok()
    {
        let holds_pole = if let Ok(Some(trim)) =
            remus_topology::sphere_trim::SphereTrim::build(topo, face, s, left)
        {
            // A great-circle walk may miss a small rim in every direction.
            // A single cap has a direct half-space test in that case too.
            cap_includes_pole(topo, wire, s, left)
                || match (
                    trim.contains(s.center() + pole),
                    trim.contains(s.center() - pole),
                ) {
                    // Both, where what is left of a merged ball has something
                    // out of its side. A small patch of a shell that winds the
                    // other way, and does not tell, reads the same and gets the
                    // whole ball.
                    (Some(true), _) | (_, Some(true)) => true,
                    // With a pole on the boundary, meridians bound the slice
                    // between them and the rest of the ball alike. One down
                    // the gap crosses no boundary: all of it is in the face,
                    // or none. Every walk from a point passes the one opposite
                    // to it, which may be undecided, so more than one is asked.
                    // None is decided where every walk misses a small rim.
                    (None, None) => {
                        let gap = f64::midpoint(u.1, u.0 + TAU);
                        [0.0, 0.4, -0.7]
                            .into_iter()
                            .find_map(|v| trim.contains(s.evaluate(gap, v)))
                            .unwrap_or_else(|| !clear_of_poles(topo, wire, s, left))
                    }
                    (Some(false), _) | (_, Some(false)) => false,
                }
        } else {
            // An edge that is no circle on the sphere: a drill's rim across
            // the equator leaves a gap in the longitudes of its samples too.
            !clear_of_poles(topo, wire, s, left)
        };
        if holds_pole {
            return whole;
        }
    }
    PatchDomain {
        u,
        v: extent(&vs).unwrap_or(whole.v),
    }
}

/// Whether a sphere face lies clear of both poles: its boundary comes round to
/// the longitude it left without a turn about them, and runs so that the face,
/// on its `left` or its right, is the side without them. `false` also where
/// that is not told.
///
/// The other side is what merging the halves of a ball leaves of it where
/// something joins its side: all of the ball but the inside of one loop.
fn clear_of_poles(topo: &Topology, wire: &Wire, s: &SphericalSurface, left: bool) -> bool {
    goes_round_the_face(topo, wire, left, false, f64::sin, &|p| s.project_point(p)) == Some(true)
}

/// Whether a wire runs along one of its edges twice, as along a seam.
fn uses_an_edge_twice(wire: &Wire) -> bool {
    let mut edges: Vec<_> = wire.edges().iter().map(OrientedEdge::edge).collect();
    edges.compact_sort_unstable();
    edges.windows(2).any(|pair| pair[0] == pair[1])
}

// On a single circular rim the stored walk selects the cap to its
// left, or to its right in a shell wound that way. The larger cap can
// contain *both* poles while its boundary covers only a small longitude
// range.
fn cap_includes_pole(topo: &Topology, wire: &Wire, sphere: &SphericalSurface, left: bool) -> bool {
    use remus_topology::edge::EdgeCurve;

    // Match the cap classifier's plane test. Neighbouring arcs on that
    // plane may have been reconstructed with separately rounded radii.
    let rounding = 16. * f64::EPSILON;
    let scale = (sphere.center() - Point3::new(0., 0., 0.)).length() + sphere.radius();
    let mut plane = None;
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return false;
        };
        let Ok((a, b)) = edge.strict_domain() else {
            return false;
        };
        let inward = if ((b > a) == oe.is_forward()) == left {
            circle.normal()
        } else {
            -circle.normal()
        };
        let (c, normal) = *plane.get_or_insert_with(|| (circle.center(), inward));
        if (inward - normal).length() > rounding
            || (circle.center() - c).dot(normal).abs() > rounding * scale
        {
            return false;
        }
    }
    // The maximum signed height of the two poles above the rim plane
    // is the center height plus the absolute axial projection.
    plane.is_some_and(|(c, n)| {
        let h = (sphere.center() - c).dot(n);
        let reach = sphere.radius() * sphere.z_axis().dot(n).abs();
        // When a great circle runs through both poles, its longitude
        // samples alone cannot distinguish the two hemispheres.
        h + reach > 0. || (h == 0. && reach == 0.)
    })
}

/// Whether every control point of `nurbs` already lies inside `aabb`.
///
/// A NURBS surface lies within the convex hull of its control points, and
/// [`NurbsSurface::new`](remus_math::nurbs::surface::NurbsSurface::new)
/// rejects non-positive weights, so this holds for rational surfaces too. When
/// it is true no point of the surface — trimmed or not — can grow the box.
fn control_hull_within(nurbs: &remus_math::nurbs::surface::NurbsSurface, aabb: &Aabb3) -> bool {
    nurbs.control_points().iter().flatten().all(|p| {
        p.x() >= aabb.min.x()
            && p.x() <= aabb.max.x()
            && p.y() >= aabb.min.y()
            && p.y() <= aabb.max.y()
            && p.z() >= aabb.min.z()
            && p.z() <= aabb.max.z()
    })
}

/// Recover the `(u, v)` box a NURBS face is trimmed to within its surface's
/// knot domain.
///
/// A NURBS surface has no closed-form inversion, so the boundary samples are
/// projected onto it. That is the whole cost of this function, and it buys the
/// same guarantee the analytic surfaces get for free: a region bounded by a
/// closed loop occupies exactly its boundary's parameter box.
///
/// A direction the surface closes on keeps its full domain. There the seam
/// bounds nothing — the face may wrap straight through it, and the two sides of
/// the domain are the same points in space, so projection cannot tell which one
/// a boundary sample came from. Same reasoning as a whole torus's seam, and the
/// same conservative answer.
fn nurbs_patch_domain(
    topo: &Topology,
    face_id: FaceId,
    nurbs: &remus_math::nurbs::surface::NurbsSurface,
) -> PatchDomain {
    let full_u = nurbs.domain_u();
    let full_v = nurbs.domain_v();
    let (closed_u, closed_v) = (nurbs.is_periodic_u(), nurbs.is_periodic_v());
    if closed_u && closed_v {
        return PatchDomain {
            u: full_u,
            v: full_v,
        };
    }

    let Some(per_edge) = nurbs_trim_samples_per_edge(face_boundary_edge_count(topo, face_id))
    else {
        // Sampling every edge would make projection and de-duplication costs
        // depend without bound on imported topology. The complete surface
        // domain is conservative and keeps bounding-box work bounded.
        return PatchDomain {
            u: full_u,
            v: full_v,
        };
    };
    let pts = limit_nurbs_trim_samples(face_boundary_samples(topo, face_id, per_edge));
    if pts.is_empty() {
        return PatchDomain {
            u: full_u,
            v: full_v,
        };
    }

    // Adjacent edges meet at a shared vertex, so a closed wire hands back each
    // of its corners twice — and at one sample per edge, which is what a
    // many-edged face gets, that is every second projection. Inverting a point
    // costs orders of magnitude more than comparing two, so drop the repeats.
    let mut distinct: Vec<Point3> = Vec::with_capacity(pts.len());
    for p in &pts {
        if !distinct
            .iter()
            .any(|q: &Point3| (*q - *p).length_squared() < 1e-14)
        {
            distinct.push(*p);
        }
    }

    // Walk the boundary carrying the last verified parameter forward as the
    // next Newton seed. `distinct` preserves wire order, so consecutive
    // entries are neighbours along the boundary and land within a step or two
    // of one another in parameter — which is the grid search's whole job, had
    // for free. A seed that leads elsewhere is caught and paid for below.
    let mut budget = SeedBudget::for_surface(nurbs);
    let mut seed: Option<(f64, f64)> = None;
    let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in &distinct {
        let Some((u, v)) = invert_boundary_sample(nurbs, *p, &mut seed, &mut budget) else {
            // Neither the seed nor the grid search could place this sample.
            // The recovered span would be missing a piece of the boundary, and
            // a span that is too small is a box that is too small, so give up
            // on trimming this face rather than report a region we cannot
            // stand behind.
            return PatchDomain {
                u: full_u,
                v: full_v,
            };
        };
        u_lo = u_lo.min(u);
        u_hi = u_hi.max(u);
        v_lo = v_lo.min(v);
        v_hi = v_hi.max(v);
    }

    let v = if closed_v {
        full_v
    } else if closed_u {
        // A rational sphere hemisphere (or an affine ellipsoid image) has a
        // full-period rim at one v endpoint and collapses the other endpoint
        // to a pole. The rim alone cannot encode which side it bounds. When
        // the surface domain is already that half-patch, retaining its full v
        // span is both tight and necessary; shrinking to the rim reported a
        // zero-height ellipsoid box.
        let extent = surface_extent(nurbs);
        let pole_tol = extent.mul_add(1e-8, 1e-12);
        let endpoint_spread = |v: f64| {
            let first = nurbs.evaluate(full_u.0, v);
            (1..=4)
                .map(|i| {
                    let u = (f64::from(i) / 4.0).mul_add(full_u.1 - full_u.0, full_u.0);
                    (nurbs.evaluate(u, v) - first).length()
                })
                .fold(0.0_f64, f64::max)
        };
        let low_is_pole = endpoint_spread(full_v.0) <= pole_tol;
        let high_is_pole = endpoint_spread(full_v.1) <= pole_tol;
        let param_tol = (full_v.1 - full_v.0) * 1e-6;
        let boundary_at_non_pole = match (low_is_pole, high_is_pole) {
            (true, false) => {
                (v_lo - full_v.1).abs() <= param_tol && (v_hi - full_v.1).abs() <= param_tol
            }
            (false, true) => {
                (v_lo - full_v.0).abs() <= param_tol && (v_hi - full_v.0).abs() <= param_tol
            }
            _ => false,
        };
        if boundary_at_non_pole {
            full_v
        } else {
            padded_span((v_lo, v_hi), full_v)
        }
    } else {
        padded_span((v_lo, v_hi), full_v)
    };

    PatchDomain {
        u: if closed_u {
            full_u
        } else {
            padded_span((u_lo, u_hi), full_u)
        },
        v,
    }
}

/// Invert one boundary sample onto its NURBS surface, seeding Newton from the
/// previous sample's parameters and carrying the answer forward.
///
/// The sample lies *on* the surface by construction — it is a point of the
/// face's own boundary — so a correct inversion leaves a residual near zero,
/// and one that does not is not this point's parameter. That is what makes a
/// seed safe to use at all: Newton solves perpendicularity rather than
/// minimising, so it settles wherever the seed's basin leads, and a seeded
/// answer is only ever as good as its seed. Accepted, the result is a verified
/// preimage; rejected, the call falls back to the grid search that ran here
/// before, so the recovered span is never worse for having tried.
///
/// Only verified parameters are carried forward — seeding the next solve from
/// an unchecked basin would let one bad inversion walk down the whole
/// boundary.
///
/// Returns `None` when even the grid search cannot place the sample.
/// [`ParametricSurface::project_point`](remus_math::traits::ParametricSurface::project_point)
/// answers the domain midpoint there, which would fold a point the face may
/// not contain into the span; the caller needs to know instead.
fn invert_boundary_sample(
    nurbs: &NurbsSurface,
    p: Point3,
    seed: &mut Option<(f64, f64)>,
    budget: &mut SeedBudget,
) -> Option<(f64, f64)> {
    let seeded = seed.and_then(|s| {
        project_point_to_surface_seeded(nurbs, p, NURBS_PROJECT_TOL, s)
            .ok()
            .filter(|proj| budget.accepts(proj.distance))
    });
    if let Some(proj) = seeded {
        *seed = Some((proj.u, proj.v));
        return Some((proj.u, proj.v));
    }

    let proj = project_point_to_surface(nurbs, p, NURBS_PROJECT_TOL).ok()?;
    budget.observe(proj.distance);
    *seed = budget.accepts(proj.distance).then_some((proj.u, proj.v));
    Some((proj.u, proj.v))
}

/// How large a residual a seeded inversion may leave on this face and still be
/// believed.
///
/// A fixed threshold cannot work. Set it at the Newton tolerance and every
/// face whose edges sit slightly off their surface — which is most imported
/// geometry — rejects every seed and pays for both paths, ending up slower
/// than never seeding. Set it loose enough for those and it stops screening
/// anything on a face whose edges are exact.
///
/// So it is learned. The grid search runs on the first sample of every face
/// and on every rejection, and what it leaves is this face's own edge-to-
/// surface gap, measured rather than assumed; the budget is a few times that,
/// never below a floor scaled to the patch. A seed that landed in the wrong
/// basin is a good fraction of the patch away and still fails it.
struct SeedBudget {
    limit: f64,
}

impl SeedBudget {
    /// Start from the floor alone: the patch's size times
    /// [`NURBS_SEED_FLOOR_FRAC`], before any edge has been measured.
    fn for_surface(nurbs: &NurbsSurface) -> Self {
        Self {
            limit: surface_extent(nurbs) * NURBS_SEED_FLOOR_FRAC,
        }
    }

    /// Fold in a residual left by the grid search — evidence of how far this
    /// face's edges genuinely lie off its surface.
    fn observe(&mut self, grid_residual: f64) {
        if grid_residual.is_finite() {
            self.limit = self.limit.max(grid_residual * NURBS_SEED_SLACK);
        }
    }

    fn accepts(&self, residual: f64) -> bool {
        residual <= self.limit
    }
}

/// Diagonal of the surface's control-point box — a cheap stand-in for how big
/// the patch is, and an upper bound on it, since the surface lies inside that
/// hull.
fn surface_extent(nurbs: &NurbsSurface) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in nurbs.control_points().iter().flatten() {
        for (axis, c) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
            lo[axis] = lo[axis].min(c);
            hi[axis] = hi[axis].max(c);
        }
    }
    if lo[0] > hi[0] {
        return 0.0;
    }
    (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(hi[2] - lo[2])
}

/// Widen a recovered parameter span by [`NURBS_DOMAIN_PAD`] on each side and
/// clamp it to `full`. A span that came back empty or inverted falls back to
/// the whole domain.
fn padded_span((lo, hi): (f64, f64), full: (f64, f64)) -> (f64, f64) {
    if !lo.is_finite() || !hi.is_finite() || hi < lo {
        return full;
    }
    let pad = (hi - lo) * NURBS_DOMAIN_PAD;
    ((lo - pad).max(full.0), (hi + pad).min(full.1))
}

/// World-space corners of the analytic patch
/// `center + (R + r·cos v)·(x̂·cos u + ŷ·sin u) + ẑ·r·sin v`
/// over `domain`. A sphere of radius `r` is this family with `R = 0`, so both
/// surfaces share one routine.
fn ring_patch_box(
    center: Point3,
    frame: [Vec3; 3],
    major: f64,
    minor: f64,
    domain: PatchDomain,
) -> (Point3, Point3) {
    let [xa, ya, za] = frame;
    let axis =
        |a: f64, b: f64, k: f64| ring_patch_axis_extent(a, b, k, major, minor, domain.u, domain.v);
    let (x_lo, x_hi) = axis(xa.x(), ya.x(), za.x());
    let (y_lo, y_hi) = axis(xa.y(), ya.y(), za.y());
    let (z_lo, z_hi) = axis(xa.z(), ya.z(), za.z());
    (
        Point3::new(center.x() + x_lo, center.y() + y_lo, center.z() + z_lo),
        Point3::new(center.x() + x_hi, center.y() + y_hi, center.z() + z_hi),
    )
}

/// Exact extent of the patch along one world axis, relative to the centre.
///
/// `a`, `b` and `k` are that world axis expressed in the surface frame
/// (`x̂·ê`, `ŷ·ê`, `ẑ·ê`). With `A = ‖(a, b)‖`, `φ = atan2(b, a)` and
/// `C = cos(u − φ)`, the component along `ê` is
/// `R·A·C + r·(A·C·cos v + k·sin v)`. For a fixed `C` the bracketed term is
/// `m·cos(v − ψ)` with `m = ‖(A·C, k)‖`, whose extremes over the `v` interval
/// are exact. Seen as a function of `C`, the maximum is a pointwise maximum of
/// affine functions plus an affine term — convex — so it is attained at an end
/// of `C`'s range; the minimum is concave for the same reason. Testing both
/// ends of `C` is therefore exact, not a sampling approximation.
///
/// A face that wraps both directions reduces to `R·A + r`, the tight bound for
/// a whole torus (and to `r` for a whole sphere).
fn ring_patch_axis_extent(
    a: f64,
    b: f64,
    k: f64,
    major: f64,
    minor: f64,
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
) -> (f64, f64) {
    let amp = a.hypot(b);
    let phi = b.atan2(a);
    let (c_lo, c_hi) = cos_range(u0 - phi, u1 - phi);

    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for c in [c_lo, c_hi] {
        let ring = amp * c;
        let m = ring.hypot(k);
        let psi = k.atan2(ring);
        let (g_lo, g_hi) = cos_range(v0 - psi, v1 - psi);
        let base = major * ring;
        lo = lo.min(minor.mul_add(m * g_lo, base));
        hi = hi.max(minor.mul_add(m * g_hi, base));
    }
    (lo, hi)
}

/// Exact `(min, max)` of `cos` over `[t0, t1]`.
///
/// The endpoints bound it unless the interval contains a peak (a multiple of
/// `2π`) or a trough (`π` plus a multiple).
fn cos_range(t0: f64, t1: f64) -> (f64, f64) {
    if t1 - t0 >= TAU {
        return (-1.0, 1.0);
    }
    let (e0, e1) = (t0.cos(), t1.cos());
    let mut lo = e0.min(e1);
    let mut hi = e0.max(e1);
    // The first `target + n·2π` at or above `t0`; the interval is shorter than
    // a period, so if that one overshoots `t1` no other lands inside either.
    let contains = |target: f64| target + TAU * ((t0 - target) / TAU).ceil() <= t1;
    if contains(0.0) {
        hi = 1.0;
    }
    if contains(PI) {
        lo = -1.0;
    }
    (lo, hi)
}

/// Sample edge midpoints along a face's outer wire to expand the AABB.
///
/// Returns `true` if any curved (non-Line) edges were found. For curved
/// edges (Circle, Ellipse, NurbsCurve), sampling at 0.25, 0.5, 0.75
/// captures the curvature.
fn sample_face_wire_midpoints(
    topo: &Topology,
    aabb: &mut Aabb3,
    face_id: remus_topology::face::FaceId,
) -> bool {
    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let mut has_curved = false;
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            continue;
        };
        if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
            has_curved = true;
        }
        let Ok(sv) = topo.vertex(edge.start()) else {
            continue;
        };
        let Ok(ev) = topo.vertex(edge.end()) else {
            continue;
        };
        let p_start = sv.point();
        let p_end = ev.point();
        let Ok((t0, t1)) = edge.strict_domain() else {
            continue;
        };
        for &frac in &[0.25, 0.5, 0.75] {
            let t = t0 + (t1 - t0) * frac;
            let pt = edge.curve().evaluate_with_endpoints(t, p_start, p_end);
            aabb_include(aabb, pt);
        }
    }
    has_curved
}

/// The angular span and axial range a cylindrical or conical face occupies,
/// from its boundary: `u` as [`arc_covered`] reads it (the full period whenever
/// the boundary does not bound it), `v` from end to end.
///
/// A face with an inner loop keeps the full period, as for the torus: those
/// samples bound holes, and could describe the complement of the face.
fn ruled_patch_domain(
    topo: &Topology,
    face_id: FaceId,
    project: &dyn Fn(Point3) -> (f64, f64),
) -> Option<PatchDomain> {
    let holed = topo
        .face(face_id)
        .is_ok_and(|face| !face.inner_wires().is_empty());
    let [us, vs] = trim_stretches(topo, face_id, false, project);
    let v = extent(&vs)?;
    let u = if holed { (0.0, TAU) } else { arc_covered(&us) };
    Some(PatchDomain { u, v })
}

/// Expand an AABB for a cylinder face over the arc and height it spans.
///
/// For a fixed angle a cylinder point is affine in its axial parameter, so
/// the box of the patch is exactly the union of the arc's box at its two end
/// slices: the ring patch box with no minor radius, at each.
fn expand_cylinder_patch(
    topo: &Topology,
    aabb: &mut Aabb3,
    face_id: FaceId,
    cyl: &remus_math::surfaces::CylindricalSurface,
) {
    let Some(domain) = ruled_patch_domain(topo, face_id, &|p| cyl.project_point(p)) else {
        return;
    };
    let frame = [cyl.x_axis(), cyl.y_axis(), cyl.axis()];
    for v in [domain.v.0, domain.v.1] {
        let (lo, hi) = ring_patch_box(
            cyl.origin() + cyl.axis() * v,
            frame,
            cyl.radius(),
            0.0,
            PatchDomain {
                u: domain.u,
                v: (0.0, 0.0),
            },
        );
        aabb_include(aabb, lo);
        aabb_include(aabb, hi);
    }
}

/// Expand an AABB for a cone face over the arc and slant range it spans.
///
/// A cone point is `apex + v·(cos a·radial(u) + sin a·axis)`: affine in `v`
/// for a fixed angle, so, as for the cylinder, the union of the arc's box at
/// the two end slices is exact. Each slice is a ring of radius `v·cos a`
/// centred `v·sin a` up the axis.
///
/// A cap holding the apex with no edge reaching it (the point of a cone an
/// oblique cut leaves, see [`remus_check::util::cone_face_may_hold_apex`])
/// spans the rulings from its rim to the apex, past the slant range of its
/// boundary: the apex joins its box, which then holds every such ruling. A
/// face that cannot be read counts as such a cap.
fn expand_cone_patch(
    topo: &Topology,
    aabb: &mut Aabb3,
    face_id: FaceId,
    cone: &remus_math::surfaces::ConicalSurface,
) {
    if remus_check::util::cone_face_may_hold_apex(topo, face_id).unwrap_or(true) {
        aabb_include(aabb, cone.apex());
    }
    let Some(mut domain) = ruled_patch_domain(topo, face_id, &|p| {
        let (u, v) = cone.project_point(p);
        // At the apex the angle is whatever rounding makes it.
        let at_apex = v.abs() < 1e-7;
        (if at_apex { f64::NAN } else { u }, v)
    }) else {
        return;
    };
    // Below the apex `project_point` answers a point's own longitude, half a
    // turn from where `evaluate` puts it at `v < 0`: chart such a face on the
    // reversed-axis cone, where it lies at `v > 0`.
    let flipped;
    let mut cone = cone;
    if domain.v.1 <= 0.0 {
        flipped = cone.with_reversed_axis();
        let Some(upper) = ruled_patch_domain(topo, face_id, &|p| flipped.project_point(p)) else {
            return;
        };
        domain = upper;
        cone = &flipped;
    }
    let (sin_a, cos_a) = cone.half_angle().sin_cos();
    let frame = [cone.x_axis(), cone.y_axis(), cone.axis()];
    for v in [domain.v.0, domain.v.1] {
        // A face across the apex: its lower slice's longitudes are not the
        // chart's, so take that whole ring (a bound, not the exact box).
        let u = if v < 0.0 { (0.0, TAU) } else { domain.u };
        let (lo, hi) = ring_patch_box(
            cone.apex() + cone.axis() * (v * sin_a),
            frame,
            v.abs() * cos_a,
            0.0,
            PatchDomain { u, v: (0.0, 0.0) },
        );
        aabb_include(aabb, lo);
        aabb_include(aabb, hi);
    }
}

/// The range of signed distances `normal · p − d` that a cavity shell is
/// proven to lie within, or the whole line where nothing is proven.
///
/// Each face is bounded by what cannot be wrong about it, never by a trim
/// domain recovered from samples (a sphere face bounded by one small circle
/// may be the cap or everything but the cap, and its recovered parameter box
/// reads the same either way):
///
/// * a planar face reaches no further than its boundary;
/// * a sphere or torus face lies on its whole carrier;
/// * a cylinder or cone face lies on its carrier between the axial extremes
///   of its boundary, the axial coordinate having no other extreme on the
///   surface. A cone's apex is always counted, since a face can close over
///   it with no edge there;
/// * a NURBS face lies in its control hull.
///
/// A boundary is read from line edges' endpoints, circles' whole carriers
/// and every other edge's certified span box. An edge without a certified
/// box, or a range that is not finite, proves nothing.
///
/// The range is of the distance as it is computed, so it is widened by a
/// bound on the rounding of its own arithmetic ([`PLANE_RANGE_ROUNDING`]):
/// far from the origin a centre's distance rounds by more than a tolerance,
/// and a range taken from it alone would clear a plane the cavity crosses.
pub fn cavity_plane_range(
    topo: &Topology,
    cavity: ShellId,
    normal: Vec3,
    d: f64,
) -> Result<(f64, f64), crate::OperationsError> {
    const UNPROVEN: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    // The largest coordinate any term below is formed from, and the most a
    // face's formula multiplies one by beyond the normal itself.
    let (mut extent, mut gain) = (0.0_f64, 1.0_f64);
    for &face_id in topo.shell(cavity)?.faces() {
        let face = topo.face(face_id)?;
        let Some(boundary) = face_boundary_reach(topo, face)? else {
            return Ok(UNPROVEN);
        };
        extent = boundary
            .iter()
            .fold(extent, |extent, piece| extent.max(piece.extent()));
        let carrier = match face.surface() {
            FaceSurface::Plane { .. } => 0.0,
            FaceSurface::Sphere(sphere) => point_extent(sphere.center()) + sphere.radius(),
            FaceSurface::Torus(torus) => {
                point_extent(torus.center()) + torus.major_radius() + torus.minor_radius()
            }
            FaceSurface::Cylinder(cylinder) => point_extent(cylinder.origin()) + cylinder.radius(),
            FaceSurface::Cone(cone) => {
                gain = gain.max(1.0 + 1.0 / cone.half_angle().tan());
                point_extent(cone.apex())
            }
            FaceSurface::Nurbs(_) => 0.0,
        };
        extent = extent.max(carrier);
        let at = |p: Point3| crate::dot_normal_point(normal, p) - d;
        let (lo, hi) = match face.surface() {
            FaceSurface::Plane { .. } => {
                let Some((lo, hi)) = reach_along(&boundary, normal) else {
                    return Ok(UNPROVEN);
                };
                (lo - d, hi - d)
            }
            FaceSurface::Sphere(sphere) => {
                let reach = sphere.radius() * normal.length();
                (at(sphere.center()) - reach, at(sphere.center()) + reach)
            }
            FaceSurface::Torus(torus) => {
                let reach = torus.major_radius() * normal.cross(torus.z_axis()).length()
                    + torus.minor_radius() * normal.length();
                (at(torus.center()) - reach, at(torus.center()) + reach)
            }
            FaceSurface::Cylinder(cylinder) => {
                let axis = cylinder.axis();
                let Some((t_lo, t_hi)) = reach_along(&boundary, axis) else {
                    return Ok(UNPROVEN);
                };
                let base = crate::dot_normal_point(axis, cylinder.origin());
                let axial = normal.dot(axis);
                let (a, b) = ((t_lo - base) * axial, (t_hi - base) * axial);
                let radial = cylinder.radius() * normal.cross(axis).length();
                (
                    at(cylinder.origin()) + a.min(b) - radial,
                    at(cylinder.origin()) + a.max(b) + radial,
                )
            }
            FaceSurface::Cone(cone) => {
                let axis = cone.axis();
                let Some((t_lo, t_hi)) = reach_along(&boundary, axis) else {
                    return Ok(UNPROVEN);
                };
                let base = crate::dot_normal_point(axis, cone.apex());
                // Axial offsets from the apex, the apex included; the
                // radius at offset `t` is `|t| / tan(half_angle)`.
                let (t_lo, t_hi) = ((t_lo - base).min(0.0), (t_hi - base).max(0.0));
                let axial = normal.dot(axis);
                let spread = normal.cross(axis).length() / cone.half_angle().tan();
                // Both bounds are piecewise linear in `t` and bend the right
                // way at the apex, so they peak at the ends.
                let hi = (t_lo * axial + t_lo.abs() * spread).max(t_hi * axial + t_hi * spread);
                let lo = (t_lo * axial - t_lo.abs() * spread).min(t_hi * axial - t_hi * spread);
                (at(cone.apex()) + lo, at(cone.apex()) + hi)
            }
            FaceSurface::Nurbs(surface) => {
                let hull =
                    remus_geometry::bounds::surface::nurbs_surface_bounds(surface, None, None);
                if !hull.is_prunable() {
                    return Ok(UNPROVEN);
                }
                extent = extent.max(BoundaryReach::Box(hull.aabb()).extent());
                let (lo, hi) = box_reach(hull.aabb(), normal);
                (lo - d, hi - d)
            }
        };
        range = (range.0.min(lo), range.1.max(hi));
    }
    let normal_reach = normal.x().abs() + normal.y().abs() + normal.z().abs();
    let rounding =
        PLANE_RANGE_ROUNDING * f64::EPSILON * gain * normal_reach.mul_add(extent, d.abs());
    let range = (range.0 - rounding, range.1 + rounding);
    if range.0.is_finite() && range.1.is_finite() && range.0 <= range.1 {
        Ok(range)
    } else {
        Ok(UNPROVEN)
    }
}

/// Rounding allowed for in [`cavity_plane_range`], in units of the machine
/// epsilon times the largest product its arithmetic forms (the normal's
/// absolute sum times the largest coordinate, and the plane's offset).
///
/// Every bound there is a few dot products, a difference of two of them, a
/// product with a factor no larger than the normal (times the cotangent of a
/// cone's half angle, which is counted separately) and a sum: under twenty
/// roundings of terms that size. At model scale it comes to parts in 1e13 and
/// decides nothing; at coordinates where one rounding is as large as a
/// tolerance it keeps the range honest.
const PLANE_RANGE_ROUNDING: f64 = 64.0;

/// The largest absolute coordinate of a point.
fn point_extent(p: Point3) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

/// One piece of a face's boundary, as far as it is certified to reach.
enum BoundaryReach {
    /// A point of the boundary.
    Point(Point3),
    /// A whole circle: centre, unit normal and radius.
    Circle(Point3, Vec3, f64),
    /// A certified box around an edge span.
    Box(Aabb3),
}

impl BoundaryReach {
    /// The largest absolute coordinate the piece reaches.
    fn extent(&self) -> f64 {
        match *self {
            Self::Point(p) => point_extent(p),
            Self::Circle(center, _, radius) => point_extent(center) + radius,
            Self::Box(aabb) => point_extent(aabb.min).max(point_extent(aabb.max)),
        }
    }
}

/// Every edge of every wire of `face` as what bounds it, or `None` when an
/// edge has no certified bound.
fn face_boundary_reach(
    topo: &Topology,
    face: &remus_topology::face::Face,
) -> Result<Option<Vec<BoundaryReach>>, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;

    let mut reach = Vec::new();
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            for vertex in [edge.start(), edge.end()] {
                reach.push(BoundaryReach::Point(topo.vertex(vertex)?.point()));
            }
            match edge.curve() {
                EdgeCurve::Line => {}
                EdgeCurve::Circle(circle) => reach.push(BoundaryReach::Circle(
                    circle.center(),
                    circle.normal(),
                    circle.radius(),
                )),
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {
                    let bound =
                        remus_check::distance::face_bounds::edge_span_bound(topo, oriented.edge())?;
                    if !bound.is_prunable() {
                        return Ok(None);
                    }
                    reach.push(BoundaryReach::Box(bound.aabb()));
                }
            }
        }
    }
    Ok(Some(reach))
}

/// The range of `direction · p` over a box.
fn box_reach(aabb: Aabb3, direction: Vec3) -> (f64, f64) {
    let half = (aabb.max - aabb.min) * 0.5;
    let at = crate::dot_normal_point(direction, aabb.min + half);
    let reach = direction.x().abs() * half.x()
        + direction.y().abs() * half.y()
        + direction.z().abs() * half.z();
    (at - reach, at + reach)
}

/// The range of `direction · p` that a boundary is certified to lie within,
/// or `None` for an empty boundary.
fn reach_along(boundary: &[BoundaryReach], direction: Vec3) -> Option<(f64, f64)> {
    let mut range: Option<(f64, f64)> = None;
    for piece in boundary {
        let (lo, hi) = match *piece {
            BoundaryReach::Point(p) => {
                let at = crate::dot_normal_point(direction, p);
                (at, at)
            }
            BoundaryReach::Circle(center, normal, radius) => {
                let at = crate::dot_normal_point(direction, center);
                let reach = radius * direction.cross(normal).length();
                (at - reach, at + reach)
            }
            BoundaryReach::Box(aabb) => box_reach(aabb, direction),
        };
        range = Some(range.map_or((lo, hi), |(a, b)| (a.min(lo), b.max(hi))));
    }
    range
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// [`cavity_plane_range`] of a solid's outer shell, as built and again
    /// with the solid and the plane moved together.
    fn outer_shell_ranges(
        topo: &mut Topology,
        solid: SolidId,
        normal: Vec3,
        d: f64,
    ) -> [(f64, f64); 2] {
        use remus_math::mat::Mat4;

        let shell = topo.solid(solid).unwrap().outer_shell();
        let as_built = cavity_plane_range(topo, shell, normal, d).unwrap();

        let moved = Mat4::translation(120.0, -75.0, 40.0)
            * Mat4::rotation_z(0.7)
            * Mat4::rotation_x(-0.4)
            * Mat4::rotation_y(1.1);
        crate::transform::transform_solid(topo, solid, &moved).unwrap();
        let origin = moved.mul_point(Point3::new(0.0, 0.0, 0.0));
        let turned = moved.mul_point(Point3::new(normal.x(), normal.y(), normal.z())) - origin;
        let shifted = d + crate::dot_normal_point(turned, origin);
        [
            as_built,
            cavity_plane_range(topo, shell, turned, shifted).unwrap(),
        ]
    }

    fn assert_range(got: (f64, f64), expected: (f64, f64), what: &str) {
        assert!(
            (got.0 - expected.0).abs() < 1e-9 && (got.1 - expected.1).abs() < 1e-9,
            "{what}: {got:?} vs {expected:?}"
        );
    }

    /// A cylinder is bounded by its rims along its axis and by its radius
    /// across it, for a plane at any angle and a body placed anywhere.
    #[test]
    fn cavity_plane_range_of_a_cylinder_is_its_rims_and_radius() {
        for (normal, d, expected) in [
            (Vec3::new(0.0, 0.0, 1.0), 1.0, (-1.0, 4.0)),
            (Vec3::new(1.0, 0.0, 0.0), 0.0, (-2.0, 2.0)),
            (Vec3::new(1.0, 0.0, 1.0), 0.0, (-2.0, 7.0)),
            (Vec3::new(0.0, -3.0, -4.0), 2.0, (-28.0, 4.0)),
        ] {
            let mut topo = Topology::new();
            let solid = crate::primitives::make_cylinder(&mut topo, 2.0, 5.0).unwrap();
            for (range, placed) in outer_shell_ranges(&mut topo, solid, normal, d)
                .into_iter()
                .zip(["as built", "moved"])
            {
                assert_range(range, expected, &format!("{normal:?}, {placed}"));
            }
        }
    }

    /// A pointed cone is bounded exactly. A frustum is bounded as the cone
    /// it was cut from: nothing in its boundary says its wall does not close
    /// over the apex, so the apex (2 above the top here) is counted.
    #[test]
    fn cavity_plane_range_of_a_cone_counts_its_apex() {
        for (top_radius, height, normal, expected) in [
            (0.0, 6.0, Vec3::new(0.0, 0.0, 1.0), (0.0, 6.0)),
            (0.0, 6.0, Vec3::new(1.0, 0.0, 0.0), (-3.0, 3.0)),
            (0.0, 6.0, Vec3::new(1.0, 0.0, 1.0), (-3.0, 6.0)),
            (0.0, 6.0, Vec3::new(2.0, 0.0, -1.0), (-6.0, 6.0)),
            (1.0, 4.0, Vec3::new(0.0, 0.0, 1.0), (0.0, 6.0)),
            (1.0, 4.0, Vec3::new(1.0, 0.0, 0.0), (-3.0, 3.0)),
            (1.0, 4.0, Vec3::new(1.0, 0.0, 1.0), (-3.0, 6.0)),
        ] {
            let mut topo = Topology::new();
            let solid = crate::primitives::make_cone(&mut topo, 3.0, top_radius, height).unwrap();
            for (range, placed) in outer_shell_ranges(&mut topo, solid, normal, 0.0)
                .into_iter()
                .zip(["as built", "moved"])
            {
                assert_range(
                    range,
                    expected,
                    &format!("top radius {top_radius}, {normal:?}, {placed}"),
                );
            }
        }
    }

    /// Review of #2287: the range is of the signed distance as the kernel
    /// computes it, rounding included. A unit ball 2^38 from the origin on
    /// two axes has a centre whose distance from a slanted plane rounds by
    /// more than the ball's reach past that plane, so a bound taken from the
    /// rounded centre alone proved the ball clear of a plane it crosses.
    #[test]
    fn cavity_plane_range_far_from_the_origin_allows_for_rounding() {
        use remus_math::mat::Mat4;

        let far = 2.0_f64.powi(38);
        let centre = Point3::new(far, -far, -0.000_03);
        let mut topo = Topology::new();
        let solid = crate::primitives::make_sphere(&mut topo, 1.0, 16).unwrap();
        let moved = Mat4::translation(centre.x(), centre.y(), centre.z());
        crate::transform::transform_solid(&mut topo, solid, &moved).unwrap();
        let shell = topo.solid(solid).unwrap().outer_shell();

        let normal = Vec3::new(0.5, 0.5, 0.5_f64.sqrt());
        let d = 0.999_975;
        let (lo, hi) = cavity_plane_range(&topo, shell, normal, d).unwrap();
        for side in [1.0, -1.0] {
            let on_ball = crate::dot_normal_point(normal, centre + normal * side) - d;
            assert!(
                lo <= on_ball && on_ball <= hi,
                "{on_ball} outside {lo}..{hi}"
            );
        }
        assert!(
            lo < 0.0 && hi > 0.0,
            "the ball crosses the plane: {lo}..{hi}"
        );
    }

    /// A sphere or torus face is bounded by its whole carrier, whatever part
    /// of it the face keeps.
    #[test]
    fn cavity_plane_range_of_a_sphere_or_torus_is_its_carrier() {
        let normal = Vec3::new(3.0, 0.0, 4.0);
        for (torus, expected) in [(false, (-11.0, 9.0)), (true, (-21.0, 19.0))] {
            let mut topo = Topology::new();
            let solid = if torus {
                crate::primitives::make_torus(&mut topo, 5.0, 1.0, 16).unwrap()
            } else {
                crate::primitives::make_sphere(&mut topo, 2.0, 16).unwrap()
            };
            for (range, placed) in outer_shell_ranges(&mut topo, solid, normal, 1.0)
                .into_iter()
                .zip(["as built", "moved"])
            {
                assert_range(range, expected, &format!("torus {torus}, {placed}"));
            }
        }
    }

    #[test]
    fn nurbs_trim_sampling_is_bounded() {
        for edge_count in 0..=NURBS_TRIM_SAMPLE_BUDGET {
            let Some(per_edge) = nurbs_trim_samples_per_edge(edge_count) else {
                unreachable!("edge count within budget must be sampled");
            };
            assert!(edge_count.saturating_mul(per_edge + 1) <= 2 * NURBS_TRIM_SAMPLE_BUDGET);
        }
        assert!(nurbs_trim_samples_per_edge(NURBS_TRIM_SAMPLE_BUDGET + 1).is_none());
        assert!(nurbs_trim_samples_per_edge(usize::MAX).is_none());
    }

    /// The point of a pointed cone left above an oblique cut is one cone
    /// face bounded by a closed ellipse, with no edge reaching the apex: the
    /// face's box, the solid's box and the conservative box all reach the
    /// apex, which the box of the face's boundary alone misses.
    #[test]
    fn cone_cap_boxes_reach_the_apex() {
        use remus_math::mat::Mat4;
        let mut topo = Topology::new();
        let cone = crate::primitives::make_cone(&mut topo, 2.0, 0.0, 6.0).unwrap();
        let side = 8.0;
        let tool = crate::primitives::make_box(&mut topo, side, side, side).unwrap();
        let (s, c) = 0.3_f64.sin_cos();
        let (x, y, z) = ([c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]);
        let top = [0.4, 0.0, 3.0];
        let o: [f64; 3] =
            std::array::from_fn(|i| top[i] - side * z[i] - 0.5 * side * (x[i] + y[i]));
        let frame = Mat4([
            [x[0], y[0], z[0], o[0]],
            [x[1], y[1], z[1], o[1]],
            [x[2], y[2], z[2], o[2]],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        crate::transform::transform_solid(&mut topo, tool, &frame).unwrap();
        let tip =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, cone, tool).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, tip).unwrap();
        let (cap, apex) = faces
            .iter()
            .find_map(|&f| match topo.face(f).unwrap().surface() {
                FaceSurface::Cone(cone) => Some((f, cone.apex())),
                FaceSurface::Plane { .. }
                | FaceSurface::Nurbs(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => None,
            })
            .unwrap();
        assert!(remus_check::util::cone_face_may_hold_apex(&topo, cap).unwrap());
        assert!(
            !face_set_vertex_bounding_box(&topo, &[cap])
                .unwrap()
                .contains_point(apex)
        );
        for (what, aabb) in [
            ("face", face_set_bounding_box(&topo, &[cap]).unwrap()),
            ("solid", solid_bounding_box(&topo, tip).unwrap()),
            (
                "conservative",
                conservative_solid_bounding_box(&topo, tip).unwrap(),
            ),
            (
                "conservative face set",
                conservative_face_set_bounding_box(&topo, &faces).unwrap(),
            ),
        ] {
            assert!(
                aabb.contains_point(apex),
                "{what} box {aabb:?} misses {apex:?}"
            );
        }
    }

    #[test]
    fn nurbs_trim_samples_are_strictly_bounded_and_span_input() {
        let samples: Vec<_> = (0..1_024)
            .map(|i| Point3::new(f64::from(i), 0.0, 0.0))
            .collect();

        let limited = limit_nurbs_trim_samples(samples);

        assert_eq!(limited.len(), NURBS_TRIM_SAMPLE_BUDGET);
        assert_eq!(limited.first().map(|point| point.x()), Some(0.0));
        assert_eq!(limited.last().map(|point| point.x()), Some(1_023.0));
    }

    #[test]
    fn nurbs_trim_samples_below_budget_are_preserved() {
        let samples = vec![Point3::new(1.0, 2.0, 3.0), Point3::new(4.0, 5.0, 6.0)];

        assert_eq!(limit_nurbs_trim_samples(samples.clone()), samples);
    }
}
