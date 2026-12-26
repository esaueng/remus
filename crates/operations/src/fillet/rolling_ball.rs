// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Rolling-ball fillet algorithm producing G1-continuous blend surfaces —
//! exact cylinders where the swept geometry is one, NURBS elsewhere.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap as HashMap, DetHashSet as HashSet};

use remus_blend::BlendFaceOrigins;
use remus_blend::end_walls::{EndLeg, wall_cuts_flat_end};
use remus_math::nurbs::fitting::interpolate_with_params;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use crate::boolean::FaceSpec;
use crate::dot_normal_point;

use super::geometry::{edge_v_samples, sample_edge_point, sample_edge_tangent};
use super::helpers::{FacePolygon, extract_inner_wire_positions};
use crate::tessellate::surface_normal::face_surface_normal_at;

mod split_runout;
mod wall_runout;

#[derive(Clone)]
enum FaceSpecOrigin {
    Modified(FaceId),
    Generated(Vec<FaceId>),
    Unattributed,
}

fn push_face_spec(
    specs: &mut Vec<FaceSpec>,
    origins: &mut Vec<FaceSpecOrigin>,
    spec: FaceSpec,
    origin: FaceSpecOrigin,
) {
    specs.push(spec);
    origins.push(origin);
}

/// Retain curved source spans that a support trim did not change. A cylinder
/// can have a non-isoparametric boundary left by an earlier blend; endpoints
/// alone cannot reconstruct that curve, even when only its opposite rim moves.
fn retain_curved_support_boundaries(
    topo: &Topology,
    specs: &mut [FaceSpec],
    origins: &[FaceSpecOrigin],
    targets: &HashSet<usize>,
    curves: &mut Vec<crate::boolean::BoundaryCurveOverride>,
    tol: Tolerance,
) -> Result<(), crate::OperationsError> {
    let same = |a: Point3, b: Point3| (a - b).length() <= tol.linear;
    let mut retained = HashSet::default();
    for (spec, origin) in specs.iter().zip(origins) {
        let FaceSpecOrigin::Modified(source) = origin else {
            continue;
        };
        let points = spec.vertices();
        if points.len() < 3 {
            continue;
        }
        let face = topo.face(*source)?;
        for oe in topo.wire(face.outer_wire())?.edges() {
            if targets.contains(&oe.edge().index()) || retained.contains(&oe.edge().index()) {
                continue;
            }
            let edge = topo.edge(oe.edge())?;
            if matches!(edge.curve(), EdgeCurve::Line) || edge.start() == edge.end() {
                continue;
            }
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let unchanged = (0..points.len()).any(|i| {
                let (a, b) = (points[i], points[(i + 1) % points.len()]);
                (same(a, start) && same(b, end)) || (same(a, end) && same(b, start))
            });
            if !unchanged {
                continue;
            }
            if !curves.iter().any(|curve| {
                (same(curve.start, start) && same(curve.end, end))
                    || (same(curve.start, end) && same(curve.end, start))
            }) {
                curves.push(crate::boolean::BoundaryCurveOverride {
                    start,
                    end,
                    curve: edge.curve().clone(),
                    trim: crate::authoritative_edge_domain(
                        edge,
                        "retained fillet support boundary",
                    )?,
                });
            }
            retained.insert(oe.edge().index());
        }
    }
    retain_known_cylinder_wires(specs, curves, tol);
    Ok(())
}

fn retain_known_cylinder_wires(
    specs: &mut [FaceSpec],
    curves: &[crate::boolean::BoundaryCurveOverride],
    tol: Tolerance,
) {
    let same = |a: Point3, b: Point3| (a - b).length() <= tol.linear;
    // `CylindricalFace` selects minor/major circle spans from UV winding.
    // A retained freeform trim can wind more than half a turn, which its two
    // endpoints cannot establish. Where every non-axial span is supplied as
    // an authoritative curve, no circle needs inferring: emit that wire as
    // supplied, including the source's unchanged NURBS trim and parameter range.
    // Missing curve coverage keeps the existing arc-inference checks.
    for spec in specs {
        let FaceSpec::CylindricalFace {
            vertices,
            cylinder,
            reversed,
            inner_wires,
        } = spec
        else {
            continue;
        };
        if !inner_wires.is_empty() {
            continue;
        }
        let mut retained_nurbs = false;
        let covered = (0..vertices.len()).all(|i| {
            let (a, b) = (vertices[i], vertices[(i + 1) % vertices.len()]);
            if let Some(curve) = curves.iter().find(|curve| {
                (same(curve.start, a) && same(curve.end, b))
                    || (same(curve.start, b) && same(curve.end, a))
            }) {
                retained_nurbs |= matches!(curve.curve, EdgeCurve::NurbsCurve(_));
                return true;
            }
            let (u0, _) = cylinder.project_point(a);
            let (u1, _) = cylinder.project_point(b);
            let radial_chord = 2.0 * cylinder.radius() * ((u1 - u0) * 0.5).sin().abs();
            radial_chord <= tol.linear
        });
        if covered && retained_nurbs {
            *spec = FaceSpec::Surface {
                vertices: vertices.clone(),
                surface: FaceSurface::Cylinder(cylinder.clone()),
                reversed: *reversed,
                inner_wires: inner_wires.clone(),
            };
        }
    }
}

fn origins_from_face_specs(
    spec_origins: &[FaceSpecOrigin],
    faces_by_spec: &[Option<FaceId>],
    final_faces: &[(FaceId, FaceId)],
) -> BlendFaceOrigins {
    let final_by_assembled: HashMap<usize, FaceId> = final_faces
        .iter()
        .map(|&(assembled, final_face)| (assembled.index(), final_face))
        .collect();
    let mut modified_by_result: HashMap<usize, (FaceId, Vec<FaceId>)> = HashMap::default();
    let mut generated_by_result: HashMap<usize, (FaceId, Vec<FaceId>)> = HashMap::default();
    let mut unattributed: HashMap<usize, FaceId> = HashMap::default();
    let mut modified_presence: HashMap<usize, (FaceId, bool)> = HashMap::default();

    for (origin, assembled) in spec_origins.iter().zip(faces_by_spec) {
        if let FaceSpecOrigin::Modified(source) = origin {
            modified_presence
                .entry(source.index())
                .and_modify(|(_, present)| *present |= assembled.is_some())
                .or_insert_with(|| (*source, assembled.is_some()));
        }
        let Some(assembled) = assembled else { continue };
        let Some(&final_face) = final_by_assembled.get(&assembled.index()) else {
            continue;
        };
        match origin {
            FaceSpecOrigin::Modified(source) => modified_by_result
                .entry(final_face.index())
                .or_insert_with(|| (final_face, Vec::new()))
                .1
                .push(*source),
            FaceSpecOrigin::Generated(sources) => generated_by_result
                .entry(final_face.index())
                .or_insert_with(|| (final_face, Vec::new()))
                .1
                .extend(sources),
            FaceSpecOrigin::Unattributed => {
                unattributed.insert(final_face.index(), final_face);
            }
        }
    }

    let mut result_indices: Vec<usize> = modified_by_result
        .keys()
        .chain(generated_by_result.keys())
        .chain(unattributed.keys())
        .copied()
        .collect();
    result_indices.compact_sort_unstable();
    result_indices.dedup();

    let mut origins = BlendFaceOrigins::default();
    for result_index in result_indices {
        let modified = modified_by_result.remove(&result_index);
        let generated = generated_by_result.remove(&result_index);
        let unknown = unattributed.remove(&result_index);
        match (modified, generated, unknown) {
            (Some((result, mut sources)), None, None) => {
                sources.compact_sort_by_key(|face| face.index());
                sources.dedup();
                origins
                    .survived
                    .extend(sources.into_iter().map(|source| (source, result)));
            }
            (None, Some((result, mut sources)), None) if !sources.is_empty() => {
                sources.compact_sort_by_key(|face| face.index());
                sources.dedup();
                origins.created.push((result, sources));
            }
            (modified, generated, unknown) => {
                let result = modified
                    .as_ref()
                    .map(|(face, _)| *face)
                    .or_else(|| generated.as_ref().map(|(face, _)| *face))
                    .or(unknown);
                if let Some(result) = result {
                    origins.created_unattributed.push(result);
                }
            }
        }
    }
    origins.deleted = modified_presence
        .into_values()
        .filter_map(|(source, present)| (!present).then_some(source))
        .collect();
    origins.deleted.compact_sort_by_key(|source| source.index());
    origins
}

/// Loft rational quadratic arc sections into one fillet strip surface.
///
/// Each grid row is `[contact1, apex, contact2]`, the apex being the tangent
/// intersection of the section arc, and `weights[i]` is that apex's rational
/// weight (`cos` of the arc's half-angle), so every station's u-isocurve is an
/// exact circular arc. The three control rows are interpolated through the
/// stations in v with one shared uniform parameterization (the stations are
/// equally spaced along the edge) — the apex row in homogeneous coordinates,
/// so the arcs stay exact at the stations even when the weight varies.
///
/// Interpolating the raw `[contact, apex, contact]` triples as data points
/// instead (a parabola through the apex) makes the wall pass through the
/// original sharp edge and bulge well outside the rolling ball.
fn loft_arc_sections(
    grid: &[[Point3; 3]],
    weights: &[f64],
) -> Result<NurbsSurface, remus_math::MathError> {
    let n = grid.len();
    if n < 2 || weights.len() != n {
        return Err(remus_math::MathError::EmptyInput);
    }
    #[allow(clippy::cast_precision_loss)]
    let params: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let degree_v = (n - 1).min(3);

    let contact1: Vec<Point3> = grid.iter().map(|row| row[0]).collect();
    let contact2: Vec<Point3> = grid.iter().map(|row| row[2]).collect();
    let apex_h: Vec<Point3> = grid
        .iter()
        .zip(weights)
        .map(|(row, &w)| Point3::new(row[1].x() * w, row[1].y() * w, row[1].z() * w))
        .collect();
    // The weight is interpolated with the same basis as the homogeneous apex
    // so the two divide back into a consistent rational control row.
    let weight_h: Vec<Point3> = weights.iter().map(|&w| Point3::new(w, 0.0, 0.0)).collect();

    let row0 = interpolate_with_params(&contact1, degree_v, &params)?;
    let row1_h = interpolate_with_params(&apex_h, degree_v, &params)?;
    let row1_w = interpolate_with_params(&weight_h, degree_v, &params)?;
    let row2 = interpolate_with_params(&contact2, degree_v, &params)?;

    let apex_weights: Vec<f64> = row1_w.control_points().iter().map(|p| p.x()).collect();
    if apex_weights.iter().any(|w| *w <= 0.0 || !w.is_finite()) {
        return Err(remus_math::MathError::EmptyInput);
    }
    let apex: Vec<Point3> = row1_h
        .control_points()
        .iter()
        .zip(&apex_weights)
        .map(|(p, &w)| Point3::new(p.x() / w, p.y() / w, p.z() / w))
        .collect();

    NurbsSurface::new(
        2,
        degree_v,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        row0.knots().to_vec(),
        vec![
            row0.control_points().to_vec(),
            apex,
            row2.control_points().to_vec(),
        ],
        vec![vec![1.0; n], apex_weights, vec![1.0; n]],
    )
}

/// The exact cylinder a constant-radius rolling ball sweeps along a straight
/// edge between two planes, or `None` if this stripe is not one.
///
/// A constant-radius blend along a line IS a portion of a right circular
/// cylinder: axis parallel to the edge, offset so the surface is tangent to
/// both neighbours. Emitting a NURBS stripe instead is a loss of exactness —
/// the face stops answering as a quadric, which costs the analytic volume
/// quadrature, the analytic boolean and measurement fast paths, a CIRCLE-based
/// STEP export, and (in OpenZCAD) the analytic face fingerprint a feature
/// reference resolves against.
///
/// `corners` are the stripe's wire positions in order — the two contacts at the
/// start station, then the two at the end. The ball touches plane 1 at
/// `corners[0]`, so its centre there is one radius along that plane's normal,
/// on whichever side also puts it one radius from `corners[1]`.
///
/// Returns `None` unless the reconstructed cylinder carries all four corners.
/// That guard keeps the swap purely representational: a stripe whose sampled
/// geometry is not exactly this cylinder — a non-right dihedral, whose contacts
/// this engine places at `radius` rather than `radius / tan(θ/2)`; a G1 junction
/// whose end sections were snapped to a neighbour; a skewed setback — keeps the
/// NURBS form it had, unchanged.
fn rolling_ball_cylinder(
    corners: [Point3; 4],
    face1_normal: Vec3,
    axis_dir: Vec3,
    radius: f64,
    tol: Tolerance,
) -> Option<CylindricalSurface> {
    let n1 = face1_normal.normalize().ok()?;
    // An oblique runout (a mitre) moves one station's contacts off a common
    // section, so read the centre from whichever station still has one.
    let stations = [(corners[0], corners[1]), (corners[3], corners[2])];
    let centre = stations
        .into_iter()
        .find_map(|(on_plane1, on_plane2)| {
            [radius, -radius]
                .into_iter()
                .map(|signed| on_plane1 + n1 * signed)
                .find(|c| ((on_plane2 - *c).length() - radius).abs() <= tol.linear)
        })
        .or_else(|| {
            // Both ends run out on two planes (see `split_runout`), so no
            // station keeps its contacts on one section: read the centre
            // off the axis line instead. The corner check below still
            // decides.
            let axis = axis_dir.normalize().ok()?;
            let (on_plane1, on_plane2) = stations[0];
            [radius, -radius]
                .into_iter()
                .map(|signed| on_plane1 + n1 * signed)
                .find(|c| {
                    let w = on_plane2 - *c;
                    ((w - axis * w.dot(axis)).length() - radius).abs() <= tol.linear
                })
        })?;

    let cylinder = CylindricalSurface::new(centre, axis_dir, radius).ok()?;
    let axis = cylinder.axis();
    for corner in corners {
        let offset = corner - centre;
        let radial = (offset - axis * offset.dot(axis)).length();
        if (radial - radius).abs() > tol.linear {
            return None;
        }
    }
    Some(cylinder)
}

/// Exact rolling-ball section between two oriented planes.
///
/// `side` is `-1` for a convex edge (the ball centre is inside both outward
/// face half-spaces) and `+1` for a concave edge. The returned contacts are
/// the orthogonal projections of the centre onto the two planes, so their
/// distance from the sharp edge is correct for any dihedral angle.
pub(super) fn planar_rolling_ball_section(
    point_on_edge: Point3,
    normal1: Vec3,
    normal2: Vec3,
    side: f64,
    radius: f64,
    tol: Tolerance,
) -> Option<(Point3, Point3, Point3)> {
    let n1 = normal1.normalize().ok()?;
    let n2 = normal2.normalize().ok()?;
    let dot = n1.dot(n2).clamp(-1.0, 1.0);
    let denominator = 1.0 - dot * dot;
    if denominator <= tol.angular * tol.angular {
        return None;
    }

    let signed_radius = side * radius;
    let a = (signed_radius - dot * signed_radius) / denominator;
    let b = (signed_radius - dot * signed_radius) / denominator;
    let center = point_on_edge + n1 * a + n2 * b;
    let contact1 = center - n1 * signed_radius;
    let contact2 = center - n2 * signed_radius;
    Some((center, contact1, contact2))
}

fn intersect_contact_line_with_plane(
    contact: Point3,
    edge_delta: Vec3,
    plane: (Vec3, f64),
    tol: Tolerance,
) -> Option<(Point3, f64)> {
    let denominator = plane.0.dot(edge_delta);
    if denominator.abs() <= tol.angular * edge_delta.length() {
        return None;
    }
    let parameter_delta = (plane.1 - dot_normal_point(plane.0, contact)) / denominator;
    Some((contact + edge_delta * parameter_delta, parameter_delta))
}

fn cylinder_plane_ellipse(
    cylinder: &CylindricalSurface,
    plane: (Vec3, f64),
    start: Point3,
    end: Point3,
    tol: Tolerance,
) -> Option<(EdgeCurve, (f64, f64))> {
    let normal = plane.0.normalize().ok()?;
    let axial_cosine = normal.dot(cylinder.axis()).abs();
    if axial_cosine <= tol.angular || 1.0 - axial_cosine <= tol.angular {
        return None;
    }
    let axis_parameter =
        (plane.1 - dot_normal_point(normal, cylinder.origin())) / normal.dot(cylinder.axis());
    let center = cylinder.origin() + cylinder.axis() * axis_parameter;
    let major_direction = cylinder.axis() - normal * cylinder.axis().dot(normal);
    let mut ellipse = remus_math::curves::Ellipse3D::new_with_ref(
        center,
        normal,
        cylinder.radius() / axial_cosine,
        cylinder.radius(),
        major_direction,
    )
    .ok()?;
    let directed_trim = |ellipse: &remus_math::curves::Ellipse3D| {
        let t0 = ellipse.project(start);
        let delta = (ellipse.project(end) - t0).rem_euclid(std::f64::consts::TAU);
        (t0, t0 + delta, delta)
    };
    let (mut t0, mut t1, delta) = directed_trim(&ellipse);
    if delta > std::f64::consts::PI {
        ellipse = ellipse.reversed();
        (t0, t1, _) = directed_trim(&ellipse);
    }
    if (ellipse.evaluate(t0) - start).length() > tol.linear
        || (ellipse.evaluate(t1) - end).length() > tol.linear
    {
        return None;
    }
    Some((EdgeCurve::Ellipse(ellipse), (t0, t1)))
}

/// Solve one radius-`R` ball tangent to every oriented plane at an N-way
/// vertex. The best-conditioned three constraints determine the centre; all
/// remaining planes then qualify it. This admits ordinary three-face corners
/// and conical N-face apexes without an orthogonality assumption.
fn solve_planar_corner_ball(
    vertex: Point3,
    constraints: &[(Vec3, f64)],
    radius: f64,
    tol: Tolerance,
) -> Option<Point3> {
    if constraints.len() < 3 {
        return None;
    }

    let mut best: Option<(usize, usize, usize, f64)> = None;
    for i in 0..constraints.len() - 2 {
        for j in i + 1..constraints.len() - 1 {
            for k in j + 1..constraints.len() {
                let det = constraints[i]
                    .0
                    .dot(constraints[j].0.cross(constraints[k].0));
                if best.is_none_or(|(_, _, _, best_det)| det.abs() > best_det.abs()) {
                    best = Some((i, j, k, det));
                }
            }
        }
    }
    let (i, j, k, det) = best?;
    if det.abs() <= tol.angular {
        return None;
    }

    let (ni, si) = constraints[i];
    let (nj, sj) = constraints[j];
    let (nk, sk) = constraints[k];
    let offset = (nj.cross(nk) * (si * radius)
        + nk.cross(ni) * (sj * radius)
        + ni.cross(nj) * (sk * radius))
        * (1.0 / det);
    let qualification_tol = tol.linear.max(radius * 1.0e-8);
    constraints
        .iter()
        .all(|(normal, side)| (normal.dot(offset) - side * radius).abs() <= qualification_tol)
        .then_some(vertex + offset)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn exact_planar_corner_ball(
    topo: &Topology,
    vertex_index: usize,
    incident_edges: &[EdgeId],
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    planar_edge_sides: &HashMap<usize, f64>,
    radius: f64,
    tol: Tolerance,
) -> Option<Point3> {
    if incident_edges.len() < 3 {
        return None;
    }
    let vertex_id = incident_edges.iter().find_map(|edge_id| {
        let edge = topo.edge(*edge_id).ok()?;
        [edge.start(), edge.end()]
            .into_iter()
            .find(|vertex| vertex.index() == vertex_index)
    })?;
    let vertex = topo.vertex(vertex_id).ok()?.point();

    let mut constraints: Vec<(usize, Vec3, f64)> = Vec::new();
    for &edge_id in incident_edges {
        let edge = topo.edge(edge_id).ok()?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return None;
        }
        let side = *planar_edge_sides.get(&edge_id.index())?;
        let faces = edge_to_faces.get(&edge_id.index())?;
        if faces.len() != 2 {
            return None;
        }
        for &face_id in faces {
            let normal = topo
                .face(face_id)
                .ok()?
                .effective_plane_normal()?
                .normalize()
                .ok()?;
            if let Some((_, existing_normal, existing_side)) = constraints
                .iter()
                .find(|(index, _, _)| *index == face_id.index())
            {
                if (*existing_side - side).abs() > tol.angular
                    || existing_normal.dot(normal) < 1.0 - tol.angular
                {
                    return None;
                }
            } else {
                constraints.push((face_id.index(), normal, side));
            }
        }
    }

    let common_side = constraints.first()?.2;
    if constraints
        .iter()
        .any(|(_, _, side)| (*side - common_side).abs() > tol.angular)
    {
        // One connected analytic sphere cap has one material-side
        // orientation. Alternating convex/concave stripes need a general
        // setback patch rather than a sphere fan with flipped normals.
        return None;
    }

    let plane_constraints: Vec<(Vec3, f64)> = constraints
        .into_iter()
        .map(|(_, normal, side)| (normal, side))
        .collect();
    solve_planar_corner_ball(vertex, &plane_constraints, radius, tol)
}

/// Record a finished stripe's four contact points against the vertices at its
/// two ends, so the vertex-blend pass can see which stripes meet there.
///
/// `contacts` is `[start-on-face1, start-on-face2, end-on-face1,
/// end-on-face2]`; `faces` and `vertices` name face 1/2 and the start/end
/// vertex by index.
fn record_strip_contacts(
    vertex_contacts: &mut HashMap<usize, Vec<(usize, Point3)>>,
    vertices: (usize, usize),
    faces: (usize, usize),
    contacts: [Point3; 4],
) {
    let (start_vi, end_vi) = vertices;
    let (f1, f2) = faces;
    let [c1_start, c2_start, c1_end, c2_end] = contacts;
    let start = vertex_contacts.entry(start_vi).or_default();
    start.push((f1, c1_start));
    start.push((f2, c2_start));
    let end = vertex_contacts.entry(end_vi).or_default();
    end.push((f1, c1_end));
    end.push((f2, c2_end));
}

/// Insert tangency-split points into a trimmed support polygon.
///
/// Q's from torus cap-tangency arcs crossing coplanar seams lie strictly
/// inside this face's straight boundary spans (never at its corners, which
/// the corner trimmer already resolved to stations). Each is inserted where
/// it lies so the assembly adopts the tangency sub-arcs instead of chording
/// across them. Spans without a Q pass through unchanged.
fn insert_tangency_splits(poly: Vec<Point3>, qs: &[Point3], tol: Tolerance) -> Vec<Point3> {
    if qs.is_empty() || poly.len() < 2 {
        return poly;
    }
    let mut out = Vec::with_capacity(poly.len() + qs.len());
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        out.push(a);
        let ab = b - a;
        let len_sq = ab.dot(ab);
        if len_sq <= tol.linear * tol.linear {
            continue;
        }
        let len = len_sq.sqrt();
        let mut hits: Vec<(f64, Point3)> = Vec::new();
        for q in qs {
            let t = (*q - a).dot(ab) / len_sq;
            if t <= tol.linear / len || t >= 1.0 - tol.linear / len {
                continue;
            }
            let proj = a + ab * t;
            if (proj - *q).length() <= tol.linear {
                hits.push((t, *q));
            }
        }
        hits.compact_sort_by(|x, y| x.0.total_cmp(&y.0));
        for (_, q) in hits {
            out.push(q);
        }
    }
    out
}

/// Cap-tangency split points for one torus corner: where its S4' arc
/// crosses straight seam edges on the cap plane (a fused-flush lip splits
/// the cap). Empty when uncrossed or uncomputable; downstream assembly
/// refuses loudly on the resulting gap, never silently.
///
/// Runs both at detection time (so Phase 3 inserts the splits into cap
/// polygons) and at emission (single source; pure and cheap).
#[allow(clippy::too_many_arguments)]
fn tangency_qs(
    topo: &Topology,
    solid: SolidId,
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    target_set: &HashSet<usize>,
    torus: &crate::fillet::notch_torus::NotchTorus,
    dirs: &[Vec3; 3],
    singleton_pos: usize,
    tol: Tolerance,
) -> Vec<Point3> {
    use crate::fillet::notch_torus::{SupportPlane, same_plane, split_tangency_span};
    // Pair directions (complement of the singleton) for the seam solve.
    let pair: Vec<usize> = (0..3).filter(|i| *i != singleton_pos).collect();
    let [Some(&pa), Some(&pb)] = [pair.first(), pair.get(1)] else {
        return Vec::new();
    };
    let (Some(&dir_a), Some(&dir_b), Some(&dir_c)) =
        (dirs.get(pa), dirs.get(pb), dirs.get(singleton_pos))
    else {
        return Vec::new();
    };
    let Some(arcs) =
        crate::fillet::notch_torus::seam_arcs(torus, dir_a, dir_b, dir_c, torus.mirror, tol)
    else {
        return Vec::new();
    };
    let s4 = &arcs[3];
    let Some((s4circle, s4trim)) =
        crate::fillet::notch_torus::oriented_seam(&s4.circle, s4.start, s4.end)
    else {
        return Vec::new();
    };
    let cap_n = torus.frame.cap_outward;
    let foot = s4circle.center();
    let cap_d = cap_n.dot(Vec3::new(foot.x(), foot.y(), foot.z()));
    let cap_plane = SupportPlane {
        normal: cap_n,
        d: cap_d,
    };
    let rbox = 2.0 * torus.radius + tol.linear;
    let mut segments: Vec<(Point3, Point3)> = Vec::new();
    let Ok(faces) = remus_topology::explorer::solid_faces(topo, solid) else {
        return Vec::new();
    };
    for fid in faces {
        let Ok(face) = topo.face(fid) else {
            return Vec::new();
        };
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let Ok(wire) = topo.wire(wid) else {
                return Vec::new();
            };
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    return Vec::new();
                };
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    continue;
                }
                if target_set.contains(&oe.edge().index()) {
                    continue;
                }
                let (Ok(va), Ok(vb)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    return Vec::new();
                };
                let (p0, p1) = (va.point(), vb.point());
                if (p0 - p1).length() <= tol.linear {
                    continue;
                }
                if p0.x().min(p1.x()) > foot.x() + rbox
                    || p0.x().max(p1.x()) < foot.x() - rbox
                    || p0.y().min(p1.y()) > foot.y() + rbox
                    || p0.y().max(p1.y()) < foot.y() - rbox
                    || p0.z().min(p1.z()) > foot.z() + rbox
                    || p0.z().max(p1.z()) < foot.z() - rbox
                {
                    continue;
                }
                let Some(adj) = edge_to_faces.get(&oe.edge().index()) else {
                    continue;
                };
                if adj.len() != 2 {
                    continue;
                }
                let mut both_cap = true;
                for f in adj {
                    let Ok(ff) = topo.face(*f) else {
                        both_cap = false;
                        break;
                    };
                    let Some(n) = remus_topology::face::Face::effective_plane_normal(ff)
                        .and_then(|n| n.normalize().ok())
                    else {
                        both_cap = false;
                        break;
                    };
                    let d = n.dot(Vec3::new(p0.x(), p0.y(), p0.z()));
                    if !same_plane(SupportPlane { normal: n, d }, cap_plane, tol) {
                        both_cap = false;
                        break;
                    }
                }
                if both_cap {
                    segments.push((p0, p1));
                }
            }
        }
    }
    split_tangency_span(&s4circle, s4trim, &segments, tol)
}

/// Tangency splits strictly inside the directed edge `pos -> far`, sorted
/// by distance from `pos`. A groove crossing owns the edge region: the
/// caller emits these instead of its setback preservation (and records no
/// runout — the edge continues past every split).
fn edge_tangency_splits(pos: Point3, far: Point3, qs: &[Point3], tol: Tolerance) -> Vec<Point3> {
    let dir = far - pos;
    let len_sq = dir.dot(dir);
    if len_sq <= tol.linear * tol.linear {
        return Vec::new();
    }
    let len = len_sq.sqrt();
    let mut hits: Vec<(f64, Point3)> = Vec::new();
    for q in qs {
        let t = (*q - pos).dot(dir) / len_sq;
        if t <= tol.linear / len || t >= 1.0 - tol.linear / len {
            continue;
        }
        let proj = pos + dir * t;
        if (proj - *q).length() <= tol.linear {
            hits.push((t, *q));
        }
    }
    hits.compact_sort_by(|x, y| x.0.total_cmp(&y.0));
    hits.into_iter().map(|(_, q)| q).collect()
}

/// The planar ledge closing a two-stripe mixed corner (see [`ledge_corner`]).
struct LedgeCorner {
    /// The ledge's corner on the sharp third edge, one radius from the vertex.
    p: Point3,
    /// Outward normal of the ledge plane: against the sharp edge's direction.
    outward: Vec3,
}

/// The run of boundary points a torus corner leaves on its cap plane in
/// place of the vertex: `B1`, the tangency-split points, `B2`, and, at a
/// ledge corner, the preserved point `P` on the sharp edge.
///
/// Every cap-plane face at the vertex takes the slice of this run between
/// the points its two incident edges enter it at. A face bounded by both pair
/// edges takes it whole; a coplanar split of the cap (a fused-flush tab)
/// takes the sub-run between its seams' crossing points, so a face whose two
/// edges at the vertex are both seams still closes.
struct CapChain {
    normal: Vec3,
    d: f64,
    /// Edge entering the run at `B1`.
    pair_a: usize,
    /// Edge entering the run at its last point (`B2`, or `P` at a ledge).
    pair_b: usize,
    points: Vec<Point3>,
}

impl CapChain {
    fn on_plane(&self, normal: Vec3, d: f64, tol: Tolerance) -> bool {
        let alignment = normal.dot(self.normal);
        let offset_tol = tol.linear * 100.0;
        ((alignment - 1.0).abs() <= 1e-9 && (d - self.d).abs() <= offset_tol)
            || ((alignment + 1.0).abs() <= 1e-9 && (d + self.d).abs() <= offset_tol)
    }

    /// Index of the run point where the face boundary edge `edge`, leaving
    /// the vertex at `pos` toward `other`, enters the run.
    fn entry(&self, edge: usize, pos: Point3, other: Point3, tol: Tolerance) -> Option<usize> {
        let last = self.points.len().checked_sub(1)?;
        if edge == self.pair_a {
            return Some(0);
        }
        if edge == self.pair_b {
            return Some(last);
        }
        // A coplanar seam: the tangency split lying on it.
        let dir = other - pos;
        let len_sq = dir.dot(dir);
        if len_sq <= tol.linear * tol.linear {
            return None;
        }
        (1..last).find(|&k| {
            let q = self.points[k];
            let t = (q - pos).dot(dir) / len_sq;
            t > 0.0 && t < 1.0 && ((pos + dir * t) - q).length() <= tol.linear
        })
    }

    fn corner(
        &self,
        pos: Point3,
        prev_pos: Point3,
        next_pos: Point3,
        prev_ei: usize,
        ei: usize,
        tol: Tolerance,
    ) -> Result<Vec<Point3>, crate::OperationsError> {
        let (Some(from), Some(to)) = (
            self.entry(prev_ei, pos, prev_pos, tol),
            self.entry(ei, pos, next_pos, tol),
        ) else {
            return Err(crate::OperationsError::Unsupported {
                operation: "fillet",
                reason: "torus corner cap face has an edge that does not enter its \
                         tangency run"
                    .to_owned(),
            });
        };
        if from == to {
            return Err(crate::OperationsError::Unsupported {
                operation: "fillet",
                reason: "torus corner cap face enters its tangency run twice at one point"
                    .to_owned(),
            });
        }
        Ok(if from < to {
            self.points[from..=to].to_vec()
        } else {
            self.points[to..=from].iter().rev().copied().collect()
        })
    }
}

/// Sections of an oblique arc stripe ([`crate::fillet::oblique_arc`]).
///
/// The stripe is lofted through them with cubic spans. On the drafted box of
/// #1743 (radius-5 rounds leaning 2.8 degrees, radius-2 fillet) the loft
/// stays within 1e-6 of the true canal surface, sampled on a 9 x 65 grid.
const OBLIQUE_ARC_STATIONS: usize = 33;

/// The tangent ball of a two-stripe corner whose third edge stays sharp
/// (see [`setback_corner`]).
#[derive(Clone, Copy)]
struct SetbackCorner {
    /// Centre of the ball tangent to the vertex's three planes.
    center: Point3,
    /// How far along the sharp edge, from the vertex, the ball's station is:
    /// the sharp edge survives from there on.
    reach: f64,
    /// Shared support and bisector for a square inset corner.
    inset_mitre: Option<(FaceId, (Vec3, f64))>,
    /// Where a mitred corner whose walls lean steps off its mitre plane.
    step: Option<MitreStepEnd>,
}

/// The step of an oblique mitre ([`crate::fillet::mitre::oblique_mitre`]) at
/// one vertex: the lower stripe ends on the mitre plane at `kink` on its
/// wall, and the upper stripe's end runs on from `kink` along its section by
/// that wall to `foot` on the sharp edge, where its own wall contact ends.
#[derive(Clone, Copy)]
struct MitreStepEnd {
    lower_edge: EdgeId,
    upper_edge: EdgeId,
    /// The face both stripes share.
    cap: FaceId,
    lower_wall: FaceId,
    upper_wall: FaceId,
    /// The lower wall's plane `(unit normal, n·p)`.
    lower_plane: (Vec3, f64),
    /// The mitre plane.
    mitre: (Vec3, f64),
    kink: Point3,
    foot: Point3,
}

impl MitreStepEnd {
    /// The points the lower wall takes in place of the vertex, in wire
    /// order: the kink beside the lower stripe's edge, the foot beside the
    /// sharp one.
    fn lower_wall_corner(&self, prev_edge: usize, next_edge: usize) -> Option<[Point3; 2]> {
        if prev_edge == self.lower_edge.index() {
            Some([self.kink, self.foot])
        } else if next_edge == self.lower_edge.index() {
            Some([self.foot, self.kink])
        } else {
            None
        }
    }

    /// The two halves of the upper stripe's end, in the order of its
    /// contacts on `first` and on its other face: on the mitre plane from
    /// the cap's contact to the kink, on the lower wall from the kink to the
    /// foot.
    fn upper_end_planes(&self, first: FaceId) -> [(Vec3, f64); 2] {
        if first == self.cap {
            [self.mitre, self.lower_plane]
        } else {
            [self.lower_plane, self.mitre]
        }
    }
}

/// Qualify a vertex where two straight stripes of one side meet and the
/// third edge stays sharp, and solve its tangent ball.
///
/// The qualified cell is the trihedral corner that bends one way: the vertex
/// is bounded by exactly three planar faces, the stripes share one of them
/// (the cap) and each has one of the others as its second support, and the
/// third edge, between those two walls, is straight, unselected and convex
/// when the stripes are convex, concave when they are concave. The planes may
/// meet at any angles.
///
/// One ball of the fillet radius is then tangent to all three planes on the
/// stripes' side. Each stripe's centreline passes through its centre, so the
/// stripes stop at its stations and their end sections are great circles of
/// it; the corner is the ball's patch between the three contacts. Without a
/// stripe on the third edge the patch's third side, the great circle in the
/// plane across that edge, bounds a planar ledge back to the point where the
/// sharp edge resumes ([`build_two_edge_corner_exact`]).
///
/// `None` outside the cell: a mixed corner is [`ledge_corner`]'s or
/// [`mitre_corner`]'s, and anything else keeps the angle-estimated setback.
#[allow(clippy::too_many_arguments)]
fn setback_corner(
    topo: &Topology,
    solid: SolidId,
    vertex_index: usize,
    incident_edges: &[EdgeId],
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    vertex_faces: &HashMap<usize, Vec<FaceId>>,
    planar_edge_sides: &HashMap<usize, f64>,
    radius: f64,
    tol: Tolerance,
    mitered: bool,
) -> Result<Option<SetbackCorner>, crate::OperationsError> {
    let [first, second] = incident_edges else {
        return Ok(None);
    };
    let (Some(&side), Some(&side_second)) = (
        planar_edge_sides.get(&first.index()),
        planar_edge_sides.get(&second.index()),
    ) else {
        return Ok(None);
    };
    if (side - side_second).abs() > tol.angular {
        return Ok(None);
    }
    let (Some(faces_a), Some(faces_b)) = (
        edge_to_faces.get(&first.index()),
        edge_to_faces.get(&second.index()),
    ) else {
        return Ok(None);
    };
    let ([a0, a1], [b0, b1]) = (faces_a.as_slice(), faces_b.as_slice()) else {
        return Ok(None);
    };
    let (cap, wall_a, wall_b) = if a0 == b0 {
        (*a0, *a1, *b1)
    } else if a0 == b1 {
        (*a0, *a1, *b0)
    } else if a1 == b0 {
        (*a1, *a0, *b1)
    } else if a1 == b1 {
        (*a1, *a0, *b0)
    } else {
        return Ok(None);
    };
    let mut at_vertex: Vec<usize> = vertex_faces
        .get(&vertex_index)
        .map_or(&[][..], Vec::as_slice)
        .iter()
        .map(|face| face.index())
        .collect();
    at_vertex.compact_sort_by_key(|face| *face);
    at_vertex.dedup();
    let mut expected = vec![cap.index(), wall_a.index(), wall_b.index()];
    expected.compact_sort_by_key(|face| *face);
    if wall_a == wall_b || at_vertex != expected {
        return Ok(None);
    }

    // The third edge: the only other edge at the vertex, between the walls.
    let mut third: Option<EdgeId> = None;
    for face in [wall_a, wall_b] {
        let face_data = topo.face(face)?;
        for wire in
            std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
        {
            for oe in topo.wire(wire)?.edges() {
                let edge_id = oe.edge();
                if edge_id == *first || edge_id == *second || third == Some(edge_id) {
                    continue;
                }
                let edge = topo.edge(edge_id)?;
                if edge.start().index() != vertex_index && edge.end().index() != vertex_index {
                    continue;
                }
                if third.replace(edge_id).is_some() {
                    return Ok(None);
                }
            }
        }
    }
    let Some(third) = third else {
        return Ok(None);
    };
    let third_edge = topo.edge(third)?;
    let third_faces = edge_to_faces
        .get(&third.index())
        .map_or(&[][..], Vec::as_slice);
    let between_walls = matches!(third_faces, [x, y]
        if (*x == wall_a && *y == wall_b) || (*x == wall_b && *y == wall_a));
    if !matches!(third_edge.curve(), EdgeCurve::Line)
        || third_edge.start() == third_edge.end()
        || !between_walls
    {
        return Ok(None);
    }

    let normal = |face: FaceId| -> Result<Option<Vec3>, crate::OperationsError> {
        Ok(topo
            .face(face)?
            .effective_plane_normal()
            .and_then(|n| n.normalize().ok()))
    };
    // Vertex position, unit direction away from it, and length of an edge.
    let away = |edge: EdgeId| -> Result<Option<(Point3, Vec3, f64)>, crate::OperationsError> {
        let data = topo.edge(edge)?;
        let (start, end) = (
            topo.vertex(data.start())?.point(),
            topo.vertex(data.end())?.point(),
        );
        let (from, to) = if data.start().index() == vertex_index {
            (start, end)
        } else {
            (end, start)
        };
        Ok((to - from)
            .normalize()
            .ok()
            .map(|dir| (from, dir, (to - from).length())))
    };
    let (
        Some(cap_n),
        Some(wall_a_n),
        Some(wall_b_n),
        Some((vertex, dir_a, _)),
        Some((_, dir_b, _)),
        Some((_, dir_sharp, sharp_len)),
    ) = (
        normal(cap)?,
        normal(wall_a)?,
        normal(wall_b)?,
        away(*first)?,
        away(*second)?,
        away(third)?,
    )
    else {
        return Ok(None);
    };
    let Some(center) = solve_planar_corner_ball(
        vertex,
        &[(cap_n, side), (wall_a_n, side), (wall_b_n, side)],
        radius,
        tol,
    ) else {
        return Ok(None);
    };
    // The ball must sit along all three edges, and leave some of the sharp
    // one: a corner that bends the other way about any edge puts its station
    // behind the vertex.
    let station = |dir: Vec3| (center - vertex).dot(dir);
    let reach = station(dir_sharp);
    if station(dir_a) <= tol.linear
        || station(dir_b) <= tol.linear
        || reach <= tol.linear
        || reach >= sharp_len - tol.linear
    {
        return Ok(None);
    }
    let probe = radius.min(sharp_len * 0.1).max(tol.linear * 10.0);
    let wanted = if side < 0.0 {
        crate::query::EdgeConcavity::Convex
    } else {
        crate::query::EdgeConcavity::Concave
    };
    if crate::query::ConcavityProbe::new(topo, solid).concavity(third, wall_a, wall_b, probe)?
        != wanted
    {
        return Ok(None);
    }
    // In the complementary solid a convex rim has the same geometry as
    // a pocket floor. Orient the wall normals into the common support.
    let mut step = None;
    let inset_mitre = if side > 0.0 || mitered {
        crate::fillet::mitre::mitre_plane(
            cap_n,
            wall_a_n * side,
            wall_b_n * side,
            vertex,
            dir_a,
            dir_b,
            tol,
        )
        .or_else(|| {
            // Opted-in mitres also take a square turn whose walls lean.
            let (plane, oblique) = crate::fillet::mitre::oblique_mitre(
                cap_n * side,
                wall_a_n * side,
                wall_b_n * side,
                center,
                vertex,
                [dir_a, dir_b],
                dir_sharp,
                sharp_len,
                radius,
                tol,
            )
            .filter(|_| mitered)?;
            if let Some(oblique) = oblique {
                let (edges, walls, normals) =
                    ([*first, *second], [wall_a, wall_b], [wall_a_n, wall_b_n]);
                let lower = oblique.lower;
                step = Some(MitreStepEnd {
                    lower_edge: edges[lower],
                    upper_edge: edges[1 - lower],
                    cap,
                    lower_wall: walls[lower],
                    upper_wall: walls[1 - lower],
                    lower_plane: (normals[lower], dot_normal_point(normals[lower], vertex)),
                    mitre: plane,
                    kink: oblique.kink,
                    foot: oblique.foot,
                });
            }
            Some(plane)
        })
        .map(|plane| (cap, plane))
    } else {
        None
    };
    Ok(Some(SetbackCorner {
        center,
        reach,
        inset_mitre,
        step,
    }))
}

/// Qualify a vertex where exactly one concave and one convex straight
/// stripe meet, and solve its corner.
///
/// The qualified cell is the 90-degree rectangular one: the stripes share one
/// support plane `T`, the concave stripe's other support `W`, the convex
/// stripe's other support `S`, and the vertex's one other non-flat edge — the
/// sharp edge `Ev` along `S ∩ W`, convex and unselected — runs from the
/// vertex along `T`'s outward normal. That is the notch of
/// [`crate::fillet::notch_torus`] with `Ev` in place of its second convex
/// stripe, and the corner is the same torus quarter: rolling the convex
/// ball around the end of the concave stripe from `S ∩ T` toward `S ∩ W`.
/// Without a stripe on `Ev` the quarter ends on the station plane one
/// radius up `Ev`, where the material along the sharp edge resumes; the
/// planar ledge `P → M2 → B2` (arc `M2 → B2` the torus's end section) closes
/// it, `P` the point one radius up `Ev`.
///
/// The mitre plane of a two-stripe reflex corner (see
/// [`crate::fillet::mitre`]): both selected edges straight, convex and
/// two-plane, sharing one cap face, and the vertex bounded by exactly the cap
/// and the two walls. A qualified post foot is the complementary case.
/// `None` outside that cell.
#[allow(clippy::too_many_arguments)]
fn mitre_corner(
    topo: &Topology,
    vertex_index: usize,
    incident_edges: &[EdgeId],
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    vertex_faces: &HashMap<usize, Vec<FaceId>>,
    planar_edge_sides: &HashMap<usize, f64>,
    tol: Tolerance,
    post_foot: bool,
) -> Result<Option<(Vec3, f64)>, crate::OperationsError> {
    let [first, second] = incident_edges else {
        return Ok(None);
    };
    let orientation = if post_foot { -1.0 } else { 1.0 };
    let same_side = |edge: &EdgeId| {
        planar_edge_sides
            .get(&edge.index())
            .is_some_and(|s| *s * orientation < 0.0)
    };
    if !same_side(first) || !same_side(second) {
        return Ok(None);
    }
    let (Some(faces_a), Some(faces_b)) = (
        edge_to_faces.get(&first.index()),
        edge_to_faces.get(&second.index()),
    ) else {
        return Ok(None);
    };
    let ([a0, a1], [b0, b1]) = (faces_a.as_slice(), faces_b.as_slice()) else {
        return Ok(None);
    };
    let (cap, wall_a, wall_b) = if a0 == b0 {
        (*a0, *a1, *b1)
    } else if a0 == b1 {
        (*a0, *a1, *b0)
    } else if a1 == b0 {
        (*a1, *a0, *b1)
    } else if a1 == b1 {
        (*a1, *a0, *b0)
    } else {
        return Ok(None);
    };
    let mut at_vertex: Vec<usize> = vertex_faces
        .get(&vertex_index)
        .map_or(&[][..], Vec::as_slice)
        .iter()
        .map(|face| face.index())
        .collect();
    at_vertex.compact_sort_by_key(|face| *face);
    at_vertex.dedup();
    let mut expected = vec![cap.index(), wall_a.index(), wall_b.index()];
    expected.compact_sort_by_key(|face| *face);
    if wall_a == wall_b || at_vertex != expected {
        return Ok(None);
    }
    let normal = |face: FaceId| -> Result<Option<Vec3>, crate::OperationsError> {
        Ok(topo
            .face(face)?
            .effective_plane_normal()
            .and_then(|n| n.normalize().ok()))
    };
    let away = |edge: EdgeId| -> Result<Option<(Point3, Vec3)>, crate::OperationsError> {
        let data = topo.edge(edge)?;
        let (start, end) = (
            topo.vertex(data.start())?.point(),
            topo.vertex(data.end())?.point(),
        );
        Ok(if data.start().index() == vertex_index {
            (end - start).normalize().ok().map(|dir| (start, dir))
        } else {
            (start - end).normalize().ok().map(|dir| (end, dir))
        })
    };
    let (Some(cap_n), Some(wall_a_n), Some(wall_b_n), Some((vertex, dir_a)), Some((_, dir_b))) = (
        normal(cap)?,
        normal(wall_a)?,
        normal(wall_b)?,
        away(*first)?,
        away(*second)?,
    ) else {
        return Ok(None);
    };
    Ok(crate::fillet::mitre::mitre_plane(
        cap_n,
        wall_a_n * orientation,
        wall_b_n * orientation,
        vertex,
        dir_a,
        dir_b,
        tol,
    ))
}

/// Returns the torus, the edge directions from the vertex and the edges
/// `[convex, Ev, concave]`, the support faces `[S, T, W]`, and the ledge;
/// `None` (the caller keeps its typed refusal) outside the cell.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn ledge_corner(
    topo: &Topology,
    solid: SolidId,
    vertex_index: usize,
    incident_edges: &[EdgeId],
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    vertex_faces: &HashMap<usize, Vec<FaceId>>,
    planar_edge_sides: &HashMap<usize, f64>,
    radius: f64,
    tol: Tolerance,
) -> Result<
    Option<(
        crate::fillet::notch_torus::NotchTorus,
        [Vec3; 3],
        [EdgeId; 3],
        [usize; 3],
        LedgeCorner,
    )>,
    crate::OperationsError,
> {
    use remus_math::det_hash::DetHashMap;
    let [first, second] = incident_edges else {
        return Ok(None);
    };
    let (Some(&side_first), Some(&side_second)) = (
        planar_edge_sides.get(&first.index()),
        planar_edge_sides.get(&second.index()),
    ) else {
        return Ok(None);
    };
    let (convex_edge, concave_edge) = match (side_first < 0.0, side_second < 0.0) {
        (true, false) => (*first, *second),
        (false, true) => (*second, *first),
        _ => return Ok(None),
    };
    let convex_data = topo.edge(convex_edge)?;
    let vertex_pos = if convex_data.start().index() == vertex_index {
        topo.vertex(convex_data.start())?.point()
    } else {
        topo.vertex(convex_data.end())?.point()
    };
    // A face's outward plane through the vertex, which lies on every face
    // considered here.
    let plane_of = |face: FaceId| -> Option<(Vec3, f64)> {
        let normal = topo
            .face(face)
            .ok()?
            .effective_plane_normal()?
            .normalize()
            .ok()?;
        Some((normal, dot_normal_point(normal, vertex_pos)))
    };
    let two_planar_faces = |edge: EdgeId| -> Option<[FaceId; 2]> {
        let faces = edge_to_faces.get(&edge.index())?;
        let [a, b] = faces.as_slice() else {
            return None;
        };
        Some([*a, *b])
    };
    // The one other non-flat edge at the vertex. Flat seams between coplanar
    // faces (a fused-flush tab splits a plane) carry no corner geometry.
    let mut third: Option<EdgeId> = None;
    let mut seen: Vec<usize> = Vec::new();
    for &face in vertex_faces
        .get(&vertex_index)
        .map_or(&[][..], Vec::as_slice)
    {
        let face_data = topo.face(face)?;
        for wire in
            std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
        {
            for oe in topo.wire(wire)?.edges() {
                let edge_id = oe.edge();
                let edge = topo.edge(edge_id)?;
                if edge.start().index() != vertex_index && edge.end().index() != vertex_index {
                    continue;
                }
                if edge_id == convex_edge
                    || edge_id == concave_edge
                    || seen.contains(&edge_id.index())
                {
                    continue;
                }
                seen.push(edge_id.index());
                let Some([fa, fb]) = two_planar_faces(edge_id) else {
                    return Ok(None);
                };
                let (Some((na, da)), Some((nb, db))) = (plane_of(fa), plane_of(fb)) else {
                    return Ok(None);
                };
                let flat = (na.dot(nb) - 1.0).abs() <= tol.angular && (da - db).abs() <= tol.linear;
                if flat {
                    continue;
                }
                if third.replace(edge_id).is_some() {
                    return Ok(None);
                }
            }
        }
    }
    let Some(third) = third else {
        return Ok(None);
    };
    let third_edge = topo.edge(third)?;
    if !matches!(third_edge.curve(), EdgeCurve::Line) {
        return Ok(None);
    }
    let start = topo.vertex(third_edge.start())?.point();
    let end = topo.vertex(third_edge.end())?.point();
    let third_len = (end - start).length();
    // `P` must sit strictly inside the sharp edge.
    if third_len <= radius + tol.linear {
        return Ok(None);
    }
    let Some([third_a, third_b]) = two_planar_faces(third) else {
        return Ok(None);
    };
    let probe = radius.min(third_len * 0.1).max(tol.linear * 10.0);
    let third_convex = matches!(
        crate::query::ConcavityProbe::new(topo, solid).concavity(third, third_a, third_b, probe)?,
        crate::query::EdgeConcavity::Convex
    );

    let edge_list = [convex_edge, third, concave_edge];
    let mut face_pairs = [[0usize; 2]; 3];
    let mut outward: DetHashMap<usize, Vec3> = DetHashMap::default();
    let mut offsets: DetHashMap<usize, f64> = DetHashMap::default();
    let mut dirs = [Vec3::new(0.0, 0.0, 0.0); 3];
    for (i, edge_id) in edge_list.iter().enumerate() {
        let Some(faces) = two_planar_faces(*edge_id) else {
            return Ok(None);
        };
        face_pairs[i] = [faces[0].index(), faces[1].index()];
        for face in faces {
            let Some((normal, d)) = plane_of(face) else {
                return Ok(None);
            };
            outward.insert(face.index(), normal);
            offsets.insert(face.index(), d);
        }
        let edge = topo.edge(*edge_id)?;
        let (s, e) = (
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        let away = if edge.start().index() == vertex_index {
            e - s
        } else {
            s - e
        };
        let Ok(dir) = away.normalize() else {
            return Ok(None);
        };
        dirs[i] = dir;
    }
    let Some((frame, 2)) = crate::fillet::notch_torus::qualify_notch(
        &face_pairs,
        &outward,
        &offsets,
        [true, third_convex, false],
        tol,
    ) else {
        return Ok(None);
    };
    // The rectangular cell's orientation: the convex stripe runs along `W`'s
    // normal, the sharp edge along `T`'s, the concave stripe against `S`'s.
    let aligned = |a: Vec3, b: Vec3| (a.dot(b) - 1.0).abs() <= 1e-9;
    if !aligned(dirs[0], frame.wall_b)
        || !aligned(dirs[1], frame.wall_a)
        || !aligned(dirs[2], -frame.cap_outward)
    {
        return Ok(None);
    }
    let Some(torus) = crate::fillet::notch_torus::notch_torus(
        frame, vertex_pos, dirs[0], dirs[1], radius, false, tol,
    ) else {
        return Ok(None);
    };
    // Support faces by plane: `S` and `T` from the convex stripe, and the
    // concave stripe must reach the same `T` face (its stations are shared
    // bitwise through the contact map, which is keyed by face).
    let pick = |pair: [usize; 2], target: Vec3| -> Option<usize> {
        pair.into_iter()
            .find(|f| outward.get(f).is_some_and(|n| aligned(*n, target)))
    };
    let (Some(cap), Some(wall_a), Some(concave_wall_a), Some(wall_b)) = (
        pick(face_pairs[0], frame.cap_outward),
        pick(face_pairs[0], frame.wall_a),
        pick(face_pairs[2], frame.wall_a),
        pick(face_pairs[2], frame.wall_b),
    ) else {
        return Ok(None);
    };
    if wall_a != concave_wall_a {
        return Ok(None);
    }
    // The same expression the side-face trim preserves `P` with, so the
    // two agree bitwise.
    let far = if third_edge.start().index() == vertex_index {
        end
    } else {
        start
    };
    let p = vertex_pos + (far - vertex_pos).normalize()? * radius;
    Ok(Some((
        torus,
        dirs,
        edge_list,
        [cap, wall_a, wall_b],
        LedgeCorner {
            p,
            outward: -frame.wall_a,
        },
    )))
}

/// The end of a straight stripe that no face closes (see the detection in
/// `fillet_rolling_ball_with_origins`): the spine runs into a step, so the
/// stripe's end section is new boundary, closed by the planar facet `c–ca–cb`.
#[derive(Clone, Copy)]
struct StraightRunout {
    /// The spine-end vertex position.
    c: Point3,
    /// The two end contacts (one on each support plane).
    contacts: [Point3; 2],
    /// The side the closing facet faces: along the spine into the stripe
    /// for a convex edge, out of it for a concave one.
    normal: Vec3,
    /// The two support faces, the facet's construction sources.
    supports: [FaceId; 2],
}

/// Whether every edge of `wire` is a short great-circle arc of `sphere`: the
/// only boundary `FaceSpec::SphereCapFace` reproduces.
fn great_circle_loop(
    topo: &Topology,
    wire: &remus_topology::wire::Wire,
    sphere: &remus_math::surfaces::SphericalSurface,
    tol: Tolerance,
) -> Result<bool, crate::OperationsError> {
    let eps = tol.linear * 100.0;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(false);
        };
        if edge.start() == edge.end()
            || (circle.center() - sphere.center()).length() > eps
            || (circle.radius() - sphere.radius()).abs() > eps
        {
            return Ok(false);
        }
        let (start, end) = (
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        // The minted arc is the short one; a stored span past a half turn is
        // a different curve.
        let span = edge.trim().map_or(0.0, |(t0, t1)| (t1 - t0).abs());
        if span >= std::f64::consts::PI - tol.angular
            || (start - sphere.center())
                .cross(end - sphere.center())
                .length()
                <= tol.linear * sphere.radius()
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `p` lies on the segment `a`–`b`, away from `a`.
fn on_segment_past_start(p: Point3, a: Point3, b: Point3, tol: Tolerance) -> bool {
    let ab = b - a;
    let len2 = ab.dot(ab);
    if len2 <= tol.linear * tol.linear {
        return false;
    }
    let t = (p - a).dot(ab) / len2;
    let eps = tol.linear * 100.0;
    let along = t * len2.sqrt();
    along > eps && t <= 1.0 + eps / len2.sqrt() && (a + ab * t - p).length() <= eps
}

/// Trim one support-face polygon corner to its blend contacts.
///
/// Shared by outer wires and blend-adjacent inner (hole) wires: returns the
/// replacement points for this corner — the original position untouched.
/// `prev_ei` / `ei` are the wire edge indices before / after the corner;
/// `face_normal` / `face_d` locate the runout tangent test; `qs` are the
/// torus tangency-split points, which preempt setback preservations on the
/// edge they cross (the groove boundary owns that edge region, so no
/// runout triangle is needed there). Cases:
/// untouched corners pass through; fillet-adjacent corners resolve to
/// Phase 4 contacts, setback preservations, and runout legs exactly as the
/// Phase 3 outer loop always has.
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn trim_support_corner(
    pos: Point3,
    prev_pos: Point3,
    next_pos: Point3,
    vi: usize,
    fi: usize,
    before_filleted: bool,
    after_filleted: bool,
    at_fillet_endpoint: bool,
    prev_ei: usize,
    ei: usize,
    face_normal: Vec3,
    face_d: f64,
    fillet_contact_map: &HashMap<(usize, usize, usize), Point3>,
    setback_map: &HashMap<(usize, usize), f64>,
    arc_runout: &HashMap<usize, (Point3, Point3, usize, Point3, usize)>,
    straight_runout: &std::collections::BTreeMap<usize, StraightRunout>,
    corner_preserved: &mut HashMap<usize, Point3>,
    qs: &[Point3],
    cap_chains: &remus_math::det_hash::DetHashMap<usize, CapChain>,
    line_paired_runout: bool,
    radius: f64,
    reach: f64,
    tol: Tolerance,
) -> Result<Vec<Point3>, crate::OperationsError> {
    // A torus corner owns the whole cap-plane neighbourhood of its vertex,
    // however many coplanar faces split it.
    if let Some(chain) = cap_chains.get(&vi)
        && chain.on_plane(face_normal, face_d, tol)
    {
        return chain.corner(pos, prev_pos, next_pos, prev_ei, ei, tol);
    }
    let mut out = Vec::new();
    match (before_filleted, after_filleted, at_fillet_endpoint) {
        (false, false, false) => {
            out.push(pos);
        }
        // Side face: use the two unique Phase 4 fillet contacts,
        // paired by proximity to boundary offsets.
        (false, false, true) => {
            // Straight runout: this face is no cap, only a neighbour of the
            // step. It keeps the corner and takes any end contact lying on one
            // of its own edges there, so the facet's legs are shared.
            if let Some(run) = straight_runout.get(&vi) {
                let on = |p: Point3, toward: Point3| on_segment_past_start(p, pos, toward, tol);
                if let Some(&b) = run.contacts.iter().find(|&&p| on(p, prev_pos)) {
                    out.push(b);
                }
                out.push(pos);
                if let Some(&b) = run.contacts.iter().find(|&&p| on(p, next_pos)) {
                    out.push(b);
                }
                return Ok(out);
            }
            // Arc runout: this flat side face only touches the strip at
            // a single contact lying on its own plane (the tangent
            // point). Keep the corner and split the adjacent edge there
            // so the runout triangle's leg corner→contact is shared.
            let runout_contact = arc_runout.get(&vi).and_then(|&(_, ca, _, cb, _)| {
                [ca, cb].into_iter().find(|p| {
                    (face_normal.dot(Vec3::new(p.x(), p.y(), p.z())) - face_d).abs()
                        < tol.linear * 100.0
                })
            });
            if let Some(b) = runout_contact {
                // Orient: keep the corner on the side of the un-split
                // edge, place the contact on the edge it lies along.
                let on_next = (next_pos - pos)
                    .normalize()
                    .ok()
                    .is_some_and(|dn| (b - pos).dot(dn) > 0.0);
                if on_next {
                    out.push(pos);
                    out.push(b);
                } else {
                    out.push(b);
                    out.push(pos);
                }
                return Ok(out);
            }

            let mut unique_contacts: Vec<Point3> = Vec::new();
            for (&(vi_k, _, _), &pt) in fillet_contact_map {
                if vi_k == vi {
                    let already = unique_contacts
                        .iter()
                        .any(|uc| (*uc - pt).length() < tol.linear);
                    if !already {
                        unique_contacts.push(pt);
                    }
                }
            }

            if unique_contacts.len() >= 2 {
                let dir_prev = (prev_pos - pos).normalize()?;
                let (c0, c1) = (unique_contacts[0], unique_contacts[1]);
                // Pair each contact with its own support-edge line, including
                // extensions past a narrower face. Only qualified planar or
                // concave run-outs use this pairing. Convex run-outs next to
                // curved stripes keep the old pairing: an unqualified G1
                // corner wall must still refuse rather than cut material
                // (`regress_g1_chain_corner_wall_dig.rs`).
                let by_line = if line_paired_runout {
                    (next_pos - pos).normalize().ok().and_then(|dir_next| {
                        let off_line = |c: Point3, dir: Vec3| (c - pos).cross(dir).length();
                        let keep = off_line(c0, dir_prev) + off_line(c1, dir_next);
                        let swap = off_line(c1, dir_prev) + off_line(c0, dir_next);
                        ((keep - swap).abs() > tol.linear).then_some(keep < swap)
                    })
                } else {
                    None
                };
                let approx_prev = pos + dir_prev * radius;
                let first_is_prev = by_line
                    .unwrap_or_else(|| (c0 - approx_prev).length() <= (c1 - approx_prev).length());
                if first_is_prev {
                    out.push(unique_contacts[0]);
                    out.push(unique_contacts[1]);
                } else {
                    out.push(unique_contacts[1]);
                    out.push(unique_contacts[0]);
                }
            } else {
                let dir_prev = (prev_pos - pos).normalize()?;
                out.push(pos + dir_prev * radius);
                let dir_next = (next_pos - pos).normalize()?;
                out.push(pos + dir_next * radius);
            }
        }
        (true, false, _) => {
            if let Some(&pt) = fillet_contact_map.get(&(vi, prev_ei, fi)) {
                out.push(pt);
                // Straight runout: keep the corner unless the leg
                // contact→corner already runs along this face's unfilleted
                // edge (then the neighbour across that edge owns the leg).
                if straight_runout.contains_key(&vi)
                    && !on_segment_past_start(pt, pos, next_pos, tol)
                {
                    out.push(pos);
                }
            } else {
                let dir = (next_pos - pos).normalize()?;
                out.push(pos + dir * radius);
            }
            // Arc runout: keep the original corner so the runout
            // triangle's leg (contact→corner, along the unfilleted edge)
            // is shared with this face (Phase 5e closes the strip end).
            if arc_runout.contains_key(&vi) {
                out.push(pos);
            }
            // The "after" edge is the unfilleted edge at this corner.
            // If the filleted edge was set back here, preserve it — unless
            // a tangency split crosses this edge first, in which case the
            // groove boundary owns the region and no runout is needed.
            if setback_map.contains_key(&(prev_ei, vi)) {
                let splits = edge_tangency_splits(pos, next_pos, qs, tol);
                if splits.is_empty() {
                    if let Ok(dir) = (next_pos - pos).normalize() {
                        let p = pos + dir * reach;
                        out.push(p);
                        corner_preserved.entry(vi).or_insert(p);
                    }
                } else {
                    out.extend(splits);
                }
            }
        }
        (false, true, _) => {
            // The "before" edge is the unfilleted edge at this corner.
            // If the filleted edge was set back here, preserve it by
            // emitting a trim point on it *before* the fillet contact —
            // unless a tangency split crosses it first (same ownership).
            if setback_map.contains_key(&(ei, vi)) {
                let mut splits = edge_tangency_splits(pos, prev_pos, qs, tol);
                if splits.is_empty() {
                    if let Ok(dir) = (prev_pos - pos).normalize() {
                        let p = pos + dir * reach;
                        out.push(p);
                        corner_preserved.entry(vi).or_insert(p);
                    }
                } else {
                    // Traversal runs toward the corner: far side first.
                    splits.reverse();
                    out.extend(splits);
                }
            }
            // Arc runout: keep the original corner (before the contact)
            // so the runout triangle's leg is shared with this face.
            if arc_runout.contains_key(&vi) {
                out.push(pos);
            }
            if let Some(&pt) = fillet_contact_map.get(&(vi, ei, fi)) {
                if straight_runout.contains_key(&vi)
                    && !on_segment_past_start(pt, pos, prev_pos, tol)
                {
                    out.push(pos);
                }
                out.push(pt);
            } else {
                let dir = (prev_pos - pos).normalize()?;
                out.push(pos + dir * radius);
            }
        }
        (true, true, _) => {
            // Emit the before-edge contact first, then the
            // after-edge contact: each contact lies on its edge
            // toward the neighbouring vertex, so this order keeps
            // the trimmed loop adjacent to both neighbours'
            // trims (before-contact meets the prev-vertex trim,
            // after-contact the next-vertex trim). At common-ball
            // corners both contacts coincide and the order is
            // immaterial; at torus-notch corners the contacts are
            // distinct (B1/B2, M1/M2) and this order is what
            // closes the loop watertight.
            if let Some(&pt) = fillet_contact_map.get(&(vi, prev_ei, fi)) {
                out.push(pt);
            } else {
                let dir_next = (next_pos - pos).normalize()?;
                out.push(pos + dir_next * radius);
            }
            if let Some(&pt) = fillet_contact_map.get(&(vi, ei, fi)) {
                out.push(pt);
            } else {
                let dir_prev = (prev_pos - pos).normalize()?;
                out.push(pos + dir_prev * radius);
            }
        }
    }
    Ok(out)
}

/// Fillet one or more edges of a solid using the rolling-ball algorithm.
///
/// Produces true NURBS cylindrical fillet surfaces with G1 tangent
/// continuity, replacing the flat-quad approximation of [`super::fillet`].
///
/// **G1 chain propagation**: the edge set is automatically expanded to
/// include all G1-continuous neighbors that share the same face pair
/// (< 10 degree tangent deviation).  This ensures that selecting one edge
/// from a smooth chain (e.g. a rounded-rectangle profile) fillets the
/// entire chain.
///
/// For each target edge between two planar faces:
/// 1. Offset both face planes inward by `radius`
/// 2. Intersect offset planes to find the fillet center line
/// 3. Compute contact points on each face
/// 4. Emit the blend surface: an exact [`FaceSurface::Cylinder`] when the
///    swept geometry is a right circular cylinder (a straight edge between
///    two planes), otherwise a degree (2,1) rational NURBS surface with a
///    circular arc cross-section
///
/// # Errors
///
/// Returns an error if:
/// - `radius` is non-positive
/// - `edges` is empty
/// - Any edge is not shared by exactly two faces
/// - Any selected edge is a closed single-edge spine
/// - Adjacent fillet strips overlap (on planar or curved faces)
/// - Fillet radius exceeds surface curvature of an adjacent face
#[allow(clippy::too_many_lines)]
#[deprecated(
    since = "2.44.0",
    note = "Use remus_blend::fillet_builder::FilletBuilder (via blend_ops::fillet_v2) instead."
)]
pub fn fillet_rolling_ball(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<SolidId, crate::OperationsError> {
    Ok(fillet_rolling_ball_with_origins(topo, solid, edges, radius, RollingBallMode::Standard)?.0)
}

/// Keep the public rolling-ball paths distinct from the native experiment.
#[derive(Clone, Copy)]
pub enum RollingBallMode {
    Standard,
    CloseRunouts,
    #[cfg(not(target_arch = "wasm32"))]
    Mitered,
}

/// [`fillet_rolling_ball`] with construction-derived face provenance.
///
/// The call is transactional and fail-closed: any failure — including the
/// post-assembly validation below — leaves the topology exactly as it was,
/// and a requested edge that carries no blend is reported by name
/// ([`remus_blend::BlendError::EdgesNotBlended`]) instead of disappearing
/// from an otherwise plausible result.
///
/// `RollingBallMode::CloseRunouts` lets a straight stripe whose end meets no cap face close
/// with a section facet (see the detection below). Callers that try this
/// engine ahead of the walking builder pass `Standard`, so a selection the
/// walking builder already handles keeps its result; the cascade's last
/// attempt passes `CloseRunouts`.
///
/// The body runs inside the closure so `run_transacted` sees every failure
/// exit; keeping the function name (rather than extracting a `_transacted`
/// body) preserves this file's reviewed boundary-mutation identity
/// (`scripts/check-edge-domain-authority.py`).
#[allow(clippy::too_many_lines)]
pub fn fillet_rolling_ball_with_origins(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    mode: RollingBallMode,
) -> Result<(SolidId, BlendFaceOrigins), crate::OperationsError> {
    let (close_runouts, mitered) = match mode {
        RollingBallMode::Standard => (false, false),
        RollingBallMode::CloseRunouts => (true, false),
        #[cfg(not(target_arch = "wasm32"))]
        RollingBallMode::Mitered => (false, true),
    };
    // Band-fit refusals that hold unless the stripe ends on a wall whose
    // boundary split was the obstacle (see `wall_runout`). They live outside
    // the transaction so that a failure before the runout verdict still
    // returns the refusal that Phase 2b would otherwise have returned first.
    let mut wall_split_cliffs: Vec<((usize, usize), crate::OperationsError)> = Vec::new();
    let result = crate::blend_ops::preview_checks::transaction(topo, |topo| {
        let tol = Tolerance::new();

        if !radius.is_finite() || radius <= tol.linear {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!("fillet radius must be finite and positive, got {radius}"),
            });
        }
        if edges.is_empty() {
            return Err(crate::OperationsError::InvalidInput {
                reason: "no edges specified for fillet".into(),
            });
        }

        crate::refuse_cavity_shells(topo, solid, "rolling-ball fillet")?;

        // Phase 1: Collect face data and build adjacency.
        let solid_data = topo.solid(solid)?;
        let shell = topo.shell(solid_data.outer_shell())?;
        let shell_face_ids: Vec<FaceId> = shell.faces().to_vec();

        let mut edge_to_faces: HashMap<usize, Vec<FaceId>> = HashMap::default();
        let mut face_polygons: HashMap<usize, FacePolygon> = HashMap::default();
        let mut face_surfaces: HashMap<usize, FaceSurface> = HashMap::default();
        let mut face_reversed: HashMap<usize, bool> = HashMap::default();
        let mut vertex_faces: HashMap<usize, Vec<FaceId>> = HashMap::default();

        for &face_id in &shell_face_ids {
            let face = topo.face(face_id)?;
            // A reversed plane (a cut's tool face) is recorded as its outward
            // plane, unreversed: every phase below reads a plane's `normal` as
            // the outward normal. Its wire still winds about the stored
            // surface normal, so `FacePolygon::reversed` re-emits it reversed.
            let plane_reversed =
                face.is_reversed() && matches!(face.surface(), FaceSurface::Plane { .. });
            let surface = match face.surface() {
                FaceSurface::Plane { normal, d } if plane_reversed => FaceSurface::Plane {
                    normal: -*normal,
                    d: -*d,
                },
                other => other.clone(),
            };
            face_surfaces.insert(face_id.index(), surface);
            face_reversed.insert(face_id.index(), face.is_reversed() && !plane_reversed);

            let wire = topo.wire(face.outer_wire())?;
            let mut vertex_ids = Vec::with_capacity(wire.edges().len());
            let mut positions = Vec::with_capacity(wire.edges().len());
            let mut wire_edge_ids = Vec::with_capacity(wire.edges().len());

            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let vid = oe.oriented_start(edge);
                vertex_ids.push(vid);
                positions.push(topo.vertex(vid)?.point());
                wire_edge_ids.push(oe.edge());
                vertex_faces.entry(vid.index()).or_default().push(face_id);

                edge_to_faces
                    .entry(oe.edge().index())
                    .or_default()
                    .push(face_id);
            }

            // Inner wire edges also contribute to adjacency.
            // Also extract inner wire vertex positions for preservation.
            let mut face_inner_wires = Vec::new();
            for &inner_wid in face.inner_wires() {
                let inner_wire = topo.wire(inner_wid)?;
                let mut iw_positions = Vec::new();
                for oe in inner_wire.edges() {
                    edge_to_faces
                        .entry(oe.edge().index())
                        .or_default()
                        .push(face_id);
                    let edge = topo.edge(oe.edge())?;
                    let vid = oe.oriented_start(edge);
                    iw_positions.push(topo.vertex(vid)?.point());
                    vertex_faces.entry(vid.index()).or_default().push(face_id);
                }
                if !iw_positions.is_empty() {
                    face_inner_wires.push(iw_positions);
                }
            }

            // Build polygon data for planar faces (used for Phase 3 trimming).
            // Non-planar faces are stored in face_surfaces and passed through
            // untrimmed — their fillet geometry is still computed in Phase 4.
            let (normal, d) = match face_surfaces.get(&face_id.index()) {
                Some(FaceSurface::Plane { normal, d }) => (*normal, *d),
                _ => continue,
            };

            face_polygons.insert(
                face_id.index(),
                FacePolygon {
                    vertex_ids,
                    positions,
                    wire_edge_ids,
                    normal,
                    d,
                    reversed: plane_reversed,
                    inner_wires: face_inner_wires,
                },
            );
        }

        // Precompute edge → polygon entries for O(|filtered_edges|) Phase 2d lookup
        // instead of O(|filtered_edges| × |planar_faces|) nested iteration.
        let mut edge_to_poly_pos: HashMap<usize, Vec<(usize, usize)>> = HashMap::default();
        for (&face_key, poly) in &face_polygons {
            for (i, eid) in poly.wire_edge_ids.iter().enumerate() {
                edge_to_poly_pos
                    .entry(eid.index())
                    .or_default()
                    .push((face_key, i));
            }
        }

        // Phase 2: Filter to manifold edges and build vertex-to-edge adjacency.
        let user_edges: Vec<EdgeId> = edges
            .iter()
            .copied()
            .filter(|edge_id| {
                edge_to_faces
                    .get(&edge_id.index())
                    .is_some_and(|faces| faces.len() == 2)
            })
            .collect();

        if user_edges.is_empty() {
            return Err(crate::OperationsError::InvalidInput {
                reason: "no manifold edges to fillet (all edges are boundary or missing)".into(),
            });
        }

        // Phase 2a: G1 chain propagation — automatically expand the edge set to
        // include all G1-continuous neighbors sharing the same face pair.
        let filtered_edges = remus_blend::g1_chain::expand_g1_chain(topo, solid, &user_edges, tol)?;
        if filtered_edges.len() > user_edges.len() {
            log::info!(
                "G1 chain: expanded {} edges to {} edges",
                user_edges.len(),
                filtered_edges.len()
            );
        }

        let target_set: HashSet<usize> = filtered_edges.iter().map(|e| e.index()).collect();
        let mut vertex_fillet_edges: HashMap<usize, Vec<EdgeId>> = HashMap::default();
        // A vertex becomes a corner on its second incident stripe. Keep that
        // traversal order for patch emission: even a fixed-seed hash table
        // changes iteration order when a fresh solid gets different arena
        // indices, changing the order of the face integrals in mass properties.
        let mut corner_order = Vec::new();

        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            for vertex in [edge.start(), edge.end()] {
                let incident = vertex_fillet_edges.entry(vertex.index()).or_default();
                incident.push(edge_id);
                if incident.len() == 2 {
                    corner_order.push(vertex.index());
                }
            }
        }

        // Qualify the material side of every straight two-plane stripe once.
        // The exact section and N-way corner solvers below use the same signed
        // plane constraints, so a stripe endpoint and its corner ball cannot
        // disagree about which side of a support face contains the result.
        let mut planar_edge_sides: HashMap<usize, f64> = HashMap::default();
        // Every other open edge found concave: a curved stripe's ball rolls
        // in the void there, not in the material.
        let mut concave_curved_edges: HashSet<usize> = HashSet::default();
        let mut concavity = crate::query::ConcavityProbe::new(topo, solid);
        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            let Some(faces) = edge_to_faces.get(&edge_id.index()) else {
                continue;
            };
            if faces.len() != 2 {
                continue;
            }
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let edge_len = (end - start).length();
            let mut probe = radius.min(edge_len * 0.1).max(tol.linear * 10.0);
            if !matches!(edge.curve(), EdgeCurve::Line)
                || topo.face(faces[0])?.effective_plane_normal().is_none()
                || topo.face(faces[1])?.effective_plane_normal().is_none()
            {
                if edge.start() != edge.end()
                    && matches!(
                        concavity.concavity(edge_id, faces[0], faces[1], probe),
                        Ok(crate::query::EdgeConcavity::Concave)
                    )
                {
                    concave_curved_edges.insert(edge_id.index());
                }
                continue;
            }
            // The quadrant probe is only a local verdict while it stays inside
            // the edge's own neighbourhood. One radius out can already reach
            // the next feature: on a 2 mm shell an R5 probe lands on the inner
            // wall, the verdict is unknown, and the stripe loses its exact
            // two-plane section (#1740). A smaller probe only gets more local,
            // so retry closer in before giving up.
            let mut side = None;
            let mut tangent = false;
            for _ in 0..4 {
                match concavity.concavity(edge_id, faces[0], faces[1], probe)? {
                    crate::query::EdgeConcavity::Convex => side = Some(-1.0),
                    crate::query::EdgeConcavity::Concave => side = Some(1.0),
                    crate::query::EdgeConcavity::Tangent => tangent = true,
                    crate::query::EdgeConcavity::Unknown => {
                        probe = (probe * 0.25).max(tol.linear * 10.0);
                        continue;
                    }
                }
                break;
            }
            let Some(side) = side else {
                // Two planes meeting tangentially (a coplanar seam) leave no
                // sharp edge for a ball to round.
                if tangent {
                    return Err(crate::OperationsError::Unsupported {
                        operation: "fillet",
                        reason: "rolling-ball fillet: the edge joins two planes tangentially, \
                                 so there is no sharp edge to round"
                            .into(),
                    });
                }
                // An undecided stripe takes the unqualified fallback, which
                // lays each contact one radius out along its face. That is
                // the ball's contact only where the planes are square; on any
                // other dihedral the ball touches `radius / tan(θ/2)` out,
                // `θ` the angle between the faces (a 0.1° knife edge: a
                // thousand radii), and the fallback
                // would round a different, smaller corner and still pass
                // every structural check. Refuse rather than build it.
                if let (Some(normal_a), Some(normal_b)) = (
                    topo.face(faces[0])?.effective_plane_normal(),
                    topo.face(faces[1])?.effective_plane_normal(),
                ) && let (Ok(normal_a), Ok(normal_b)) =
                    (normal_a.normalize(), normal_b.normalize())
                    && radius * normal_a.dot(normal_b).abs() > tol.linear
                {
                    return Err(crate::OperationsError::Unsupported {
                        operation: "fillet",
                        reason: "rolling-ball fillet could not decide the material side of a \
                                 sharp edge between two planes that are not square"
                            .into(),
                    });
                }
                continue;
            };
            planar_edge_sides.insert(edge_id.index(), side);
        }
        drop(concavity);
        if mitered
            && (user_edges.len() != edges.len()
                || planar_edge_sides.len() != filtered_edges.len()
                || vertex_fillet_edges
                    .values()
                    .any(|incident| incident.len() > 2)
                || corner_order.is_empty())
        {
            return Err(crate::OperationsError::Unsupported {
                operation: "fillet",
                reason: "mitered fillet needs straight planar runs and two-edge corners".into(),
            });
        }

        // A qualified N-way vertex has one ball tangent to every incident
        // planar face. Store it before computing setbacks: projecting this
        // centre onto each sharp edge gives the exact station where that edge's
        // rolling-ball centreline reaches the common corner ball.
        let mut exact_corner_balls: HashMap<usize, Point3> = vertex_fillet_edges
            .iter()
            .filter_map(|(&vertex_index, incident_edges)| {
                exact_planar_corner_ball(
                    topo,
                    vertex_index,
                    incident_edges,
                    &edge_to_faces,
                    &planar_edge_sides,
                    radius,
                    tol,
                )
                .map(|center| (vertex_index, center))
            })
            .collect();
        // Two stripes of one side over a trihedral corner whose third edge
        // stays sharp have the same tangent ball, whatever angles the planes
        // meet at; it stations them exactly as it does an N-way corner. The
        // sharp edge resumes at the ball's station on it.
        let mut inset_corners: HashMap<FaceId, Vec<_>> = HashMap::default();
        let mut setback_reach: HashMap<usize, f64> = HashMap::default();
        let mut mitre_steps: HashMap<usize, MitreStepEnd> = HashMap::default();
        for (&vertex_index, incident_edges) in &vertex_fillet_edges {
            if let Some(corner) = setback_corner(
                topo,
                solid,
                vertex_index,
                incident_edges,
                &edge_to_faces,
                &vertex_faces,
                &planar_edge_sides,
                radius,
                tol,
                mitered,
            )? {
                exact_corner_balls.insert(vertex_index, corner.center);
                setback_reach.insert(vertex_index, corner.reach);
                if let Some(step) = corner.step {
                    mitre_steps.insert(vertex_index, step);
                }
                if let Some((floor, plane)) = corner.inset_mitre {
                    inset_corners
                        .entry(floor)
                        .or_default()
                        .push((vertex_index, plane));
                }
            }
        }
        let exact_corner_balls = exact_corner_balls;

        // Mixed-side notch vertices (two convex + one concave planar edge
        // over a 90-degree rectangular corner) close with an exact torus
        // patch, not a sphere: solve them here, station their three stripes
        // one radius out from the vertex (contact crossings), and skip the
        // N-way refusal below for exactly this qualified family. Anything
        // unqualified keeps its typed refusal (fail-closed).
        //
        // Stored per vertex: solved torus, edge directions from the vertex
        // (aligned with `edge_list` below), and the concave position.
        let mut torus_corners: HashMap<
            usize,
            (crate::fillet::notch_torus::NotchTorus, [Vec3; 3], usize),
        > = HashMap::default();
        // (edge index, vertex index) -> setback distance, merged into
        // `setback_map` with the ball stations below.
        let mut torus_setbacks: HashMap<(usize, usize), f64> = HashMap::default();
        // Per torus vertex: incident edges [pair_a, pair_b, singleton] and
        // support faces [cap, wall_a, wall_b], for the contact-map overwrite
        // below (exact stations must be bitwise identical everywhere).
        let mut torus_station_faces: HashMap<usize, ([EdgeId; 3], [usize; 3])> = HashMap::default();
        for (&vertex_index, incident_edges) in &vertex_fillet_edges {
            if incident_edges.len() != 3 || exact_corner_balls.contains_key(&vertex_index) {
                continue;
            }
            // All three incident edges must be straight two-plane stripes
            // with known material sides.
            let mut edge_list = [incident_edges[0], incident_edges[0], incident_edges[0]];
            let mut qualified = true;
            for (i, edge_id) in incident_edges.iter().enumerate().take(3) {
                edge_list[i] = *edge_id;
                let edge_ok = topo
                    .edge(*edge_id)
                    .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
                    && planar_edge_sides.contains_key(&edge_id.index())
                    && edge_to_faces
                        .get(&edge_id.index())
                        .is_some_and(|faces| faces.len() == 2);
                if !edge_ok {
                    qualified = false;
                    break;
                }
            }
            if !qualified {
                continue;
            }
            // Per-edge support faces and material sides, resolved fail-closed:
            // the pre-check above guarantees two faces and a known side, but
            // the maps are keyed lookups, so re-validate instead of indexing.
            let mut face_pairs = [[0usize; 2]; 3];
            let mut convex = [false; 3];
            for (i, edge_id) in edge_list.iter().enumerate() {
                let (Some(faces), Some(side)) = (
                    edge_to_faces.get(&edge_id.index()),
                    planar_edge_sides.get(&edge_id.index()),
                ) else {
                    qualified = false;
                    break;
                };
                let [Some(fa), Some(fb)] = [faces.first(), faces.get(1)] else {
                    qualified = false;
                    break;
                };
                face_pairs[i] = [fa.index(), fb.index()];
                convex[i] = *side < 0.0;
            }
            if !qualified {
                continue;
            }
            // Outward support normals. The plane normals stored by
            // construction (extrude, primitives, exact booleans) face
            // outward; this is the same trust the corner-ball solver above
            // places in `effective_plane_normal`, and the Phase 6 validation
            // gates arbitrate the assembled result either way.
            let mut outward: remus_math::det_hash::DetHashMap<usize, Vec3> =
                remus_math::det_hash::DetHashMap::with_capacity_and_hasher(
                    3,
                    remus_math::det_hash::DetState,
                );
            for pair in &face_pairs {
                for face_index in pair {
                    if outward.contains_key(face_index) {
                        continue;
                    }
                    let Some(normal) = edge_to_faces
                        .values()
                        .flat_map(|faces| faces.iter())
                        .find(|face| face.index() == *face_index)
                        .and_then(|face| topo.face(*face).ok())
                        .and_then(remus_topology::face::Face::effective_plane_normal)
                        .and_then(|normal| normal.normalize().ok())
                    else {
                        qualified = false;
                        break;
                    };
                    outward.insert(*face_index, normal);
                }
                if !qualified {
                    break;
                }
            }
            if !qualified {
                continue;
            }
            // Vertex position and edge directions from the vertex (exact for
            // straight edges).
            let mut vertex_pos = None;
            let mut dirs = [Vec3::new(0.0, 0.0, 0.0); 3];
            for (i, edge_id) in edge_list.iter().enumerate() {
                let Ok(edge) = topo.edge(*edge_id) else {
                    qualified = false;
                    break;
                };
                let (Ok(vs), Ok(ve)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    qualified = false;
                    break;
                };
                if edge.start().index() == vertex_index {
                    vertex_pos = Some(vs.point());
                    let Ok(dir) = (ve.point() - vs.point()).normalize() else {
                        qualified = false;
                        break;
                    };
                    dirs[i] = dir;
                } else if edge.end().index() == vertex_index {
                    vertex_pos = Some(ve.point());
                    let Ok(dir) = (vs.point() - ve.point()).normalize() else {
                        qualified = false;
                        break;
                    };
                    dirs[i] = dir;
                } else {
                    qualified = false;
                    break;
                }
            }
            if !qualified {
                continue;
            }
            let Some(vertex_pos) = vertex_pos else {
                continue;
            };
            // Plane offsets along the outward normals through the corner
            // vertex (which lies on every support face): coplanar fuse
            // splits share one logical plane and pair by plane, not index.
            let mut offsets: remus_math::det_hash::DetHashMap<usize, f64> =
                remus_math::det_hash::DetHashMap::with_capacity_and_hasher(
                    3,
                    remus_math::det_hash::DetState,
                );
            for (face_index, normal) in &outward {
                let d = normal.dot(Vec3::new(vertex_pos.x(), vertex_pos.y(), vertex_pos.z()));
                offsets.insert(*face_index, d);
            }
            // Concave-singleton notch first, then the convex-singleton rib
            // mirror. The two qualifiers are disjoint by convexity pattern;
            // unqualified keeps its typed refusal (fail-closed).
            let (frame, singleton_pos, mirror) = if let Some((frame, pos)) =
                crate::fillet::notch_torus::qualify_notch(
                    &face_pairs,
                    &outward,
                    &offsets,
                    convex,
                    tol,
                ) {
                (frame, pos, false)
            } else if let Some((frame, pos)) = crate::fillet::notch_torus::qualify_convex_singleton(
                &face_pairs,
                &outward,
                &offsets,
                convex,
                tol,
            ) {
                (frame, pos, true)
            } else {
                continue;
            };
            // The pair is the majority side: the convex pair for a notch, the
            // concave pair for a rib mirror. Resolved fail-closed (the
            // qualifier guarantees exactly one singleton, but the maps are
            // keyed lookups).
            let pair_pos: Vec<usize> = (0..3).filter(|i| *i != singleton_pos).collect();
            let [Some(&pa), Some(&pb)] = [pair_pos.first(), pair_pos.get(1)] else {
                continue;
            };
            let (Some(&dir_a), Some(&dir_b)) = (dirs.get(pa), dirs.get(pb)) else {
                continue;
            };
            let Some(torus) = crate::fillet::notch_torus::notch_torus(
                frame, vertex_pos, dir_a, dir_b, radius, mirror, tol,
            ) else {
                continue;
            };
            torus_corners.insert(vertex_index, (torus, dirs, singleton_pos));
            // Support-face indices for the contact-map overwrite below
            // (exact stations must be bitwise identical everywhere): match
            // each incident edge's supports to the frame by nearest outward
            // normal (supports are 90 degrees apart; the qualifier already
            // established the pairing by plane). Fail closed on any
            // mismatch — the caller keeps today's values instead.
            {
                let pick = |pair: [usize; 2], target: Vec3| -> Option<usize> {
                    let (Some(&n0), Some(&n1)) = (outward.get(&pair[0]), outward.get(&pair[1]))
                    else {
                        return None;
                    };
                    Some(if n0.dot(target) >= n1.dot(target) {
                        pair[0]
                    } else {
                        pair[1]
                    })
                };
                let other = |pair: [usize; 2], chosen: usize| -> usize {
                    if pair[0] == chosen { pair[1] } else { pair[0] }
                };
                let near = |idx: usize, target: Vec3| -> bool {
                    outward
                        .get(&idx)
                        .is_some_and(|n| (n.dot(target) - 1.0).abs() <= tol.angular)
                };
                let (Some(wa_a), Some(wb_b), Some(wa_s), Some(wb_s)) = (
                    pick(face_pairs[pa], frame.wall_a),
                    pick(face_pairs[pb], frame.wall_b),
                    pick(face_pairs[singleton_pos], frame.wall_a),
                    pick(face_pairs[singleton_pos], frame.wall_b),
                ) else {
                    continue;
                };
                let (cap_a, cap_b) = (other(face_pairs[pa], wa_a), other(face_pairs[pb], wb_b));
                if wa_s == wb_s
                    || !near(cap_a, frame.cap_outward)
                    || !near(cap_b, frame.cap_outward)
                    || wa_a != wa_s
                    || wb_b != wb_s
                {
                    continue;
                }
                torus_station_faces.insert(
                    vertex_index,
                    (
                        [edge_list[pa], edge_list[pb], edge_list[singleton_pos]],
                        [cap_a, wa_a, wb_b],
                    ),
                );
            }
            // Stations one radius out from the vertex along each incident
            // stripe (contact crossings): standard setback semantics.
            for edge_id in edge_list {
                torus_setbacks.insert((edge_id.index(), vertex_index), radius);
            }
        }

        // Two-stripe mixed corners: one concave and one convex stripe meet
        // over a 90-degree rectangular corner whose third edge stays sharp.
        // This is the notch above with its second convex stripe absent: the
        // same torus quarter closes the corner, and the station plane that
        // stripe would have started on carries a planar ledge back to `P`,
        // one radius up the sharp edge (see `ledge_corner` below).
        let mut ledge_corners: remus_math::det_hash::DetHashMap<usize, LedgeCorner> =
            remus_math::det_hash::DetHashMap::default();
        for (&vertex_index, incident_edges) in &vertex_fillet_edges {
            if incident_edges.len() != 2 || exact_corner_balls.contains_key(&vertex_index) {
                continue;
            }
            if let Some((torus, dirs, edge_list, faces, ledge)) = ledge_corner(
                topo,
                solid,
                vertex_index,
                incident_edges,
                &edge_to_faces,
                &vertex_faces,
                &planar_edge_sides,
                radius,
                tol,
            )? {
                torus_corners.insert(vertex_index, (torus, dirs, 2));
                torus_station_faces.insert(vertex_index, (edge_list, faces));
                for edge_id in incident_edges {
                    torus_setbacks.insert((edge_id.index(), vertex_index), radius);
                }
                ledge_corners.insert(vertex_index, ledge);
            }
        }

        // Foot corners: two concave stripes along a base under a post's
        // square, sharp, convex edge (see `foot_torus`). The stripes run to
        // the vertex and a horn torus about the sharp edge closes the
        // corner; anything outside the cell keeps the paths below.
        let mut foot_corners: HashMap<usize, super::foot_torus::FootCorner> = HashMap::default();
        for (&vertex_index, incident_edges) in &vertex_fillet_edges {
            if incident_edges.len() != 2
                || exact_corner_balls.contains_key(&vertex_index)
                || torus_corners.contains_key(&vertex_index)
            {
                continue;
            }
            if let Some(corner) = super::foot_torus::foot_corner(
                topo,
                solid,
                vertex_index,
                incident_edges,
                &edge_to_faces,
                &vertex_faces,
                &planar_edge_sides,
                radius,
                tol,
                mitered,
            )? {
                foot_corners.insert(vertex_index, corner);
            }
        }

        // Cap-tangency split points per torus vertex, computed now so
        // Phase 3 inserts them into cap polygons (emission reuses the same
        // source; both are pure and deterministic).
        let mut torus_qs: HashMap<usize, Vec<Point3>> = HashMap::default();
        for (&vi, (torus, dirs, singleton_pos)) in &torus_corners {
            torus_qs.insert(
                vi,
                tangency_qs(
                    topo,
                    solid,
                    &edge_to_faces,
                    &target_set,
                    torus,
                    dirs,
                    *singleton_pos,
                    tol,
                ),
            );
        }
        let all_qs: Vec<Point3> = torus_qs.values().flatten().copied().collect();
        // The cap-plane run each torus corner leaves in place of its vertex.
        let mut cap_chains: remus_math::det_hash::DetHashMap<usize, CapChain> =
            remus_math::det_hash::DetHashMap::default();
        for (&vi, (torus, _, _)) in &torus_corners {
            let Some(([pair_a, pair_b, _], _)) = torus_station_faces.get(&vi) else {
                continue;
            };
            let mut points = vec![torus.b1];
            points.extend(torus_qs.get(&vi).into_iter().flatten().copied());
            points.push(torus.b2);
            if let Some(ledge) = ledge_corners.get(&vi) {
                points.push(ledge.p);
            }
            let normal = torus.frame.cap_outward;
            cap_chains.insert(
                vi,
                CapChain {
                    normal,
                    d: dot_normal_point(normal, torus.b1),
                    pair_a: pair_a.index(),
                    pair_b: pair_b.index(),
                    points,
                },
            );
        }

        // A wholly planar N-way junction that did not qualify above must not
        // drift into the legacy normal-sum corner heuristic. That estimate is
        // only exact for an orthogonal, consistently oriented corner and can
        // otherwise return a plausible closed solid with the wrong material
        // side. Keep alternating sides and inconsistent plane systems typed.
        for (&vertex_index, incident_edges) in &vertex_fillet_edges {
            if incident_edges.len() < 3
                || exact_corner_balls.contains_key(&vertex_index)
                || torus_corners.contains_key(&vertex_index)
            {
                continue;
            }
            let wholly_planar = incident_edges.iter().all(|edge_id| {
                topo.edge(*edge_id).is_ok_and(|edge| {
                    matches!(edge.curve(), EdgeCurve::Line)
                        && edge_to_faces.get(&edge_id.index()).is_some_and(|faces| {
                            faces.len() == 2
                                && faces.iter().all(|face_id| {
                                    topo.face(*face_id)
                                        .is_ok_and(|face| face.effective_plane_normal().is_some())
                                })
                        })
                })
            });
            if wholly_planar {
                let vertex = incident_edges.iter().find_map(|edge_id| {
                    let edge = topo.edge(*edge_id).ok()?;
                    [edge.start(), edge.end()]
                        .into_iter()
                        .find(|candidate| candidate.index() == vertex_index)
                });
                if let Some(vertex) = vertex {
                    return Err(crate::OperationsError::Blend(
                        remus_blend::BlendError::UnsupportedVertexBlend {
                            vertex,
                            stripes: incident_edges.len(),
                        },
                    ));
                }
            }
        }

        // A lone planar stripe can terminate exactly on a transverse plane.
        // Its two support contacts generally reach that plane at different
        // axial parameters, making the end boundary an ellipse rather than a
        // circular section. Remember the unique transverse plane now; the
        // contact pre-pass and analytic boundary construction consume it.
        let mut planar_runout_planes: HashMap<(usize, usize), (Vec3, f64)> = vertex_fillet_edges
            .iter()
            .filter(|(_, incident)| incident.len() == 1)
            .filter_map(|(&vertex_index, incident)| {
                let edge_id = incident[0];
                planar_edge_sides.get(&edge_id.index())?;
                let adjacent = edge_to_faces.get(&edge_id.index())?;
                let candidates = vertex_faces.get(&vertex_index)?;
                let mut plane: Option<(Vec3, f64)> = None;
                for &face_id in candidates {
                    if adjacent.contains(&face_id) {
                        continue;
                    }
                    let FaceSurface::Plane { normal, d } = topo.face(face_id).ok()?.surface()
                    else {
                        return None;
                    };
                    let length = normal.length();
                    if length <= tol.linear {
                        return None;
                    }
                    let mut candidate = (*normal * (1.0 / length), *d / length);
                    if let Some((existing_normal, existing_d)) = plane {
                        if existing_normal.dot(candidate.0) < 0.0 {
                            candidate = (-candidate.0, -candidate.1);
                        }
                        if existing_normal.dot(candidate.0) < 1.0 - tol.angular
                            || (existing_d - candidate.1).abs() > tol.linear
                        {
                            return None;
                        }
                    } else {
                        plane = Some(candidate);
                    }
                }
                plane.map(|plane| ((edge_id.index(), vertex_index), plane))
            })
            .collect();

        // Two convex stripes over a reflex corner whose third edge stays sharp
        // run past the vertex to their shared mitre plane: the same oblique
        // runout, with no setback and no corner patch. Their contacts cross
        // that plane beyond the vertex, which an ordinary runout never does.
        let mut mitre_runouts: HashSet<(usize, usize)> = HashSet::default();
        for (&vertex_index, incident_edges) in &vertex_fillet_edges {
            if exact_corner_balls.contains_key(&vertex_index)
                || torus_corners.contains_key(&vertex_index)
            {
                continue;
            }
            // Consume the qualified foot before emitting contacts so that
            // no horn patch can survive in the mitered construction.
            let post_foot = mitered && foot_corners.remove(&vertex_index).is_some();
            let Some(plane) = mitre_corner(
                topo,
                vertex_index,
                incident_edges,
                &edge_to_faces,
                &vertex_faces,
                &planar_edge_sides,
                tol,
                post_foot,
            )?
            else {
                continue;
            };
            for edge_id in incident_edges {
                planar_runout_planes.insert((edge_id.index(), vertex_index), plane);
                mitre_runouts.insert((edge_id.index(), vertex_index));
            }
        }

        // Vertices that only split the boundary a cylinder wall shares with one
        // other face: the feet of the wall's seam standing on that boundary,
        // and the splits a union leaves along it.
        let wall_splits: HashSet<usize> = {
            let mut splits = HashSet::default();
            for &face_id in &shell_face_ids {
                let face = topo.face(face_id)?;
                if !matches!(face.surface(), FaceSurface::Cylinder(_)) {
                    continue;
                }
                for oe in topo.wire(face.outer_wire())?.edges() {
                    let edge = topo.edge(oe.edge())?;
                    for vertex in [edge.start(), edge.end()] {
                        let mut faces: Vec<usize> = vertex_faces
                            .get(&vertex.index())
                            .map(|faces| faces.iter().map(|face| face.index()).collect())
                            .unwrap_or_default();
                        faces.compact_sort_unstable();
                        faces.dedup();
                        if faces.len() == 2 {
                            splits.insert(vertex.index());
                        }
                    }
                }
            }
            splits
        };
        // Phase 2b: Validate that the fillet band fits within adjacent face geometry.
        // On each planar support face the band's contact line runs one setback
        // from the target edge: `radius · tan(θ/2)` between planes
        // (`blend_ops::fillet_contact_setback`). A stripe this rebuild could not
        // classify takes the cross-product fallback, which lays contacts one
        // radius out, so its setback is never taken below `radius` (the hole
        // guard, which runs before classification, keeps that floor always).
        // At each end of the edge
        // that line must land on the face's adjacent non-target edge, so the
        // adjacent edge has to reach farther from the target edge's line than the
        // setback: its perpendicular extent, not its length, bounds the band.
        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            let p_start = topo.vertex(edge.start())?.point();
            let p_end = topo.vertex(edge.end())?.point();
            let edge_dir = p_end - p_start;
            let edge_len_sq = edge_dir.dot(edge_dir);
            // A curved target edge has no single line for the setback to be
            // measured from; it keeps the legacy radius-against-length bound.
            let straight = matches!(edge.curve(), EdgeCurve::Line);

            let Some(face_list) = edge_to_faces.get(&edge_id.index()) else {
                continue;
            };
            let setback = if !straight {
                radius
            } else if planar_edge_sides.contains_key(&edge_id.index()) {
                // A classified two-plane stripe takes the exact section. At a
                // right angle that is exactly `radius`; tan(π/4) rounds a ulp
                // short, so snap it within the angular tolerance.
                let setback = crate::blend_ops::fillet_contact_setback(topo, face_list, radius)?;
                if (setback / radius - 1.0).abs() <= tol.angular {
                    radius
                } else {
                    setback
                }
            } else {
                crate::blend_ops::fillet_contact_setback(topo, face_list, radius)?.max(radius)
            };
            for &fid in face_list {
                let poly = match face_polygons.get(&fid.index()) {
                    Some(p) => p,
                    None => continue,
                };
                for (edge_pt, end_vertex) in [(p_start, edge.start()), (p_end, edge.end())] {
                    // (the reach the band needs, what the face offers) at the
                    // tightest adjacent edge sharing this vertex. `past_splits`
                    // reads an adjacent rim arc through the vertices that
                    // only split it (`wall_splits`).
                    let tightest_reach = |past_splits: bool| -> Option<(f64, f64)> {
                        let count = poly.positions.len();
                        let mut tightest: Option<(f64, f64)> = None;
                        for (i, pos) in poly.positions.iter().enumerate() {
                            let next_i = (i + 1) % count;
                            let next_pos = poly.positions[next_i];
                            // Skip the target edge itself
                            if target_set.contains(&poly.wire_edge_ids[i].index()) {
                                continue;
                            }
                            // Only check edges sharing the vertex
                            let (mut far_i, onward) = if (*pos - edge_pt).length() < tol.linear {
                                (next_i, true)
                            } else if (next_pos - edge_pt).length() < tol.linear {
                                (i, false)
                            } else {
                                continue;
                            };
                            for _ in 0..count {
                                if !past_splits
                                    || !wall_splits.contains(&poly.vertex_ids[far_i].index())
                                {
                                    break;
                                }
                                let (beyond, across) = if onward {
                                    ((far_i + 1) % count, far_i)
                                } else {
                                    ((far_i + count - 1) % count, (far_i + count - 1) % count)
                                };
                                if target_set.contains(&poly.wire_edge_ids[across].index()) {
                                    break;
                                }
                                far_i = beyond;
                            }
                            let far = poly.positions[far_i];
                            let offset = far - edge_pt;
                            let extent = if edge_len_sq > 0.0 {
                                (offset - edge_dir * (offset.dot(edge_dir) / edge_len_sq)).length()
                            } else {
                                offset.length()
                            };
                            // A collinear continuation runs alongside the contact
                            // line rather than across it; it keeps the legacy bound
                            // too.
                            let bound = if straight && extent > tol.linear {
                                (setback, extent)
                            } else {
                                (radius, offset.length())
                            };
                            if tightest.is_none_or(|(need, have)| bound.1 - bound.0 < have - need) {
                                tightest = Some(bound);
                            }
                        }
                        tightest
                    };
                    if let Some((need, have)) = tightest_reach(false)
                        && need >= have
                    {
                        let cliff = crate::OperationsError::Blend(
                            remus_blend::BlendError::CliffEncountered {
                                edge: edge_id,
                                face: fid,
                                requested_radius: radius,
                                margin_only: false,
                                // The setback scales with the radius.
                                available_radius: if need > 0.0 {
                                    radius * have / need
                                } else {
                                    0.0
                                },
                            },
                        );
                        // Only a stripe that turns out to end on that wall
                        // may reach past such a split; the refusal waits for the
                        // wall-runout verdict.
                        if tightest_reach(true).is_some_and(|(need, have)| need < have) {
                            wall_split_cliffs.push(((edge_id.index(), end_vertex.index()), cliff));
                        } else {
                            return Err(cliff);
                        }
                    }
                }
            }
        }

        // Phase 2c: Validate radius against adjacent face curvature (analytic surfaces).
        // The rolling ball rolls on the adjacent face; its radius must not meet or
        // exceed the minimum principal radius of curvature of that surface, or the
        // offset surface degenerates (e.g. a cylinder of radius R offset by R
        // collapses to a line, a sphere offset by its own radius collapses to a point).
        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            let p_start = topo.vertex(edge.start())?.point();
            let p_end = topo.vertex(edge.end())?.point();

            let Some(face_list) = edge_to_faces.get(&edge_id.index()) else {
                continue;
            };
            for &fid in face_list {
                let Some(surf) = face_surfaces.get(&fid.index()) else {
                    continue;
                };
                let min_curvature_r: f64 = match surf {
                    // Planar faces have infinite curvature radius — no constraint.
                    // NURBS curvature is not yet estimated analytically — skip.
                    FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => continue,
                    // Cylinder: principal curvature κ₁ = 1/R, κ₂ = 0 → min radius = R.
                    FaceSurface::Cylinder(s) => s.radius(),
                    // Sphere: κ₁ = κ₂ = 1/R → min radius = R.
                    FaceSurface::Sphere(s) => s.radius(),
                    // Torus: κ₁ = 1/r (minor cross-section, always present).
                    // On the inner equator, the major curvature = 1/(R−r), which
                    // can exceed 1/r for fat tori (R < 2r). Use the tighter bound.
                    FaceSurface::Torus(s) => {
                        let inner_r = s.major_radius() - s.minor_radius();
                        if inner_r > tol.linear {
                            s.minor_radius().min(inner_r)
                        } else {
                            s.minor_radius()
                        }
                    }
                    // Cone: circumferential κ₂ = tan(α)/v at slant distance v from apex,
                    // where α = half_angle from the radial plane.
                    // → min curvature radius = v_min * cos(α) / sin(α).
                    FaceSurface::Cone(s) => {
                        let (_, v0) = s.project_point(p_start);
                        let (_, v1) = s.project_point(p_end);
                        let v_min = v0.min(v1).abs().max(tol.linear);
                        let cos_a = s.half_angle().cos();
                        let sin_a = s.half_angle().sin();
                        if sin_a < tol.linear {
                            // Near-flat cone (half_angle ≈ 0): curvature radius → ∞, no constraint.
                            continue;
                        }
                        v_min * cos_a / sin_a
                    }
                };
                if radius >= min_curvature_r {
                    // One equality is exact rather than degenerate: a circular
                    // edge around a convex cylinder of the blend's own radius,
                    // where the offset collapses to the axis and the blend is a
                    // sphere. `blend_cross_sections` solves it in closed form.
                    let other = face_list.iter().copied().find(|f| f.index() != fid.index());
                    let is_sphere_cap = other.is_some_and(|other_fid| {
                        face_surfaces
                            .get(&other_fid.index())
                            .is_some_and(|other_surf| {
                                remus_blend::fillet_builder::equal_radius_cap(
                                    edge,
                                    other_surf,
                                    face_reversed
                                        .get(&other_fid.index())
                                        .copied()
                                        .unwrap_or(false),
                                    surf,
                                    face_reversed.get(&fid.index()).copied().unwrap_or(false),
                                    radius,
                                    tol,
                                )
                                .is_some()
                            })
                    });
                    if is_sphere_cap {
                        continue;
                    }
                    // A reversed cylinder (an earlier concave fillet's band) keeps
                    // its material outside: across a convex edge the ball rolls on
                    // that outside, its centre `R + r` from the axis, so the offset
                    // never collapses whatever the two radii.
                    if matches!(surf, FaceSurface::Cylinder(_))
                        && face_reversed.get(&fid.index()).copied().unwrap_or(false)
                        && let Some(other_fid) = other
                    {
                        let probe = radius
                            .min((p_end - p_start).length() * 0.1)
                            .max(tol.linear * 10.0);
                        if matches!(
                            crate::query::ConcavityProbe::new(topo, solid)
                                .concavity(edge_id, fid, other_fid, probe)?,
                            crate::query::EdgeConcavity::Convex
                        ) {
                            continue;
                        }
                    }
                    return Err(crate::OperationsError::InvalidInput {
                        reason: format!(
                            "fillet radius {radius:.6} meets or exceeds minimum surface \
                         curvature radius {min_curvature_r:.6} of adjacent face"
                        ),
                    });
                }
            }
        }

        // This legacy engine builds strips from distinct endpoint vertices.
        // A closed edge has no such endpoints, so construction can either
        // collapse a face or disconnect the result depending on rim orientation.
        // Run radius preflight first to retain its more specific diagnostics,
        // then refuse both construction cases so the dispatcher can use fillet_v2.
        for &edge_id in &filtered_edges {
            if topo.edge(edge_id)?.is_closed() {
                return Err(crate::OperationsError::InvalidInput {
                    reason: format!(
                        "fillet would produce a degenerate face: closed single-edge spine {edge_id:?} \
                         is not supported by the rolling-ball engine"
                    ),
                });
            }
        }

        // The other outward wall of a selected, convex, straight two-plane
        // stripe. Unknown and concave sides do not certify an inward trim.
        let convex_wall = |edge: EdgeId, support: usize| -> Option<Vec3> {
            if *planar_edge_sides.get(&edge.index())? >= 0.0 {
                return None;
            }
            let wall = edge_to_faces
                .get(&edge.index())?
                .iter()
                .find(|face| face.index() != support)?;
            face_polygons.get(&wall.index())?.normal.normalize().ok()
        };

        // Phase 2d: Detect adjacent fillet overlap on planar faces.
        // When two target edges share a vertex on a common planar face, the rolling
        // ball on each edge creates a contact setback along the other edge from that
        // vertex.  If the sum of setbacks from both vertices of a target edge equals
        // or exceeds the polygon edge length, the fillet strips would overlap.
        //
        // setback along edge E from vertex V (where adjacent edge B is also target):
        //   setback = R / tan(θ / 2)
        // where θ is the interior polygon angle at V between E and B.
        //
        // Only applies to planar adjacent faces (face_polygons).  Curved faces are
        // handled by Phase 2c (curvature bound).
        for &edge_id in &filtered_edges {
            let Some(poly_entries) = edge_to_poly_pos.get(&edge_id.index()) else {
                continue;
            };
            for &(face_key, i_e) in poly_entries {
                let poly = &face_polygons[&face_key];
                // Unit direction of polygon edge `k` leaving `at` towards `other`.
                // A curved edge leaves along its tangent, not its chord: an arc
                // continuing a line smoothly (an earlier band's end meeting its
                // neighbour) is no corner, and its chord would read as one.
                let leaving = |k: usize, at: Point3, other: Point3| -> Vec3 {
                    let chord = other - at;
                    let tangent = topo.edge(poly.wire_edge_ids[k]).ok().and_then(|edge| {
                        if matches!(edge.curve(), EdgeCurve::Line) {
                            return None;
                        }
                        let start = topo.vertex(edge.start()).ok()?.point();
                        let end = topo.vertex(edge.end()).ok()?.point();
                        let t = if (start - at).length() <= (end - at).length() {
                            0.0
                        } else {
                            1.0
                        };
                        let tangent = sample_edge_tangent(edge.curve(), start, end, t);
                        let tangent = if tangent.dot(chord) < 0.0 {
                            -tangent
                        } else {
                            tangent
                        };
                        tangent.normalize().ok()
                    });
                    tangent.unwrap_or_else(|| chord * (1.0 / chord.length()))
                };
                let n = poly.positions.len();
                let next_i = (i_e + 1) % n;
                let prev_i = (i_e + n - 1) % n;
                let next_next_i = (next_i + 1) % n;

                let e_vec = poly.positions[next_i] - poly.positions[i_e];
                let e_len = e_vec.length();
                if e_len < tol.linear {
                    continue;
                }

                // Across one *unselected* straight edge, Phase 2b only checks
                // each stripe separately. If the walls at its ends face
                // directly away from each other, each contact consumes one
                // radius along the span. Beyond equality the remaining edge
                // runs backwards, even though the shell can still close.
                // Inclined walls can have smaller setbacks or swallow a face.
                let span = poly.wire_edge_ids[next_i];
                let opposite = poly.wire_edge_ids[next_next_i];
                if !target_set.contains(&span.index())
                    && target_set.contains(&opposite.index())
                    && matches!(topo.edge(span)?.curve(), EdgeCurve::Line)
                    && let Some(left) = convex_wall(edge_id, face_key)
                    && let Some(right) = convex_wall(opposite, face_key)
                {
                    let across = poly.positions[next_next_i] - poly.positions[next_i];
                    let width = across.length();
                    let max_radius = 0.5 * width;
                    if radius > max_radius
                        && !tol.approx_eq(radius, max_radius)
                        && let Ok(axis) = across.normalize()
                        && (left + axis).length() <= tol.angular
                        && (right - axis).length() <= tol.angular
                        && poly.normal.dot(axis).abs() <= tol.angular
                    {
                        return Err(remus_blend::BlendError::RadiusTooLarge {
                            edge: edge_id,
                            max_radius,
                        }
                        .into());
                    }
                }

                // Where one ball touches every face at the corner, the stripe
                // stops at that ball's station whatever angles they meet at.
                // The polygon's angle alone reads the stripe beside it as if
                // its two faces were square.
                let station = |k: usize, along: Vec3| -> Option<f64> {
                    let vertex = poly.vertex_ids[k].index();
                    let three = vertex_fillet_edges.get(&vertex)?.len() >= 3;
                    let center = exact_corner_balls.get(&vertex).filter(|_| three)?;
                    Some((*center - poly.positions[k]).dot(along) / e_len)
                };

                // Setback from start vertex if the previous polygon edge is a target.
                let setback_start: f64 = 'start: {
                    if let Some(station) = station(i_e, e_vec) {
                        break 'start station;
                    }
                    let prev_target = target_set.contains(&poly.wire_edge_ids[prev_i].index());
                    if prev_target {
                        // Interior angle at start: between (E forward) and (prev backward from start).
                        let d_e = leaving(i_e, poly.positions[i_e], poly.positions[next_i]);
                        let d_prev_raw = poly.positions[prev_i] - poly.positions[i_e];
                        let prev_len = d_prev_raw.length();
                        if prev_len < tol.linear {
                            break 'start 0.0;
                        }
                        let d_prev = leaving(prev_i, poly.positions[i_e], poly.positions[prev_i]);
                        let cos_t = d_e.dot(d_prev).clamp(-1.0, 1.0);
                        let theta = cos_t.acos();
                        let half_tan = (theta / 2.0).tan();
                        if half_tan < tol.linear {
                            break 'start 0.0;
                        }
                        radius / half_tan
                    } else {
                        0.0
                    }
                };

                // Setback from end vertex if the next polygon edge is also a target.
                let setback_end: f64 = 'end: {
                    if let Some(station) = station(next_i, -e_vec) {
                        break 'end station;
                    }
                    let next_target = target_set.contains(&poly.wire_edge_ids[next_i].index());
                    if next_target {
                        // Interior angle at end: between (E backward from end) and (next forward).
                        let d_next_raw = poly.positions[next_next_i] - poly.positions[next_i];
                        let next_len = d_next_raw.length();
                        if next_len < tol.linear {
                            break 'end 0.0;
                        }
                        let d_e_bwd_n = leaving(i_e, poly.positions[next_i], poly.positions[i_e]);
                        let d_next_n =
                            leaving(next_i, poly.positions[next_i], poly.positions[next_next_i]);
                        let cos_t = d_e_bwd_n.dot(d_next_n).clamp(-1.0, 1.0);
                        let theta = cos_t.acos();
                        let half_tan = (theta / 2.0).tan();
                        if half_tan < tol.linear {
                            break 'end 0.0;
                        }
                        radius / half_tan
                    } else {
                        0.0
                    }
                };

                // Only reject when setbacks come from BOTH ends (one non-target end is
                // already bounded by Phase 2b; two target-edge ends need this check).
                if setback_start > 0.0 && setback_end > 0.0 {
                    let total = setback_start + setback_end;
                    if total >= e_len {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: format!(
                                "adjacent fillet strips overlap: combined setback \
                             ({setback_start:.6} + {setback_end:.6} = {total:.6}) \
                             equals or exceeds edge length {e_len:.6}"
                            ),
                        });
                    }
                }
            }
        }

        // Phase 2d-b: Overlap detection for non-planar adjacent faces.
        // For non-planar faces (cylinder, cone, sphere, torus, NURBS) there is no
        // polygon data.  Instead of interior polygon angles we use edge tangent
        // angles at shared vertices to compute setback distances.
        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            let start_vid = edge.start();
            let end_vid = edge.end();
            let p_start = topo.vertex(start_vid)?.point();
            let p_end = topo.vertex(end_vid)?.point();
            let edge_len = (p_end - p_start).length();
            if edge_len < tol.linear {
                continue;
            }

            let Some(face_list) = edge_to_faces.get(&edge_id.index()) else {
                continue;
            };

            for &fid in face_list {
                // Skip planar faces (already handled by Phase 2d).
                if face_polygons.contains_key(&fid.index()) {
                    continue;
                }

                // For this non-planar face, find other target edges sharing vertices
                // with the current edge.
                let face = topo.face(fid)?;
                let wire = topo.wire(face.outer_wire())?;
                let edge_curve = edge.curve().clone();

                let mut setback_start = 0.0_f64;
                let mut setback_end = 0.0_f64;

                for oe in wire.edges() {
                    let adj_eid = oe.edge();
                    if adj_eid.index() == edge_id.index() {
                        continue; // skip self
                    }
                    if !target_set.contains(&adj_eid.index()) {
                        continue; // only check other target edges
                    }

                    let adj_edge = topo.edge(adj_eid)?;
                    let adj_start_vid = adj_edge.start();
                    let adj_end_vid = adj_edge.end();
                    let adj_start = topo.vertex(adj_start_vid)?.point();
                    let adj_end = topo.vertex(adj_end_vid)?.point();
                    let adj_curve = adj_edge.curve().clone();

                    // Check if adjacent edge shares start vertex of current edge.
                    let shares_start = adj_start_vid == start_vid || adj_end_vid == start_vid;
                    if shares_start {
                        let t1 = sample_edge_tangent(&edge_curve, p_start, p_end, 0.0);
                        let adj_t = if adj_start_vid == start_vid {
                            sample_edge_tangent(&adj_curve, adj_start, adj_end, 0.0)
                        } else {
                            sample_edge_tangent(&adj_curve, adj_start, adj_end, 1.0)
                        };
                        if let (Ok(t1n), Ok(t2n)) = (t1.normalize(), adj_t.normalize()) {
                            let cos_t = t1n.dot(t2n).clamp(-1.0, 1.0);
                            let theta = cos_t.acos();
                            let half_tan = (theta / 2.0).tan();
                            if half_tan > tol.linear {
                                setback_start = setback_start.max(radius / half_tan);
                            }
                        }
                    }

                    // Check if adjacent edge shares end vertex of current edge.
                    let shares_end = adj_start_vid == end_vid || adj_end_vid == end_vid;
                    if shares_end {
                        let t1 = sample_edge_tangent(&edge_curve, p_start, p_end, 1.0);
                        let adj_t = if adj_start_vid == end_vid {
                            sample_edge_tangent(&adj_curve, adj_start, adj_end, 0.0)
                        } else {
                            sample_edge_tangent(&adj_curve, adj_start, adj_end, 1.0)
                        };
                        if let (Ok(t1n), Ok(t2n)) = (t1.normalize(), adj_t.normalize()) {
                            let cos_t = t1n.dot(t2n).clamp(-1.0, 1.0);
                            let theta = cos_t.acos();
                            let half_tan = (theta / 2.0).tan();
                            if half_tan > tol.linear {
                                setback_end = setback_end.max(radius / half_tan);
                            }
                        }
                    }
                }

                if setback_start > 0.0 && setback_end > 0.0 {
                    let total = setback_start + setback_end;
                    if total >= edge_len {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: format!(
                                "adjacent fillet strips overlap on curved face: combined setback \
                             ({setback_start:.6} + {setback_end:.6} = {total:.6}) \
                             equals or exceeds edge length {edge_len:.6}"
                            ),
                        });
                    }
                }
            }
        }

        // G1 chain detection — moved before the contact pre-pass so that G1
        // junction vertices are known when computing canonical contacts.
        // Detect chains of consecutive fillet edges that share a vertex.
        // When two fillet strips meet at a vertex on the same pair of faces,
        // or on face pairs that are tangent there (a box edge running onto
        // the arc of an earlier fillet's band), they should share contact
        // points for G1 tangent continuity rather than get a corner patch.
        let mut vertex_fillet_adjacency: HashMap<usize, Vec<(EdgeId, usize, usize)>> =
            HashMap::default();
        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            if let Some(faces) = edge_to_faces.get(&edge_id.index())
                && faces.len() >= 2
            {
                let f1 = faces[0].index();
                let f2 = faces[1].index();
                let (fa, fb) = if f1 < f2 { (f1, f2) } else { (f2, f1) };
                vertex_fillet_adjacency
                    .entry(edge.start().index())
                    .or_default()
                    .push((edge_id, fa, fb));
                vertex_fillet_adjacency
                    .entry(edge.end().index())
                    .or_default()
                    .push((edge_id, fa, fb));
            }
        }
        let away_tangent =
            |edge_id: EdgeId, vi: usize| -> Result<Option<Vec3>, crate::OperationsError> {
                let edge = topo.edge(edge_id)?;
                let p_start = topo.vertex(edge.start())?.point();
                let p_end = topo.vertex(edge.end())?.point();
                let t = if edge.start().index() == vi {
                    sample_edge_tangent(edge.curve(), p_start, p_end, 0.0)
                } else {
                    -sample_edge_tangent(edge.curve(), p_start, p_end, 1.0)
                };
                Ok(t.normalize().ok())
            };
        let mut g1_chain_vertices: HashSet<usize> = HashSet::default();
        for (vi, adj) in &vertex_fillet_adjacency {
            if adj.len() != 2 {
                continue;
            }
            let same_faces = adj[0].1 == adj[1].1 && adj[0].2 == adj[1].2;
            let tangent_junction =
                match (away_tangent(adj[0].0, *vi)?, away_tangent(adj[1].0, *vi)?) {
                    (Some(a), Some(b)) => a.dot(b) < -0.985,
                    _ => false,
                };
            if same_faces || tangent_junction {
                g1_chain_vertices.insert(*vi);
            }
        }

        // Setback map: at a junction vertex where this edge meets ANOTHER filleted
        // edge sharing one of its adjacent faces, the blend strip must stop short
        // of the vertex by setback = radius / tan(θ/2), where θ is the angle (via
        // edge tangents at the vertex) between the two filleted edges.  This leaves
        // a corner gap that the spherical-triangle patch (Phase 5b) fills, rather
        // than letting full-length strips interpenetrate and over-remove material.
        //
        // Key: (edge_index, vertex_index) → setback distance along the edge.
        let mut setback_map: HashMap<(usize, usize), f64> = {
            let mut map = HashMap::default();
            for &edge_id in &filtered_edges {
                let edge = topo.edge(edge_id)?;
                let start_vid = edge.start();
                let end_vid = edge.end();
                let p_start = topo.vertex(start_vid)?.point();
                let p_end = topo.vertex(end_vid)?.point();
                let curve = edge.curve().clone();

                for &(vid, t_self) in &[(start_vid, 0.0_f64), (end_vid, 1.0_f64)] {
                    let Some(neighbors) = vertex_fillet_edges.get(&vid.index()) else {
                        continue;
                    };
                    let t_away = sample_edge_tangent(&curve, p_start, p_end, t_self);
                    let t_away = if t_self > 0.5 { -t_away } else { t_away };
                    let Ok(t_self_n) = t_away.normalize() else {
                        continue;
                    };

                    let mut max_setback = 0.0_f64;
                    for &nb in neighbors {
                        if nb.index() == edge_id.index() {
                            continue;
                        }
                        let nb_edge = topo.edge(nb)?;
                        let nb_start = nb_edge.start();
                        let nb_end = nb_edge.end();
                        let nbp_start = topo.vertex(nb_start)?.point();
                        let nbp_end = topo.vertex(nb_end)?.point();
                        let nb_curve = nb_edge.curve().clone();
                        let t_nb_param = if nb_start.index() == vid.index() {
                            0.0
                        } else {
                            1.0
                        };
                        let t_nb_raw =
                            sample_edge_tangent(&nb_curve, nbp_start, nbp_end, t_nb_param);
                        let t_nb_raw = if t_nb_param > 0.5 {
                            -t_nb_raw
                        } else {
                            t_nb_raw
                        };
                        let Ok(t_nb_n) = t_nb_raw.normalize() else {
                            continue;
                        };

                        let cos_t = t_self_n.dot(t_nb_n).clamp(-1.0, 1.0);
                        let theta = cos_t.acos();
                        let half_tan = (theta / 2.0).tan();
                        if half_tan > tol.linear {
                            max_setback = max_setback.max(radius / half_tan);
                        }
                    }

                    if max_setback > tol.linear {
                        map.insert((edge_id.index(), vid.index()), max_setback);
                    }
                }
            }
            map
        };

        // Replace angle heuristics at qualified N-way corners with the exact
        // common-ball station. This is identical to R at an orthogonal box
        // corner and differs materially at an oblique pyramid apex.
        //
        // Where a face's angle at the vertex is obtuse enough, the ball's
        // centre projects onto an edge at or behind the vertex: that stripe's
        // centreline meets the ball past the edge's end, and its end section
        // lies outside the edge's span (a skewed parallelepiped). At a fully
        // rounded vertex, every edge of its fan selected, every face there is
        // trimmed between two stripe contacts, so the stripe runs on along its
        // straight edge to that station and all stripes end on the ball's
        // tangency points. Elsewhere such a station keeps the angle estimate.
        let mut full_ball_corners = HashSet::default();
        for (&vertex_index, &center) in &exact_corner_balls {
            let Some(incident_edges) = vertex_fillet_edges.get(&vertex_index) else {
                continue;
            };
            let fully_rounded = {
                let mut faces: Vec<usize> = vertex_faces
                    .get(&vertex_index)
                    .map_or(&[][..], Vec::as_slice)
                    .iter()
                    .map(|face| face.index())
                    .collect();
                faces.compact_sort_by_key(|face| *face);
                faces.dedup();
                let mut edges: Vec<usize> = incident_edges.iter().map(|e| e.index()).collect();
                edges.compact_sort_by_key(|edge| *edge);
                edges.dedup();
                // A closed fan of k faces has k edges.
                faces.len() >= 3 && faces.len() == edges.len()
            };
            if fully_rounded {
                full_ball_corners.insert(vertex_index);
            }
            for &edge_id in incident_edges {
                let edge = topo.edge(edge_id)?;
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                let (vertex, away) = if edge.start().index() == vertex_index {
                    (start, end - start)
                } else {
                    (end, start - end)
                };
                let Ok(away) = away.normalize() else {
                    continue;
                };
                let setback = (center - vertex).dot(away);
                if setback > tol.linear || fully_rounded {
                    setback_map.insert((edge_id.index(), vertex_index), setback);
                }
            }
        }

        // Mixed-notch torus stations: one radius out from the vertex along
        // each incident stripe (contact crossings). These agree with the
        // angle-heuristic setbacks above at rectangular junctions and pin
        // the exact station planes the torus seams consume.
        for ((edge_index, vertex_index), setback) in &torus_setbacks {
            let entry = setback_map
                .entry((*edge_index, *vertex_index))
                .or_insert(0.0);
            if *setback > *entry {
                *entry = *setback;
            }
        }
        // A mitred stripe runs to its vertex and on to the mitre plane.
        for key in &mitre_runouts {
            setback_map.remove(key);
        }
        // A foot corner's stripes run all the way to its vertex.
        for (&vertex_index, corner) in &foot_corners {
            for edge_id in corner.edges {
                setback_map.remove(&(edge_id.index(), vertex_index));
            }
        }

        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let edge_len = (end - start).length();
            let start_setback = setback_map
                .get(&(edge_id.index(), edge.start().index()))
                .copied()
                .unwrap_or(0.0);
            let end_setback = setback_map
                .get(&(edge_id.index(), edge.end().index()))
                .copied()
                .unwrap_or(0.0);
            if start_setback + end_setback >= edge_len - tol.linear {
                return Err(crate::OperationsError::InvalidInput {
                    reason: format!(
                        "adjacent fillet strips overlap: exact corner setbacks \
                         ({start_setback:.6} + {end_setback:.6}) reach edge length {edge_len:.6}"
                    ),
                });
            }
        }

        // The inset contacts still need room for both setbacks (checked
        // above), but the wall contacts run all the way to the vertex.
        // On a complete rectangular concave loop the fillet is the union
        // of the four runs. At each height the nearer wall determines the
        // boundary, so adjacent cylinders meet on their bisector, from
        // the sharp wall edge to the inset floor corner. A ball octant
        // and ledge here would fill material outside both runs.
        // The default needs all four corners on one rectangular floor.
        // Opt-in mitres qualify per endpoint, including on open chains.
        let mut floor_mitres: HashSet<usize> = HashSet::default();
        for (floor, corners) in inset_corners {
            let face = topo.face(floor)?;
            if !mitered
                && (corners.len() != 4
                    || !face.inner_wires().is_empty()
                    || topo.wire(face.outer_wire())?.edges().len() != 4)
            {
                continue;
            }
            for (vertex, plane) in corners {
                for edge in &vertex_fillet_edges[&vertex] {
                    let key = (edge.index(), vertex);
                    planar_runout_planes.insert(key, plane);
                    if mitered {
                        mitre_runouts.insert(key);
                    } else {
                        floor_mitres.insert(edge.index());
                    }
                    setback_map.remove(&key);
                }
            }
        }

        if mitered {
            for &vertex in &corner_order {
                if vertex_fillet_edges[&vertex]
                    .iter()
                    .any(|edge| !planar_runout_planes.contains_key(&(edge.index(), vertex)))
                {
                    return Err(crate::OperationsError::Unsupported {
                        operation: "fillet",
                        reason: "no exact bisector for the selected corner".into(),
                    });
                }
            }
        }

        // Oblique arc stripes: a curved edge between a plane and a cylinder
        // that crosses it at a lean, running from one of the cylinder's
        // tangent flanks to the other (an earlier round's end on a drafted
        // body). Its sections are solved in closed form over the band's
        // whole angle between its seams, and each neighbouring wall stripe
        // ends on its first or last section: the ball changes supports where
        // its contact reaches the seam, not at the chain's vertex.
        //
        // Per edge: the sections in the edge's own face order and direction.
        let mut oblique_arcs: HashMap<usize, Vec<remus_blend::fillet_builder::BlendCrossSection>> =
            HashMap::default();
        // Per (wall edge, vertex): the wall stripe's station there, as a
        // fraction of the edge, which may lie past either end.
        let mut handover_fractions: HashMap<(usize, usize), f64> = HashMap::default();
        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            if matches!(edge.curve(), EdgeCurve::Line) || edge.start() == edge.end() {
                continue;
            }
            let Some(&[f1, f2]) = edge_to_faces.get(&edge_id.index()).map(Vec::as_slice) else {
                continue;
            };
            let (Some(s1), Some(s2)) = (
                face_surfaces.get(&f1.index()),
                face_surfaces.get(&f2.index()),
            ) else {
                continue;
            };
            let (plane_face, plane, band_face, band, plane_first) =
                if let (FaceSurface::Plane { normal, d }, FaceSurface::Cylinder(band)) = (s1, s2) {
                    (f1, (*normal, *d), f2, band, true)
                } else if let (FaceSurface::Cylinder(band), FaceSurface::Plane { normal, d }) =
                    (s1, s2)
                {
                    (f2, (*normal, *d), f1, band, false)
                } else {
                    continue;
                };
            // Square to the plane, the band's end is a circle and the stripe
            // an exact torus or sphere.
            if band.axis().cross(plane.0).length() <= tol.angular.max(1e-9) {
                continue;
            }
            let band_outward_radial = !face_reversed
                .get(&band_face.index())
                .copied()
                .unwrap_or(false);
            let side = if concave_curved_edges.contains(&edge_id.index()) {
                1.0
            } else {
                -1.0
            };
            // The wall stripe the chain continues on at each end: a straight
            // two-plane stripe of the same side, between this plane and a
            // wall tangent to the band along the ruling through the vertex.
            let flank =
                |vertex: VertexId| -> Result<Option<(EdgeId, Vec3)>, crate::OperationsError> {
                    if !g1_chain_vertices.contains(&vertex.index()) {
                        return Ok(None);
                    }
                    let Some(&(wall_edge, _, _)) = vertex_fillet_adjacency
                        .get(&vertex.index())
                        .and_then(|adjacent| {
                            adjacent.iter().find(|(other, _, _)| *other != edge_id)
                        })
                    else {
                        return Ok(None);
                    };
                    if planar_edge_sides
                        .get(&wall_edge.index())
                        .is_none_or(|wall_side| (*wall_side - side).abs() > tol.angular)
                    {
                        return Ok(None);
                    }
                    let Some(&[w1, w2]) = edge_to_faces.get(&wall_edge.index()).map(Vec::as_slice)
                    else {
                        return Ok(None);
                    };
                    let wall = if w1 == plane_face {
                        w2
                    } else if w2 == plane_face {
                        w1
                    } else {
                        return Ok(None);
                    };
                    let Some(FaceSurface::Plane { normal, .. }) = face_surfaces.get(&wall.index())
                    else {
                        return Ok(None);
                    };
                    let Ok(normal) = normal.normalize() else {
                        return Ok(None);
                    };
                    // Tangent along the ruling through the vertex: the band's
                    // face normal there is the wall's.
                    let offset = topo.vertex(vertex)?.point() - band.origin();
                    let radial = offset - band.axis() * offset.dot(band.axis());
                    let band_normal = if band_outward_radial { radial } else { -radial };
                    let eps = (band.radius() * 1e-9).max(tol.linear);
                    if (band_normal - normal * band.radius()).length() > eps {
                        return Ok(None);
                    }
                    Ok(Some((wall_edge, normal)))
                };
            let (Some((wall_start, flank_start)), Some((wall_end, flank_end))) =
                (flank(edge.start())?, flank(edge.end())?)
            else {
                continue;
            };
            let Some(sections) = crate::fillet::oblique_arc::sections(
                plane,
                band,
                band_outward_radial,
                side,
                radius,
                flank_start,
                flank_end,
                OBLIQUE_ARC_STATIONS,
                tol,
            ) else {
                continue;
            };
            // Each wall stripe's station at the shared vertex is the foot of
            // the handover centre on its edge.
            let mut stations = Vec::with_capacity(2);
            for (wall_edge, vertex, section) in [
                (wall_start, edge.start(), sections.first()),
                (wall_end, edge.end(), sections.last()),
            ] {
                let Some(section) = section else { continue };
                let wall = topo.edge(wall_edge)?;
                let from = topo.vertex(wall.start())?.point();
                let delta = topo.vertex(wall.end())?.point() - from;
                let length_sq = delta.dot(delta);
                if length_sq <= tol.linear * tol.linear {
                    continue;
                }
                let fraction = (section.centre - from).dot(delta) / length_sq;
                // The wall stripe must keep some length of its own.
                let inside = if wall.start() == vertex {
                    fraction < 0.5
                } else {
                    fraction > 0.5
                };
                if inside {
                    stations.push(((wall_edge.index(), vertex.index()), fraction));
                }
            }
            if stations.len() != 2 {
                continue;
            }
            handover_fractions.extend(stations);
            oblique_arcs.insert(
                edge_id.index(),
                sections
                    .iter()
                    .map(|section| {
                        let (contact1, contact2) = if plane_first {
                            (section.plane, section.band)
                        } else {
                            (section.band, section.plane)
                        };
                        // The arc's middle control point is where its end
                        // tangents cross: along the bisector, 1 / cos² of the
                        // half angle times as far as the chord's midpoint.
                        let mid = Point3::new(
                            (contact1.x() + contact2.x()) * 0.5,
                            (contact1.y() + contact2.y()) * 0.5,
                            (contact1.z() + contact2.z()) * 0.5,
                        );
                        let weight = ((mid - section.centre).length() / radius).clamp(0.0, 1.0);
                        let apex = if weight > 1e-9 {
                            section.centre + (mid - section.centre) * (1.0 / (weight * weight))
                        } else {
                            mid
                        };
                        remus_blend::fillet_builder::BlendCrossSection {
                            contact1,
                            apex,
                            contact2,
                            weight,
                        }
                    })
                    .collect(),
            );
        }
        // A stripe's sampled interval on its edge: its setbacks as fractions
        // of the edge (for a curved edge the strip is still sampled in
        // normalised t, an approximation adequate for the gap), or the
        // handover station where it meets an oblique arc.
        let stripe_span = |edge_id: EdgeId,
                           start: VertexId,
                           end: VertexId,
                           edge_len: f64,
                           setback_map: &HashMap<(usize, usize), f64>|
         -> (f64, f64) {
            let fraction = |vertex: VertexId| {
                if edge_len <= tol.linear {
                    return 0.0;
                }
                let setback = setback_map
                    .get(&(edge_id.index(), vertex.index()))
                    .copied()
                    .unwrap_or(0.0);
                let fraction = setback / edge_len;
                // The overlap check already compared the two signed stations.
                // Clipping a fully rounded end to either the vertex or the
                // midpoint would pull the stripe off its corner ball.
                if full_ball_corners.contains(&vertex.index()) {
                    fraction
                } else {
                    fraction.clamp(0.0, 0.49)
                }
            };
            (
                handover_fractions
                    .get(&(edge_id.index(), start.index()))
                    .copied()
                    .unwrap_or_else(|| fraction(start)),
                handover_fractions
                    .get(&(edge_id.index(), end.index()))
                    .copied()
                    .unwrap_or_else(|| 1.0 - fraction(end)),
            )
        };

        // Station fractions Phase 4 samples for an edge: `n_v` points evenly spaced
        // across the (possibly setback-trimmed) interval `[t_lo, t_hi]`. Shared by
        // the contact cache below, the contact-map pre-pass, and Phase 4 so all
        // three see identical positions.
        let station_fractions = |edge_id: EdgeId, n_v: usize| -> Vec<f64> {
            let edge = match topo.edge(edge_id) {
                Ok(e) => e,
                Err(_) => return Vec::new(),
            };
            let (Ok(a), Ok(b)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                return Vec::new();
            };
            let edge_len = (b.point() - a.point()).length();
            let (t_lo, t_hi) =
                stripe_span(edge_id, edge.start(), edge.end(), edge_len, &setback_map);
            (0..n_v)
                .map(|s| {
                    #[allow(clippy::cast_precision_loss)]
                    let frac = s as f64 / (n_v - 1).max(1) as f64;
                    t_lo + (t_hi - t_lo) * frac
                })
                .collect()
        };

        // Curved-neighbour contact cache. For an edge with a non-planar neighbour,
        // the planar cross-product offset (`contact = p + dir·r`) lands off the
        // curved surface, so the trimmed face and the blend strip disagree and the
        // shell is not watertight. Instead solve the true rolling-ball contacts via
        // the walking engine once per edge and reuse them in both the contact-map
        // pre-pass and Phase 4. Edges where the walker can't converge (e.g. a
        // tangent/G1 edge between a fillet face and its neighbour) are left
        // uncached and fall through to the planar path / are skipped.
        let blend_section_cache: HashMap<
            usize,
            Vec<remus_blend::fillet_builder::BlendCrossSection>,
        > = {
            let mut cache = HashMap::default();
            for &edge_id in &filtered_edges {
                let Ok(edge) = topo.edge(edge_id) else {
                    continue;
                };
                let edge_curve = edge.curve().clone();
                let Some(face_list) = edge_to_faces.get(&edge_id.index()) else {
                    continue;
                };
                if face_list.len() < 2 {
                    continue;
                }
                let (f1, f2) = (face_list[0], face_list[1]);
                let (Some(s1), Some(s2)) = (
                    face_surfaces.get(&f1.index()),
                    face_surfaces.get(&f2.index()),
                ) else {
                    continue;
                };
                let both_planar = matches!(s1, FaceSurface::Plane { .. })
                    && matches!(s2, FaceSurface::Plane { .. });
                if both_planar {
                    continue; // exact planar path handles these
                }
                if let Some(sections) = oblique_arcs.get(&edge_id.index()) {
                    cache.insert(edge_id.index(), sections.clone());
                    continue;
                }
                let n_v = edge_v_samples(&edge_curve).max(7);
                let fractions = station_fractions(edge_id, n_v);
                if fractions.len() != n_v {
                    continue;
                }
                let r1 = face_reversed.get(&f1.index()).copied().unwrap_or(false);
                let r2 = face_reversed.get(&f2.index()).copied().unwrap_or(false);
                if let Ok(sections) = remus_blend::fillet_builder::blend_cross_sections_on_side(
                    topo,
                    edge_id,
                    s1,
                    r1,
                    s2,
                    r2,
                    radius,
                    &fractions,
                    concave_curved_edges.contains(&edge_id.index()),
                ) {
                    cache.insert(edge_id.index(), sections);
                }
            }
            cache
        };

        // Pre-pass: precompute fillet strip endpoint contacts using Phase 4's
        // cross-product method.  Phase 3's face trimming will look up these exact
        // values instead of recomputing them from polygon neighbour directions.
        // This ensures both phases produce bitwise-identical positions, preventing
        // duplicate vertices (and thus boundary edges) in assemble_solid_mixed.
        //
        // The contact is sampled at the setback STATION (not the raw vertex), so
        // the trimmed flat-face corner coincides with the setback-trimmed strip end
        // and the spherical-triangle corner-patch boundary.
        //
        // Key: (vertex_index, edge_index, face_index) → contact Point3
        let mut fillet_contact_map: HashMap<(usize, usize, usize), Point3> = {
            let mut map = HashMap::default();
            // For G1 junctions: keep the first edge's contacts (entry().or_insert).
            for &edge_id in &filtered_edges {
                let edge = topo.edge(edge_id)?;
                let p_start = topo.vertex(edge.start())?.point();
                let p_end = topo.vertex(edge.end())?.point();
                let edge_len = (p_end - p_start).length();

                let Some(face_list) = edge_to_faces.get(&edge_id.index()) else {
                    continue;
                };
                if face_list.len() < 2 {
                    continue;
                }
                let f1 = face_list[0];
                let f2 = face_list[1];

                // Curved-neighbour edges: use the walker contacts (strip endpoints
                // are the first/last cached cross-sections, sampled at t_lo / t_hi)
                // so the trimmed face corners coincide with the blend strip ends.
                if let Some(sections) = blend_section_cache.get(&edge_id.index()) {
                    for (sec, vid) in [
                        (sections.first(), edge.start()),
                        (sections.last(), edge.end()),
                    ] {
                        let Some(sec) = sec else { continue };
                        if g1_chain_vertices.contains(&vid.index()) {
                            map.entry((vid.index(), edge_id.index(), f1.index()))
                                .or_insert(sec.contact1);
                            map.entry((vid.index(), edge_id.index(), f2.index()))
                                .or_insert(sec.contact2);
                        } else {
                            map.insert((vid.index(), edge_id.index(), f1.index()), sec.contact1);
                            map.insert((vid.index(), edge_id.index(), f2.index()), sec.contact2);
                        }
                    }
                    continue;
                }

                let (Some(surf1), Some(surf2)) = (
                    face_surfaces.get(&f1.index()),
                    face_surfaces.get(&f2.index()),
                ) else {
                    continue;
                };

                let edge_curve = edge.curve().clone();
                let edge_tan_start = sample_edge_tangent(&edge_curve, p_start, p_end, 0.0);
                if edge_tan_start.length() < tol.linear {
                    continue;
                }

                // Compute contacts at the setback stations near start and end.
                let (t_lo, t_hi) =
                    stripe_span(edge_id, edge.start(), edge.end(), edge_len, &setback_map);
                for &(t, vid) in &[(t_lo, edge.start()), (t_hi, edge.end())] {
                    let p = sample_edge_point(&edge_curve, p_start, p_end, t);
                    let tan = sample_edge_tangent(&edge_curve, p_start, p_end, t);
                    let local_dir = match tan.normalize() {
                        Ok(d) => d,
                        Err(_) => continue,
                    };

                    let ln1 = match face_surface_normal_at(surf1, p) {
                        Some(n) => n,
                        None => continue,
                    };
                    let ln2 = match face_surface_normal_at(surf2, p) {
                        Some(n) => n,
                        None => continue,
                    };

                    let exact_planar = planar_edge_sides.get(&edge_id.index()).and_then(|&side| {
                        let normal1 = topo.face(f1).ok()?.effective_plane_normal()?;
                        let normal2 = topo.face(f2).ok()?.effective_plane_normal()?;
                        planar_rolling_ball_section(p, normal1, normal2, side, radius, tol)
                    });
                    let (mut contact1, mut contact2) =
                        if let Some((_, contact1, contact2)) = exact_planar {
                            (contact1, contact2)
                        } else {
                            // Curved or unqualified planar fallback — same sign
                            // convention as Phase 4.
                            let c1 = local_dir.cross(ln1);
                            let c2 = local_dir.cross(ln2);
                            let ld1 = if c1.dot(ln2) < 0.0 { c1 } else { -c1 };
                            let ld2 = if c2.dot(ln1) < 0.0 { c2 } else { -c2 };
                            let ld1 = ld1.normalize().unwrap_or(c1);
                            let ld2 = ld2.normalize().unwrap_or(c2);
                            (p + ld1 * radius, p + ld2 * radius)
                        };
                    if let Some(&plane) = planar_runout_planes.get(&(edge_id.index(), vid.index()))
                    {
                        let mitre = floor_mitres.contains(&edge_id.index())
                            || mitre_runouts.contains(&(edge_id.index(), vid.index()));
                        // On a bevel one rail can already lie on the end plane.
                        // Subtracting world plane offsets may put that station
                        // just outside [0,1] and discard both contacts. Test the
                        // zero advance locally at the end vertex in that case.
                        let project = |contact: Point3| {
                            let hit = intersect_contact_line_with_plane(
                                contact,
                                p_end - p_start,
                                plane,
                                tol,
                            )?;
                            if !mitre
                                && !(0.0..=1.0).contains(&(t + hit.1))
                                && (t == 0.0 || t.to_bits() == 1.0_f64.to_bits())
                                && plane.0.dot(contact - p).abs()
                                    <= tol.angular * (contact - p).length()
                                && (hit.0 - contact).length() <= tol.linear
                            {
                                return Some((contact, 0.0));
                            }
                            Some(hit)
                        };
                        if let (Some((runout1, delta1)), Some((runout2, delta2))) =
                            (project(contact1), project(contact2))
                            && (mitre
                                || ((0.0..=1.0).contains(&(t + delta1))
                                    && (0.0..=1.0).contains(&(t + delta2))))
                        {
                            contact1 = runout1;
                            contact2 = runout2;
                        }
                    }

                    // At G1 junctions, keep the first edge's contacts.
                    if g1_chain_vertices.contains(&vid.index()) {
                        map.entry((vid.index(), edge_id.index(), f1.index()))
                            .or_insert(contact1);
                        map.entry((vid.index(), edge_id.index(), f2.index()))
                            .or_insert(contact2);
                    } else {
                        map.insert((vid.index(), edge_id.index(), f1.index()), contact1);
                        map.insert((vid.index(), edge_id.index(), f2.index()), contact2);
                    }
                }
            }
            map
        };
        log::debug!("fillet contact map: {} entries", fillet_contact_map.len());

        // Exact torus stations overwrite the section-computed contacts: every
        // consumer (support trims, stripe ends, cap tangency) must share
        // bitwise-identical stations, or assembly mints duplicate edges that
        // no tolerance can merge. Entries absent here keep today's values;
        // validation arbitrates either way.
        for (&vi, (torus, _, _)) in &torus_corners {
            let Some((edges, faces)) = torus_station_faces.get(&vi) else {
                continue;
            };
            let ([ea, eb, es], [cap, wa, wb]) = (*edges, *faces);
            for ((ei, fi), pt) in [
                ((ea.index(), wa), torus.m1),
                ((ea.index(), cap), torus.b1),
                ((eb.index(), wb), torus.m2),
                ((eb.index(), cap), torus.b2),
                ((es.index(), wa), torus.m1),
                ((es.index(), wb), torus.m2),
            ] {
                // A ledge corner's pair-B edge stays sharp: it has no stripe
                // and so no contacts.
                if !target_set.contains(&ei) {
                    continue;
                }
                fillet_contact_map.insert((vi, ei, fi), pt);
            }
        }

        // Foot corners pin their stripes' end contacts to the exact apex and
        // base contacts the corner patch is bounded by.
        for (&vi, corner) in &foot_corners {
            for ((ei, fi), pt) in corner.contacts() {
                fillet_contact_map.insert((vi, ei, fi), pt);
            }
        }

        // An oblique mitre's upper stripe ends its wall contact where it
        // meets the sharp edge, not on the mitre plane; the lower stripe's
        // wall contact ends at the kink, which the runout above found.
        for (&vi, step) in &mitre_steps {
            let at_kink = fillet_contact_map
                .get(&(vi, step.lower_edge.index(), step.lower_wall.index()))
                .is_some_and(|&contact| (contact - step.kink).length() <= tol.linear);
            if !at_kink {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "oblique mitre: the lower stripe's wall contact misses its kink".into(),
                });
            }
            fillet_contact_map.insert(
                (vi, step.upper_edge.index(), step.upper_wall.index()),
                step.foot,
            );
        }

        // Lone straight stripes ending at a convex four-plane corner (a
        // chamfered box's mitred corner) run out on two side planes at once;
        // see `split_runout`. Their end contacts replace the vertex-section
        // contacts, so every consumer below reads the same exact points.
        let mut split_runouts: HashMap<usize, split_runout::SplitRunout> = HashMap::default();
        for &edge_id in &filtered_edges {
            let Some(&side) = planar_edge_sides.get(&edge_id.index()) else {
                continue;
            };
            let Some(&[f1, f2]) = edge_to_faces.get(&edge_id.index()).map(Vec::as_slice) else {
                continue;
            };
            // `side` is -1 (convex) or 1 (concave). A concave stripe has only
            // the three-plane cell: its ball rolls in the air of a strictly
            // concave corner (a drafted pocket's floor), whose leaning walls
            // carry its contacts down past the vertex's section to the floor
            // (#1780), or in the walls' wedge under convex rims (an undercut
            // pocket's top), whose walls carry them up to the top (#1815).
            let concave = side > 0.0;
            let edge = topo.edge(edge_id)?;
            for vid in [edge.start(), edge.end()] {
                let vi = vid.index();
                if vertex_fillet_edges.get(&vi).map_or(0, Vec::len) != 1
                    || g1_chain_vertices.contains(&vi)
                    || exact_corner_balls.contains_key(&vi)
                    || torus_corners.contains_key(&vi)
                    || setback_map
                        .get(&(edge_id.index(), vi))
                        .is_some_and(|setback| *setback > 0.0)
                {
                    continue;
                }
                let (Some(&c1), Some(&c2)) = (
                    fillet_contact_map.get(&(vi, edge_id.index(), f1.index())),
                    fillet_contact_map.get(&(vi, edge_id.index(), f2.index())),
                ) else {
                    continue;
                };
                if let Some(&plane) = planar_runout_planes.get(&(edge_id.index(), vi)) {
                    // One side plane. The pre-pass ran the contacts onto it
                    // when both reach it within the edge's span; a contact
                    // that reaches it past the vertex was left on the vertex
                    // section, off the plane, which bends the side face.
                    let on_plane =
                        |c: Point3| (dot_normal_point(plane.0, c) - plane.1).abs() <= tol.linear;
                    if on_plane(c1) && on_plane(c2) {
                        continue;
                    }
                    if let Some([r1, r2]) = split_runout::qualify_single(
                        topo,
                        vi,
                        edge_id,
                        [f1, f2],
                        [c1, c2],
                        &vertex_faces,
                        &edge_to_faces,
                        &face_polygons,
                        concave,
                        tol,
                    )? {
                        fillet_contact_map.insert((vi, edge_id.index(), f1.index()), r1);
                        fillet_contact_map.insert((vi, edge_id.index(), f2.index()), r2);
                        continue;
                    }
                    // Left on the vertex's section, the stripe's end would be
                    // drawn into a side face whose plane it leaves, or closed
                    // by a flat stub short of (or past) that face. A plane
                    // along the edge ends nothing: a support that runs on.
                    let reach =
                        topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point();
                    if plane.0.dot(reach).abs() > 1e-6 * reach.length() {
                        return Err(crate::OperationsError::Unsupported {
                            operation: "fillet",
                            reason: format!(
                                "the round along edge {} meets the oblique face at its end past \
                                 vertex {vi}",
                                edge_id.index()
                            ),
                        });
                    }
                    continue;
                }
                if concave {
                    continue;
                }
                if let Some(split) = split_runout::qualify(
                    topo,
                    vi,
                    edge_id,
                    [f1, f2],
                    [c1, c2],
                    &vertex_faces,
                    &edge_to_faces,
                    &face_polygons,
                    radius,
                    tol,
                )? {
                    fillet_contact_map.insert((vi, edge_id.index(), f1.index()), split.contacts[0]);
                    fillet_contact_map.insert((vi, edge_id.index(), f2.index()), split.contacts[1]);
                    split_runouts.insert(vi, split);
                }
            }
        }

        // Lone convex stripes that run end-on into a cylindrical wall (a
        // block's top edge dead-ending in a round boss); see `wall_runout`.
        // Their end contacts land on the wall, and the wall's loop is
        // restated to follow the stripe's end.
        let mut wall_wires = wall_runout::WallWires::default();
        let mut wall_runouts: HashMap<(usize, usize), wall_runout::WallRunout> = HashMap::default();
        for &edge_id in &filtered_edges {
            let Some(&side) = planar_edge_sides.get(&edge_id.index()) else {
                continue;
            };
            if side > 0.0 {
                continue;
            }
            let Some(&[f1, f2]) = edge_to_faces.get(&edge_id.index()).map(Vec::as_slice) else {
                continue;
            };
            let (Some(normal1), Some(normal2)) = (
                topo.face(f1)?.effective_plane_normal(),
                topo.face(f2)?.effective_plane_normal(),
            ) else {
                continue;
            };
            let edge = topo.edge(edge_id)?;
            for vid in [edge.start(), edge.end()] {
                let vi = vid.index();
                if vertex_fillet_edges.get(&vi).map_or(0, Vec::len) != 1
                    || g1_chain_vertices.contains(&vi)
                    || exact_corner_balls.contains_key(&vi)
                    || torus_corners.contains_key(&vi)
                    || split_runouts.contains_key(&vi)
                    || planar_runout_planes.contains_key(&(edge_id.index(), vi))
                    || setback_map
                        .get(&(edge_id.index(), vi))
                        .is_some_and(|setback| *setback > 0.0)
                {
                    continue;
                }
                let Some((centre, c1, c2)) = planar_rolling_ball_section(
                    topo.vertex(vid)?.point(),
                    normal1,
                    normal2,
                    side,
                    radius,
                    tol,
                ) else {
                    continue;
                };
                let end = wall_runout::StripeEnd {
                    edge: edge_id,
                    vertex: vid,
                    supports: [f1, f2],
                    centre,
                    section: [c1, c2],
                    radius,
                };
                if let Some(run) =
                    wall_wires.qualify(topo, &end, &vertex_faces, &edge_to_faces, tol)?
                {
                    fillet_contact_map.insert((vi, edge_id.index(), f1.index()), run.contacts[0]);
                    fillet_contact_map.insert((vi, edge_id.index(), f2.index()), run.contacts[1]);
                    wall_runouts.insert((edge_id.index(), vi), run);
                }
            }
        }
        // The verdict: every held refusal is either returned or resolved
        // here, so a later failure is no longer answered with one.
        for (end, cliff) in std::mem::take(&mut wall_split_cliffs) {
            if !wall_runouts.contains_key(&end) {
                return Err(cliff);
            }
        }

        // Arc-runout closure data. When a single arc fillet terminates tangent to a
        // flat neighbour, its strip end cross-section straddles two planes (the two
        // contact-face planes) and cannot be shared by either neighbour alone. The
        // gap is a small planar triangle: the original corner C, the contact A on
        // one fillet face, and the contact B on the other. Closing it requires both
        // contact faces to keep C (so the triangle's two straight legs C→A and C→B
        // are shared) plus the triangle facet itself (Phase 5e).
        //
        // Key: corner vertex index → (corner C, contact A on fa, fa, contact B on fb, fb).
        #[allow(clippy::type_complexity)]
        let arc_runout: HashMap<usize, (Point3, Point3, usize, Point3, usize)> = {
            let mut map = HashMap::default();
            for &edge_id in &filtered_edges {
                // Only arcs run out tangent to a neighbour; straight fillets meet a
                // perpendicular face whose plane already contains the strip end.
                let Ok(edge) = topo.edge(edge_id) else {
                    continue;
                };
                if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_)) {
                    continue;
                }
                let Some(face_list) = edge_to_faces.get(&edge_id.index()) else {
                    continue;
                };
                if face_list.len() < 2 {
                    continue;
                }
                let (fa, fb) = (face_list[0], face_list[1]);
                for vid in [edge.start(), edge.end()] {
                    let vi = vid.index();
                    // Exactly one filleted edge ends here (a true runout endpoint,
                    // not an interior chain junction handled by the corner patch).
                    if vertex_fillet_edges.get(&vi).map_or(0, Vec::len) != 1 {
                        continue;
                    }
                    if g1_chain_vertices.contains(&vi) {
                        continue;
                    }
                    let (Some(&ca), Some(&cb)) = (
                        fillet_contact_map.get(&(vi, edge_id.index(), fa.index())),
                        fillet_contact_map.get(&(vi, edge_id.index(), fb.index())),
                    ) else {
                        continue;
                    };
                    let c = match topo.vertex(vid) {
                        Ok(v) => v.point(),
                        Err(_) => continue,
                    };
                    // Skip degenerate triangles (contacts coincident with the
                    // corner or each other).
                    if (ca - c).length() < tol.linear
                        || (cb - c).length() < tol.linear
                        || (ca - cb).length() < tol.linear
                    {
                        continue;
                    }
                    // Only a neighbour the arc runs into smoothly leaves its
                    // end open. A wall across it cuts the round, which the
                    // facet would stop square, short of that wall or past it.
                    let along = sample_edge_tangent(
                        edge.curve(),
                        topo.vertex(edge.start())?.point(),
                        topo.vertex(edge.end())?.point(),
                        if edge.start() == vid { 0.0 } else { 1.0 },
                    )
                    .normalize()?;
                    // Beside the arc each support leaves the corner along one
                    // more edge, which the facet's leg to its contact follows.
                    let leg = |support: FaceId, contact: Point3| {
                        let face = topo.face(support)?;
                        let mut at_corner = Vec::new();
                        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
                            for oe in topo.wire(wire)?.edges() {
                                let e = topo.edge(oe.edge())?;
                                if oe.edge() != edge_id && (e.start() == vid || e.end() == vid) {
                                    at_corner.push(oe.edge());
                                }
                            }
                        }
                        let along_edge = match at_corner[..] {
                            [only] => Some(only),
                            _ => None,
                        };
                        Ok::<_, crate::OperationsError>(EndLeg::straight(
                            topo, along_edge, vid, contact,
                        )?)
                    };
                    let legs = [leg(fa, ca)?, leg(fb, cb)?];
                    for &across in vertex_faces.get(&vi).into_iter().flatten() {
                        if across == fa || across == fb {
                            continue;
                        }
                        if wall_cuts_flat_end(topo, across, vid, along, &legs)? {
                            return Err(crate::OperationsError::Unsupported {
                                operation: "fillet",
                                reason: format!(
                                    "the round along edge {} runs into the oblique face at vertex {vi}",
                                    edge_id.index()
                                ),
                            });
                        }
                    }
                    map.insert(vi, (c, ca, fa.index(), cb, fb.index()));
                }
            }
            map
        };

        // Straight-runout closure data. A straight stripe normally ends on a cap
        // face: one face at the spine-end vertex C whose two edges there carry
        // the two end contacts, so replacing its corner C by the contacts traces
        // the end arc. When the spine runs into a step instead (a wall rising
        // from one support, or a support continuing coplanar past C), no face
        // holds both contacts and the end section is new boundary. It is closed
        // by the planar facet C–A–B in the section plane (after Phase 5e), with each
        // leg C→A, C→B shared by the face that keeps C beside it. Only
        // all-planar corners qualify; anything else keeps the cap path.
        let straight_runout: std::collections::BTreeMap<usize, StraightRunout> = if close_runouts {
            let outward = |fi: usize| -> Option<Vec3> {
                let poly = face_polygons.get(&fi)?;
                Some(if face_reversed.get(&fi).copied().unwrap_or(false) {
                    -poly.normal
                } else {
                    poly.normal
                })
            };
            let mut map = std::collections::BTreeMap::new();
            for &edge_id in &filtered_edges {
                let Ok(edge) = topo.edge(edge_id) else {
                    continue;
                };
                if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                    continue;
                }
                let Some(&[fa, fb]) = edge_to_faces.get(&edge_id.index()).map(Vec::as_slice) else {
                    continue;
                };
                let (Some(na), Some(_)) = (outward(fa.index()), outward(fb.index())) else {
                    continue;
                };
                for (vid, other) in [(edge.start(), edge.end()), (edge.end(), edge.start())] {
                    let vi = vid.index();
                    if vertex_fillet_edges.get(&vi).map_or(0, Vec::len) != 1
                        || g1_chain_vertices.contains(&vi)
                        || split_runouts.contains_key(&vi)
                    {
                        continue;
                    }
                    let (Some(&ca), Some(&cb)) = (
                        fillet_contact_map.get(&(vi, edge_id.index(), fa.index())),
                        fillet_contact_map.get(&(vi, edge_id.index(), fb.index())),
                    ) else {
                        continue;
                    };
                    let (Ok(cv), Ok(ov)) = (topo.vertex(vid), topo.vertex(other)) else {
                        continue;
                    };
                    let c = cv.point();
                    let Ok(inward) = (ov.point() - c).normalize() else {
                        continue;
                    };
                    let Some(corner_faces) = vertex_faces.get(&vi) else {
                        continue;
                    };
                    if corner_faces
                        .iter()
                        .any(|f| !face_polygons.contains_key(&f.index()))
                    {
                        continue;
                    }
                    // Every wire counts: a cap corner can sit on a hole loop.
                    let mut capped = false;
                    for &f in corner_faces {
                        if f == fa || f == fb {
                            continue;
                        }
                        let Ok(face) = topo.face(f) else {
                            continue;
                        };
                        let mut legs = Vec::new();
                        for wid in std::iter::once(face.outer_wire())
                            .chain(face.inner_wires().iter().copied())
                        {
                            let Ok(wire) = topo.wire(wid) else {
                                continue;
                            };
                            for oe in wire.edges() {
                                let Ok(e) = topo.edge(oe.edge()) else {
                                    continue;
                                };
                                let far = if e.start() == vid {
                                    e.end()
                                } else if e.end() == vid {
                                    e.start()
                                } else {
                                    continue;
                                };
                                if let Ok(v) = topo.vertex(far) {
                                    legs.push(v.point());
                                }
                            }
                        }
                        let on = |p: Point3| {
                            legs.iter()
                                .position(|&t| on_segment_past_start(p, c, t, tol))
                        };
                        if let (Some(i), Some(j)) = (on(ca), on(cb))
                            && i != j
                        {
                            capped = true;
                            break;
                        }
                    }
                    if capped {
                        continue;
                    }
                    // The section region is material beyond the end of a convex
                    // stripe (the facet faces back along the spine) and air
                    // beyond a concave one.
                    let convex = (cb - c).dot(na) < 0.0;
                    let normal = if convex { inward } else { -inward };
                    map.insert(
                        vi,
                        StraightRunout {
                            c,
                            contacts: [ca, cb],
                            normal,
                            supports: [fa, fb],
                        },
                    );
                }
            }
            map
        } else {
            std::collections::BTreeMap::new()
        };

        // Classify faces the positional `FaceSpec` vocabulary cannot describe.
        //
        // Every spec except `FaceSpec::Existing` states a wire as a list of vertex
        // positions, so the assembler can only mint straight edges between
        // consecutive positions. A drilled hole's rim is ONE closed circle edge —
        // a single position — and the assembler used to drop such loops outright:
        // the cap came back solid, its bore wall kept the rim it no longer shared,
        // and the shell was left with a free edge. That is why every holed cap
        // (boolean-result plates, flanges) made this engine emit an open shell.
        //
        // Such faces are copied verbatim instead. `verbatim` marks the faces whose
        // loops must survive as topology; `untouched` marks the ones the blend does
        // not reach, whose outer wire can be copied as well instead of rebuilt.
        //
        // The same holds for a face the blend does not reach whose boundary has
        // a curved edge: rebuilt from positions, only an arc some cylindrical
        // spec happens to mint survives, and every other one becomes a chord.
        // An earlier blend's sphere corner and the ledge under it share their
        // z-level great-circle arc and nothing else, so a later fillet anywhere
        // on the body flattened both onto the chord and silently cut away the
        // material between them. Copied whole, the face keeps its exact edges,
        // and neighbours rebuilt from positions reuse them by vertex sharing.
        let (verbatim_faces, untouched_faces) = {
            let mut verbatim: HashSet<usize> = HashSet::default();
            let mut untouched: HashSet<usize> = HashSet::default();
            for &face_id in &shell_face_ids {
                let face = topo.face(face_id)?;
                let has_holes = !face.inner_wires().is_empty();
                let mut closed_edge = false;
                let mut curved_edge = false;
                let mut touched = false;
                for wid in
                    std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
                {
                    for oe in topo.wire(wid)?.edges() {
                        let edge = topo.edge(oe.edge())?;
                        closed_edge |= edge.start() == edge.end();
                        curved_edge |= !matches!(edge.curve(), EdgeCurve::Line);
                        touched |= target_set.contains(&oe.edge().index());
                        touched |= vertex_fillet_edges.contains_key(&edge.start().index());
                        touched |= vertex_fillet_edges.contains_key(&edge.end().index());
                    }
                }
                if has_holes || closed_edge || (curved_edge && !touched) {
                    verbatim.insert(face_id.index());
                }
                if !touched {
                    untouched.insert(face_id.index());
                }
            }
            (verbatim, untouched)
        };

        // A curved stripe keeps the conservative pairing throughout its
        // connected selected-stripe component, including planar endpoints
        // reached through G1 propagation. Independent planar features retain
        // line pairing even when the request also contains a curved feature.
        let mut curved_components: HashSet<usize> = HashSet::default();
        let mut pending: Vec<usize> = vertex_fillet_edges
            .iter()
            .filter(|(_, incident)| {
                incident
                    .iter()
                    .any(|edge_id| !planar_edge_sides.contains_key(&edge_id.index()))
            })
            .map(|(&vi, _)| vi)
            .collect();
        while let Some(vi) = pending.pop() {
            if !curved_components.insert(vi) {
                continue;
            }
            if let Some(incident) = vertex_fillet_edges.get(&vi) {
                for &edge_id in incident {
                    let edge = topo.edge(edge_id)?;
                    pending.extend([edge.start().index(), edge.end().index()]);
                }
            }
        }
        let line_paired_runouts: HashSet<usize> = vertex_fillet_edges
            .iter()
            .filter(|(vi, incident)| {
                !curved_components.contains(vi)
                    || incident.iter().all(|edge_id| {
                        planar_edge_sides
                            .get(&edge_id.index())
                            .is_some_and(|side| *side > 0.0)
                    })
            })
            .map(|(&vi, _)| vi)
            .collect();

        // Phase 3: Build modified (trimmed) planar faces.
        let mut all_specs: Vec<FaceSpec> = Vec::new();
        // The arc stripes emitted as exact tori, by their index in
        // `all_specs`: their corners are distinct contacts however near the
        // ball's centre runs to the axis, and assembly must keep them apart.
        let mut arc_torus_specs: Vec<usize> = Vec::new();
        let mut all_spec_origins: Vec<FaceSpecOrigin> = Vec::new();

        // At a corner where exactly two filleted edges meet (sharing one face), the
        // strips are set back from the vertex and a corner patch fills the gap (see
        // Phase 5b). The *third*, unfilleted edge at that corner must be preserved
        // rather than collapsed onto the far corner: each side face trims it to a
        // point P just inside the corner. Both side faces compute the same P (it is
        // a fixed distance up the shared unfilleted edge), so the sub-edge survives
        // as a shared boundary. Phase 5b reads P to close the patch against it.
        // Key: corner vertex index → preserved trim point P.
        let mut corner_preserved: HashMap<usize, Point3> = HashMap::default();
        // Analytic seam overrides for the assembly: torus corner patches
        // (Phase 5b) and carried-through analytic faces (below) publish
        // their exact boundary circles here; neighbours pick them up by
        // vertex sharing. Declared before Phase 3 so pass-through faces
        // can publish too.
        let mut analytic_boundary_curves: Vec<crate::boolean::BoundaryCurveOverride> = Vec::new();
        analytic_boundary_curves.extend(wall_wires.take_curves());
        // The restated loops of the walls stripes run end-on into.
        let mut rewired_outers = crate::boolean::RewiredOuters::default();

        for &face_id in &shell_face_ids {
            // A wall some stripe runs end-on into: its loop was restated when
            // the runout qualified.
            if let Some((outer, curves)) = wall_wires.wall_outer(topo, face_id)? {
                analytic_boundary_curves.extend(curves);
                rewired_outers.insert(face_id.index(), outer);
                push_face_spec(
                    &mut all_specs,
                    &mut all_spec_origins,
                    FaceSpec::Existing {
                        face: face_id,
                        outer: None,
                    },
                    FaceSpecOrigin::Modified(face_id),
                );
                continue;
            }

            // A face the blend never reaches, carrying a loop only topology can
            // express: copy it whole. Its edges join the assembly's shared pool, so
            // the trimmed cap that keeps the same hole reuses the very same rim.
            if verbatim_faces.contains(&face_id.index())
                && untouched_faces.contains(&face_id.index())
            {
                push_face_spec(
                    &mut all_specs,
                    &mut all_spec_origins,
                    FaceSpec::Existing {
                        face: face_id,
                        outer: None,
                    },
                    FaceSpecOrigin::Modified(face_id),
                );
                continue;
            }

            // Non-planar faces: either pass through or trim at fillet contact points.
            let Some(poly) = face_polygons.get(&face_id.index()) else {
                let face = topo.face(face_id)?;
                let surface = face.surface().clone();
                let wire = topo.wire(face.outer_wire())?;

                // Check if this non-planar face has any target edges.
                let has_target = wire
                    .edges()
                    .iter()
                    .any(|oe| target_set.contains(&oe.edge().index()));

                if !has_target {
                    // No target edges: pass through unchanged.
                    let verts = crate::boolean::face_polygon(topo, face_id)?;
                    let np_inner = extract_inner_wire_positions(topo, face)?;
                    // Orientation is part of the face: a blend-built face
                    // (a concave stripe, a mirror torus patch) passing
                    // through a later feature keeps its reversal flag, or
                    // its outward normal flips.
                    let pass_reversed = face.is_reversed();
                    // A cylindrical pass-through face whose boundary has angular
                    // (constant-v) arc edges — e.g. a rounded-corner wall — must be
                    // emitted as a CylindricalFace so the assembler rebuilds those
                    // boundaries as Circle arcs (and shares them with the adjacent
                    // planar caps). Emitting it as Surface degrades every boundary
                    // to a Line, flattening the rounded corner into a chord; the
                    // mating planar cap then carries the same chord, so a later
                    // fuse onto a solid with the true arc goes non-manifold at the
                    // corner. Full-circle (closed) cylinder walls keep the Surface
                    // path since their single closed edge has no angular endpoints.
                    let has_closed_edge = wire
                        .edges()
                        .iter()
                        .any(|oe| topo.edge(oe.edge()).is_ok_and(|e| e.start() == e.end()));
                    if let FaceSurface::Cylinder(cyl) = &surface
                        && !has_closed_edge
                    {
                        push_face_spec(
                            &mut all_specs,
                            &mut all_spec_origins,
                            FaceSpec::CylindricalFace {
                                vertices: verts,
                                cylinder: cyl.clone(),
                                reversed: pass_reversed,
                                inner_wires: np_inner,
                            },
                            FaceSpecOrigin::Modified(face_id),
                        );
                    } else if let FaceSurface::Sphere(sphere) = &surface
                        && np_inner.is_empty()
                        && great_circle_loop(topo, wire, sphere, tol)?
                    {
                        // A corner ball patch from an earlier fillet, bounded
                        // by great-circle arcs: the same rule. As a Surface its
                        // arcs, and the planar spandrel sharing one, would
                        // come back as chords.
                        push_face_spec(
                            &mut all_specs,
                            &mut all_spec_origins,
                            FaceSpec::SphereCapFace {
                                vertices: verts,
                                sphere: sphere.clone(),
                                reversed: pass_reversed,
                                inner_wires: np_inner,
                            },
                            FaceSpecOrigin::Modified(face_id),
                        );
                    } else {
                        push_face_spec(
                            &mut all_specs,
                            &mut all_spec_origins,
                            FaceSpec::Surface {
                                vertices: verts,
                                surface: surface.clone(),
                                reversed: pass_reversed,
                                inner_wires: np_inner,
                            },
                            FaceSpecOrigin::Modified(face_id),
                        );
                    }
                    // A carried torus patch keeps its analytic seams: publish
                    // its wire circles as overrides (with their stored trims,
                    // else recomputed), or the assembly pre-check — which
                    // cannot recover small-circle arcs positionally — refuses
                    // a face its own earlier step built. Closed rims need no
                    // override (their single-vertex spans auto-cover).
                    if let FaceSurface::Torus(_) = &surface {
                        for oe in wire.edges() {
                            let Ok(edge) = topo.edge(oe.edge()) else {
                                continue;
                            };
                            let EdgeCurve::Circle(circle) = edge.curve() else {
                                continue;
                            };
                            if edge.start() == edge.end() {
                                continue;
                            }
                            let (Ok(va), Ok(vb)) =
                                (topo.vertex(edge.start()), topo.vertex(edge.end()))
                            else {
                                continue;
                            };
                            let (start, end) = (va.point(), vb.point());
                            let trim = if let Some(trim) = edge.trim() {
                                trim
                            } else if let Some((_, trim)) =
                                crate::fillet::notch_torus::oriented_seam(circle, start, end)
                            {
                                trim
                            } else {
                                continue;
                            };
                            analytic_boundary_curves.push(crate::boolean::BoundaryCurveOverride {
                                start,
                                end,
                                curve: EdgeCurve::Circle(circle.clone()),
                                trim,
                            });
                        }
                    }
                    continue;
                }

                // Has target edges: build trimmed boundary by offsetting vertices
                // at fillet contact locations along the face boundary directions.
                // Collect per-edge vertex positions and edge IDs from the wire.
                let wire_edges: Vec<_> = wire.edges().to_vec();
                let n_we = wire_edges.len();
                let mut positions = Vec::with_capacity(n_we);
                let mut wire_edge_ids = Vec::with_capacity(n_we);
                let mut vertex_ids_np = Vec::with_capacity(n_we);

                for oe in &wire_edges {
                    let edge_data = topo.edge(oe.edge())?;
                    let vid = oe.oriented_start(edge_data);
                    vertex_ids_np.push(vid);
                    positions.push(topo.vertex(vid)?.point());
                    wire_edge_ids.push(oe.edge());
                }

                if n_we < 3 {
                    // Degenerate non-planar face: pass through unchanged.
                    let verts = crate::boolean::face_polygon(topo, face_id)?;
                    let np_inner = extract_inner_wire_positions(topo, face)?;
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::Surface {
                            vertices: verts,
                            surface,
                            reversed: false,
                            inner_wires: np_inner,
                        },
                        FaceSpecOrigin::Modified(face_id),
                    );
                    continue;
                }

                let mut trimmed_verts: Vec<Point3> = Vec::with_capacity(n_we * 2);

                for i in 0..n_we {
                    let prev_i = if i == 0 { n_we - 1 } else { i - 1 };
                    let next_i = (i + 1) % n_we;

                    let before_filleted = target_set.contains(&wire_edge_ids[prev_i].index());
                    let after_filleted = target_set.contains(&wire_edge_ids[i].index());
                    let at_fillet_endpoint =
                        vertex_fillet_edges.contains_key(&vertex_ids_np[i].index());

                    let pos = positions[i];
                    let prev_pos = positions[prev_i];
                    let next_pos = positions[next_i];

                    // For fillet-adjacent vertices, use Phase 4's exact contact
                    // to ensure the trimmed boundary matches the fillet strip.
                    let vi = vertex_ids_np[i].index();
                    let fi = face_id.index();
                    match (before_filleted, after_filleted, at_fillet_endpoint) {
                        (false, false, false) => {
                            trimmed_verts.push(pos);
                        }
                        // Side face: vertex is at a fillet endpoint but neither
                        // adjacent edge of this face is the filleted edge.
                        // Use the two unique Phase 4 fillet contacts at this vertex,
                        // paired by proximity to boundary offsets.
                        (false, false, true) => {
                            let mut unique_contacts: Vec<Point3> = Vec::new();
                            for (&(vi_k, _, _), &pt) in &fillet_contact_map {
                                if vi_k == vi {
                                    let already = unique_contacts
                                        .iter()
                                        .any(|uc| (*uc - pt).length() < tol.linear);
                                    if !already {
                                        unique_contacts.push(pt);
                                    }
                                }
                            }

                            if unique_contacts.len() >= 2 {
                                // Pair by proximity: assign closer-to-prev first,
                                // force the other for next (prevents both mapping
                                // to the same contact).
                                let approx_prev = if let Ok(d) = (prev_pos - pos).normalize() {
                                    pos + d * radius
                                } else {
                                    pos
                                };
                                let d0 = (unique_contacts[0] - approx_prev).length();
                                let d1 = (unique_contacts[1] - approx_prev).length();
                                if d0 <= d1 {
                                    trimmed_verts.push(unique_contacts[0]);
                                    trimmed_verts.push(unique_contacts[1]);
                                } else {
                                    trimmed_verts.push(unique_contacts[1]);
                                    trimmed_verts.push(unique_contacts[0]);
                                }
                            } else {
                                // Fallback: original boundary offset computation.
                                if let Ok(dir_prev) = (prev_pos - pos).normalize() {
                                    trimmed_verts.push(pos + dir_prev * radius);
                                } else {
                                    trimmed_verts.push(pos);
                                }
                                if let Ok(dir_next) = (next_pos - pos).normalize() {
                                    trimmed_verts.push(pos + dir_next * radius);
                                } else {
                                    trimmed_verts.push(pos);
                                }
                            }
                        }
                        (true, false, _) => {
                            // The "before" edge is filleted — use its specific contact.
                            let ei = wire_edge_ids[prev_i].index();
                            if let Some(&pt) = fillet_contact_map.get(&(vi, ei, fi)) {
                                trimmed_verts.push(pt);
                            } else if let Ok(dir) = (next_pos - pos).normalize() {
                                trimmed_verts.push(pos + dir * radius);
                            } else {
                                trimmed_verts.push(pos);
                            }
                            // Preserve the unfilleted "after" edge at a setback corner.
                            if setback_map.contains_key(&(ei, vi))
                                && let Ok(dir) = (next_pos - pos).normalize()
                            {
                                let p =
                                    pos + dir * setback_reach.get(&vi).copied().unwrap_or(radius);
                                trimmed_verts.push(p);
                                corner_preserved.entry(vi).or_insert(p);
                            }
                        }
                        (false, true, _) => {
                            // The "after" edge is filleted — use its specific contact.
                            let ei = wire_edge_ids[i].index();
                            // Preserve the unfilleted "before" edge at a setback corner.
                            if setback_map.contains_key(&(ei, vi))
                                && let Ok(dir) = (prev_pos - pos).normalize()
                            {
                                let p =
                                    pos + dir * setback_reach.get(&vi).copied().unwrap_or(radius);
                                trimmed_verts.push(p);
                                corner_preserved.entry(vi).or_insert(p);
                            }
                            if let Some(&pt) = fillet_contact_map.get(&(vi, ei, fi)) {
                                trimmed_verts.push(pt);
                            } else if let Ok(dir) = (prev_pos - pos).normalize() {
                                trimmed_verts.push(pos + dir * radius);
                            } else {
                                trimmed_verts.push(pos);
                            }
                        }
                        (true, true, _) => {
                            // dir_prev (along "before" edge) is perpendicular to
                            // the "after" fillet edge → use the "after" edge's contact.
                            let ei_after = wire_edge_ids[i].index();
                            if let Some(&pt) = fillet_contact_map.get(&(vi, ei_after, fi)) {
                                trimmed_verts.push(pt);
                            } else if let Ok(dir_prev) = (prev_pos - pos).normalize() {
                                trimmed_verts.push(pos + dir_prev * radius);
                            } else {
                                trimmed_verts.push(pos);
                            }
                            // dir_next (along "after" edge) is perpendicular to
                            // the "before" fillet edge → use the "before" edge's contact.
                            let ei_before = wire_edge_ids[prev_i].index();
                            if let Some(&pt) = fillet_contact_map.get(&(vi, ei_before, fi)) {
                                trimmed_verts.push(pt);
                            } else if let Ok(dir_next) = (next_pos - pos).normalize() {
                                trimmed_verts.push(pos + dir_next * radius);
                            } else {
                                trimmed_verts.push(pos);
                            }
                        }
                    }
                }

                let np_inner = extract_inner_wire_positions(topo, face)?;
                // The trimmed loop keeps the source wire's order, so it keeps the
                // source's reversal too: a concave band from an earlier fillet
                // emitted unreversed comes out inside-out.
                let trimmed_reversed = face.is_reversed();
                // As in the pass-through branch above, a trimmed cylindrical face
                // keeps its non-target (constant-v) boundary as a true arc only if
                // emitted as a CylindricalFace; otherwise the untouched far edge
                // (e.g. the bottom of a rounded corner wall whose top was trimmed
                // by the fillet) degrades to a Line and flattens the corner. Only
                // applies when no boundary edge is a closed full circle.
                let has_closed_edge = wire_edges
                    .iter()
                    .any(|oe| topo.edge(oe.edge()).is_ok_and(|e| e.start() == e.end()));
                if let FaceSurface::Cylinder(cyl) = &surface
                    && !has_closed_edge
                {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::CylindricalFace {
                            vertices: trimmed_verts,
                            cylinder: cyl.clone(),
                            reversed: trimmed_reversed,
                            inner_wires: np_inner,
                        },
                        FaceSpecOrigin::Modified(face_id),
                    );
                } else {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::Surface {
                            vertices: trimmed_verts,
                            surface,
                            reversed: trimmed_reversed,
                            inner_wires: np_inner,
                        },
                        FaceSpecOrigin::Modified(face_id),
                    );
                }
                continue;
            };
            let n = poly.positions.len();

            // Skip polygon trimming for degenerate faces (e.g., disc caps with a
            // single closed circular edge where start==end vertex).
            if n < 3 {
                if verbatim_faces.contains(&face_id.index()) {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::Existing {
                            face: face_id,
                            outer: None,
                        },
                        FaceSpecOrigin::Modified(face_id),
                    );
                } else {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        poly.spec(poly.positions.clone(), poly.d),
                        FaceSpecOrigin::Modified(face_id),
                    );
                }
                continue;
            }

            let mut new_verts: Vec<Point3> = Vec::with_capacity(n + target_set.len());

            for i in 0..n {
                let prev_i = if i == 0 { n - 1 } else { i - 1 };
                let next_i = (i + 1) % n;

                let before_filleted = target_set.contains(&poly.wire_edge_ids[prev_i].index());
                let after_filleted = target_set.contains(&poly.wire_edge_ids[i].index());

                let pos = poly.positions[i];
                let prev_pos = poly.positions[prev_i];
                let next_pos = poly.positions[next_i];

                // Check if this vertex sits at the endpoint of a filleted edge
                // (even if neither adjacent edge of THIS face is the filleted edge).
                // This handles "side faces" that share a corner vertex with the
                // filleted edge — they need the corner split into two contact points.
                let at_fillet_endpoint =
                    vertex_fillet_edges.contains_key(&poly.vertex_ids[i].index());

                // For fillet-adjacent vertices, use Phase 4's exact contact.
                let vi = poly.vertex_ids[i].index();
                let fi = face_id.index();
                if let Some(points) = mitre_steps
                    .get(&vi)
                    .filter(|step| step.lower_wall == face_id)
                    .and_then(|step| {
                        step.lower_wall_corner(
                            poly.wire_edge_ids[prev_i].index(),
                            poly.wire_edge_ids[i].index(),
                        )
                    })
                {
                    new_verts.extend(points);
                    continue;
                }
                if let Some(points) = split_runouts
                    .get(&vi)
                    .and_then(|split| split.side_corner(fi, pos, prev_pos, next_pos, tol))
                {
                    new_verts.extend(points?);
                    continue;
                }
                new_verts.extend(trim_support_corner(
                    pos,
                    prev_pos,
                    next_pos,
                    vi,
                    fi,
                    before_filleted,
                    after_filleted,
                    at_fillet_endpoint,
                    poly.wire_edge_ids[prev_i].index(),
                    poly.wire_edge_ids[i].index(),
                    poly.normal,
                    poly.d,
                    &fillet_contact_map,
                    &setback_map,
                    &arc_runout,
                    &straight_runout,
                    &mut corner_preserved,
                    &all_qs,
                    &cap_chains,
                    line_paired_runouts.contains(&vi),
                    radius,
                    setback_reach.get(&vi).copied().unwrap_or(radius),
                    tol,
                )?);
            }

            // Trim blend-adjacent inner (hole) wires with the same corner
            // logic as the outer: a rib standing in its plate cap leaves a
            // footprint hole whose corners are fillet vertices (replaced by
            // contacts, so the cap-tangency arcs close the loop), while an
            // untouched bore keeps its rim for its bore wall. Only planar
            // support faces reach this loop.
            let face_is_plane = matches!(topo.face(face_id)?.surface(), FaceSurface::Plane { .. });
            // Per-inner-wire sources for the Existing spec below: untouched
            // loops stay `None` (verbatim topology, still shared); touched
            // loops carry their trimmed positions.
            let mut inner_override: Vec<Option<Vec<Point3>>> = Vec::new();
            // Fail closed on any inner-wire bookkeeping mismatch: keep the
            // original positions unless every inner loop trims cleanly.
            let inner_ids: Vec<_> = topo.face(face_id)?.inner_wires().to_vec();
            if face_is_plane && inner_ids.len() == poly.inner_wires.len() {
                for wid in inner_ids {
                    let wire = topo.wire(wid)?;
                    let oes = wire.edges();
                    let m = oes.len();
                    let mut ids = Vec::with_capacity(m);
                    for oe in oes {
                        let edge = topo.edge(oe.edge())?;
                        ids.push(if oe.is_forward() {
                            edge.start()
                        } else {
                            edge.end()
                        });
                    }
                    let mut trimmed = Vec::new();
                    let mut touched = false;
                    for j in 0..m {
                        let prev_j = if j == 0 { m - 1 } else { j - 1 };
                        let next_j = (j + 1) % m;
                        let before = target_set.contains(&oes[prev_j].edge().index());
                        let after = target_set.contains(&oes[j].edge().index());
                        let at_end = vertex_fillet_edges.contains_key(&ids[j].index());
                        touched |= before || after || at_end;
                        let pos = topo.vertex(ids[j])?.point();
                        let prev_pos = topo.vertex(ids[prev_j])?.point();
                        let next_pos = topo.vertex(ids[next_j])?.point();
                        if let Some(points) = mitre_steps
                            .get(&ids[j].index())
                            .filter(|step| step.lower_wall == face_id)
                            .and_then(|step| {
                                step.lower_wall_corner(
                                    oes[prev_j].edge().index(),
                                    oes[j].edge().index(),
                                )
                            })
                        {
                            trimmed.extend(points);
                            continue;
                        }
                        if let Some(points) = split_runouts.get(&ids[j].index()).and_then(|split| {
                            split.side_corner(face_id.index(), pos, prev_pos, next_pos, tol)
                        }) {
                            trimmed.extend(points?);
                            continue;
                        }
                        trimmed.extend(trim_support_corner(
                            pos,
                            prev_pos,
                            next_pos,
                            ids[j].index(),
                            face_id.index(),
                            before,
                            after,
                            at_end,
                            oes[prev_j].edge().index(),
                            oes[j].edge().index(),
                            poly.normal,
                            poly.d,
                            &fillet_contact_map,
                            &setback_map,
                            &arc_runout,
                            &straight_runout,
                            &mut corner_preserved,
                            &all_qs,
                            &cap_chains,
                            line_paired_runouts.contains(&ids[j].index()),
                            radius,
                            setback_reach
                                .get(&ids[j].index())
                                .copied()
                                .unwrap_or(radius),
                            tol,
                        )?);
                    }
                    if touched && trimmed.len() >= 3 {
                        inner_override.push(Some(trimmed));
                    } else {
                        inner_override.push(None);
                    }
                }
            }
            // A split the stripe's end passed on its way to a wall is no
            // longer a vertex of this support.
            new_verts.retain(|&point| !wall_wires.dropped(point, tol));
            // Tangency-split points from torus corners crossing coplanar
            // seams land strictly inside straight boundary spans here.
            let new_verts = insert_tangency_splits(new_verts, &all_qs, tol);
            let inner_override: Vec<Option<Vec<Point3>>> = inner_override
                .into_iter()
                .map(|w| w.map(|pts| insert_tangency_splits(pts, &all_qs, tol)))
                .collect();
            let inners_touched = inner_override.iter().any(Option::is_some);

            if verbatim_faces.contains(&face_id.index()) {
                // A trimmed cap that carries holes: the outer wire is rebuilt from
                // the blend contacts. Untouched inner loops copy verbatim so a
                // bore rim stays the edge its bore wall is bounded by; a
                // blend-adjacent inner loop (a rib footprint) rebuilds from
                // contacts instead.
                if inners_touched && face_is_plane {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::ExistingTrimmedInners {
                            face: face_id,
                            outer: Some(new_verts),
                            inner: inner_override,
                        },
                        FaceSpecOrigin::Modified(face_id),
                    );
                } else {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::Existing {
                            face: face_id,
                            outer: Some(new_verts),
                        },
                        FaceSpecOrigin::Modified(face_id),
                    );
                }
            } else {
                let new_d = dot_normal_point(poly.normal, new_verts[0]);
                push_face_spec(
                    &mut all_specs,
                    &mut all_spec_origins,
                    poly.spec(new_verts, new_d),
                    FaceSpecOrigin::Modified(face_id),
                );
            }
        }

        // Phase 4: Build NURBS fillet faces for each target edge.
        // Also collect contact points per vertex for vertex blend patches.
        // vertex_contacts maps vertex_index → list of (face_index, contact_point) pairs.
        //
        // `blended_edges` records which edges actually got a blend face. Every
        // `continue` below skips an edge — an unreadable surface normal, a
        // degenerate tangent, a dihedral too flat to round — and the loop then
        // carries on and assembles a perfectly valid solid that is simply missing
        // the blend the caller asked for. The guard after the loop turns that into
        // a typed error naming the edges, so a partial blend can never be mistaken
        // for a complete one.
        let mut blended_edges: HashSet<usize> = HashSet::default();
        let mut vertex_contacts: HashMap<usize, Vec<(usize, Point3)>> = HashMap::default();
        // For G1 chain junctions, store the contact points computed by the first
        // edge so the second edge can reuse them exactly.
        let mut g1_contact_cache: HashMap<usize, (Point3, Point3)> = HashMap::default();

        for &edge_id in &filtered_edges {
            let edge = topo.edge(edge_id)?;
            let p_start = topo.vertex(edge.start())?.point();
            let p_end = topo.vertex(edge.end())?.point();

            let Some(face_list) = edge_to_faces.get(&edge_id.index()) else {
                continue; // Edge not in map, skip
            };
            if face_list.len() < 2 {
                continue; // Non-manifold edge, skip
            }
            let f1 = face_list[0];
            let f2 = face_list[1];

            // Get face surfaces — needed for normal evaluation on curved faces.
            let (Some(surf1), Some(surf2)) = (
                face_surfaces.get(&f1.index()),
                face_surfaces.get(&f2.index()),
            ) else {
                continue;
            };

            // Evaluate surface normals at the edge start point.
            let Some(n1_start) = face_surface_normal_at(surf1, p_start) else {
                continue;
            };
            let Some(n2_start) = face_surface_normal_at(surf2, p_start) else {
                continue;
            };

            // Snapshot the edge curve before further borrows.
            let edge_curve = edge.curve().clone();
            let edge_domain = edge.strict_domain().ok();

            // Edge direction at the start (used for cross-section geometry).
            let edge_tan = sample_edge_tangent(&edge_curve, p_start, p_end, 0.0);
            if edge_tan.length() < tol.linear {
                continue;
            }
            let edge_dir = edge_tan.normalize()?;

            // Compute reference inward-pointing directions at the edge start.
            let cross1 = edge_dir.cross(n1_start);
            let cross2 = edge_dir.cross(n2_start);

            let d1_raw = if cross1.dot(n2_start) > 0.0 {
                cross1
            } else {
                -cross1
            };
            let d2_raw = if cross2.dot(n1_start) > 0.0 {
                cross2
            } else {
                -cross2
            };

            let d1_ref = d1_raw.normalize().unwrap_or(d1_raw);
            let d2_ref = d2_raw.normalize().unwrap_or(d2_raw);

            // Half dihedral angle at the start (reference for the whole edge).
            let cos_half = d1_ref.dot(d2_ref).clamp(-1.0, 1.0);
            let half_angle = cos_half.acos() / 2.0;

            if half_angle.abs() < tol.angular
                || (std::f64::consts::PI - half_angle).abs() < tol.angular
            {
                continue;
            }

            // For curved faces, need more samples even if the edge is straight,
            // because the surface normal varies along the edge.
            let both_planar = matches!(surf1, FaceSurface::Plane { .. })
                && matches!(surf2, FaceSurface::Plane { .. });
            let n_v = if both_planar {
                edge_v_samples(&edge_curve)
            } else {
                edge_v_samples(&edge_curve).max(7)
            };
            // An oblique arc brings its own sections.
            let oblique_arc = oblique_arcs.get(&edge_id.index());
            let n_v = oblique_arc.map_or(n_v, Vec::len);

            // Setback-trim the swept interval so the strip stops short of any
            // multi-fillet junction vertex, leaving room for the corner patch.
            let edge_len = (p_end - p_start).length();
            let (t_lo, t_hi) =
                stripe_span(edge_id, edge.start(), edge.end(), edge_len, &setback_map);

            // Sample cross-section geometry at each v-station along the edge curve.
            let mut grid: Vec<[Point3; 3]> = Vec::with_capacity(n_v);
            // Rational weight of each row's apex: `cos` of the section arc's
            // half-angle, so the row is an exact circular arc.
            let mut section_weights: Vec<f64> = Vec::with_capacity(n_v);
            let mut bisector_ref = Vec3::new(0.0, 0.0, 0.0);

            if let Some(sections) = blend_section_cache
                .get(&edge_id.index())
                .filter(|s| s.len() == n_v)
            {
                // Curved-neighbour edge: use the walker's true rolling-ball contacts
                // and tangent-intersection apex (same positions the contact-map
                // pre-pass used to trim the neighbour faces, so they stay watertight).
                for (i, sec) in sections.iter().enumerate() {
                    grid.push([sec.contact1, sec.apex, sec.contact2]);
                    section_weights.push(sec.weight);
                    if i == 0 {
                        let mid = Point3::new(
                            (sec.contact1.x() + sec.contact2.x()) * 0.5,
                            (sec.contact1.y() + sec.contact2.y()) * 0.5,
                            (sec.contact1.z() + sec.contact2.z()) * 0.5,
                        );
                        // Points from the edge into the material: toward the
                        // ball on a convex edge, away from it on a concave one.
                        let toward_ball = (mid - sec.apex).normalize().unwrap_or(d1_ref);
                        bisector_ref = if concave_curved_edges.contains(&edge_id.index()) {
                            -toward_ball
                        } else {
                            toward_ball
                        };
                    }
                }
            } else {
                #[allow(clippy::cast_precision_loss)]
                for s in 0..n_v {
                    let frac = s as f64 / (n_v - 1).max(1) as f64;
                    let t = t_lo + (t_hi - t_lo) * frac;
                    let p = sample_edge_point(&edge_curve, p_start, p_end, t);
                    let tan = sample_edge_tangent(&edge_curve, p_start, p_end, t);
                    let local_dir = tan.normalize().unwrap_or(edge_dir);

                    // Evaluate surface normals at this sample point. For planar faces,
                    // these are constant; for curved faces, they vary along the edge.
                    let ln1 = face_surface_normal_at(surf1, p).unwrap_or(n1_start);
                    let ln2 = face_surface_normal_at(surf2, p).unwrap_or(n2_start);

                    let exact_planar = planar_edge_sides.get(&edge_id.index()).and_then(|&side| {
                        let normal1 = topo.face(f1).ok()?.effective_plane_normal()?;
                        let normal2 = topo.face(f2).ok()?.effective_plane_normal()?;
                        planar_rolling_ball_section(p, normal1, normal2, side, radius, tol)
                    });
                    let side = planar_edge_sides
                        .get(&edge_id.index())
                        .copied()
                        .unwrap_or(-1.0);
                    let (contact1, contact2, bisector) =
                        if let Some((center, contact1, contact2)) = exact_planar {
                            // Bisector must point from the edge toward the
                            // MATERIAL interior: the ball center sits inside
                            // the material on convex edges but out in the
                            // void on concave ones, so flip by side. The
                            // stripe `reversed` flags below compare the
                            // surface normal against this direction; getting
                            // it backwards silently winds concave stripes
                            // inside-out.
                            let to_center = (center - p).normalize().unwrap_or(d1_ref);
                            let bisector = if side < 0.0 { to_center } else { -to_center };
                            (contact1, contact2, bisector)
                        } else {
                            // Curved or unqualified planar fallback.
                            let c1 = local_dir.cross(ln1);
                            let c2 = local_dir.cross(ln2);
                            // ld1 points from the edge toward the contact point on
                            // face 1, inside the dihedral angle (toward material).
                            let ld1 = if c1.dot(ln2) < 0.0 { c1 } else { -c1 };
                            let ld2 = if c2.dot(ln1) < 0.0 { c2 } else { -c2 };
                            let ld1 = ld1.normalize().unwrap_or(d1_ref);
                            let ld2 = ld2.normalize().unwrap_or(d2_ref);
                            (
                                p + ld1 * radius,
                                p + ld2 * radius,
                                (ld1 + ld2).normalize().unwrap_or(d1_ref),
                            )
                        };

                    if s == 0 {
                        bisector_ref = bisector;
                    }

                    // Rational-quadratic arc middle control point: the intersection
                    // of the face-tangents at the two contacts, which for a
                    // rolling-ball fillet is the original sharp-edge point `p` (the
                    // cylinder axis sits on the opposite side, toward the material
                    // interior).  Using `p` makes the arc bulge toward the edge (a
                    // true convex fillet); placing it at the ball centre would
                    // invert the arc and over-cut.
                    let mid_cp = p;

                    // The arc turns through the supplement of the angle the
                    // two contact directions make at the apex.
                    let apex_weight = match (
                        (contact1 - mid_cp).normalize(),
                        (contact2 - mid_cp).normalize(),
                    ) {
                        (Ok(a), Ok(b)) => {
                            let interior = a.dot(b).clamp(-1.0, 1.0).acos();
                            ((std::f64::consts::PI - interior) * 0.5).cos()
                        }
                        _ => half_angle.cos(),
                    };
                    grid.push([contact1, mid_cp, contact2]);
                    section_weights.push(apex_weight);
                }
            }

            // A transverse planar runout cuts the cylinder obliquely. Reuse the
            // pre-pass contacts that were intersected with that plane; the edge
            // between them is recorded as an analytic ellipse below.
            for (row, vertex) in [(0, edge.start()), (n_v - 1, edge.end())] {
                let runs_out = foot_corners.contains_key(&vertex.index())
                    || planar_runout_planes.contains_key(&(edge_id.index(), vertex.index()))
                    || wall_runouts.contains_key(&(edge_id.index(), vertex.index()))
                    || split_runouts
                        .get(&vertex.index())
                        .is_some_and(|split| split.edge == edge_id.index());
                if runs_out
                    && let (Some(&contact1), Some(&contact2)) = (
                        fillet_contact_map.get(&(vertex.index(), edge_id.index(), f1.index())),
                        fillet_contact_map.get(&(vertex.index(), edge_id.index(), f2.index())),
                    )
                {
                    grid[row][0] = contact1;
                    grid[row][2] = contact2;
                }
            }

            // G1 chain continuity: at chain junction vertices, snap contact points
            // to match the adjacent fillet strip's endpoints for G1 continuity.
            let start_vi = edge.start().index();
            let end_vi = edge.end().index();
            // The cached pair is in the previous strip's face order, which
            // need not be this strip's: across a tangent seam the two strips
            // do not even share a face pair. Snap each contact to whichever
            // cached point is nearer rather than trusting the order.
            let snap_nearest = |row: &mut [Point3; 3], cached: (Point3, Point3)| {
                let (c1, c2) = cached;
                let straight = (row[0] - c1).length() + (row[2] - c2).length();
                let crossed = (row[0] - c2).length() + (row[2] - c1).length();
                if straight <= crossed {
                    row[0] = c1;
                    row[2] = c2;
                } else {
                    row[0] = c2;
                    row[2] = c1;
                }
            };
            if g1_chain_vertices.contains(&start_vi) {
                if let Some(&cached) = g1_contact_cache.get(&start_vi) {
                    // Snap this strip's start to match the previous strip's end.
                    snap_nearest(&mut grid[0], cached);
                } else {
                    // First strip at this junction — cache for the next strip.
                    g1_contact_cache.insert(start_vi, (grid[0][0], grid[0][2]));
                }
            }
            if g1_chain_vertices.contains(&end_vi) {
                let last = n_v - 1;
                if let Some(&cached) = g1_contact_cache.get(&end_vi) {
                    snap_nearest(&mut grid[last], cached);
                } else {
                    g1_contact_cache.insert(end_vi, (grid[last][0], grid[last][2]));
                }
            }

            // Build the fillet surface from the cross-section grid.
            let contact1_start = grid[0][0];
            let contact2_start = grid[0][2];
            let contact1_end = grid[n_v - 1][0];
            let contact2_end = grid[n_v - 1][2];

            let strip_wire = vec![contact1_start, contact2_start, contact2_end, contact1_end];

            // A straight edge between two planes sweeps an exact right circular
            // cylinder. Emit it as one — a NURBS stripe here would be an analytic
            // result thrown away, and it also flattens the stripe's two end
            // sections into chords, which the mating cap then inherits.
            // `CylindricalFace` mints those ends as `Circle` edges instead, and the
            // assembler shares them with the trimmed cap.
            if n_v == 2
                && both_planar
                && let Some(cylinder) = rolling_ball_cylinder(
                    [contact1_start, contact2_start, contact2_end, contact1_end],
                    n1_start,
                    edge_dir,
                    radius,
                    tol,
                )
            {
                let mut kinks: Vec<(Point3, Point3, Point3)> = Vec::new();
                for (vertex, start, end) in [
                    (edge.start(), contact1_start, contact2_start),
                    (edge.end(), contact1_end, contact2_end),
                ] {
                    if let Some(step) = mitre_steps
                        .get(&vertex.index())
                        .filter(|step| step.upper_edge == edge_id)
                    {
                        // An oblique mitre's upper stripe: the mitre's
                        // ellipse up to the kink, then its section by the
                        // lower wall (a circle when that wall is square to
                        // the stripe, which the assembly mints itself).
                        let planes = step.upper_end_planes(f1);
                        for (plane, a, b) in
                            [(planes[0], start, step.kink), (planes[1], step.kink, end)]
                        {
                            let (_, va) = cylinder.project_point(a);
                            let (_, vb) = cylinder.project_point(b);
                            if let Some((curve, trim)) =
                                cylinder_plane_ellipse(&cylinder, plane, a, b, tol)
                            {
                                analytic_boundary_curves.push(
                                    crate::boolean::BoundaryCurveOverride {
                                        start: a,
                                        end: b,
                                        curve,
                                        trim,
                                    },
                                );
                            } else if (va - vb).abs() > tol.linear {
                                return Err(crate::OperationsError::InvalidInput {
                                    reason: "oblique mitre end is neither a circle nor an \
                                             ellipse of the stripe"
                                        .into(),
                                });
                            }
                        }
                        let offset = step.kink - cylinder.origin();
                        let axis = cylinder.axis();
                        if ((offset - axis * offset.dot(axis)).length() - radius).abs() > tol.linear
                        {
                            return Err(crate::OperationsError::InvalidInput {
                                reason: "oblique mitre kink is off the stripe".into(),
                            });
                        }
                        kinks.push((start, end, step.kink));
                    } else if let Some(split) = split_runouts
                        .get(&vertex.index())
                        .filter(|split| split.edge == edge_id.index())
                    {
                        // Each half of the end boundary is the section by its
                        // own side plane: an ellipse, or a circle the
                        // assembly mints itself when that plane is
                        // transverse. Anything else is not this cylinder's
                        // runout and must not be chorded.
                        for (plane, a, b) in [
                            (split.planes[0], start, split.kink),
                            (split.planes[1], split.kink, end),
                        ] {
                            let (_, va) = cylinder.project_point(a);
                            let (_, vb) = cylinder.project_point(b);
                            if let Some((curve, trim)) =
                                cylinder_plane_ellipse(&cylinder, plane, a, b, tol)
                            {
                                analytic_boundary_curves.push(
                                    crate::boolean::BoundaryCurveOverride {
                                        start: a,
                                        end: b,
                                        curve,
                                        trim,
                                    },
                                );
                            } else if (va - vb).abs() > tol.linear {
                                return Err(crate::OperationsError::InvalidInput {
                                    reason: "two-plane fillet runout section is neither a \
                                             circle nor an ellipse of the stripe"
                                        .into(),
                                });
                            }
                        }
                        let offset = split.kink - cylinder.origin();
                        let axis = cylinder.axis();
                        if ((offset - axis * offset.dot(axis)).length() - radius).abs() > tol.linear
                        {
                            return Err(crate::OperationsError::InvalidInput {
                                reason: "two-plane fillet runout kink is off the stripe".into(),
                            });
                        }
                        kinks.push((start, end, split.kink));
                    } else if let Some(&plane) =
                        planar_runout_planes.get(&(edge_id.index(), vertex.index()))
                        && let Some((curve, trim)) =
                            cylinder_plane_ellipse(&cylinder, plane, start, end, tol)
                    {
                        analytic_boundary_curves.push(crate::boolean::BoundaryCurveOverride {
                            start,
                            end,
                            curve,
                            trim,
                        });
                    } else if floor_mitres.contains(&edge_id.index())
                        || (mitered && mitre_runouts.contains(&(edge_id.index(), vertex.index())))
                    {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: if mitered {
                                "mitre needs an exact elliptical section"
                            } else {
                                "floor mitre needs an exact elliptical section"
                            }
                            .into(),
                        });
                    } else if let Some(kink) = wall_runouts
                        .get(&(edge_id.index(), vertex.index()))
                        .and_then(|run| run.kink)
                    {
                        // The wall's seam crosses this end: its foot splits
                        // the end boundary, whose pieces the wall published.
                        kinks.push((start, end, kink));
                    }
                }
                // `grid[0][1]` is the original sharp-edge point, which sits on the
                // far side of the axis from the material — so the radial direction
                // through it is the stripe's own outward direction, and is
                // well-conditioned for any dihedral this loop did not already skip.
                let (u, v) = cylinder.project_point(grid[0][1]);
                let outward = cylinder.normal(u, v);
                // A wire is stored counter-clockwise about its surface's OWN
                // normal, with `reversed` recording that the solid is on the other
                // side. The NURBS stripe gets that for free — its (u, v) grid runs
                // contact1→contact2 by edge start→end, so `[c1s, c2s, c2e, c1e]` is
                // always counter-clockwise about the normal that grid induces. A
                // cylinder's normal is instead fixed outward-radial, which that
                // grid normal matches only for half the strips (it depends on which
                // neighbour is face 1 and which way the edge runs). Wind the wire to
                // suit, or every shared edge of the stripe is traversed the same way
                // by both its faces and the shell reads as inconsistently oriented.
                let grid_normal =
                    (contact2_start - contact1_start).cross(contact1_end - contact1_start);
                let strip_wire = if grid_normal.dot(outward) >= 0.0 {
                    strip_wire
                } else {
                    vec![contact2_start, contact1_start, contact1_end, contact2_end]
                };
                // A two-plane runout end gains its kink between its contacts.
                let strip_wire = if kinks.is_empty() {
                    strip_wire
                } else {
                    let mut wire = Vec::with_capacity(strip_wire.len() + kinks.len());
                    for (i, &a) in strip_wire.iter().enumerate() {
                        wire.push(a);
                        let b = strip_wire[(i + 1) % strip_wire.len()];
                        if let Some(&(_, _, kink)) = kinks.iter().find(|(p, q, _)| {
                            let same = |x: Point3, y: Point3| (x - y).length() <= tol.linear;
                            (same(*p, a) && same(*q, b)) || (same(*p, b) && same(*q, a))
                        }) {
                            wire.push(kink);
                        }
                    }
                    wire
                };
                push_face_spec(
                    &mut all_specs,
                    &mut all_spec_origins,
                    FaceSpec::CylindricalFace {
                        vertices: strip_wire,
                        cylinder,
                        // Convex blends put the material inside the cylinder, so the
                        // outward-radial normal already faces out; a concave one is
                        // rounded from the far side and needs the flip.
                        reversed: outward.dot(bisector_ref) > 0.0,
                        inner_wires: vec![],
                    },
                    FaceSpecOrigin::Generated(vec![f1, f2]),
                );
                record_strip_contacts(
                    &mut vertex_contacts,
                    (edge.start().index(), edge.end().index()),
                    (f1.index(), f2.index()),
                    [contact1_start, contact2_start, contact1_end, contact2_end],
                );
                blended_edges.insert(edge_id.index());
                continue;
            }

            if mitered || floor_mitres.contains(&edge_id.index()) {
                return Err(crate::OperationsError::InvalidInput {
                    reason: if mitered {
                        "mitre needs an exact cylindrical stripe"
                    } else {
                        "floor mitre needs an exact cylindrical stripe"
                    }
                    .into(),
                });
            }
            // A two-plane runout is built only on the exact cylinder above.
            if [edge.start(), edge.end()].iter().any(|vertex| {
                split_runouts
                    .get(&vertex.index())
                    .is_some_and(|split| split.edge == edge_id.index())
            }) {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "two-plane fillet runout needs an exact cylindrical stripe".into(),
                });
            }
            // So is a runout onto a cylindrical wall: its end boundary is
            // where the two cylinders cross.
            if [edge.start(), edge.end()]
                .iter()
                .any(|vertex| wall_runouts.contains_key(&(edge_id.index(), vertex.index())))
            {
                return Err(crate::OperationsError::InvalidInput {
                    reason:
                        "fillet runout onto a cylindrical wall needs an exact cylindrical stripe"
                            .into(),
                });
            }

            // At the band's own radius that torus has no ring: the ball's
            // centre stays on the band's axis and the stripe is the sphere
            // triangle between the arc's centre and the two band contacts,
            // bounded by three great circles. A loft through it would be the
            // only approximate face of an otherwise exact blend.
            if !both_planar
                && let Some(cap) = crate::fillet::arc_torus::arc_stripe_sphere(
                    &edge_curve,
                    surf1,
                    surf2,
                    [contact1_start, contact2_start, contact2_end, contact1_end],
                    {
                        let mid = grid[n_v / 2];
                        if matches!(surf1, FaceSurface::Plane { .. }) {
                            mid[2]
                        } else {
                            mid[0]
                        }
                    },
                    radius,
                    tol,
                )
            {
                let [band_start, band_end] = cap.band;
                let outward =
                    ((cap.pole - cap.centre) + (band_start - cap.centre) + (band_end - cap.centre))
                        .normalize()
                        .unwrap_or(bisector_ref);
                // Wound counter-clockwise about the sphere's outward radial,
                // the winding `SphereCapFace` stores.
                let corners = if (band_start - cap.pole)
                    .cross(band_end - cap.pole)
                    .dot(outward)
                    >= 0.0
                {
                    [cap.pole, band_start, band_end]
                } else {
                    [cap.pole, band_end, band_start]
                };
                if let Some(spec) =
                    build_sphere_cap(&corners, cap.centre, outward.dot(bisector_ref) > 0.0)
                {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        spec,
                        FaceSpecOrigin::Generated(vec![f1, f2]),
                    );
                    record_strip_contacts(
                        &mut vertex_contacts,
                        (edge.start().index(), edge.end().index()),
                        (f1.index(), f2.index()),
                        [contact1_start, contact2_start, contact1_end, contact2_end],
                    );
                    blended_edges.insert(edge_id.index());
                    continue;
                }
            }

            // An arc between a plane and a coaxial cylinder sweeps an exact
            // torus: emit it with its four seam circles rather than a loft,
            // which would leave the plane's contact arc a chord.
            if !both_planar
                && let Some(arc) = crate::fillet::arc_torus::arc_stripe_torus(
                    &edge_curve,
                    surf1,
                    surf2,
                    [contact1_start, contact2_start, contact2_end, contact1_end],
                    radius,
                    tol,
                )
            {
                let pushed = analytic_boundary_curves.len();
                let mut seams_ok = true;
                // The spine's own midpoint says which way round the arc runs:
                // the two contact seams are coaxial with it, so the seam point
                // at its angle lies on each, and an arc of half a turn or more
                // (a boss foot's round) keeps its span instead of its short
                // complement. The section seams are quarter turns.
                let spine_mid = edge_domain.map(|(lo, hi)| {
                    edge_curve.evaluate_with_endpoints(0.5 * (lo + hi), p_start, p_end)
                });
                for (index, (circle, start, end)) in arc.seams.iter().enumerate() {
                    let oriented = match spine_mid {
                        Some(mid) if index < 2 => {
                            crate::fillet::notch_torus::oriented_seam_through(
                                circle,
                                *start,
                                *end,
                                circle.evaluate(circle.project(mid)),
                            )
                        }
                        _ => crate::fillet::notch_torus::oriented_seam(circle, *start, *end),
                    };
                    let Some((circle, trim)) = oriented else {
                        seams_ok = false;
                        break;
                    };
                    analytic_boundary_curves.push(crate::boolean::BoundaryCurveOverride {
                        start: *start,
                        end: *end,
                        curve: EdgeCurve::Circle(circle),
                        trim,
                    });
                }
                if seams_ok {
                    // Probe the normal mid-section: both start contacts lie on
                    // one section arc, so their midpoint projects onto the
                    // stripe. The four corners' centroid does not: across a
                    // quarter turn the chord pulls it to the far side of the
                    // tube.
                    let probe = Point3::new(
                        (contact1_start.x() + contact2_start.x()) * 0.5,
                        (contact1_start.y() + contact2_start.y()) * 0.5,
                        (contact1_start.z() + contact2_start.z()) * 0.5,
                    );
                    let (u, v) = arc.torus.project_point(probe);
                    let parametric_normal = arc.torus.normal(u, v);
                    // Wound counter-clockwise about the torus's own normal, as
                    // the cylinder branch above does for its radial normal.
                    // The way along the stripe is read toward the spine's
                    // midpoint, not its end: past half a turn the chord to the
                    // end points back against the travel and would wind the
                    // face inside out. Under half a turn both agree.
                    let along =
                        spine_mid.map_or(contact1_end - contact1_start, |mid| mid - p_start);
                    let grid_normal = (contact2_start - contact1_start).cross(along);
                    let vertices = if grid_normal.dot(parametric_normal) >= 0.0 {
                        strip_wire
                    } else {
                        vec![contact2_start, contact1_start, contact1_end, contact2_end]
                    };
                    arc_torus_specs.push(all_specs.len());
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::Surface {
                            vertices,
                            surface: FaceSurface::Torus(arc.torus),
                            reversed: parametric_normal.dot(bisector_ref) > 0.0,
                            inner_wires: vec![],
                        },
                        FaceSpecOrigin::Generated(vec![f1, f2]),
                    );
                    record_strip_contacts(
                        &mut vertex_contacts,
                        (edge.start().index(), edge.end().index()),
                        (f1.index(), f2.index()),
                        [contact1_start, contact2_start, contact1_end, contact2_end],
                    );
                    blended_edges.insert(edge_id.index());
                    continue;
                }
                analytic_boundary_curves.truncate(pushed);
            }

            // The lofted strip's wire runs straight between its corner
            // contacts, and a planar neighbour is rebuilt as the polygon those
            // corners span. Along a curved edge whose contact on a plane is
            // itself curved and that no exact branch above took, that is a
            // chord across the true contact: a squared cap and a strip that
            // is not bounded by its own edges, which still closes, validates
            // and lands inside the volume envelope. (Quarter arcs of a rim
            // filleted at half its radius or more reached here until the
            // torus branch took spindle tori.) Refuse it.
            // An oblique arc is bounded by its two contact ellipses instead:
            // the plane's, cut from the cylinder the plane contacts lie on,
            // and the band's, cut from the band by the plane its contacts
            // lie in.
            if oblique_arc.is_some() {
                let (plane, band, band_face, plane_ends, band_ends, band_mid) =
                    if let (FaceSurface::Plane { normal, d }, FaceSurface::Cylinder(band)) =
                        (surf1, surf2)
                    {
                        (
                            (*normal, *d),
                            band,
                            f2,
                            (contact1_start, contact1_end),
                            (contact2_start, contact2_end),
                            grid[n_v / 2][2],
                        )
                    } else if let (FaceSurface::Cylinder(band), FaceSurface::Plane { normal, d }) =
                        (surf1, surf2)
                    {
                        (
                            (*normal, *d),
                            band,
                            f1,
                            (contact2_start, contact2_end),
                            (contact1_start, contact1_end),
                            grid[n_v / 2][0],
                        )
                    } else {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: "oblique arc stripe lost its plane and band".into(),
                        });
                    };
                let band_outward_radial = !face_reversed
                    .get(&band_face.index())
                    .copied()
                    .unwrap_or(false);
                let side = if concave_curved_edges.contains(&edge_id.index()) {
                    1.0
                } else {
                    -1.0
                };
                let plane_ellipse = crate::fillet::oblique_arc::plane_contact_cylinder(
                    band,
                    band_outward_radial,
                    plane.0,
                    side,
                    radius,
                )
                .and_then(|carrier| {
                    cylinder_plane_ellipse(&carrier, plane, plane_ends.0, plane_ends.1, tol)
                });
                let band_ellipse = (band_mid - band_ends.0)
                    .cross(band_ends.1 - band_ends.0)
                    .normalize()
                    .ok()
                    .and_then(|normal| {
                        cylinder_plane_ellipse(
                            band,
                            (normal, dot_normal_point(normal, band_ends.0)),
                            band_ends.0,
                            band_ends.1,
                            tol,
                        )
                    });
                let (Some((plane_curve, plane_trim)), Some((band_curve, band_trim))) =
                    (plane_ellipse, band_ellipse)
                else {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "oblique arc stripe contacts are not the ellipses of its \
                                 plane and band"
                            .into(),
                    });
                };
                analytic_boundary_curves.push(crate::boolean::BoundaryCurveOverride {
                    start: plane_ends.0,
                    end: plane_ends.1,
                    curve: plane_curve,
                    trim: plane_trim,
                });
                analytic_boundary_curves.push(crate::boolean::BoundaryCurveOverride {
                    start: band_ends.0,
                    end: band_ends.1,
                    curve: band_curve,
                    trim: band_trim,
                });
            }
            if n_v > 2 && oblique_arc.is_none() {
                let limit = (radius * 1e-3).max(1e-6);
                for (side, surface) in [(0, surf1), (2, surf2)] {
                    if !matches!(surface, FaceSurface::Plane { .. }) {
                        continue;
                    }
                    let sag = planar_contact_chord_sag(&grid, side);
                    if sag > limit {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: format!(
                                "the rolling-ball engine would bound a curved planar contact \
                                 with a straight chord (sag {sag:.3e} > {limit:.3e})"
                            ),
                        });
                    }
                }
            }

            let fillet_surface = if n_v == 2 {
                // Line edge: exact rational quadratic arc × linear.
                let arc_half = half_angle;
                let w_mid = arc_half.cos();
                NurbsSurface::new(
                    2,
                    1,
                    vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                    vec![0.0, 0.0, 1.0, 1.0],
                    vec![
                        vec![contact1_start, contact1_end],
                        vec![grid[0][1], grid[1][1]],
                        vec![contact2_start, contact2_end],
                    ],
                    vec![vec![1.0, 1.0], vec![w_mid, w_mid], vec![1.0, 1.0]],
                )
                .map_err(crate::OperationsError::Math)?
            } else {
                // Curved edge: exact rational arcs at every station, lofted
                // through the stations.
                loft_arc_sections(&grid, &section_weights).map_err(crate::OperationsError::Math)?
            };

            // The fillet strip's outward normal must point away from the solid
            // interior.  `bisector_ref` points from the edge toward the material
            // (interior), so the surface is reversed when its natural normal agrees
            // with the bisector.  Setting `reversed` here (instead of patching the
            // assembled shell afterwards) keeps the flag attached to the spec, which
            // survives face reordering and merging in assembly.
            let strip_normal = fillet_surface.normal(0.5, 0.5).unwrap_or(bisector_ref);
            let strip_reversed = strip_normal.dot(bisector_ref) > 0.0;

            push_face_spec(
                &mut all_specs,
                &mut all_spec_origins,
                FaceSpec::Surface {
                    vertices: strip_wire,
                    surface: FaceSurface::Nurbs(fillet_surface),
                    reversed: strip_reversed,
                    inner_wires: vec![],
                },
                FaceSpecOrigin::Generated(vec![f1, f2]),
            );

            record_strip_contacts(
                &mut vertex_contacts,
                (edge.start().index(), edge.end().index()),
                (f1.index(), f2.index()),
                [contact1_start, contact2_start, contact1_end, contact2_end],
            );
            blended_edges.insert(edge_id.index());
        }

        // Every edge the CALLER named must carry a blend. An edge dropped by the
        // manifold filter in Phase 2 or skipped by any of Phase 4's `continue`s
        // reaches here unblended, and the assembly below would still produce a
        // closed, valid, plausibly-sized solid — one the caller has no way to tell
        // apart from the blend it asked for. Report it instead; the dispatcher can
        // then try another engine, and if none succeeds the caller hears which
        // edges were missed rather than receiving a quiet subset.
        {
            let mut missing: Vec<EdgeId> = Vec::new();
            for &requested in edges {
                if blended_edges.contains(&requested.index())
                    || missing.iter().any(|e| e.index() == requested.index())
                {
                    continue;
                }
                missing.push(requested);
            }
            if !missing.is_empty() {
                return Err(crate::OperationsError::Blend(
                    remus_blend::BlendError::EdgesNotBlended {
                        edges: missing,
                        reason: "the rolling-ball engine produced no blend surface for them \
                             (non-manifold edge, unreadable surface normal, or a dihedral \
                             too flat to round)"
                            .into(),
                    },
                ));
            }
        }

        // Phase 5b: Build vertex blend patches at junctions where 2+ fillet edges meet.
        // At such a vertex, each fillet strip contributes contact points on two faces.
        // Two fillet strips that share a face will have contact points on that face that
        // are at the same position (both offset R from the vertex along the face).
        // We deduplicate by face, giving exactly N unique contact points for N fillet edges.
        // For 3+ edges these points form a polygon closed by an analytic sphere cap;
        // for exactly 2 edges they form a four-sided patch that also picks up the
        // preserved point on the unfilleted edge (see the fillet_count == 2 branch).
        for vi in corner_order {
            // An oblique mitre needs no corner face: its stripes' ends and
            // the lower wall's step close it.
            if mitre_steps.contains_key(&vi) {
                continue;
            }
            let Some(contacts) = vertex_contacts.get(&vi) else {
                continue;
            };
            let fillet_count = vertex_fillet_edges.get(&vi).map_or(0, Vec::len);
            // A foot corner closes with its horn torus, bounded by the two
            // stripes' end sections and the base arc; it never falls through
            // to the ball paths below.
            if let Some(corner) = foot_corners.get(&vi) {
                let geometry = &corner.geometry;
                let Some((loop_points, arcs)) = geometry.boundary(tol) else {
                    let vertex = topo.edge(corner.edges[0]).ok().and_then(|edge| {
                        [edge.start(), edge.end()]
                            .into_iter()
                            .find(|candidate| candidate.index() == vi)
                    });
                    return Err(vertex.map_or_else(
                        || crate::OperationsError::Unsupported {
                            operation: "fillet",
                            reason: "foot torus corner failed to emit".to_owned(),
                        },
                        |vertex| {
                            crate::OperationsError::Blend(
                                remus_blend::BlendError::UnsupportedVertexBlend {
                                    vertex,
                                    stripes: fillet_count,
                                },
                            )
                        },
                    ));
                };
                push_face_spec(
                    &mut all_specs,
                    &mut all_spec_origins,
                    FaceSpec::Surface {
                        vertices: loop_points,
                        surface: FaceSurface::Torus(geometry.torus.clone()),
                        // The torus's own normal points into the added
                        // material, away from the ball.
                        reversed: true,
                        inner_wires: vec![],
                    },
                    FaceSpecOrigin::Generated(vec![corner.cap, corner.walls[0], corner.walls[1]]),
                );
                for (circle, trim, start, end) in arcs {
                    analytic_boundary_curves.push(crate::boolean::BoundaryCurveOverride {
                        start,
                        end,
                        curve: EdgeCurve::Circle(circle),
                        trim,
                    });
                }
                continue;
            }

            // Deduplicate contact points by spatial proximity.
            // At a 3-edge box corner, 6 contact entries collapse to 3 unique positions
            // (each position is shared by two fillet strips on different faces).
            let mut blend_points: Vec<Point3> = Vec::new();
            for &(_face_idx, pt) in contacts {
                let already = blend_points
                    .iter()
                    .any(|existing| (*existing - pt).length() < tol.linear);
                if !already {
                    blend_points.push(pt);
                }
            }
            if mitered && blend_points.len() != 2 {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "mitered runs must share both section endpoints".into(),
                });
            }
            if blend_points.len() < 3 {
                continue;
            }
            let mut corner_sources: Vec<FaceId> = contacts
                .iter()
                .filter_map(|(face_index, _)| {
                    shell_face_ids
                        .iter()
                        .copied()
                        .find(|face| face.index() == *face_index)
                })
                .collect();
            corner_sources.compact_sort_by_key(|face| face.index());
            corner_sources.dedup();
            let corner_origin = if corner_sources.is_empty() {
                FaceSpecOrigin::Unattributed
            } else {
                FaceSpecOrigin::Generated(corner_sources)
            };

            // Mixed-notch torus corner: emit the exact torus patch with its
            // four analytic seam overrides and skip every ball/runout path
            // below for this vertex. Stripe spans, contact maps, and support
            // trims already account for the R-setback stations; the assembly
            // shares each seam circle with the stripe or cap that mints it.
            // The loop runs CCW about the parametric normal (reversed when
            // the cross product says otherwise) for the notch and the
            // rib-base mirror alike; the overrides match bidirectionally.
            if let Some((torus, dirs, singleton_pos)) = torus_corners.get(&vi) {
                // Fail-closed vertex resolution for the typed refusal below.
                let torus_vertex_id: Option<VertexId> =
                    vertex_fillet_edges.get(&vi).and_then(|incident| {
                        incident.iter().find_map(|edge_id| {
                            let edge = topo.edge(*edge_id).ok()?;
                            [edge.start(), edge.end()]
                                .into_iter()
                                .find(|candidate| candidate.index() == vi)
                        })
                    });
                let unsupported = |vertex: Option<VertexId>| {
                    if let Some(vertex) = vertex {
                        crate::OperationsError::Blend(
                            remus_blend::BlendError::UnsupportedVertexBlend {
                                vertex,
                                stripes: fillet_count,
                            },
                        )
                    } else {
                        crate::OperationsError::Unsupported {
                            operation: "fillet",
                            reason: "mixed-notch torus corner failed to emit".to_owned(),
                        }
                    }
                };
                // A torus-qualified vertex must never fall through to the
                // legacy ball paths below: the wholly-planar refusal above
                // was skipped for it, so any emission failure is a typed
                // refusal, never a silent normal-sum ball.
                // The pair is the majority side (complement of the singleton),
                // for both the notch and the rib mirror.
                let pair_pos: Vec<usize> = (0..3).filter(|i| *i != *singleton_pos).collect();
                let [Some(&pa), Some(&pb)] = [pair_pos.first(), pair_pos.get(1)] else {
                    return Err(unsupported(torus_vertex_id));
                };
                let (Some(&dir_a), Some(&dir_b), Some(&dir_c)) =
                    (dirs.get(pa), dirs.get(pb), dirs.get(*singleton_pos))
                else {
                    return Err(unsupported(torus_vertex_id));
                };
                if let Some(arcs) = crate::fillet::notch_torus::seam_arcs(
                    torus,
                    dir_a,
                    dir_b,
                    dir_c,
                    torus.mirror,
                    tol,
                ) {
                    // Loop order M1 -> B1 -> B2 -> M2, oriented CCW about
                    // the torus parametric normal at the patch centroid
                    // (the face convention, notch and mirror alike); the
                    // seam overrides match bidirectionally. The rib-base
                    // mirror's outward is the negated parametric normal
                    // (the ring sits in rib material), so its face is
                    // marked reversed.
                    let (m1, b1, b2, m2) = (torus.m1, torus.b1, torus.b2, torus.m2);
                    // The tangency span may cross coplanar cap seams (a
                    // fused-flush lip splits the cap plane): split it there
                    // so each cap face adopts its half (same source Phase 3
                    // used, so the split vertices coincide exactly).
                    let s4 = &arcs[3];
                    let mut tangency_chain = vec![s4.start];
                    tangency_chain.extend(tangency_qs(
                        topo,
                        solid,
                        &edge_to_faces,
                        &target_set,
                        torus,
                        dirs,
                        *singleton_pos,
                        tol,
                    ));
                    tangency_chain.push(s4.end);
                    let centroid = Point3::new(
                        (m1.x() + b1.x() + b2.x() + m2.x()) * 0.25,
                        (m1.y() + b1.y() + b2.y() + m2.y()) * 0.25,
                        (m1.z() + b1.z() + b2.z() + m2.z()) * 0.25,
                    );
                    let Ok(loop_normal) = ((b1 - m1).cross(b2 - m1)).normalize() else {
                        return Err(unsupported(torus_vertex_id));
                    };
                    let (pu, pv) = torus.torus.project_point(centroid);
                    let parametric_normal = torus.torus.normal(pu, pv);
                    let mut loop_verts = vec![m1];
                    // Analytic seam spans for the override bag below (the
                    // tangency span contributes one override per
                    // coplanar-split sub-arc); loop_verts consumes the
                    // chain afterwards.
                    let mut span_arcs: Vec<(&remus_math::curves::Circle3D, Point3, Point3)> =
                        vec![(&arcs[0].circle, arcs[0].start, arcs[0].end)];
                    for w in tangency_chain.windows(2) {
                        span_arcs.push((&s4.circle, w[0], w[1]));
                    }
                    span_arcs.push((&arcs[1].circle, arcs[1].start, arcs[1].end));
                    span_arcs.push((&arcs[2].circle, arcs[2].start, arcs[2].end));
                    loop_verts.extend(tangency_chain);
                    loop_verts.push(m2);
                    // tangency_chain is [b1, Q..., b2], so the loop holds
                    // [m1, b1, Q..., b2, m2] before orientation below.
                    if loop_normal.dot(parametric_normal) < 0.0 {
                        loop_verts.reverse();
                    }
                    let pushed_specs = all_specs.len();
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        FaceSpec::Surface {
                            vertices: loop_verts,
                            surface: FaceSurface::Torus(torus.torus.clone()),
                            reversed: torus.mirror,
                            inner_wires: vec![],
                        },
                        corner_origin.clone(),
                    );
                    // Analytic seam overrides (assembly mints each circle
                    // once; neighbours pick them up by sharing).
                    let pushed = analytic_boundary_curves.len();
                    let mut overrides_ok = true;
                    for (circle, start, end) in span_arcs {
                        let Some((circle, trim)) =
                            crate::fillet::notch_torus::oriented_seam(circle, start, end)
                        else {
                            overrides_ok = false;
                            break;
                        };
                        analytic_boundary_curves.push(crate::boolean::BoundaryCurveOverride {
                            start,
                            end,
                            curve: EdgeCurve::Circle(circle),
                            trim,
                        });
                    }
                    if overrides_ok {
                        // A ledge corner closes the torus's pair-B end section
                        // (arc M2 -> B2, minted by the override above) with the
                        // planar ledge back to P on the sharp edge.
                        if let Some(ledge) = ledge_corners.get(&vi) {
                            let (p, m2, b2) = (ledge.p, torus.m2, torus.b2);
                            let vertices = if (m2 - p).cross(b2 - p).dot(ledge.outward) >= 0.0 {
                                vec![p, m2, b2]
                            } else {
                                vec![p, b2, m2]
                            };
                            push_face_spec(
                                &mut all_specs,
                                &mut all_spec_origins,
                                FaceSpec::Planar {
                                    vertices,
                                    normal: ledge.outward,
                                    d: dot_normal_point(ledge.outward, p),
                                    inner_wires: vec![],
                                },
                                corner_origin.clone(),
                            );
                        }
                        continue;
                    }
                    // Override failure: retract the spec and refuse. Falling
                    // through to the legacy paths would emit a silent
                    // normal-sum ball here (the planar refusal was skipped
                    // for torus vertices above) — never a silent gap.
                    analytic_boundary_curves.truncate(pushed);
                    all_specs.truncate(pushed_specs);
                    all_spec_origins.truncate(pushed_specs);
                    return Err(unsupported(torus_vertex_id));
                }
                // Seam construction itself failed: same typed refusal, never
                // the legacy ball.
                return Err(unsupported(torus_vertex_id));
            }

            // The original (about to be rounded away) vertex position.
            let original_vertex = face_polygons
                .values()
                .flat_map(|fp| {
                    fp.vertex_ids
                        .iter()
                        .zip(fp.positions.iter())
                        .filter(|(vid, _)| vid.index() == vi)
                        .map(|(_, pos)| *pos)
                })
                .next();

            // The corner ball: radius `radius`, nestled into this vertex tangent to
            // every face the strips contact. Its centre is the vertex offset one
            // radius along each of those faces' outward normals — subtracting on a
            // convex corner, adding on a concave one. Every patch below is built
            // and oriented against it, so it is computed once here.
            let mut face_normals: Vec<Vec3> = Vec::new();
            for &(face_idx, _) in contacts {
                if let Some(poly) = face_polygons.get(&face_idx) {
                    let n = poly.normal;
                    if !face_normals.iter().any(|e| (*e - n).length() < 1e-10) {
                        face_normals.push(n);
                    }
                }
            }
            let normal_sum = face_normals.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, n| {
                Vec3::new(a.x() + n.x(), a.y() + n.y(), a.z() + n.z())
            });
            let fillet_edges = vertex_fillet_edges
                .get(&vi)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            let is_concave = corner_is_concave(topo, vi, fillet_edges, normal_sum)?;
            let offset_sign = if is_concave { 1.0 } else { -1.0 };
            let sphere_center = exact_corner_balls.get(&vi).copied().or_else(|| {
                original_vertex.map(|v_pos| {
                    Point3::new(
                        v_pos.x() + offset_sign * radius * normal_sum.x(),
                        v_pos.y() + offset_sign * radius * normal_sum.y(),
                        v_pos.z() + offset_sign * radius * normal_sum.z(),
                    )
                })
            });

            let centroid = {
                let sum = blend_points
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |acc, p| {
                        Vec3::new(acc.x() + p.x(), acc.y() + p.y(), acc.z() + p.z())
                    });
                #[allow(clippy::cast_precision_loss)]
                let count = blend_points.len() as f64;
                Point3::new(sum.x() / count, sum.y() / count, sum.z() / count)
            };

            // Which way is OUT of the finished solid here? Away from the corner
            // ball's centre: the material is the ball's side of the patch.
            //
            // This used to be "away from the original vertex", which is exactly
            // backwards on a convex corner — rounding it REMOVES the vertex, so the
            // vertex ends up OUTSIDE the new surface and outward points toward it.
            // Every corner patch was therefore emitted inside out. The shell still
            // closed and `validate_solid` still passed (wire winding against face
            // normal is only a Warning), but the patch shaded and exported
            // inverted, and the divergence-theorem volume integral counted its
            // contribution with the wrong sign — which is the whole of the reported
            // "corner blends over-remove material". No material was over-cut; one
            // face per corner was inside out.
            let outward_ref = match (sphere_center, original_vertex) {
                (Some(centre), _) => {
                    let radial = centroid - centre;
                    if is_concave { -radial } else { radial }
                }
                (None, Some(v_pos)) => v_pos - centroid,
                (None, None) => Vec3::new(0.0, 0.0, 0.0),
            };

            let e1 = blend_points[1] - blend_points[0];
            let e2 = blend_points[2] - blend_points[0];
            let Ok(raw_normal) = e1.cross(e2).normalize() else {
                continue; // Degenerate (collinear points)
            };
            let blend_normal = if raw_normal.dot(outward_ref) < 0.0 {
                -raw_normal
            } else {
                raw_normal
            };

            // Two filleted edges meeting at this corner (sharing one face). The two
            // strips were set back and the third, unfilleted edge was preserved at
            // P (Phase 3). The gap is a four-sided region P–near1–far–near2: its two
            // straight P-edges meet the trimmed side faces and its two arc-edges
            // meet the strip ends.
            //
            // It is filled by the SAME eighth-sphere the 3-edge corner uses, plus
            // the planar ledge that closes it back to P — see
            // `build_two_edge_corner_exact`. (One patch spanning the whole gap was
            // tried first: being neither surface, it left the corner a few tenths
            // of a percent short of the closed form and cost the ball its exact
            // analytic form. It survives as the fallback for oblique corners.)
            if fillet_count == 2 {
                let mut built = false;
                if let (Some(&p_pt), Some(centre)) = (corner_preserved.get(&vi), sphere_center)
                    && blend_points.len() == 3
                {
                    // `far` is the contact on the face BOTH strips touch, so it is
                    // the one both strips reported and appears twice among the
                    // contact entries. (Falling back to "farthest from P" keeps the
                    // previous choice when no duplicate can be identified.)
                    let far_idx = (0..3)
                        .find(|&i| {
                            contacts
                                .iter()
                                .filter(|(_, pt)| (*pt - blend_points[i]).length() < tol.linear)
                                .count()
                                >= 2
                        })
                        .unwrap_or_else(|| {
                            (0..3)
                                .max_by(|&a, &b| {
                                    (blend_points[a] - p_pt)
                                        .length()
                                        .partial_cmp(&(blend_points[b] - p_pt).length())
                                        .unwrap_or(std::cmp::Ordering::Equal)
                                })
                                .unwrap_or(0)
                        });
                    let far = blend_points[far_idx];
                    let near: Vec<Point3> = (0..3)
                        .filter(|&i| i != far_idx)
                        .map(|i| blend_points[i])
                        .collect();

                    // Preferred: the exact two-face corner (ball octant + ledge).
                    // The approximating patch stays as the fallback for corners
                    // whose faces do not meet squarely.
                    if let Some(specs) = build_two_edge_corner_exact(
                        p_pt, near[0], far, near[1], centre, radius, is_concave, tol,
                    ) {
                        for spec in specs {
                            push_face_spec(
                                &mut all_specs,
                                &mut all_spec_origins,
                                spec,
                                corner_origin.clone(),
                            );
                        }
                        built = true;
                    } else if let Some(spec) =
                        build_two_edge_corner_patch(p_pt, near[0], far, near[1], centre, is_concave)
                    {
                        push_face_spec(
                            &mut all_specs,
                            &mut all_spec_origins,
                            spec,
                            corner_origin.clone(),
                        );
                        built = true;
                    }
                }
                if !built {
                    // The setback gap could not be closed (no preserved point on the
                    // unfilleted edge, contacts that didn't deduplicate to a triangle,
                    // or a degenerate patch). Surface it — the junction may be left
                    // non-watertight rather than failing silently.
                    log::warn!(
                        "2-edge fillet corner at vertex {vi}: corner patch not built \
                     (preserved={}, unique_contacts={}); junction may be non-watertight",
                        corner_preserved.contains_key(&vi),
                        blend_points.len()
                    );
                }
                continue;
            }

            // Order the blend points consistently (counter-clockwise when viewed from
            // the outward normal direction).
            // Build a local reference frame: normal + two tangent axes
            let ref_dir = (blend_points[0] - centroid)
                .normalize()
                .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
            let tangent_u = ref_dir;
            let tangent_v = blend_normal.cross(tangent_u);

            let mut indexed_points: Vec<(f64, Point3)> = blend_points
                .iter()
                .map(|p| {
                    let d = *p - centroid;
                    let angle = d.dot(tangent_v).atan2(d.dot(tangent_u));
                    (angle, *p)
                })
                .collect();
            indexed_points
                .compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

            let ordered_points: Vec<Point3> = indexed_points.into_iter().map(|(_, p)| p).collect();

            // Build an analytic spherical cap instead of a flat polygon.
            // The fillet sphere at a vertex corner is tangent to each adjacent
            // face.  Its center is the corner ball centre computed above: the
            // original vertex offset inward by R along each contact face's normal.
            if let Some(sphere_center) = sphere_center {
                // Three-face legacy corners may still use the established
                // equidistance qualification. Four or more faces require the
                // explicit all-plane solve above; a normal-sum estimate can happen
                // to be equidistant while carrying the wrong radius.
                let solved_radius = exact_corner_balls.contains_key(&vi).then_some(radius);
                // A cap is stored wound about its sphere's own radial normal
                // and marked reversed where the material is outside the ball,
                // so a concave corner's points run the other way round.
                let mut cap_points = ordered_points.clone();
                if is_concave {
                    cap_points.reverse();
                }
                if (cap_points.len() == 3 || solved_radius.is_some())
                    && let Some(spec) =
                        sphere_cap_on_ball(&cap_points, sphere_center, is_concave, solved_radius)
                {
                    push_face_spec(
                        &mut all_specs,
                        &mut all_spec_origins,
                        spec,
                        corner_origin.clone(),
                    );
                    continue;
                }

                if ordered_points.len() == 3 {
                    let p0 = ordered_points[0];
                    let p1 = ordered_points[1];
                    let p2 = ordered_points[2];

                    // Helper: compute the tangent-intersection control point and
                    // weight for a rational quadratic Bézier circular arc from a to b
                    // on the sphere.  The middle CP sits at distance r/cos(θ/2) from
                    // center (the tangent intersection), and the weight is cos(θ/2).
                    let arc_mid_and_weight =
                        |a: Point3, b: Point3| rational_arc_control_point(sphere_center, a, b);

                    // Compute per-edge arc midpoints and weights.
                    if let (Some((m01, w01)), Some((m12, w12)), Some((m20, w20))) = (
                        arc_mid_and_weight(p0, p1),
                        arc_mid_and_weight(p1, p2),
                        arc_mid_and_weight(p2, p0),
                    ) {
                        // Interior control point: a single degree-(2,2) rational
                        // patch over a wide spherical triangle sags inward at its
                        // centre if the interior control point sits on the sphere.
                        // Place it instead at the intersection of the three corner
                        // tangent planes (the apex of the tangent cone), pushed out
                        // along the average radial direction.  For an orthogonal
                        // (box) corner this lands at center + r·Σdir (overshoot √3),
                        // and the rational blend then tracks the sphere within a few
                        // percent of R — inside the corner-blend deviation budget.
                        let r_actual = (p0 - sphere_center).length();
                        let dir0 = (p0 - sphere_center) * (1.0 / r_actual);
                        let dir1 = (p1 - sphere_center) * (1.0 / r_actual);
                        let dir2 = (p2 - sphere_center) * (1.0 / r_actual);
                        let radial_sum = dir0 + dir1 + dir2;
                        let apex = Point3::new(
                            sphere_center.x() + radial_sum.x() * r_actual,
                            sphere_center.y() + radial_sum.y() * r_actual,
                            sphere_center.z() + radial_sum.z() * r_actual,
                        );

                        // Apex weight: the product of the three edge weights yields
                        // the rational triangle that hugs the sphere most closely.
                        let w_apex = w01 * w12 * w20;

                        // Degree (2,2) rational patch with a degenerate column.
                        let cap_surface = NurbsSurface::new(
                            2,
                            2,
                            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                            vec![vec![p0, m20, p2], vec![m01, apex, p2], vec![p1, m12, p2]],
                            vec![
                                vec![1.0, w20, 1.0],
                                vec![w01, w_apex, 1.0],
                                vec![1.0, w12, 1.0],
                            ],
                        )
                        .map_err(crate::OperationsError::Math)?;

                        // The cap's outward normal must point away from the sphere
                        // centre (for a convex corner) so the tessellated patch faces
                        // outward.  Evaluating the natural normal at an interior
                        // station and comparing against the radial direction gives a
                        // robust reversal flag that is stored on the spec (so it is
                        // not lost when assembly reorders/merges faces).
                        let cap_mid = cap_surface.evaluate(0.5, 0.5);
                        let radial = (cap_mid - sphere_center)
                            .normalize()
                            .unwrap_or(blend_normal);
                        let outward = if is_concave { -radial } else { radial };
                        let cap_norm = cap_surface.normal(0.5, 0.5).unwrap_or(outward);
                        let cap_reversed = cap_norm.dot(outward) < 0.0;

                        // This corner is geometrically a spherical triangle, but it is
                        // NOT emitted as `FaceSurface::Sphere`: a sphere face bounded by
                        // a triangular wire measures its own area over the wrong extent
                        // (9.42 = 3pi per corner instead of the octant's pi/2), which
                        // drops a filleted 10-cube from 975.59 to 973.70. Until sphere
                        // faces carry a correct trimmed extent, the rational patch above
                        // is the accurate representation even though it only tracks the
                        // sphere to within a few percent.
                        push_face_spec(
                            &mut all_specs,
                            &mut all_spec_origins,
                            FaceSpec::Surface {
                                vertices: ordered_points,
                                surface: FaceSurface::Nurbs(cap_surface),
                                reversed: cap_reversed,
                                inner_wires: vec![],
                            },
                            corner_origin.clone(),
                        );
                        continue;
                    }
                }
            }

            // Fallback: flat planar blend for non-triangular or degenerate cases.
            log::debug!(
                target: "remus_approx",
                "fillet(rolling-ball): corner patch fell back to flat planar blend (non-triangular/degenerate corner)"
            );
            let blend_d = dot_normal_point(blend_normal, ordered_points[0]);
            push_face_spec(
                &mut all_specs,
                &mut all_spec_origins,
                FaceSpec::Planar {
                    vertices: ordered_points,
                    normal: blend_normal,
                    d: blend_d,
                    inner_wires: vec![],
                },
                corner_origin,
            );
        }

        // Phase 5c: Remove zero-length edges from face specs.
        // Two fillet contacts can coincide when two fillet strips meet at the
        // same point on a face (e.g., two target edges sharing a vertex on the
        // same face pair).  Remove consecutive duplicate vertices.
        // Only apply to faces where we actually detected fillet contact lookups
        // (indicated by having both (true,true) case AND coincident contacts).
        for spec in &mut all_specs {
            let verts = match spec {
                FaceSpec::Planar { vertices, .. }
                | FaceSpec::Surface { vertices, .. }
                | FaceSpec::CylindricalFace { vertices, .. }
                | FaceSpec::SphereCapFace { vertices, .. } => vertices,
                FaceSpec::Existing {
                    outer: Some(vertices),
                    ..
                }
                | FaceSpec::ExistingTrimmedInners {
                    outer: Some(vertices),
                    ..
                } => vertices,
                // A face copied verbatim has no positional wire to clean up.
                FaceSpec::Existing { outer: None, .. }
                | FaceSpec::ExistingTrimmedInners { outer: None, .. } => continue,
            };
            // Only dedup if there are actually zero-length edges (consecutive
            // vertices within tolerance). Count them first.
            if verts.len() > 3 {
                let has_zero_len = verts
                    .windows(2)
                    .any(|w| (w[0] - w[1]).length() < tol.linear)
                    || (verts
                        .first()
                        .zip(verts.last())
                        .is_some_and(|(f, l)| (*f - *l).length() < tol.linear));
                if has_zero_len {
                    let mut deduped: Vec<Point3> = Vec::with_capacity(verts.len());
                    for (i, &v) in verts.iter().enumerate() {
                        let next = verts[(i + 1) % verts.len()];
                        if (v - next).length() > tol.linear {
                            deduped.push(v);
                        }
                    }
                    if deduped.len() >= 3 && deduped.len() < verts.len() {
                        *verts = deduped;
                    }
                }
            }
        }

        // Phase 5d: Snap passthrough face vertices to original solid positions.
        // Residual precision drift from polygon extraction can produce vertices
        // that are nearly coincident with original positions.
        {
            let snap_tol = tol.linear * 100.0;
            let mut original_verts = super::vertex_snap::SnapGrid::new(snap_tol);
            for poly in face_polygons.values() {
                for &p in &poly.positions {
                    original_verts.insert_unique(p, tol.linear);
                }
            }
            for &fid in &shell_face_ids {
                if face_polygons.contains_key(&fid.index()) {
                    continue;
                }
                if let Ok(face) = topo.face(fid)
                    && let Ok(wire) = topo.wire(face.outer_wire())
                {
                    for oe in wire.edges() {
                        if let Ok(edge_data) = topo.edge(oe.edge()) {
                            let vid = oe.oriented_start(edge_data);
                            if let Ok(v) = topo.vertex(vid) {
                                original_verts.insert_unique(v.point(), tol.linear);
                            }
                        }
                    }
                }
            }
            // Also collect inner wire vertex positions.
            for poly in face_polygons.values() {
                for iw in &poly.inner_wires {
                    for &p in iw {
                        original_verts.insert_unique(p, tol.linear);
                    }
                }
            }
            for spec in &mut all_specs {
                // Snap outer wire vertices.
                let verts = match spec {
                    FaceSpec::Planar { vertices, .. }
                    | FaceSpec::Surface { vertices, .. }
                    | FaceSpec::CylindricalFace { vertices, .. }
                    | FaceSpec::SphereCapFace { vertices, .. } => vertices,
                    FaceSpec::Existing {
                        outer: Some(vertices),
                        ..
                    }
                    | FaceSpec::ExistingTrimmedInners {
                        outer: Some(vertices),
                        ..
                    } => vertices,
                    // A face copied verbatim keeps its own vertices.
                    FaceSpec::Existing { outer: None, .. }
                    | FaceSpec::ExistingTrimmedInners { outer: None, .. } => continue,
                };
                for v in verts.iter_mut() {
                    if let Some(closest) = original_verts.nearest_within(*v, snap_tol) {
                        *v = closest;
                    }
                }
                // Snap inner wire vertices.
                for iw in spec.inner_wires_mut() {
                    for v in iw.iter_mut() {
                        if let Some(closest) = original_verts
                            // Same winner and tie rule as the outer wire's snap.
                            .nearest_within(*v, snap_tol)
                        {
                            *v = closest;
                        }
                    }
                }
            }
        }

        // Phase 5e: Close arc-runout strip ends with a planar triangle facet.
        // At a single-arc runout the strip end cross-section (contact A → contact B)
        // is joined to the original corner C via two legs (C→A on one fillet face,
        // C→B on the other, both kept in Phase 3). The triangle A–C–B fills the gap.
        for (&vi, &(c, ca, fa, cb, fb)) in &arc_runout {
            // Outward direction: along the filleted arc's tangent at C, pointing
            // away from the edge interior (out of the solid at the runout).
            let outward = vertex_fillet_edges
                .get(&vi)
                .and_then(|edges| edges.first().copied())
                .and_then(|eid| {
                    let edge = topo.edge(eid).ok()?;
                    let p_s = topo.vertex(edge.start()).ok()?.point();
                    let p_e = topo.vertex(edge.end()).ok()?.point();
                    let curve = edge.curve().clone();
                    let (t_self, sign) = if edge.start().index() == vi {
                        (0.0, -1.0)
                    } else {
                        (1.0, 1.0)
                    };
                    (sample_edge_tangent(&curve, p_s, p_e, t_self) * sign)
                        .normalize()
                        .ok()
                });
            let Some(outward) = outward else { continue };

            // Order (C, A, B) so the facet normal agrees with `outward`.
            let n = (ca - c).cross(cb - c);
            let verts = if n.dot(outward) >= 0.0 {
                vec![c, ca, cb]
            } else {
                vec![c, cb, ca]
            };
            let normal = match (verts[1] - verts[0]).cross(verts[2] - verts[0]).normalize() {
                Ok(nn) => nn,
                Err(_) => continue,
            };
            let d = dot_normal_point(normal, verts[0]);
            let sources: Vec<FaceId> = [fa, fb]
                .into_iter()
                .filter_map(|face_index| {
                    shell_face_ids
                        .iter()
                        .copied()
                        .find(|face| face.index() == face_index)
                })
                .collect();
            let origin = if sources.is_empty() {
                FaceSpecOrigin::Unattributed
            } else {
                FaceSpecOrigin::Generated(sources)
            };
            push_face_spec(
                &mut all_specs,
                &mut all_spec_origins,
                FaceSpec::Planar {
                    vertices: verts,
                    normal,
                    d,
                    inner_wires: vec![],
                },
                origin,
            );
        }

        // Close straight runouts with their section facet C–A–B. The plane
        // comes from the facet itself (an oblique end plane moves the contacts
        // onto it); `run.normal` only picks the side. The winding follows the
        // neighbour that already runs along a leg: loops share each edge in
        // opposite directions, and the winding convention relative to the
        // normal is the body's, not fixed.
        for run in straight_runout.values() {
            let (c, [ca, cb]) = (run.c, run.contacts);
            let Ok(mut normal) = (ca - c).cross(cb - c).normalize() else {
                continue;
            };
            if normal.dot(run.normal) < 0.0 {
                normal = -normal;
            }
            let same = |p: Point3, q: Point3| (p - q).length() <= tol.linear;
            let runs_along = |from: Point3, to: Point3| {
                all_specs.iter().any(|spec| {
                    let v = spec.vertices();
                    (0..v.len()).any(|k| same(v[k], from) && same(v[(k + 1) % v.len()], to))
                })
            };
            let forward = if runs_along(c, ca) || runs_along(cb, c) {
                false
            } else if runs_along(ca, c) || runs_along(c, cb) {
                true
            } else {
                (ca - c).cross(cb - c).dot(normal) >= 0.0
            };
            let verts = if forward {
                vec![c, ca, cb]
            } else {
                vec![c, cb, ca]
            };
            push_face_spec(
                &mut all_specs,
                &mut all_spec_origins,
                FaceSpec::Planar {
                    vertices: verts,
                    normal,
                    d: dot_normal_point(normal, c),
                    inner_wires: vec![],
                },
                FaceSpecOrigin::Generated(run.supports.to_vec()),
            );
        }

        // Phase 6: Assemble the solid using mixed-surface assembly.  Each fillet
        // strip and corner-patch spec already carries the `reversed` flag needed
        // for an outward-facing normal, so no post-assembly fix-up is required.

        retain_curved_support_boundaries(
            topo,
            &mut all_specs,
            &all_spec_origins,
            &target_set,
            &mut analytic_boundary_curves,
            tol,
        )?;

        // Consecutive corners of each exact arc torus, as the earlier phases
        // left them: where the ball's centre runs a hair off the axis (a
        // round down the crease between two rounds of nearly its radius),
        // the two contacts on the plane lie only that far apart.
        let torus_corners: Vec<(Point3, Point3)> = arc_torus_specs
            .iter()
            .filter_map(|&index| {
                if let Some(FaceSpec::Surface {
                    vertices,
                    surface: FaceSurface::Torus(_),
                    ..
                }) = all_specs.get(index)
                {
                    Some(vertices)
                } else {
                    None
                }
            })
            .flat_map(|vertices| {
                vertices
                    .iter()
                    .zip(vertices.iter().cycle().skip(1))
                    .map(|(&a, &b)| (a, b))
            })
            .collect();
        let assembly = crate::boolean::assemble_solid_mixed_rewired(
            topo,
            &all_specs,
            &analytic_boundary_curves,
            &rewired_outers,
            &torus_corners,
            tol,
        )?;
        let solid_id = assembly.solid;

        // Merge co-surface faces that the fillet may have split. This keeps the
        // face count minimal, preventing the downstream boolean from triggering
        // the mesh boolean fallback on moderate-complexity filleted solids.
        //
        // A wall some stripe runs end-on into is left out of that merge. Where
        // it has grown under the foot of its neighbour's seam, the two walls of
        // the one cylinder would merge into a face whose seam stops short
        // inside it: the shell still validates, but the face meshes to nothing
        // and ray casts read the uncovered sliver as material. The restated
        // walls stay the faces the body had, and so does every face the
        // merge groups with one: the whole group is left as it stands.
        // Taking only the restated walls out of a group can leave faces
        // that no longer touch (bands above and below the walls); merged as
        // one face they fail validation, which takes every other merge of
        // the pass back with them. Every other group, and every fillet
        // without such a wall, merges exactly as before.
        let restated: HashSet<FaceId> = all_specs
            .iter()
            .zip(&assembly.faces_by_spec)
            .filter_map(|(spec, made)| {
                if let FaceSpec::Existing { face, outer: None } = spec
                    && rewired_outers.contains_key(&face.index())
                {
                    *made
                } else {
                    None
                }
            })
            .collect();
        let unify_history = if restated.is_empty() {
            crate::heal::unify_faces_with_history(topo, solid_id)
        } else {
            crate::heal::unify_faces_with_history_selecting(topo, solid_id, |_, faces| {
                (!faces.iter().any(|face| restated.contains(face))).then(|| faces.to_vec())
            })
        }
        .ok();
        // Reject a geometrically-degenerate assembly. This engine is built around
        // polygonal wires with distinct corner vertices; a closed circular edge
        // (a cylinder/cone rim, where start vertex == end vertex) collapses its
        // blend strip and the adjacent disc cap to zero-area faces while still
        // passing the manifold check, silently dropping the caps and shrinking the
        // wall. Surface it as an error so the dispatcher (`try_fillet`) falls
        // through to the walking blend engine (`blend_ops::fillet_v2`), which
        // rounds a closed rim correctly. The guard is keyed on actual face area,
        // not edge topology, so a valid fillet (every face has real area) is never
        // rejected.
        let faces = remus_topology::explorer::solid_faces(topo, solid_id)
            .map_err(crate::OperationsError::Topology)?;
        let area_floor = (radius * radius) * 1e-6;
        for fid in faces {
            // Fast accept first. `face_area` tessellates NURBS faces, and the
            // corner patch's degenerate column subdivides far past what its
            // curvature warrants (up to 1490 triangles for a patch the size of a
            // sphere octant), so measuring every face that way cost more than
            // building the whole fillet. For an untrimmed face, a boundary wire
            // that already encloses real area cannot bound a collapsed face, so
            // clearing the floor on the cheap polygon is conclusive. Holed faces
            // always return zero from `boundary_polygon_area`, because their inner
            // wires can cancel nearly all of the outer area, and therefore go
            // through the exact measurement below.
            if boundary_polygon_area(topo, fid)? > area_floor {
                continue;
            }
            let area = crate::measure::face_area(topo, fid, radius * 0.1)?;
            if area <= area_floor {
                return Err(crate::OperationsError::InvalidInput {
                    reason: format!(
                        "fillet produced a degenerate face (area {area:.3e} <= {area_floor:.3e}); \
                     closed circular edges are not supported by the rolling-ball engine"
                    ),
                });
            }
        }

        // Fail closed on a plausible-but-wrong result even when this engine is
        // called directly (not through `try_fillet`'s closed-shell gate): no new
        // validation errors against the input baseline, and the volume change
        // must be one a fillet of this radius can physically produce.
        // `blend_ops::planar_fillet_result` relies on these two checks, with
        // exactly these arguments, instead of repeating them.
        let mut baseline = crate::blend_ops::BlendBaseline::new(topo, solid);
        crate::blend_ops::validate_blend_solid_against_input(&mut baseline, "fillet", solid_id)?;
        crate::blend_ops::validate_blend_volume(
            &mut baseline,
            "fillet",
            solid_id,
            edges,
            crate::blend_ops::BlendSize::Fillet { radius },
        )?;

        let face_origins = if let Some(history) = unify_history {
            origins_from_face_specs(
                &all_spec_origins,
                &assembly.faces_by_spec,
                &history.modified,
            )
        } else {
            BlendFaceOrigins {
                survived: Vec::new(),
                deleted: Vec::new(),
                created: Vec::new(),
                created_unattributed: remus_topology::explorer::solid_faces(topo, solid_id)?,
            }
        };

        Ok((solid_id, face_origins))
    });
    // A failure before the verdict (a curvature or overlap check between
    // Phase 2b and the runouts) would have come after the held refusal
    // without the hold: answer it with that refusal, so the cascade sees the
    // same typed limit it saw before runouts onto walls existed.
    match (result, wall_split_cliffs.into_iter().next()) {
        (Err(_), Some((_, cliff))) => Err(cliff),
        (result, _) => result,
    }
}

/// Whether a corner vertex is concave (rolling-ball sphere centre on the
/// +normal side rather than −normal). Detected by comparing the summed outward
/// face normals with the summed edge tangents pointing away from the vertex:
/// they oppose for a convex corner and align for a concave one. Mirrors the
/// 3-edge concavity test in Phase 5b.
fn corner_is_concave(
    topo: &Topology,
    vi: usize,
    fillet_edges: &[EdgeId],
    normal_sum: Vec3,
) -> Result<bool, crate::OperationsError> {
    let mut tangent_sum = Vec3::new(0.0, 0.0, 0.0);
    let mut count = 0;
    for &eid in fillet_edges {
        let Ok(edge) = topo.edge(eid) else { continue };
        let (Ok(vs), Ok(ve)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
            continue;
        };
        let (p_s, p_e) = (vs.point(), ve.point());
        let curve = edge.curve().clone();
        let domain = crate::authoritative_edge_domain(edge, "rolling-ball corner classification")?;
        let (t_param, sign) = if edge.start().index() == vi {
            (domain.0, 1.0)
        } else {
            (domain.1, -1.0)
        };
        let tan = curve.tangent_with_endpoints(t_param, p_s, p_e);
        if let Ok(n) = (tan * sign).normalize() {
            tangent_sum = Vec3::new(
                tangent_sum.x() + n.x(),
                tangent_sum.y() + n.y(),
                tangent_sum.z() + n.z(),
            );
            count += 1;
        }
    }
    Ok(count >= 2 && normal_sum.dot(tangent_sum) > 0.0)
}

/// Build the corner patch where exactly two filleted edges meet at a vertex
/// (sharing one face).
///
/// Build an N-way vertex-blend cap as one exact spherical face.
///
/// The cap's corners are the strip-end contact points; its boundary arcs
/// (minted by the adjacent `CylindricalFace` specs and shared through the
/// assembly edge map) are circles of the corner ball. When all contacts
/// are equidistant from `sphere_center` the interior is exactly the ball
/// surface, so the face carries `FaceSurface::Sphere` and tessellates with
/// exact positions and normals.
///
/// The parameterization frame keeps both singularities of the sphere chart
/// away from the patch: the poles go 90° off the patch-centre direction and
/// the `u`-seam to its antipode, so UV projection of the boundary is
/// continuous for any patch smaller than a hemisphere.
///
/// Returns `None` when fewer than three contacts are supplied or they are not equidistant from `sphere_center`
/// (obliquely meeting faces — the offset centre is not a tangent-ball centre
/// there) or the geometry is degenerate; the caller then falls back to the
/// rational approximation.
pub(super) fn build_sphere_cap(
    points: &[Point3],
    sphere_center: Point3,
    is_concave: bool,
) -> Option<FaceSpec> {
    sphere_cap_on_ball(points, sphere_center, is_concave, None)
}

fn sphere_cap_on_ball(
    points: &[Point3],
    sphere_center: Point3,
    is_concave: bool,
    solved_radius: Option<f64>,
) -> Option<FaceSpec> {
    if points.len() < 3 {
        return Option::None;
    }

    let directions: Vec<Vec3> = points.iter().map(|point| *point - sphere_center).collect();
    let r = directions
        .iter()
        .map(|direction| direction.length())
        .sum::<f64>()
        / points.len() as f64;
    if r < 1e-12 {
        return Option::None;
    }
    let radius_tol = r * 1e-6;
    if directions
        .iter()
        .any(|direction| (direction.length() - r).abs() > radius_tol)
    {
        return Option::None;
    }

    // A solved tangent ball and its bounding arcs share the specified
    // radius. Averaging distances between rounded world positions can
    // separate those carriers, especially for small parts far from zero.
    // Only substitute the solved radius when every projected contact
    // rounds back to the stored point. Otherwise keep the legacy cap.
    let r = solved_radius
        .filter(|&solved| {
            solved.is_finite()
                && solved >= 1e-12
                && directions
                    .iter()
                    .zip(points)
                    .all(|(&d, &point)| sphere_center + d * (solved / d.length()) == point)
        })
        .unwrap_or(r);

    let mean = directions
        .iter()
        .copied()
        .fold(Vec3::new(0.0, 0.0, 0.0), |sum, direction| sum + direction);
    let mean_dir = mean.normalize().ok()?;
    // Any direction perpendicular to the patch centre serves as the polar
    // axis; Frame3 supplies one. The seam reference then points at the
    // antipode of the patch.
    let polar = remus_math::frame::Frame3::from_normal(sphere_center, mean_dir)
        .ok()?
        .x;
    let sphere =
        remus_math::surfaces::SphericalSurface::with_frame(sphere_center, r, polar, -mean_dir)
            .ok()?;

    Some(FaceSpec::SphereCapFace {
        vertices: points.to_vec(),
        sphere,
        // The sphere's parametric normal is the outward radial: a convex
        // corner keeps it (material on the far side of the ball), a concave
        // corner shows the ball from inside.
        reversed: is_concave,
        inner_wires: vec![],
    })
}

/// Build the EXACT corner where two filleted edges meet at a vertex whose third
/// edge stays sharp.
///
/// Once both bands are set back to the stations of the ball tangent to the
/// corner's three faces, the blend surface is the patch of that ball facing
/// the corner: the same spherical patch a 3-edge vertex blend uses. Its three
/// boundary arcs are the two band-end sections (`near1`→`far`, `near2`→`far`)
/// and a third arc `near1`→`near2`, the ball's great circle in the plane
/// across the third edge. When the third edge is filleted too, its band
/// consumes that third arc. Here it is not, so the body along it survives
/// right up to that plane and the arc instead bounds a planar LEDGE: the arc
/// plus two straight legs back to `p`, the point where the two side faces
/// trimmed the unfilleted edge.
///
/// Emitting those two exact faces rather than one patch spanning both keeps the
/// corner analytic. The sphere shares its arcs with the cylindrical band ends
/// (the assembler mints arc edges before polygonal ones, so the ledge picks the
/// third arc up instead of cutting a chord across it). At a square convex
/// corner the material removed is exactly the `radius` cube minus the ball
/// octant, `r³(1 − π/6)`; a square concave corner adds the same.
///
/// A convex corner's ledge faces the removed vertex, the side the ball touches
/// the shared face on; a concave corner's faces the other way, with the added
/// material behind it.
///
/// Returns `None` unless the corner really is that shape — every contact one
/// radius from the ball centre, and the centre in the plane of `p` and the two
/// near contacts — so a corner stationed off its tangent ball keeps the
/// approximating patch it had.
#[allow(clippy::too_many_arguments)]
pub(super) fn build_two_edge_corner_exact(
    p: Point3,
    near1: Point3,
    far: Point3,
    near2: Point3,
    sphere_center: Point3,
    radius: f64,
    is_concave: bool,
    tol: Tolerance,
) -> Option<Vec<FaceSpec>> {
    let radial = |q: Point3| q - sphere_center;
    let radius_tol = radius * 1e-6;
    for q in [near1, near2, far] {
        if (radial(q).length() - radius).abs() > radius_tol {
            return Option::None;
        }
    }

    // The ledge lies in the plane across the sharp edge through the ball's
    // centre, where the third arc is a great circle. Convex, it faces the
    // side the shared-face contact is on; concave, the other.
    let across = (near1 - p).cross(near2 - p).normalize().ok()?;
    let toward_far = if across.dot(radial(far)) >= 0.0 {
        across
    } else {
        -across
    };
    let ledge_normal = if is_concave { -toward_far } else { toward_far };
    let ledge_d = dot_normal_point(ledge_normal, p);
    let plane_tol = tol.linear * 100.0;
    if (dot_normal_point(ledge_normal, sphere_center) - ledge_d).abs() > plane_tol {
        return Option::None;
    }

    // The ball patch, wound counter-clockwise about the sphere's own outward
    // (radial) normal, which is the winding `SphereCapFace` stores; a concave
    // corner's face is marked reversed over that same wire.
    let mean = (radial(near1) + radial(far) + radial(near2))
        .normalize()
        .ok()?;
    let cap_points = if (far - near1).cross(near2 - near1).dot(mean) >= 0.0 {
        vec![near1, far, near2]
    } else {
        vec![near1, near2, far]
    };
    let cap = build_sphere_cap(&cap_points, sphere_center, is_concave)?;

    // The ledge, wound counter-clockwise about its outward normal.
    let ledge_vertices = if (near1 - p).cross(near2 - p).dot(ledge_normal) >= 0.0 {
        vec![p, near1, near2]
    } else {
        vec![p, near2, near1]
    };
    Some(vec![
        cap,
        FaceSpec::Planar {
            vertices: ledge_vertices,
            normal: ledge_normal,
            d: ledge_d,
            inner_wires: vec![],
        },
    ])
}

/// The four corners are `p` (the preserved trim point on the third, unfilleted
/// edge), the two near contacts `near1`/`near2` that join `p` along the trimmed
/// side faces, and the far contact `far` on the two edges' shared face. The two
/// `near→far` boundaries are circular arcs of the corner sphere (matching the
/// setback strip ends); the two `p→near` boundaries are straight (matching the
/// side faces). Returns a degree-(2,2) rational NURBS patch oriented away from
/// the corner ball's centre, or `None` if the geometry is degenerate.
///
/// This is the fallback for corners [`build_two_edge_corner_exact`] declines
/// (oblique faces, concave corners): it approximates the ball octant and the
/// ledge with one blended surface, so the material it removes is a fraction of
/// a percent off the closed form.
fn build_two_edge_corner_patch(
    p: Point3,
    near1: Point3,
    far: Point3,
    near2: Point3,
    sphere_center: Point3,
    is_concave: bool,
) -> Option<FaceSpec> {
    // Rational-quadratic middle control point + weight for the circular arc
    // a→b on the sphere: the mid CP is the tangent intersection at distance
    // r/cos(θ/2) from the centre, carrying weight cos(θ/2).
    let arc_mid = |a: Point3, b: Point3| -> Option<(Point3, f64)> {
        let va = (a - sphere_center).normalize().ok()?;
        let vb = (b - sphere_center).normalize().ok()?;
        let r = (a - sphere_center).length();
        let sum = va + vb;
        let len = sum.length();
        if len < 1e-9 {
            return None;
        }
        let cos_half = len / 2.0;
        let cp = Point3::new(
            sphere_center.x() + sum.x() / len * r / cos_half,
            sphere_center.y() + sum.y() / len * r / cos_half,
            sphere_center.z() + sum.z() / len * r / cos_half,
        );
        Some((cp, cos_half))
    };

    let (m1f, w1f) = arc_mid(near1, far)?;
    let (m2f, w2f) = arc_mid(near2, far)?;
    let mid = |a: Point3, b: Point3| {
        Point3::new(
            (a.x() + b.x()) * 0.5,
            (a.y() + b.y()) * 0.5,
            (a.z() + b.z()) * 0.5,
        )
    };
    let m_p1 = mid(p, near1);
    let m_p2 = mid(p, near2);

    // Interior control point: lift the corner centroid onto the sphere so the
    // patch bulges outward — a sag here would gouge into the corner.
    let centroid4 = Point3::new(
        (p.x() + near1.x() + near2.x() + far.x()) * 0.25,
        (p.y() + near1.y() + near2.y() + far.y()) * 0.25,
        (p.z() + near1.z() + near2.z() + far.z()) * 0.25,
    );
    let r = (far - sphere_center).length();
    let interior = match (centroid4 - sphere_center).normalize() {
        Ok(d) => Point3::new(
            sphere_center.x() + d.x() * r,
            sphere_center.y() + d.y() * r,
            sphere_center.z() + d.z() * r,
        ),
        Err(_) => centroid4,
    };
    let w_int = (w1f * w2f).sqrt();

    // (u,v) control grid — boundary corners traverse p → near1 → far → near2:
    //   u=0: p     m_p1      near1     (straight p→near1)
    //   u=1: m_p2  interior  m1f
    //   u=2: near2 m2f       far       (arc near2→far)
    // v=0 column is straight p→near2; v=2 column is the arc near1→far.
    let surface = NurbsSurface::new(
        2,
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![
            vec![p, m_p1, near1],
            vec![m_p2, interior, m1f],
            vec![near2, m2f, far],
        ],
        vec![
            vec![1.0, 1.0, 1.0],
            vec![1.0, w_int, w1f],
            vec![1.0, w2f, 1.0],
        ],
    )
    .ok()?;

    // Orient the patch outward: away from the corner ball's centre, because the
    // material is the ball's side of the patch. (A concave corner shows the
    // ball from inside, so the reference flips.) The reference used to be
    // "away from the original sharp corner", which is backwards — rounding the
    // corner removes that vertex, leaving it OUTSIDE the surface — and every
    // corner patch came out inside out.
    let radial = centroid4 - sphere_center;
    let outward_ref = if is_concave { -radial } else { radial };
    let outward = outward_ref
        .normalize()
        .unwrap_or_else(|_| Vec3::new(0.0, 0.0, 1.0));
    let nrm = surface.normal(0.5, 0.5).unwrap_or(outward);
    let reversed = nrm.dot(outward) < 0.0;

    Some(FaceSpec::Surface {
        vertices: vec![p, near1, far, near2],
        surface: FaceSurface::Nurbs(surface),
        reversed,
        inner_wires: vec![],
    })
}

/// Largest distance from the contacts in column `side` of a strip's section
/// grid to the straight segment between its first and last contact: how far
/// the strip's straight boundary on that side cuts across the real contact.
pub(super) fn planar_contact_chord_sag(grid: &[[Point3; 3]], side: usize) -> f64 {
    let (Some(first), Some(last)) = (grid.first(), grid.last()) else {
        return 0.0;
    };
    let (start, end) = (first[side], last[side]);
    let span = end - start;
    let length_sq = span.dot(span);
    grid.iter()
        .map(|row| {
            let offset = row[side] - start;
            let t = if length_sq > 0.0 {
                (offset.dot(span) / length_sq).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (offset - span * t).length()
        })
        .fold(0.0, f64::max)
}

/// Area of a face's outer boundary wire, via Newell's method.
///
/// A lower bound on the face's true area for untrimmed blend patches, used only
/// as a fast "clearly not degenerate" test. Holed faces return zero so the
/// caller measures their net area exactly instead of ignoring their inner
/// wires.
fn boundary_polygon_area(topo: &Topology, face_id: FaceId) -> Result<f64, crate::OperationsError> {
    if !topo.face(face_id)?.inner_wires().is_empty() {
        return Ok(0.0);
    }
    let pts = crate::boolean::face_polygon(topo, face_id)?;
    if pts.len() < 3 {
        return Ok(0.0);
    }
    let mut n = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        n += Vec3::new(
            a.y() * b.z() - a.z() * b.y(),
            a.z() * b.x() - a.x() * b.z(),
            a.x() * b.y() - a.y() * b.x(),
        );
    }
    Ok(n.length() * 0.5)
}

/// Middle control point and weight of the rational quadratic Bézier circular
/// arc from `a` to `b` on the sphere centred at `center`. The control point
/// is the tangent intersection at distance `r / cos(θ/2)` along the bisector
/// of the two radial directions, and the weight is `cos(θ/2)`. `None` for
/// a degenerate radial direction or an antipodal pair.
fn rational_arc_control_point(center: Point3, a: Point3, b: Point3) -> Option<(Point3, f64)> {
    let va = (a - center).normalize().ok()?;
    let vb = (b - center).normalize().ok()?;
    let r_actual = (a - center).length();
    let sum = va + vb;
    let len = sum.length();
    if len < 1e-15 {
        return None;
    }
    let dir = Vec3::new(sum.x() / len, sum.y() / len, sum.z() / len);
    let cos_half = len / 2.0; // cos(θ/2) for unit vectors
    let r_ctrl = r_actual / cos_half;
    let cp = Point3::new(
        center.x() + dir.x() * r_ctrl,
        center.y() + dir.y() * r_ctrl,
        center.z() + dir.z() * r_ctrl,
    );
    Some((cp, cos_half))
}

#[cfg(test)]
mod rational_arc_tests {
    #![allow(clippy::unwrap_used)]
    use super::rational_arc_control_point;
    use remus_math::vec::Point3;

    #[test]
    fn solved_radius_must_reproduce_the_stored_contacts() {
        use super::{FaceSpec, sphere_cap_on_ball};
        use remus_math::vec::Vec3;

        let cap_radius = |x, solved| {
            let center = Point3::new(x, x, x);
            let points = [
                center + Vec3::new(0.2, 0.0, 0.0),
                center + Vec3::new(0.0, 0.2, 0.0),
                center + Vec3::new(0.0, 0.0, 0.2),
            ];
            match sphere_cap_on_ball(&points, center, false, solved) {
                Some(FaceSpec::SphereCapFace { sphere, .. }) => Some(sphere.radius().to_bits()),
                _ => None,
            }
        };
        // The rounded offset is 0.200000762939453125. Even though this
        // differs from 0.2 by more than a part per million, moving by 0.2
        // reproduces all three contacts exactly at this placement.
        let far = 2.0_f64.powi(33);
        assert_eq!(cap_radius(far, Some(0.2)), Some(0.2_f64.to_bits()));
        assert_ne!(cap_radius(far, None), cap_radius(far, Some(0.2)));
        // An actual displacement at the origin must not be rounded away.
        let original = cap_radius(0.0, None);
        assert!(original.is_some());
        assert_eq!(cap_radius(0.0, Some(0.2 + 1e-9)), original);
    }

    /// Mutation survivor (2026-09-06): the z component of the bisector was
    /// only reachable through a three-stripe corner whose analytic sphere cap
    /// declined, which no fixture drives. Pin the closed form directly: a
    /// quarter arc's control point is the corner of the bounding square and
    /// its weight is cos(45°), on every axis pair and off the origin.
    #[test]
    fn quarter_arc_control_point_is_the_tangent_corner_on_every_axis_pair() {
        let cases = [
            (
                Point3::new(0.0, 0.0, 0.0),
                1.0,
                [1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
            ),
            (
                Point3::new(0.0, 0.0, 0.0),
                1.0,
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ),
            (
                Point3::new(3.0, -4.0, 5.0),
                2.0,
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ),
            (
                Point3::new(3.0, -4.0, 5.0),
                2.0,
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
            ),
        ];
        for (center, radius, da, db) in cases {
            let a = Point3::new(
                center.x() + da[0] * radius,
                center.y() + da[1] * radius,
                center.z() + da[2] * radius,
            );
            let b = Point3::new(
                center.x() + db[0] * radius,
                center.y() + db[1] * radius,
                center.z() + db[2] * radius,
            );
            let (cp, weight) = rational_arc_control_point(center, a, b).unwrap();
            let expected = Point3::new(
                center.x() + (da[0] + db[0]) * radius,
                center.y() + (da[1] + db[1]) * radius,
                center.z() + (da[2] + db[2]) * radius,
            );
            assert!(
                (cp - expected).length() < 1e-12,
                "{center:?} {da:?} {db:?}: {cp:?}"
            );
            assert!(
                (weight - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12,
                "{weight}"
            );
        }
        assert!(
            rational_arc_control_point(
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(-1.0, 0.0, 0.0)
            )
            .is_none()
        );
    }
}
