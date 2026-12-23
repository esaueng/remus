//! Differential geometry of a valid, oriented solid's trimmed boundary.

use super::native_torus;
use crate::OperationsError;
use remus_check::analyze::curvature::surface_curvature;
use remus_check::classify::BodyShells;
use remus_math::aabb::Aabb3;
use remus_math::det_hash::DetHashMap;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::{FaceId, SolidId, Topology};

mod band;
#[cfg(not(target_arch = "wasm32"))]
mod bezier;
use band::{Band, TorusRect};
#[cfg(test)]
mod tests;

/// Outward unit normals, in input order, on a valid oriented solid.
///
/// Returns `None` at a crease, a cone apex, a horn torus pinch or more
/// than ten default linear tolerances from the boundary. Within the band
/// the normal is taken at the nearest boundary point. Tangent faces share
/// a normal. Cavity faces must be oriented into the void, as for volume.
///
/// A crease is a band, not a line: a point within the linear tolerance
/// (1e-7) of an edge whose two faces meet at an angle, or within the
/// edge's tolerance where that is larger, reads as the crease
/// (`None`), whichever face's foot is nearer. The band is a length, so it
/// reads alike wherever the part lies; the query's arithmetic rounding
/// stays its floor. Along an edge the band is the edge's effective
/// tolerance (RFC 0004): its own stored tolerance where it stores one, and
/// for an edge that stores none, the larger of its two vertex tolerances,
/// the tube sewing records its closed gaps in. Within a vertex's ball, the
/// band is at least that vertex's tolerance.
/// A point farther than the band from every such edge keeps its face's
/// normal, and an edge between tangent (G1) faces is no crease at any
/// distance. Feet that tie on the two faces of a sharp edge read as its
/// crease when the point lies in its band; ties elsewhere still refuse.
///
/// Two angular readings meet here, and they differ. An edge is G1 (no
/// band) when its faces' normals at three samples agree to `1 − cos θ ≤
/// 1e-10`, about 1.4e-5 rad, which keeps fitted smooth joins from reading
/// as creases. Feet that coincide on the edge itself are compared at the
/// angular tolerance, 1e-12. So an edge whose faces meet at, say, 2e-6 rad
/// reads `None` exactly on it, and each face's own normal 1e-10 away.
///
/// # Errors
/// Refuses the batch on invalid input, unresolved projection or conflicting
/// nearest points, and at a point in the band of a sharp edge whose distance
/// cannot be bounded either way (an edge whose nearest point is unresolved
/// and which is not a trimmed ellipse or NURBS curve the band can be settled
/// on directly, or any such edge in the browser kernel). Supports line/circle-trimmed planes, circular cylinder
/// and cone bands, complete or circularly trimmed spheres, native ring or horn tori,
/// and torus faces bounded by two parallels and two meridians clear of the axis,
/// wound round that rectangle (not the rest of the torus).
/// Native builds also support qualified near-boundary contacts on complete
/// regular rational Bézier patches and their incident planar supports.
/// No mesh fallback.
pub fn solid_boundary_normals(
    topo: &Topology,
    points: &[Point3],
    solid: SolidId,
) -> Result<Vec<Option<Vec3>>, OperationsError> {
    query(
        topo,
        points,
        solid,
        Some(10.0 * Tolerance::new().linear),
        |_, normal| Ok(normal),
        same_normal,
    )
}

/// Principal curvatures at the nearest boundary (including from inside),
/// in input order, largest first, in inverse model units.
///
/// Convex curvature is positive relative to the outward normal. A crease
/// (within the same band as [`solid_boundary_normals`]) or singularity
/// gives `None`. There is no distance cutoff.
///
/// # Errors
/// As for [`solid_boundary_normals`]. Also refuses a non-unique curvature,
/// including a tangent join whose two sides give different values.
/// Native queries on solids with Bézier patches require a nearest
/// boundary within the normal band. More distant queries on those
/// solids return an error because the projection is unqualified.
pub fn nearest_boundary_curvatures(
    topo: &Topology,
    points: &[Point3],
    solid: SolidId,
) -> Result<Vec<Option<[f64; 2]>>, OperationsError> {
    query(
        topo,
        points,
        solid,
        None,
        |hit, _| {
            #[cfg(not(target_arch = "wasm32"))]
            {
                let face = topo.face(hit.id)?;
                if let FaceSurface::Nurbs(s) = face.surface() {
                    return bezier::curvatures(s, hit, face.is_reversed());
                }
            }
            let report = surface_curvature(topo, hit.id, hit.u, hit.v)?;
            if !report.k1.is_finite() || !report.k2.is_finite() {
                return Err(unresolved());
            }
            Ok([report.k1, report.k2])
        },
        |a, b| {
            a.into_iter()
                .zip(b)
                .all(|(x, y)| (x - y).abs() <= Tolerance::new().relative * x.abs().max(y.abs()))
        },
    )
}

fn same_normal(a: Vec3, b: Vec3) -> bool {
    (a - b).length() <= Tolerance::new().angular
}

fn unsupported() -> OperationsError {
    OperationsError::Unsupported {
        operation: "solid boundary geometry",
        reason: "no analytic minimum for this surface or trim".into(),
    }
}

/// The crease band's one refusal: a sharp edge whose box holds the query
/// point (or that has none), whose nearest point cannot be bounded, for
/// which the direct test of the band settles neither way, and whose answer
/// could change the query's.
fn unbounded_crease() -> OperationsError {
    remus_check::CheckError::DistanceFailed(
        "crease band: the distance to a sharp edge near the point is unbounded".into(),
    )
    .into()
}

fn unresolved() -> OperationsError {
    remus_check::CheckError::DistanceFailed(
        "nearest boundary geometry is ambiguous or numerically unresolved".into(),
    )
    .into()
}

struct Patch {
    id: FaceId,
    band: Option<Band>,
    rect: Option<TorusRect>,
    whole_sphere: bool,
    plane_bounds: Option<Aabb3>,
    #[cfg(not(target_arch = "wasm32"))]
    extra: Option<bezier::Geometry>,
}

// Every shell participates. Face reversal already includes material sense
// on the walls of bores and on Boolean cavity shells.
fn prepare(topo: &Topology, solid: SolidId) -> Result<Vec<Patch>, OperationsError> {
    let body = topo.solid(solid)?;
    let mut patches = Vec::new();
    let mut planes = Vec::new();
    for sid in std::iter::once(body.outer_shell()).chain(body.inner_shells().iter().copied()) {
        let shell = topo.shell(sid)?;
        remus_topology::validation::validate_shell_closed(shell, topo)?;
        let &first = shell.faces().first().ok_or_else(unresolved)?;
        let face = topo.face(first)?;
        // A closed shell entirely on the same sphere covers it. Its
        // partition edges, even the equatorial seam, are immaterial.
        let whole_sphere = if let FaceSurface::Sphere(s) = face.surface() {
            let mut same = true;
            for &id in shell.faces() {
                let other = topo.face(id)?;
                same &= matches!(other.surface(), FaceSurface::Sphere(t)
                    if s.center() == t.center() && s.radius().to_bits() == t.radius().to_bits())
                    && other.is_reversed() == face.is_reversed();
            }
            same
        } else {
            false
        };
        if whole_sphere {
            patches.push(Patch {
                id: first,
                band: None,
                rect: None,
                whole_sphere,
                plane_bounds: None,
                #[cfg(not(target_arch = "wasm32"))]
                extra: None,
            });
            continue;
        }
        for &id in shell.faces() {
            let f = topo.face(id)?;
            let mut rect = None;
            let band = match f.surface() {
                FaceSurface::Plane { .. } => {
                    #[cfg(not(target_arch = "wasm32"))]
                    let mut extra = None;
                    let mut has_arc = false;
                    let mut valid_domains = true;
                    for wid in
                        std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied())
                    {
                        for oe in topo.wire(wid)?.edges() {
                            let edge = topo.edge(oe.edge())?;
                            #[cfg(not(target_arch = "wasm32"))]
                            if matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
                                extra = Some(bezier::Geometry::Plane);
                                valid_domains = false;
                                continue;
                            }
                            if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)) {
                                return Err(unsupported());
                            }
                            has_arc |=
                                matches!(edge.curve(), EdgeCurve::Circle(_)) && !edge.is_closed();
                            valid_domains &= edge.strict_domain().is_ok();
                        }
                    }
                    // Coplanar ledges can share a wall contact's support
                    // plane without reaching it. Their parity rays may graze
                    // an arc end or even admit a spurious distant foot.
                    let plane_bounds = if has_arc && valid_domains {
                        let bound = remus_check::distance::face_bounds::face_bound(topo, id)?;
                        bound.prunable.then_some(bound.aabb)
                    } else {
                        None
                    };
                    planes.push(Patch {
                        id,
                        band: None,
                        rect: None,
                        whole_sphere,
                        plane_bounds,
                        #[cfg(not(target_arch = "wasm32"))]
                        extra,
                    });
                    continue;
                }
                FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => Some(Band::read(topo, f)?),
                FaceSurface::Torus(t)
                    if t.major_radius() >= t.minor_radius() && native_torus(topo, f) =>
                {
                    None
                }
                FaceSurface::Torus(t) => {
                    rect = Some(TorusRect::read(topo, f, t)?);
                    None
                }
                // Qualify every arc before using trimmed point-to-face
                // distance. This check is independent of the loop side.
                FaceSurface::Sphere(s)
                    if remus_topology::sphere_trim::SphereTrim::build(topo, f, s, true)?
                        .is_some() =>
                {
                    None
                }
                #[cfg(not(target_arch = "wasm32"))]
                FaceSurface::Nurbs(_) => None,
                #[cfg(target_arch = "wasm32")]
                FaceSurface::Nurbs(_) => return Err(unsupported()),
                FaceSurface::Sphere(_) => return Err(unsupported()),
            };
            patches.push(Patch {
                id,
                band,
                rect,
                whole_sphere,
                plane_bounds: None,
                #[cfg(not(target_arch = "wasm32"))]
                extra: None,
            });
        }
    }
    patches.extend(planes);
    #[cfg(not(target_arch = "wasm32"))]
    bezier::prepare(topo, &mut patches)?;
    Ok(patches)
}

enum Foot {
    Regular,
    Singular,
    // Different closest points have the same principal values but
    // disagree on the normal (e.g. a ball queried at its centre).
    MultipleNormals,
    Ambiguous,
}

struct Hit {
    id: FaceId,
    point: Point3,
    distance: f64,
    u: f64,
    v: f64,
    kind: Foot,
}

impl Patch {
    fn out_of_reach(
        &self,
        topo: &Topology,
        p: Point3,
        upper: f64,
    ) -> Result<bool, OperationsError> {
        let reach = upper + Tolerance::new().linear;
        Ok(
            plane_lower_bound(topo.face(self.id)?.surface(), p).is_some_and(|gap| gap > reach)
                || self
                    .plane_bounds
                    .is_some_and(|bounds| !bounds.expanded(reach).contains_point(p)),
        )
    }

    /// The nearest point of the patch, a face of `body`.
    fn project(
        &self,
        topo: &Topology,
        body: &BodyShells,
        p: Point3,
    ) -> Result<Hit, OperationsError> {
        let id = self.id;
        let surface = topo.face(id)?.surface();
        let mut rim_extent = None;
        let (point, u, v, kind) = match surface {
            FaceSurface::Plane { .. } => {
                let (_, q) =
                    remus_check::distance::point_to_face(topo, p, id)?.ok_or_else(unresolved)?;
                (q, 0.0, 0.0, Foot::Regular)
            }
            FaceSurface::Sphere(s) => {
                let q = if self.whole_sphere {
                    p
                } else {
                    remus_check::distance::point_to_face_of(
                        topo,
                        body,
                        p,
                        id,
                        remus_check::distance::DistanceOptions::default(),
                    )?
                    .ok_or_else(unresolved)?
                    .1
                };
                let r = q - s.center();
                // atan2 retains the radial component even very near a pole.
                let (x, y) = (r.dot(s.x_axis()), r.dot(s.y_axis()));
                let (u, v) = (y.atan2(x), r.dot(s.z_axis()).atan2(x.hypot(y)));
                let kind = if p == s.center() {
                    Foot::MultipleNormals
                } else {
                    Foot::Regular
                };
                let point = if self.whole_sphere {
                    s.evaluate(u, v)
                } else {
                    q
                };
                (point, u, v, kind)
            }
            FaceSurface::Torus(t) if self.rect.is_some() => {
                let rect = self.rect.as_ref().ok_or_else(unsupported)?;
                rect.project(t, p)
            }
            FaceSurface::Torus(t) => {
                let r = p - t.center();
                let (x, y) = (r.dot(t.x_axis()), r.dot(t.y_axis()));
                let radial = x.hypot(y) - t.major_radius();
                let z = r.dot(t.z_axis());
                // On the spine every tube angle minimizes distance. Only
                // relevant if this patch wins and lies within the cutoff.
                let uncertainty = 32.0 * f64::EPSILON * t.major_radius();
                let (u, v) = (y.atan2(x), z.atan2(radial));
                // In the equatorial plane the entire interior of the
                // spine circle projects to the pinch of a horn torus.
                let pinch = t.major_radius().to_bits() == t.minor_radius().to_bits()
                    && radial < 0.0
                    && z == 0.0;
                let kind = if pinch {
                    Foot::Singular
                } else if radial.hypot(z) <= uncertainty {
                    Foot::Ambiguous
                } else if x.hypot(y) <= uncertainty {
                    Foot::MultipleNormals
                } else {
                    Foot::Regular
                };
                let point = if pinch { t.center() } else { t.evaluate(u, v) };
                (point, u, v, kind)
            }
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
                let band = self.band.as_ref().ok_or_else(unsupported)?;
                let (u, v, on_axis) = band.project(p);
                let apex = matches!(surface, FaceSurface::Cone(_)) && v == 0.0;
                let kind = if apex {
                    Foot::Singular
                } else if on_axis {
                    Foot::MultipleNormals
                } else {
                    Foot::Regular
                };
                let mut foot = surface.evaluate(u, v).ok_or_else(unresolved)?;
                // Near a shallow cone's rim, reconstructing a point from
                // the distant apex can lose the shared edge. Include each
                // stored trim as a candidate for the nearest point.
                if matches!(surface, FaceSurface::Cone(_)) && !apex {
                    for &edge in &band.rims {
                        let (_, q) = remus_check::distance::point_to_edge(topo, p, edge)?;
                        let EdgeCurve::Circle(circle) = topo.edge(edge)?.curve() else {
                            return Err(unsupported());
                        };
                        let radius = circle.radius();
                        let gap = (q - p).length();
                        // A point on a stored rim has a direct witness
                        // independent of the flank's distant apex. Prefer
                        // it on a tie. Keep the apex budget off the rim.
                        if gap <= 64.0 * f64::EPSILON * radius {
                            foot = q;
                            rim_extent = Some(radius);
                            break;
                        }
                        if gap < (foot - p).length() {
                            foot = q;
                        }
                    }
                }
                (foot, u, v, kind)
            }
            FaceSurface::Nurbs(_) => return Err(unsupported()),
        };
        // A large carrier can cancel its placement almost completely.
        // Looking only at the world coordinates of the foot then misses
        // the rounding of e.g. radius * sin(pi) on the far meridian.
        let extent = match surface {
            FaceSurface::Plane { d, .. } => d.abs(),
            FaceSurface::Sphere(s) => s.radius(),
            FaceSurface::Cylinder(c) => c.radius().max(v.abs()),
            FaceSurface::Cone(_) => rim_extent.unwrap_or(v),
            FaceSurface::Torus(t) => t.major_radius() + t.minor_radius(),
            FaceSurface::Nurbs(_) => return Err(unsupported()),
        };
        // Squaring a finite, far-off query can overflow before the
        // normal cutoff has a chance to discard it.
        let d = point - p;
        let distance = d.x().hypot(d.y()).hypot(d.z());
        if !distance.is_finite() || 64.0 * f64::EPSILON * extent > Tolerance::new().linear {
            return Err(unresolved());
        }
        Ok(Hit {
            id,
            point,
            distance,
            u,
            v,
            kind,
        })
    }
}

// An axial plane needs just one subtraction. In particular a
// representable gap beside a nonzero offset must not be consumed by
// a general dot-product error budget.
fn axis_gap(surface: &FaceSurface, p: Point3) -> Option<f64> {
    let FaceSurface::Plane { normal, d } = surface else {
        return None;
    };
    let [x, y, z] = normal.0;
    match (x, y, z) {
        (1.0 | -1.0, 0.0, 0.0) => Some((p.x() - x * d).abs()),
        (0.0, 1.0 | -1.0, 0.0) => Some((p.y() - y * d).abs()),
        (0.0, 0.0, 1.0 | -1.0) => Some((p.z() - z * d).abs()),
        _ => None,
    }
}

/// Distance to a unit support plane bounds distance to its trim from
/// below. Charge the dot product for coordinates it actually uses. An
/// unrelated axial translation should not enlarge a side wall's band.
fn plane_lower_bound(surface: &FaceSurface, p: Point3) -> Option<f64> {
    let FaceSurface::Plane { normal, d } = surface else {
        return None;
    };
    let [x, y, z] = normal.0;
    let gap = (crate::dot_normal_point(*normal, p) - d).abs();
    let error =
        64.0 * f64::EPSILON * ((x * p.x()).abs() + (y * p.y()).abs() + (z * p.z()).abs() + d.abs());
    Some(gap - error)
}

fn query<T: Copy>(
    topo: &Topology,
    points: &[Point3],
    solid: SolidId,
    cutoff: Option<f64>,
    read: impl Fn(&Hit, Vec3) -> Result<T, OperationsError>,
    agrees: impl Fn(T, T) -> bool,
) -> Result<Vec<Option<T>>, OperationsError> {
    let patches = prepare(topo, solid)?;
    let body = BodyShells::of_solid(solid);
    // A finite coordinate can overflow squared lengths inside a trim
    // projection. Reject remote normal queries before projecting, only
    // when the conservative carrier and span bounds prove separation.
    // Avoid building the box for ordinary batches or unbounded queries.
    let envelope = cutoff.and_then(|limit| {
        if !points
            .iter()
            .any(|p| p.0.iter().any(|x| x.abs() > f64::MAX.sqrt() / 8.0))
        {
            return None;
        }
        let bounds = crate::measure::conservative_solid_bounding_box(topo, solid).ok()?;
        let magnitude = bounds
            .min
            .0
            .into_iter()
            .chain(bounds.max.0)
            .map(f64::abs)
            .fold(1.0, f64::max);
        Some(bounds.expanded(limit + 64.0 * f64::EPSILON * magnitude))
    });
    let mut hits = Vec::with_capacity(patches.len());
    let mut normals: Vec<(Point3, Vec3)> = Vec::new();
    let mut edges = CreaseEdges::default();
    let mut tied: Vec<FaceId> = Vec::new();
    points
        .iter()
        .map(|&p| {
            if !p.0.iter().all(|x| x.is_finite()) {
                return Err(OperationsError::InvalidInput {
                    reason: "nonfinite boundary query point".into(),
                });
            }
            if envelope.is_some_and(|bounds| !bounds.contains_point(p)) {
                return Ok(None);
            }
            hits.clear();
            let mut unresolved_planes = Vec::new();
            let mut upper = cutoff.unwrap_or(f64::INFINITY);
            #[cfg(not(target_arch = "wasm32"))]
            let mut deferred = Vec::new();
            for patch in &patches {
                // Visit curved patches first. A plane farther away than
                // an actual witness cannot contribute, even if a trim
                // ray on that plane would meet an unresolved arc end.
                if patch.out_of_reach(topo, p, upper)? {
                    continue;
                }
                #[cfg(not(target_arch = "wasm32"))]
                if let Some(extra) = &patch.extra {
                    match extra.project(topo, patch.id, p) {
                        Ok(Some(hit)) => {
                            upper = upper.min(hit.distance);
                            hits.push((patch, hit));
                        }
                        Ok(None) => {}
                        Err(err) => match extra {
                            bezier::Geometry::Patch(net, error) => {
                                deferred.push((net, *error, err));
                            }
                            bezier::Geometry::Plane => return Err(err),
                        },
                    }
                    continue;
                }
                let hit = match (patch.project(topo, &body, p), patch.plane_bounds) {
                    (Ok(hit), Some(bounds))
                        if !bounds
                            .expanded(Tolerance::new().linear)
                            .contains_point(hit.point) =>
                    {
                        unresolved_planes.push((patch, unresolved()));
                        continue;
                    }
                    (Ok(hit), _) => hit,
                    (Err(err), Some(_)) => {
                        unresolved_planes.push((patch, err));
                        continue;
                    }
                    (Err(err), None) => return Err(err),
                };
                upper = upper.min(hit.distance);
                hits.push((patch, hit));
            }
            // An earlier arc may have no usable parity ray. Only the final
            // witness can prove it too far away, independently of shell order.
            for (patch, err) in unresolved_planes {
                if !patch.out_of_reach(topo, p, upper)? {
                    return Err(err);
                }
            }
            // An unresolved side (e.g. a cylindrical patch seen from
            // its axis) need not win. Discard it only if its entire
            // hull subdivision clears the final witness and tie band.
            #[cfg(not(target_arch = "wasm32"))]
            for (net, error, err) in deferred {
                // A resolved witness competes at the arithmetic tie
                // precision below. Each coordinate of its foot lies
                // within upper of p. Retain the full cutoff allowance
                // when no witness is in range.
                let guard = if hits.is_empty() || cutoff.is_some_and(|c| upper >= c) {
                    Tolerance::new().linear
                } else {
                    let scale = p.0.into_iter().map(f64::abs).fold(1., f64::max);
                    error.max(64. * f64::EPSILON * (scale + upper).next_up())
                };
                if !upper.is_finite() || !net.certify(p, (upper + guard).next_up(), None) {
                    return Err(err);
                }
            }
            if hits.is_empty() && cutoff.is_some() {
                return Ok(None);
            }
            let best = hits
                .iter()
                .map(|(_, hit)| hit)
                .min_by(|a, b| a.distance.total_cmp(&b.distance))
                .ok_or_else(unresolved)?;
            #[cfg(not(target_arch = "wasm32"))]
            if cutoff.is_none()
                && best.distance > bezier::REACH
                && patches.iter().any(|patch| patch.extra.is_some())
            {
                return Err(unresolved());
            }
            // Resolve coincident feet at arithmetic precision, independently
            // of the normal cutoff. A nearby distinct face is not a crease
            // by itself; the crease band (`CreaseEdges`) reads it as one
            // only when the point lies within an edge's tolerance of a
            // sharp edge, after the faces' answer is settled.
            let scale =
                p.0.into_iter()
                    .chain(best.point.0)
                    .map(f64::abs)
                    .fold(1.0, f64::max);
            let rounding = 64.0 * f64::EPSILON * scale;
            if cutoff.is_some_and(|limit| best.distance > limit + rounding) {
                return Ok(None);
            }
            if rounding > Tolerance::new().linear {
                return Err(unresolved());
            }
            if cutoff.is_some_and(|limit| best.distance > limit) {
                return Ok(None);
            }
            let axial_witness = axis_gap(topo.face(best.id)?.surface(), p)
                .is_some_and(|gap| gap.to_bits() == best.distance.to_bits());
            let mut answer = None;
            let mut crease = false;
            let mut conflict = false;
            let mut separate = false;
            normals.clear();
            tied.clear();
            for (patch, hit) in hits
                .iter()
                .filter(|(_, h)| h.distance <= best.distance + rounding)
            {
                let surface = topo.face(hit.id)?.surface();
                let lower = if axial_witness {
                    axis_gap(surface, p).or_else(|| plane_lower_bound(surface, p))
                } else {
                    plane_lower_bound(surface, p)
                };
                if hit.id != best.id
                    && lower.is_some_and(|gap| gap > best.distance * (1.0 + 4.0 * f64::EPSILON))
                {
                    continue;
                }
                if !tied.contains(&hit.id) {
                    tied.push(hit.id);
                }
                // On the axis of a bore the cap and wall may return
                // different longitudes of the same sharp rim. Check
                // incidence at a common foot before comparing normals.
                let at_best;
                let hit = if (hit.point - best.point).length() > rounding {
                    #[cfg(not(target_arch = "wasm32"))]
                    if patch.extra.is_some() {
                        return Err(unresolved());
                    }
                    at_best = patch.project(topo, &body, best.point)?;
                    if at_best.distance <= rounding {
                        &at_best
                    } else {
                        hit
                    }
                } else {
                    hit
                };
                separate |= (hit.point - best.point).length() > rounding;
                match hit.kind {
                    Foot::Ambiguous => return Err(unresolved()),
                    Foot::MultipleNormals if cutoff.is_some() => return Err(unresolved()),
                    Foot::Singular => {
                        crease = true;
                        continue;
                    }
                    Foot::Regular | Foot::MultipleNormals => {}
                }
                let face = topo.face(hit.id)?;
                let n = match face.surface() {
                    FaceSurface::Nurbs(s) => s.normal(hit.u, hit.v)?,
                    other => other.normal(hit.u, hit.v).normalize()?,
                };
                let normal = if face.is_reversed() { -n } else { n };
                for &(q, other) in &normals {
                    if (hit.point - q).length() <= rounding && !same_normal(normal, other) {
                        crease = true;
                    }
                }
                normals.push((hit.point, normal));
                let value = read(hit, normal)?;
                conflict |= answer.is_some_and(|prior| !agrees(prior, value));
                answer = Some(value);
            }
            // Tied feet that disagree are a crease, not a refusal, when the
            // point lies in the band of the sharp edges joining their faces.
            // Ties on faces no such edge joins still refuse.
            if (crease && separate) || (!crease && conflict) {
                if edges.joined_by_creases(topo, solid, &tied, p, rounding)? {
                    Ok(None)
                } else {
                    Err(unresolved())
                }
            } else if crease {
                Ok(None)
            } else if answer.is_some() && edges.near_a_crease(topo, solid, best.id, p, rounding)? {
                Ok(None)
            } else {
                Ok(answer)
            }
        })
        .collect()
}

/// The edges of one solid read for the crease band: which faces each edge
/// bounds, whether it is a crease, and a conservative box of its curve,
/// each read once per query batch.
#[derive(Default)]
struct CreaseEdges {
    faces: Option<DetHashMap<EdgeId, Vec<FaceId>>>,
    crease: DetHashMap<EdgeId, bool>,
    boxes: DetHashMap<EdgeId, Option<Aabb3>>,
}

#[cfg(test)]
thread_local! {
    /// Point-to-edge projections the crease band ran on this thread (tests).
    static BAND_PROJECTIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Whether the crease band's box prefilter runs on this thread (tests).
    static BAND_PREFILTER: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
    /// An edge whose nearest point the crease band reads as unbounded, and
    /// whether its direct settle fails too, on this thread (tests).
    static BAND_UNBOUNDED: std::cell::Cell<(Option<EdgeId>, bool)> =
        const { std::cell::Cell::new((None, false)) };
    /// Direct band tests the crease band ran on this thread (tests).
    static BAND_SETTLES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Point-to-edge projections the crease band has run on this thread.
#[cfg(test)]
fn band_projections() -> usize {
    BAND_PROJECTIONS.with(std::cell::Cell::get)
}

impl CreaseEdges {
    /// Whether `p` lies within the crease band of an edge of `face` whose
    /// two sides meet at an angle. A point that close to a crease is on it,
    /// whichever face's foot is nearer.
    fn near_a_crease(
        &mut self,
        topo: &Topology,
        solid: SolidId,
        face: FaceId,
        p: Point3,
        rounding: f64,
    ) -> Result<bool, OperationsError> {
        // A sharp edge whose band cannot be settled refuses only when no
        // other edge settles the question, whatever order the edges come in.
        let mut unsettled = false;
        for edge_id in face_edges(topo, face)? {
            match self.holds(topo, solid, edge_id, p, rounding)? {
                Some(true) => return Ok(true),
                Some(false) => {}
                None => unsettled = true,
            }
        }
        if unsettled {
            Err(unbounded_crease())
        } else {
            Ok(false)
        }
    }

    /// Whether the faces whose feet tie at `p` are joined to one another
    /// by crease edges whose bands hold `p`: a point in the band of a sharp
    /// edge equidistant from both its faces (inside a convex edge, outside
    /// a concave one). Feet that tie on faces no such edge joins (separate
    /// minima, the middle of a thin wall, two feet on one face) are not.
    fn joined_by_creases(
        &mut self,
        topo: &Topology,
        solid: SolidId,
        faces: &[FaceId],
        p: Point3,
        rounding: f64,
    ) -> Result<bool, OperationsError> {
        fn find(root: &mut [usize], mut i: usize) -> usize {
            while root[i] != i {
                root[i] = root[root[i]];
                i = root[i];
            }
            i
        }
        if faces.len() < 2 {
            return Ok(false);
        }
        // Union-find over the tied faces; at most a handful.
        let mut root: Vec<usize> = (0..faces.len()).collect();
        let mut unsettled = Vec::new();
        for (i, &face) in faces.iter().enumerate() {
            for edge_id in face_edges(topo, face)? {
                match self.holds(topo, solid, edge_id, p, rounding)? {
                    Some(true) => self.join(&mut root, faces, i, edge_id, find),
                    Some(false) => {}
                    None => unsettled.push((i, edge_id)),
                }
            }
        }
        let joined = |root: &mut [usize]| {
            let first = find(root, 0);
            (1..faces.len()).all(|i| find(root, i) == first)
        };
        if joined(&mut root) {
            return Ok(true);
        }
        // Not joined by the settled edges. Edges whose band could not be
        // settled refuse only if they could still join the faces.
        for (i, edge_id) in unsettled.iter().copied() {
            self.join(&mut root, faces, i, edge_id, find);
        }
        if joined(&mut root) {
            Err(unbounded_crease())
        } else {
            Ok(false)
        }
    }

    /// Joins tied face `i` to the other tied faces `edge` bounds.
    fn join(
        &self,
        root: &mut [usize],
        faces: &[FaceId],
        i: usize,
        edge: EdgeId,
        find: fn(&mut [usize], usize) -> usize,
    ) {
        let others = self
            .faces
            .as_ref()
            .and_then(|map| map.get(&edge))
            .map_or(&[][..], Vec::as_slice);
        for other in others {
            if let Some(j) = faces.iter().position(|f| f == other) {
                let (a, b) = (find(root, i), find(root, j));
                root[a] = b;
            }
        }
    }

    /// Whether `p` lies in the crease band of `edge`, a crease. The band is
    /// a length: along the edge, the edge's effective tolerance (RFC 0004:
    /// its own stored tolerance, or for an edge that stores none, the tube
    /// of its larger vertex tolerance, as sewing records the gaps it
    /// closes), never below the default linear tolerance or the query's
    /// `rounding`; and within an end vertex's own ball, at least that
    /// vertex's tolerance.
    ///
    /// The cheap readings come first: an edge whose box (grown by twice the
    /// band) misses `p` is out, then a G1 edge has no band at all, and only
    /// then is `p` measured against the curve. Where the curve's nearest
    /// point cannot be bounded, the band is settled on the curve directly
    /// ([`crate::distance::point_within_edge`]); a sharp edge for which that
    /// too settles neither way reads `None`, unsettled, and its callers
    /// refuse only where it could change their answer. It needs a sharp
    /// edge whose grown box holds `p` (or that has no box): in the browser
    /// kernel, or for a carrier the direct test does not read (lines,
    /// circles, hyperbolas, parabolas), the nearest point alone decides.
    fn holds(
        &mut self,
        topo: &Topology,
        solid: SolidId,
        edge_id: EdgeId,
        p: Point3,
        rounding: f64,
    ) -> Result<Option<bool>, OperationsError> {
        let edge = topo.edge(edge_id)?;
        // A point-like edge (a cone apex written as an edge) has no two
        // sides; the apex itself reads as singular.
        if edge.start() == edge.end() && matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(Some(false));
        }
        let (start, end) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
        let band = Tolerance::new()
            .linear
            .max(edge.effective_tolerance(start.tolerance().max(end.tolerance())))
            .max(rounding);
        let at_vertex = [start, end]
            .into_iter()
            .any(|vertex| (p - vertex.point()).length() <= vertex.tolerance().max(band));
        // Project only onto edges whose conservative box, grown by twice
        // the band, holds `p`: any other edge lies farther than the band.
        if !at_vertex {
            let bound = if let Some(bound) = self.boxes.get(&edge_id) {
                *bound
            } else {
                let bound = edge_box(topo, edge_id)?;
                self.boxes.insert(edge_id, bound);
                bound
            };
            #[cfg(test)]
            let bound = bound.filter(|_| BAND_PREFILTER.with(std::cell::Cell::get));
            if bound.is_some_and(|aabb| !aabb.expanded(2.0 * band).contains_point(p)) {
                return Ok(Some(false));
            }
        }
        // A smooth edge has no band, so nothing about it can refuse.
        if !self.is_crease(topo, solid, edge_id)? {
            return Ok(Some(false));
        }
        if at_vertex {
            return Ok(Some(true));
        }
        #[cfg(test)]
        BAND_PROJECTIONS.with(|n| n.set(n.get() + 1));
        #[cfg(test)]
        let forced = BAND_UNBOUNDED.with(std::cell::Cell::get);
        #[cfg(not(test))]
        let forced = (None, false);
        let projected = if forced.0 == Some(edge_id) {
            Err(unresolved())
        } else {
            crate::distance::point_to_edge(topo, p, edge_id)
        };
        // A distance that is not a number is never within the band.
        if let Ok(found) = projected {
            return Ok(Some(found.distance <= band));
        }
        // The nearest point could not be bounded (it may be ambiguous far
        // from the band). Whether `p` is within the band is a smaller
        // question: settle it on the curve directly, and refuse only a sharp
        // edge for which neither answer is certified.
        #[cfg(test)]
        BAND_SETTLES.with(|n| n.set(n.get() + 1));
        if forced.0 == Some(edge_id) && forced.1 {
            return Ok(None);
        }
        crate::distance::point_within_edge(topo, p, edge_id, band)
    }

    /// Whether the faces either side of `edge` meet at an angle: not G1
    /// across it, as the solid's smooth-edge query reads it (normals within
    /// about 1.4e-5 rad at three samples). That is looser than the 1e-12
    /// coincident feet are compared at; see [`solid_boundary_normals`].
    /// An edge that reading cannot decide (fewer than three samples, or a
    /// failed reading) is a crease, never smooth by default; so is an edge
    /// with no two sides.
    fn is_crease(
        &mut self,
        topo: &Topology,
        solid: SolidId,
        edge: EdgeId,
    ) -> Result<bool, OperationsError> {
        if let Some(&crease) = self.crease.get(&edge) {
            return Ok(crease);
        }
        if self.faces.is_none() {
            let mut faces: DetHashMap<EdgeId, Vec<FaceId>> = DetHashMap::default();
            for face in solid_faces(topo, solid)? {
                for e in face_edges(topo, face)? {
                    faces.entry(e).or_default().push(face);
                }
            }
            self.faces = Some(faces);
        }
        let sides = self
            .faces
            .as_ref()
            .and_then(|faces| faces.get(&edge))
            .map_or(&[][..], Vec::as_slice);
        // A reading that fails, like one that cannot sample the edge, is no
        // proof of smoothness: the edge keeps its band.
        let smooth = match *sides {
            [face] => crate::query::self_seam_is_g1(topo, edge, face).unwrap_or(false),
            [a, b] => crate::query::edge_is_g1(topo, edge, a, b).unwrap_or(false),
            _ => false,
        };
        self.crease.insert(edge, !smooth);
        Ok(!smooth)
    }
}

/// A certified conservative box of an edge's curve over its stored trim, or
/// `None` where no such box is known: an edge with no stored trim (whose
/// range a guess from its end points could get wrong) or a curve with no
/// certified bound. The crease band always projects onto such an edge.
fn edge_box(topo: &Topology, edge_id: EdgeId) -> Result<Option<Aabb3>, OperationsError> {
    use remus_geometry::bounds::curve::{
        circle_arc_bounds, ellipse_arc_bounds, hyperbola_arc_bounds, line_segment_bounds,
        nurbs_curve_bounds, parabola_arc_bounds,
    };
    let edge = topo.edge(edge_id)?;
    let bound = match (edge.curve(), edge.trim()) {
        // A line edge is the segment between its vertices.
        (EdgeCurve::Line, _) => line_segment_bounds(
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        ),
        (_, None) => return Ok(None),
        (EdgeCurve::Circle(c), Some((t0, t1))) => circle_arc_bounds(c, t0, t1),
        (EdgeCurve::Ellipse(e), Some((t0, t1))) => ellipse_arc_bounds(e, t0, t1),
        (EdgeCurve::Parabola(c), Some((t0, t1))) => parabola_arc_bounds(c, t0, t1),
        (EdgeCurve::Hyperbola(c), Some((t0, t1))) => hyperbola_arc_bounds(c, t0, t1),
        (EdgeCurve::NurbsCurve(c), Some((t0, t1))) => nurbs_curve_bounds(c, t0, t1),
    };
    Ok(bound.is_prunable().then(|| bound.aabb()))
}
