//! Line contacts an exact boolean result must not keep.
//!
//! A face of one operand can be tangent to a face of the other along a
//! straight line: a plane that holds one ruling of a cylinder, or two
//! cylinders with parallel axes that touch. Phase FF emits no section there,
//! because a grazing line splits no face, so both faces can reach the result
//! whole. When they bound the same piece of material, the boundary touches
//! itself along that line. A hole drilled tangent to a wall from the inside
//! leaves a wall of zero thickness (#1739): every edge still has two faces
//! and the Euler count balances, so no topological gate sees it, yet the
//! result is not a solid.
//!
//! [`result_touches_itself_along_a_line`] finds the tangent lines of the
//! operand pair and refuses a result in which one of them runs through the
//! interior of two faces of one piece. Two separate pieces that touch along
//! a line (a cylinder fused against a box wall) are a disjoint union and are
//! left alone, as is a tangent line that is an edge of the faces it joins
//! (a fillet meeting its support).
//!
//! # What is decided, and how
//!
//! The tangent lines are closed form, read within phase FF's own tangency
//! band ([`TANGENT_BAND`]): the pairs FF leaves unsectioned because they
//! graze. Whether a point of a line is on a face
//! is read with [`remus_check::distance::point_to_face`] and its distance to
//! the face's edges with [`remus_check::distance::point_to_edge`], which is
//! exact for lines and circles; other edge curves are measured on
//! [`EDGE_SAMPLES`] chords. The line is tested at the midpoint of every
//! interval between the places where an edge of a candidate face meets or
//! ends beside it, so a contact shorter than one such interval of a sampled
//! curve can be missed. A point counts only when it is on both faces and
//! farther than [`MARGIN_TOLERANCES`] linear tolerances from every edge of
//! each, which proves a contact at least twice that long. A measurement that
//! fails leaves the point undecided, and undecided never refuses.

use remus_math::compact_sort::CompactSort;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Sine below which two unit directions are read as parallel, and cosine
/// below which as perpendicular: phase FF's own bound for a plane parallel
/// to a cylinder axis.
pub(super) const PARALLEL: f64 = 1.0e-9;

/// Relative band within which a plane or cylinder is read as tangent to a
/// cylinder: phase FF's own. A plane whose distance from the axis is within
/// `1e-9` of the radius gets no section there, and a nearer one is cut along
/// two lines. A surface clear of the cylinder by more than this, however
/// little, leaves a wall, and that wall is geometry the engine resolves (a
/// bore `1e-7` inside a plate's side is cut exactly).
pub(super) const TANGENT_BAND: f64 = 1.0e-9;

/// Sine bound for a radial direction measured from a point, which carries
/// the point's rounding.
const RADIAL_ALIGNMENT: f64 = 1.0e-6;

/// Distance, in linear tolerances, a contact point keeps from every edge of
/// both faces. The drilled-hole cell demands the same clearance before it
/// calls a tool clear of a face (`local_cut::CLEARANCE_TOLERANCES`).
const MARGIN_TOLERANCES: f64 = 1.0e3;

/// Chords a curved edge other than a circle is measured on.
const EDGE_SAMPLES: usize = 32;

/// A straight line along which two surfaces share a tangent plane.
#[derive(Clone, Copy)]
pub(super) struct ContactLine {
    pub(super) point: Point3,
    /// Unit direction.
    pub(super) dir: Vec3,
    /// Unit normal of the shared tangent plane.
    pub(super) normal: Vec3,
}

impl ContactLine {
    fn parameter(&self, point: Point3) -> f64 {
        (point - self.point).dot(self.dir)
    }

    fn at(&self, t: f64) -> Point3 {
        self.point + self.dir * t
    }

    fn same_line(&self, other: &Self, tol: f64) -> bool {
        let offset = other.point - self.point;
        self.dir.cross(other.dir).length() <= PARALLEL
            && (offset - self.dir * offset.dot(self.dir)).length() <= tol
    }
}

fn is_unit(v: Vec3) -> bool {
    (v.length() - 1.0).abs() <= PARALLEL
}

/// The plane of `surface` as `(normal, d)`, when it is one.
fn as_plane(surface: &FaceSurface) -> Option<(Vec3, f64)> {
    match surface {
        FaceSurface::Plane { normal, d } => Some((*normal, *d)),
        FaceSurface::Cylinder(_)
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    }
}

/// The cylinder of `surface`, when it is one.
fn as_cylinder(surface: &FaceSurface) -> Option<&CylindricalSurface> {
    match surface {
        FaceSurface::Cylinder(cylinder) => Some(cylinder),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    }
}

/// The line along which a plane holds one ruling of `cylinder`.
fn plane_cylinder_line(normal: Vec3, d: f64, cylinder: &CylindricalSurface) -> Option<ContactLine> {
    let axis = cylinder.axis();
    if !is_unit(normal) || !is_unit(axis) || normal.dot(axis).abs() > PARALLEL {
        return None;
    }
    let origin = cylinder.origin();
    let height = normal.dot(origin - Point3::new(0.0, 0.0, 0.0)) - d;
    let radius = cylinder.radius();
    ((height.abs() - radius).abs() <= TANGENT_BAND * radius).then(|| ContactLine {
        point: origin - normal * height,
        dir: axis,
        normal,
    })
}

/// The line along which two cylinders with parallel axes touch, from outside
/// or one inside the other.
fn cylinder_cylinder_line(
    one: &CylindricalSurface,
    two: &CylindricalSurface,
    tol: f64,
) -> Option<ContactLine> {
    let axis = one.axis();
    if !is_unit(axis) || !is_unit(two.axis()) || axis.cross(two.axis()).length() > PARALLEL {
        return None;
    }
    let offset = two.origin() - one.origin();
    let across = offset - axis * offset.dot(axis);
    let distance = across.length();
    if distance <= tol {
        // Coaxial: the same carrier or nested ones, never one line.
        return None;
    }
    let toward = across * (1.0 / distance);
    let (r1, r2) = (one.radius(), two.radius());
    let reach = if (distance - (r1 + r2)).abs() <= TANGENT_BAND * (r1 + r2) {
        r1
    } else if (distance - (r1 - r2).abs()).abs() <= TANGENT_BAND * r1.max(r2) {
        if r1 > r2 { r1 } else { -r1 }
    } else {
        return None;
    };
    Some(ContactLine {
        point: one.origin() + toward * reach,
        dir: axis,
        normal: toward,
    })
}

/// The line along which `first` and `second` are tangent, when they are a
/// plane holding a ruling of a cylinder or two parallel cylinders touching.
pub(super) fn tangent_line(
    first: &FaceSurface,
    second: &FaceSurface,
    tol: f64,
) -> Option<ContactLine> {
    if let (Some(one), Some(two)) = (as_cylinder(first), as_cylinder(second)) {
        return cylinder_cylinder_line(one, two, tol);
    }
    let (plane, cylinder) = as_plane(first)
        .zip(as_cylinder(second))
        .or_else(|| as_plane(second).zip(as_cylinder(first)))?;
    plane_cylinder_line(plane.0, plane.1, cylinder)
}

/// Whether `surface` contains `line` and has `line.normal` as its normal
/// along it.
fn holds_line(surface: &FaceSurface, line: &ContactLine, tol: f64) -> bool {
    match surface {
        FaceSurface::Plane { normal, d } => {
            is_unit(*normal)
                && normal.cross(line.normal).length() <= RADIAL_ALIGNMENT
                && (normal.dot(line.point - Point3::new(0.0, 0.0, 0.0)) - d).abs() <= tol
        }
        FaceSurface::Cylinder(cylinder) => {
            let axis = cylinder.axis();
            if !is_unit(axis) || axis.cross(line.dir).length() > PARALLEL {
                return false;
            }
            let offset = line.point - cylinder.origin();
            let radial = offset - axis * offset.dot(axis);
            let length = radial.length();
            (length - cylinder.radius()).abs() <= tol
                && radial.cross(line.normal).length() <= RADIAL_ALIGNMENT * length
        }
        FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => false,
    }
}

/// The distinct lines along which a face of `a` is tangent to a face of `b`.
fn operand_contact_lines(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    tol: f64,
) -> Result<Vec<ContactLine>, crate::OperationsError> {
    let carriers = |solid: SolidId| -> Result<Vec<&FaceSurface>, crate::OperationsError> {
        let mut surfaces = Vec::new();
        for face in remus_topology::explorer::solid_faces(topo, solid)? {
            let surface = topo.face(face)?.surface();
            if matches!(
                surface,
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_)
            ) {
                surfaces.push(surface);
            }
        }
        Ok(surfaces)
    };
    let of_a = carriers(a)?;
    let of_b = carriers(b)?;
    let mut lines: Vec<ContactLine> = Vec::new();
    for first in &of_a {
        for second in &of_b {
            if let Some(line) = tangent_line(first, second, tol)
                && !lines.iter().any(|known| known.same_line(&line, tol))
            {
                lines.push(line);
            }
        }
    }
    Ok(lines)
}

/// The edges that bound `face`: every edge its wires use once. An edge used
/// twice is a seam the surface runs straight through.
fn bounding_edges(topo: &Topology, face: FaceId) -> Result<Vec<EdgeId>, crate::OperationsError> {
    let face = topo.face(face)?;
    let mut uses: Vec<(EdgeId, usize)> = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            match uses.iter_mut().find(|(edge, _)| *edge == oriented.edge()) {
                Some((_, count)) => *count += 1,
                None => uses.push((oriented.edge(), 1)),
            }
        }
    }
    Ok(uses
        .into_iter()
        .filter_map(|(edge, count)| (count == 1).then_some(edge))
        .collect())
}

/// `edge` as a polyline: its two ends when straight, else its ends and
/// [`EDGE_SAMPLES`] chords between them.
fn edge_polyline(topo: &Topology, edge: EdgeId) -> Result<Vec<Point3>, crate::OperationsError> {
    let edge = topo.edge(edge)?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    if matches!(edge.curve(), EdgeCurve::Line) {
        return Ok(vec![start, end]);
    }
    let Ok((t0, t1)) = edge.strict_domain() else {
        return Ok(vec![start, end]);
    };
    Ok((0..=EDGE_SAMPLES)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = (t1 - t0).mul_add(k as f64 / EDGE_SAMPLES as f64, t0);
            edge.curve().evaluate_with_endpoints(t, start, end)
        })
        .collect())
}

fn point_segment_distance(point: Point3, a: Point3, b: Point3) -> f64 {
    let along = b - a;
    let length_sq = along.dot(along);
    let s = if length_sq > 0.0 {
        ((point - a).dot(along) / length_sq).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (point - (a + along * s)).length()
}

/// Parameter on `line` of its closest approach to the segment `a`–`b`, when
/// the two come within `band` and are not parallel.
fn approach_parameter(line: &ContactLine, a: Point3, b: Point3, band: f64) -> Option<f64> {
    let along = b - a;
    let from = line.point - a;
    let cosine = line.dir.dot(along);
    let length_sq = along.dot(along);
    let denominator = length_sq - cosine * cosine;
    if denominator <= length_sq * PARALLEL {
        return None;
    }
    let s = ((along.dot(from) - line.dir.dot(from) * cosine) / denominator).clamp(0.0, 1.0);
    let foot = a + along * s;
    let t = line.parameter(foot);
    ((foot - line.at(t)).length() <= band).then_some(t)
}

/// Whether `point`, a point of the face's surface, is on `face` and farther
/// than `margin` from every edge that bounds it. `false` when undecided.
fn strictly_inside(
    topo: &Topology,
    face: FaceId,
    edges: &[EdgeId],
    point: Point3,
    margin: f64,
    tol: f64,
) -> bool {
    let on_face = match remus_check::distance::point_to_face(topo, point, face) {
        Ok(Some((distance, _))) => distance <= tol,
        Ok(None) | Err(_) => {
            remus_check::classify::surface_point_in_face(topo, face, point).unwrap_or(false)
        }
    };
    on_face
        && edges.iter().all(|&edge| {
            let distance = match remus_check::distance::point_to_edge(topo, point, edge) {
                Ok((distance, _)) => distance,
                Err(_) => match edge_polyline(topo, edge) {
                    Ok(polyline) => polyline
                        .windows(2)
                        .map(|pair| point_segment_distance(point, pair[0], pair[1]))
                        .fold(f64::INFINITY, f64::min),
                    Err(_) => return false,
                },
            };
            distance > margin
        })
}

/// A face of the result that holds a contact line.
struct Holder {
    face: FaceId,
    /// Index of the face's outer-shell component; `None` on a cavity shell.
    piece: Option<usize>,
    edges: Vec<EdgeId>,
}

/// Whether two faces bound the same piece of material: not two outer
/// components, which are separate bodies. A cavity bounds the body around it.
fn same_piece(a: &Holder, b: &Holder) -> bool {
    a.piece.zip(b.piece).is_none_or(|(a, b)| a == b)
}

/// Whether `line` runs through the interior of two of `holders` that bound
/// the same piece of material.
fn line_inside_two_faces(
    topo: &Topology,
    holders: &[Holder],
    line: &ContactLine,
    margin: f64,
    tol: f64,
) -> Result<bool, crate::OperationsError> {
    // Where an edge ends beside the line or meets it: the membership of the
    // line in each face can only change there.
    let mut events: Vec<f64> = Vec::new();
    for holder in holders {
        for &edge in &holder.edges {
            let polyline = edge_polyline(topo, edge)?;
            events.extend(polyline.iter().map(|&point| line.parameter(point)));
            events.extend(
                polyline
                    .windows(2)
                    .filter_map(|pair| approach_parameter(line, pair[0], pair[1], margin)),
            );
        }
    }
    events.retain(|t| t.is_finite());
    events.compact_sort_by(f64::total_cmp);
    for pair in events.windows(2) {
        if pair[1] - pair[0] <= 2.0 * margin {
            continue;
        }
        let point = line.at(0.5 * (pair[0] + pair[1]));
        let mut inside: Vec<&Holder> = Vec::new();
        for holder in holders {
            if inside.iter().any(|known| same_piece(known, holder))
                && strictly_inside(topo, holder.face, &holder.edges, point, margin, tol)
            {
                return Ok(true);
            }
            if !inside.iter().any(|known| same_piece(known, holder))
                && strictly_inside(topo, holder.face, &holder.edges, point, margin, tol)
            {
                inside.push(holder);
            }
        }
    }
    Ok(false)
}

/// Whether the boundary of `result` touches itself along a line where a face
/// of `a` is tangent to a face of `b`.
///
/// # Errors
///
/// Returns an error for a failed topology lookup.
pub(super) fn result_touches_itself_along_a_line(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    result: SolidId,
    tolerance: Tolerance,
) -> Result<bool, crate::OperationsError> {
    let tol = tolerance.linear;
    let lines = operand_contact_lines(topo, a, b, tol)?;
    if lines.is_empty() {
        return Ok(false);
    }
    let margin = MARGIN_TOLERANCES * tol;
    let components = super::assembly::face_components(topo, result);
    let faces = remus_topology::explorer::solid_faces(topo, result)?;
    for line in &lines {
        let mut holders = Vec::new();
        for &face in &faces {
            if holds_line(topo.face(face)?.surface(), line, tol) {
                holders.push(Holder {
                    face,
                    piece: components.iter().position(|piece| piece.contains(&face)),
                    edges: bounding_edges(topo, face)?,
                });
            }
        }
        if holders.len() >= 2 && line_inside_two_faces(topo, &holders, line, margin, tol)? {
            log::debug!(
                "boolean result touches itself along the tangent line through {:?} along {:?}",
                line.point,
                line.dir
            );
            return Ok(true);
        }
    }
    Ok(false)
}

/// Sine of the angle between two cylinder axes below which they are read as
/// too near parallel for an isolated tangent point: their contacts are lines
/// ([`cylinder_cylinder_line`]) or are not resolved in closed form.
const CROSSING: f64 = 1.0e-6;

/// Relative bound below which the second-order model at a tangent contact is
/// read as degenerate, and the contact left undecided.
const DEGENERATE_FORM: f64 = 1.0e-9;

/// Points along a tangent line at which [`zero_thickness_contacts`]
/// looks for one where the two walls alone meet.
const LINE_SAMPLES: usize = 64;

/// How the material of a boolean and its complement fall about a tangent
/// contact, on a small sphere about a point (or circle about a line).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Pinch {
    /// Connected sectors of material.
    pub(super) inside: usize,
    /// Connected sectors of the complement.
    pub(super) outside: usize,
    /// Whether some sector lies inside both operands: the operands do more
    /// than touch there.
    pub(super) overlap: bool,
}

impl Pinch {
    /// Whether the boundary is not a manifold at the contact: the material
    /// there is not one disc (one sector, with one complementary sector).
    pub(super) const fn pinched(self) -> bool {
        self.inside > 0 && self.outside > 0 && (self.inside > 1 || self.outside > 1)
    }
}

/// What the material of a boolean is, from whether a point is inside the
/// first operand and the second.
fn material(op: super::BooleanOp, first: bool, second: bool) -> bool {
    match op {
        super::BooleanOp::Fuse => first || second,
        super::BooleanOp::Intersect => first && second,
        super::BooleanOp::Cut => first && !second,
    }
}

/// The sectors of `op`'s material and complement among regions in the given
/// operand `states` (inside the first, inside the second), connected where
/// `adjacent` says.
fn sectors(op: super::BooleanOp, states: &[[bool; 2]], adjacent: &[(usize, usize)]) -> Pinch {
    let solid: Vec<bool> = states
        .iter()
        .map(|state| material(op, state[0], state[1]))
        .collect();
    let components = |want: bool| -> usize {
        let mut label: Vec<usize> = (0..solid.len()).collect();
        let mut changed = true;
        while changed {
            changed = false;
            for &(i, j) in adjacent {
                if solid[i] == want && solid[j] == want && label[i] != label[j] {
                    let low = label[i].min(label[j]);
                    label[i] = low;
                    label[j] = low;
                    changed = true;
                }
            }
        }
        let mut roots: Vec<usize> = (0..solid.len())
            .filter(|&i| solid[i] == want)
            .map(|i| label[i])
            .collect();
        roots.compact_sort_unstable();
        roots.dedup();
        roots.len()
    };
    Pinch {
        inside: components(true),
        outside: components(false),
        overlap: states.iter().any(|state| state[0] && state[1]),
    }
}

/// A point at which a cylinder of the first operand and one of the second,
/// with crossing axes, share a tangent plane: the walls touch there to first
/// order, and near it they are two quadric sheets meeting at the point.
#[derive(Clone, Copy, Debug)]
pub(super) struct ContactPoint {
    pub(super) point: Point3,
    /// Unit normal of the shared tangent plane.
    pub(super) normal: Vec3,
    /// Whether `normal` points out of the first cylinder at `point`, and out
    /// of the second.
    outward: [bool; 2],
    /// Unit axes of the two cylinders.
    axes: [Vec3; 2],
    /// Radii of the two cylinders.
    radii: [f64; 2],
}

/// The points at which two cylinders whose axes cross are tangent.
///
/// The normal of a cylinder is radial, so a shared normal is square to both
/// axes: along `n = a₁ × a₂ / |a₁ × a₂|`. The point is then `r₁` from the
/// first axis and `r₂` from the second along `n`, at the axes' closest
/// points, which lie `d = (o₂ − o₁)·n` apart along `n`: `s₁r₁ = d + s₂r₂`
/// for signs `s₁, s₂`, within phase FF's relative band ([`TANGENT_BAND`]).
/// `|d| = r₁ + r₂` is an external touch, `|d| = |r₁ − r₂|` an internal one
/// (one wall inside the other but for the point).
///
/// The band is not widened to the linear tolerance. A drill `1e-8` to `5e-8`
/// off tangency (outside the band from `1.7e-8` on) leaves no pinch in the
/// B-rep: the section edges nearest the point lie `3.7e-4` to `1e-3` from
/// it (the opening's real size, `√(2rε)`), vertex-disjoint edges at least
/// `8.9e-4` apart; the non-manifold edges some of their display meshes show
/// are the tessellation's, varying with the deflection.
pub(super) fn cylinder_cylinder_points(
    one: &CylindricalSurface,
    two: &CylindricalSurface,
) -> Vec<ContactPoint> {
    let (a1, a2) = (one.axis(), two.axis());
    if !is_unit(a1) || !is_unit(a2) {
        return Vec::new();
    }
    let cross = a1.cross(a2);
    let sine = cross.length();
    if sine <= CROSSING {
        return Vec::new();
    }
    let normal = cross * (1.0 / sine);
    let delta = two.origin() - one.origin();
    let t1 = delta.cross(a2).dot(cross) / (sine * sine);
    let d = delta.dot(normal);
    let (r1, r2) = (one.radius(), two.radius());
    let band = TANGENT_BAND * (r1 + r2);
    let foot = one.origin() + a1 * t1;
    let mut points = Vec::new();
    for s1 in [1.0_f64, -1.0] {
        for s2 in [1.0_f64, -1.0] {
            let residual = s1.mul_add(r1, -s2 * r2) - d;
            if residual.abs() <= band && t1.is_finite() {
                points.push(ContactPoint {
                    point: foot + normal * (s1 * r1),
                    normal,
                    outward: [s1 > 0.0, s2 > 0.0],
                    axes: [a1, a2],
                    radii: [r1, r2],
                });
            }
        }
    }
    points
}

/// The material of `op` about `contact`, read from the two walls'
/// second-order shapes there. `reversed` says, for each operand, whether its
/// face is reversed against the cylinder's outward normal, so that its
/// material lies outside the radius (a bore) rather than inside it.
///
/// On a small sphere about the point, each operand's inside is the cap below
/// its wall, which crosses the sphere's equator (the tangent plane) at a
/// height `−s (τ·e)² / 2r` times the radius squared, for a tangent direction
/// `τ`, `e` square to the axis in the tangent plane and `s` the sign of the
/// normal out of the cylinder. So the sphere splits into the cap beneath
/// both walls, the cap above both, and a band in which only the wall that
/// crossed lower has been passed: which one changes where the quadratic form
/// `g(τ) = h₂ − h₁` changes sign, four arcs when it is indefinite and one
/// all round when it is definite. The result's material on the sphere is the
/// operation of the two insides on each of those regions.
///
/// Returns `None` for a form too near degenerate to read.
pub(super) fn pinch_at(
    op: super::BooleanOp,
    contact: &ContactPoint,
    reversed: [bool; 2],
) -> Option<Pinch> {
    let n = contact.normal;
    let u = contact.axes[0];
    let v = n.cross(u);
    // `e₁ = n × a₁ = v`; the second's square direction in the same plane.
    let e2 = n.cross(contact.axes[1]);
    let (e2u, e2v) = (e2.dot(u), e2.dot(v));
    let sign = |outward: bool| if outward { 1.0 } else { -1.0 };
    let (s1, s2) = (sign(contact.outward[0]), sign(contact.outward[1]));
    let (k1, k2) = (0.5 / contact.radii[0], 0.5 / contact.radii[1]);
    // g(φ) = s₁k₁ sin²φ − s₂k₂ (cos φ e₂u + sin φ e₂v)², τ = cos φ u + sin φ v.
    let a = -s2 * k2 * e2u * e2u;
    let b = -s2 * k2 * e2u * e2v;
    let c = s1.mul_add(k1, -s2 * k2 * e2v * e2v);
    let det = a.mul_add(c, -b * b);
    let scale = k1.max(k2);
    if det.abs() <= DEGENERATE_FORM * scale * scale {
        return None;
    }
    // Inside the radius below the wall: at the sphere's bottom pole (`−n`) a
    // cylinder's inside lies there when its normal is `n`; a reversed face's
    // material is the outside.
    let bottom = [
        contact.outward[0] != reversed[0],
        contact.outward[1] != reversed[1],
    ];
    let top = [!bottom[0], !bottom[1]];
    // Where `g > 0` the first wall is crossed lower, so only it has flipped.
    let positive = [!bottom[0], bottom[1]];
    let negative = [bottom[0], !bottom[1]];
    let arcs: Vec<[bool; 2]> = if det < 0.0 {
        vec![positive, negative, positive, negative]
    } else if a + c > 0.0 {
        vec![positive]
    } else {
        vec![negative]
    };
    let mut states = vec![bottom, top];
    states.extend(arcs.iter().copied());
    // Regions 0 and 1 are the caps; each arc borders both caps and the arcs
    // either side of it.
    let count = arcs.len();
    let mut adjacent = Vec::new();
    for k in 0..count {
        adjacent.push((0, 2 + k));
        adjacent.push((1, 2 + k));
        if count > 1 {
            adjacent.push((2 + k, 2 + (k + 1) % count));
        }
    }
    Some(sectors(op, &states, &adjacent))
}

/// The material of `op` about a tangent `line` of `surfaces` (a plane or a
/// cylinder each, as [`tangent_line`] finds them), read on a small circle
/// about the line in its cross-section. Each wall bends away from the
/// tangent plane by its signed curvature there (none for a plane), so the
/// circle splits into the part below both walls, the part above both, and
/// two wedges, one either side, between them: the regions in cyclic order
/// bottom, wedge, top, wedge. `reversed` as for [`pinch_at`].
///
/// Returns `None` when the walls bend alike (the same carrier) or a surface
/// is neither a plane nor a cylinder.
fn line_pinch(
    op: super::BooleanOp,
    line: &ContactLine,
    surfaces: [&FaceSurface; 2],
    reversed: [bool; 2],
) -> Option<Pinch> {
    let n = line.normal;
    let mut bottom = [false; 2];
    let mut bend = [0.0_f64; 2];
    for (k, surface) in surfaces.iter().enumerate() {
        match surface {
            FaceSurface::Plane { normal, .. } => {
                bottom[k] = (normal.dot(n) > 0.0) != reversed[k];
            }
            FaceSurface::Cylinder(cylinder) => {
                let axis = cylinder.axis();
                let offset = line.point - cylinder.origin();
                let radial = offset - axis * offset.dot(axis);
                let outward = radial.dot(n) > 0.0;
                bottom[k] = outward != reversed[k];
                bend[k] = if outward { 1.0 } else { -1.0 } / cylinder.radius();
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return None,
        }
    }
    let c = bend[0] - bend[1];
    let scale = bend[0].abs().max(bend[1].abs());
    if scale <= 0.0 || c.abs() <= DEGENERATE_FORM * scale {
        return None;
    }
    let top = [!bottom[0], !bottom[1]];
    let wedge = if c > 0.0 {
        [!bottom[0], bottom[1]]
    } else {
        [bottom[0], !bottom[1]]
    };
    let states = [bottom, wedge, top, wedge];
    Some(sectors(op, &states, &[(0, 1), (1, 2), (2, 3), (3, 0)]))
}

/// The faces of an operand, each with the edges that bound it.
struct OperandFaces {
    faces: Vec<(FaceId, Vec<EdgeId>)>,
}

impl OperandFaces {
    fn of(topo: &Topology, solid: SolidId) -> Result<Self, crate::OperationsError> {
        let mut faces = Vec::new();
        for face in remus_topology::explorer::solid_faces(topo, solid)? {
            faces.push((face, bounding_edges(topo, face)?));
        }
        Ok(Self { faces })
    }

    fn edges(&self, face: FaceId) -> &[EdgeId] {
        self.faces
            .iter()
            .find(|(known, _)| *known == face)
            .map_or(&[], |(_, edges)| edges.as_slice())
    }

    /// Whether `point` lies inside `face` farther than `margin` from its
    /// edges.
    fn alone_at(
        &self,
        topo: &Topology,
        face: FaceId,
        point: Point3,
        margin: f64,
        tol: f64,
    ) -> bool {
        strictly_inside(topo, face, self.edges(face), point, margin, tol)
    }
}

/// Whether `point` lies inside `first` (a face of the first operand) and
/// `second` (one of the second), farther than `margin` from every edge that
/// bounds either: about it, those two walls are whole. `false` when any of
/// it is undecided.
///
/// Other faces of the operands are not read. The material about the point
/// is read on a sphere about it as small as need be ([`pinch_at`]), so a
/// face of a lump beside the contact, however near (a cube `1e-8` off the
/// bar's wall at the K10 point), changes nothing there, and the pieces of
/// the result meeting there are told from such a lump by the walls they lie
/// on ([`pieces_at_contact`]), not by its distance. A face running through
/// the point itself (another contact there, within the tolerance) is a
/// further contact the two walls do not describe; a result one piece of
/// whose wall faces reaches the point is refused with it.
fn isolated_at(
    topo: &Topology,
    operands: [(&OperandFaces, FaceId); 2],
    point: Point3,
    margin: f64,
    tol: f64,
) -> bool {
    operands
        .iter()
        .all(|(faces, face)| faces.alone_at(topo, *face, point, margin, tol))
}

/// A point of `line` within the reach of both faces' edges that is isolated
/// (see [`isolated_at`]), when there is one.
fn line_isolated(
    topo: &Topology,
    operands: [(&OperandFaces, FaceId); 2],
    line: &ContactLine,
    margin: f64,
    tol: f64,
) -> Result<Option<Point3>, crate::OperationsError> {
    let mut low = f64::NEG_INFINITY;
    let mut high = f64::INFINITY;
    for (faces, face) in operands {
        let mut range = (f64::INFINITY, f64::NEG_INFINITY);
        for &edge in faces.edges(face) {
            for point in edge_polyline(topo, edge)? {
                let t = line.parameter(point);
                range = (range.0.min(t), range.1.max(t));
            }
        }
        low = low.max(range.0);
        high = high.min(range.1);
    }
    if !(low.is_finite() && high.is_finite() && high - low > 2.0 * margin) {
        return Ok(None);
    }
    #[allow(clippy::cast_precision_loss)]
    let step = (high - low) / LINE_SAMPLES as f64;
    Ok((0..LINE_SAMPLES)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = step.mul_add(k as f64 + 0.5, low);
            line.at(t)
        })
        .find(|&point| isolated_at(topo, operands, point, margin, tol)))
}

/// The carrier of one operand's wall at a tangent contact: a plane or a
/// cylinder, read without its orientation.
#[derive(Clone, Copy, Debug)]
enum Wall {
    Plane {
        /// Unit normal.
        normal: Vec3,
        d: f64,
    },
    Cylinder {
        origin: Point3,
        /// Unit axis.
        axis: Vec3,
        radius: f64,
    },
}

impl Wall {
    fn of(surface: &FaceSurface) -> Option<Self> {
        if let Some((normal, d)) = as_plane(surface) {
            return is_unit(normal).then_some(Self::Plane { normal, d });
        }
        let cylinder = as_cylinder(surface)?;
        is_unit(cylinder.axis()).then(|| Self::Cylinder {
            origin: cylinder.origin(),
            axis: cylinder.axis(),
            radius: cylinder.radius(),
        })
    }

    /// Distance from `point` to the carrier.
    fn distance(self, point: Point3) -> f64 {
        match self {
            Self::Plane { normal, d } => (normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs(),
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let offset = point - origin;
                ((offset - axis * offset.dot(axis)).length() - radius).abs()
            }
        }
    }

    /// Whether `surface` is this carrier, within `tol`, either way round.
    fn carries(self, surface: &FaceSurface, tol: f64) -> bool {
        match (self, Self::of(surface)) {
            (Self::Plane { normal, d }, Some(Self::Plane { normal: n, d: e })) => {
                let side = normal.dot(n).signum();
                normal.cross(n).length() <= PARALLEL && side.mul_add(e, -d).abs() <= tol
            }
            (
                Self::Cylinder {
                    origin,
                    axis,
                    radius,
                },
                Some(Self::Cylinder {
                    origin: o,
                    axis: a,
                    radius: r,
                }),
            ) => {
                let offset = o - origin;
                axis.cross(a).length() <= PARALLEL
                    && (radius - r).abs() <= tol
                    && (offset - axis * offset.dot(axis)).length() <= tol
            }
            _ => false,
        }
    }
}

/// A place where the operands alone prove a boolean result to have zero
/// thickness (see [`zero_thickness_contacts`]): a tangent point, or a point
/// of a tangent line, the material about it, the two walls meeting there,
/// and the faces of each operand on its wall's carrier (the wall's finite
/// extent).
#[derive(Clone, Debug)]
pub(super) struct ZeroThickness {
    point: Point3,
    pinch: Pinch,
    walls: [Wall; 2],
    wall_faces: [Vec<FaceId>; 2],
}

/// The faces of `operand` that lie on `wall`'s carrier.
fn faces_on(topo: &Topology, operand: &OperandFaces, wall: Wall, tol: f64) -> Vec<FaceId> {
    operand
        .faces
        .iter()
        .filter_map(|&(face, _)| {
            topo.face(face)
                .is_ok_and(|data| wall.carries(data.surface(), tol))
                .then_some(face)
        })
        .collect()
}

/// The places where the result of `op` on `a` and `b` is proven, from the
/// operands alone, to have zero thickness: a point where a cylinder wall of
/// each is tangent ([`pinch_at`]), or a line where a plane or cylinder of
/// each is and the operands overlap (do more than touch from outside;
/// [`line_pinch`]), about which the material is not one disc, and where the
/// two walls are whole ([`isolated_at`]). A line along which the operands
/// only touch from outside (a cylinder lying on a box) is left out: the
/// mesh fallback's handling of it is unchanged.
///
/// Whether the material either side of such a place is one piece of the
/// result or two is not read from the operands: the bar less an internally
/// tangent drill is one body pinched at the point, and the drill less the
/// bar two bodies touching there. An operation that falls back to the mesh
/// reads it from the mesh it builds ([`mesh_result_touches_itself`]).
///
/// # Errors
///
/// Returns an error for a failed topology lookup.
pub(super) fn zero_thickness_contacts(
    topo: &Topology,
    op: super::BooleanOp,
    a: SolidId,
    b: SolidId,
    tolerance: Tolerance,
) -> Result<Vec<ZeroThickness>, crate::OperationsError> {
    let tol = tolerance.linear;
    let margin = MARGIN_TOLERANCES * tol;
    let of_a = OperandFaces::of(topo, a)?;
    let of_b = OperandFaces::of(topo, b)?;
    let mut contacts = Vec::new();
    for &(first, _) in &of_a.faces {
        for &(second, _) in &of_b.faces {
            let (face_a, face_b) = (topo.face(first)?, topo.face(second)?);
            let reversed = [face_a.is_reversed(), face_b.is_reversed()];
            let surfaces = [face_a.surface(), face_b.surface()];
            let (Some(wall_a), Some(wall_b)) = (Wall::of(surfaces[0]), Wall::of(surfaces[1]))
            else {
                continue;
            };
            let walls = [wall_a, wall_b];
            let operands = [(&of_a, first), (&of_b, second)];
            if let (Some(one), Some(two)) = (as_cylinder(surfaces[0]), as_cylinder(surfaces[1])) {
                for contact in cylinder_cylinder_points(one, two) {
                    if let Some(pinch) = pinch_at(op, &contact, reversed)
                        && pinch.pinched()
                        && isolated_at(topo, operands, contact.point, margin, tol)
                    {
                        log::debug!(
                            "the operands meet with zero thickness at the tangent point {:?}",
                            contact.point
                        );
                        contacts.push(ZeroThickness {
                            point: contact.point,
                            pinch,
                            walls,
                            wall_faces: [
                                faces_on(topo, &of_a, wall_a, tol),
                                faces_on(topo, &of_b, wall_b, tol),
                            ],
                        });
                    }
                }
            }
            if let Some(line) = tangent_line(surfaces[0], surfaces[1], tol)
                && let Some(pinch) = line_pinch(op, &line, surfaces, reversed)
                && pinch.pinched()
                && pinch.overlap
                && let Some(point) = line_isolated(topo, operands, &line, margin, tol)?
            {
                log::debug!(
                    "the operands meet with zero thickness along the tangent line at {point:?}"
                );
                contacts.push(ZeroThickness {
                    point,
                    pinch,
                    walls,
                    wall_faces: [
                        faces_on(topo, &of_a, wall_a, tol),
                        faces_on(topo, &of_b, wall_b, tol),
                    ],
                });
            }
        }
    }
    Ok(contacts)
}

/// A label per face of `faces`, equal for faces joined through shared edges:
/// the pieces of a result.
fn face_pieces(topo: &Topology, faces: &[FaceId]) -> Vec<usize> {
    let mut uses: Vec<(usize, usize)> = Vec::new();
    for (index, &face) in faces.iter().enumerate() {
        let Ok(face) = topo.face(face) else { continue };
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let Ok(wire) = topo.wire(wire) else { continue };
            uses.extend(
                wire.edges()
                    .iter()
                    .map(|oriented| (oriented.edge().index(), index)),
            );
        }
    }
    uses.compact_sort_unstable();
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let find = |parent: &mut Vec<usize>, mut at: usize| {
        while parent[at] != at {
            parent[at] = parent[parent[at]];
            at = parent[at];
        }
        at
    };
    for pair in uses.windows(2) {
        if pair[0].0 == pair[1].0 {
            let (x, y) = (find(&mut parent, pair[0].1), find(&mut parent, pair[1].1));
            parent[x.max(y)] = x.min(y);
        }
    }
    (0..faces.len()).map(|at| find(&mut parent, at)).collect()
}

/// The pieces of a result that take part in a tangent contact at `point`:
/// those holding a face on one of the contact's two walls (`on_wall`) among
/// the wall faces nearest the point. Faces on neither wall (a lump of
/// another operand face beside the contact) take no part, however near.
///
/// The wall faces read are those within the margin of the nearest one, or
/// within twice its distance: the section marcher does not resolve the
/// crossing of the section loops at a tangency, so the walls may stop short
/// of the point (3.5e-4 short for the bar less the drill at a hundredth of
/// the K10 scale, 5e-3 for the drill less the bar at full scale).
///
/// Returns, for each distinct piece, which of the two walls it holds faces
/// on, or `None` when no wall face was measured.
fn pieces_at_contact(
    topo: &Topology,
    faces: &[FaceId],
    pieces: &[usize],
    point: Point3,
    on_wall: impl Fn(FaceId) -> [bool; 2],
    margin: f64,
) -> Option<Vec<[bool; 2]>> {
    let distances: Vec<(usize, [bool; 2], f64)> = faces
        .iter()
        .enumerate()
        .filter_map(|(index, &face)| {
            let on = on_wall(face);
            if !(on[0] || on[1]) {
                return None;
            }
            match remus_check::distance::point_to_face(topo, point, face) {
                Ok(Some((distance, _))) => Some((index, on, distance)),
                _ => None,
            }
        })
        .collect();
    let nearest = distances
        .iter()
        .map(|&(_, _, distance)| distance)
        .reduce(f64::min)?;
    let reach = nearest + nearest.max(margin);
    Some(held_walls(
        distances
            .iter()
            .filter(|&&(_, _, distance)| distance <= reach)
            .map(|&(index, on, _)| (pieces[index], on)),
    ))
}

/// For each distinct piece among `faces` (piece, walls the face lies on),
/// the walls it holds faces on.
fn held_walls(faces: impl Iterator<Item = (usize, [bool; 2])>) -> Vec<[bool; 2]> {
    let mut held: Vec<(usize, [bool; 2])> = Vec::new();
    for (piece, on) in faces {
        match held.iter_mut().find(|(known, _)| *known == piece) {
            Some((_, walls)) => {
                walls[0] |= on[0];
                walls[1] |= on[1];
            }
            None => held.push((piece, on)),
        }
    }
    held.into_iter().map(|(_, walls)| walls).collect()
}

/// Whether, where two walls touch from outside (no sector of material
/// lies in both operands), one piece holds faces on both: each sector is
/// bounded by one wall, so such a piece holds both sectors, however many
/// other pieces take part (a lump beside one wall, or another body on the
/// same carrier).
fn one_piece_on_both_walls(pinch: Pinch, held: &[[bool; 2]]) -> bool {
    !pinch.overlap && held.iter().any(|walls| walls[0] && walls[1])
}

/// Whether a result whose material about a contact is `pinch`, with `met`
/// pieces taking part there, touches itself: the material is one sector
/// whose complement is not (air pinched), or fewer pieces reach the point
/// than there are sectors of material, so one piece holds two of them.
const fn touches_itself(pinch: Pinch, met: usize) -> bool {
    pinch.inside == 1 || met < pinch.inside
}

/// Whether the exact result of `op` on `a` and `b`, bounded by
/// `result_faces`, touches itself at a point where a cylinder wall of `a` is
/// tangent to one of `b` (#2375).
///
/// A drill internally tangent to a bar (`r₁ − r₂` from its axis, the axes
/// crossing) cuts a body whose two sides meet at that point and nowhere near
/// it. Each wall's section loop passes through the point, so the built
/// result can keep a vertex-free neck there that every edge-based check
/// passes and a display mesh welds into non-manifold edges. The material
/// about the point comes from the operands alone ([`pinch_at`]), so it does
/// not depend on how the result's edges meet there. The pieces are read at
/// the point ([`pieces_at_contact`]): the result faces on either cylinder
/// nearest it, grouped by shared edges, so a lump bounded by other faces,
/// however near, is no piece of the contact. When the material is one
/// sector whose complement is not (air pinched), or fewer pieces reach the
/// point than there are sectors of material, a piece touches itself there
/// and the result is refused. Separate pieces touching at the point, one
/// sector each (a cross-drill of equal radii severs a shaft into two; the
/// drill less the bar), are left alone, however the rest of the result is
/// connected.
///
/// # Errors
///
/// Returns an error for a failed topology lookup.
pub(super) fn result_touches_itself_at_a_point(
    topo: &Topology,
    op: super::BooleanOp,
    a: SolidId,
    b: SolidId,
    result_faces: &[FaceId],
    tolerance: Tolerance,
) -> Result<bool, crate::OperationsError> {
    let tol = tolerance.linear;
    let margin = MARGIN_TOLERANCES * tol;
    let of_a = OperandFaces::of(topo, a)?;
    let of_b = OperandFaces::of(topo, b)?;
    let mut pieces: Option<Vec<usize>> = None;
    for &(first, _) in &of_a.faces {
        let face_a = topo.face(first)?;
        let Some(one) = as_cylinder(face_a.surface()) else {
            continue;
        };
        for &(second, _) in &of_b.faces {
            let face_b = topo.face(second)?;
            let Some(two) = as_cylinder(face_b.surface()) else {
                continue;
            };
            let (Some(wall_a), Some(wall_b)) =
                (Wall::of(face_a.surface()), Wall::of(face_b.surface()))
            else {
                continue;
            };
            let reversed = [face_a.is_reversed(), face_b.is_reversed()];
            for contact in cylinder_cylinder_points(one, two) {
                let Some(pinch) = pinch_at(op, &contact, reversed) else {
                    continue;
                };
                if !pinch.pinched()
                    || !isolated_at(
                        topo,
                        [(&of_a, first), (&of_b, second)],
                        contact.point,
                        margin,
                        tol,
                    )
                {
                    continue;
                }
                let pieces = pieces.get_or_insert_with(|| face_pieces(topo, result_faces));
                let on_wall = |face: FaceId| {
                    topo.face(face).map_or([false; 2], |face| {
                        [
                            wall_a.carries(face.surface(), tol),
                            wall_b.carries(face.surface(), tol),
                        ]
                    })
                };
                let Some(held) =
                    pieces_at_contact(topo, result_faces, pieces, contact.point, on_wall, margin)
                else {
                    continue;
                };
                let met = held.len();
                if touches_itself(pinch, met) || one_piece_on_both_walls(pinch, &held) {
                    log::debug!(
                        "boolean result touches itself at the tangent point {:?} \
                         ({} sectors of material, {met} pieces reach it)",
                        contact.point,
                        pinch.inside,
                    );
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// A face of the mesh fallback's result, as read about a contact: the
/// vertices of its wires, the segments they run along and its plane.
struct MeshFace {
    vertices: Vec<Point3>,
    segments: Vec<(Point3, Point3)>,
    plane: Option<(Vec3, f64)>,
}

impl MeshFace {
    fn of(topo: &Topology, face: FaceId) -> Result<Self, crate::OperationsError> {
        let data = topo.face(face)?;
        let mut vertices = Vec::new();
        let mut segments = Vec::new();
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                vertices.push(topo.vertex(edge.start())?.point());
                vertices.push(topo.vertex(edge.end())?.point());
                let polyline = edge_polyline(topo, oriented.edge())?;
                segments.extend(polyline.windows(2).map(|pair| (pair[0], pair[1])));
            }
        }
        let plane = as_plane(data.surface()).filter(|&(normal, _)| is_unit(normal));
        Ok(Self {
            vertices,
            segments,
            plane,
        })
    }

    /// Distance from `point` to the face: to its plane where the point's
    /// foot there lies inside its wires (even-odd), else to its wires.
    fn distance(&self, point: Point3) -> f64 {
        let to_wires = self
            .segments
            .iter()
            .map(|&(a, b)| point_segment_distance(point, a, b))
            .reduce(f64::min)
            .unwrap_or(f64::INFINITY);
        let Some((normal, d)) = self.plane else {
            return to_wires;
        };
        let height = normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d;
        let foot = point - normal * height;
        if self.encloses(normal, foot) {
            height.abs().min(to_wires)
        } else {
            to_wires
        }
    }

    /// Whether `foot`, a point of the face's plane with unit `normal`, lies
    /// inside its wires: an odd number of them crossed by a ray in the
    /// plane, read in the coordinate plane the face projects onto best.
    fn encloses(&self, normal: Vec3, foot: Point3) -> bool {
        let n = [normal.x().abs(), normal.y().abs(), normal.z().abs()];
        let drop = if n[0] >= n[1] && n[0] >= n[2] {
            0
        } else if n[1] >= n[2] {
            1
        } else {
            2
        };
        let flat = |p: Point3| match drop {
            0 => (p.y(), p.z()),
            1 => (p.z(), p.x()),
            _ => (p.x(), p.y()),
        };
        let (x, y) = flat(foot);
        let mut inside = false;
        for &(a, b) in &self.segments {
            let ((ax, ay), (bx, by)) = (flat(a), flat(b));
            if (ay > y) != (by > y) && x < (bx - ax) * (y - ay) / (by - ay) + ax {
                inside = !inside;
            }
        }
        inside
    }
}

/// Whether `vertex` lies on one of `faces` (an operand's faces on a wall's
/// carrier) within the linear tolerance: inside the wall's finite extent,
/// not merely on its carrier.
fn on_operand_face(
    topo: &Topology,
    faces: &[FaceId],
    vertex: Point3,
    tolerance: Tolerance,
) -> bool {
    faces.iter().any(|&face| {
        matches!(
            remus_check::distance::point_to_face(topo, vertex, face),
            Ok(Some((distance, _))) if distance <= tolerance.linear
        )
    })
}

/// Whether one of `contacts` makes any result touch itself, however its
/// pieces are connected: its material is one sector whose complement is
/// not (air pinched), so the body holding that sector meets itself across
/// the pinch. Where the material is several sectors, the result may be as
/// many bodies touching there (the drill less the bar), which only a built
/// result shows.
pub(super) fn touches_itself_however_connected(contacts: &[ZeroThickness]) -> bool {
    contacts.iter().any(|contact| contact.pinch.inside == 1)
}

/// The mean of `points`.
fn centroid(points: &[Point3]) -> Option<Point3> {
    let first = *points.first()?;
    #[allow(clippy::cast_precision_loss)]
    let count = points.len() as f64;
    let sum = points.iter().fold(Vec3::new(0.0, 0.0, 0.0), |sum, &point| {
        sum + (point - first)
    });
    Some(first + sum * (1.0 / count))
}

/// Whether the mesh-fallback `result`, built within `deflection` for
/// operands that meet with zero thickness at `contacts`
/// ([`zero_thickness_contacts`]), touches itself at one of them.
///
/// The mesh carries no carriers, and near a tangency its two sides are cut
/// apart by more than the deflection (the drill less the bar at the K10
/// placement leaves its two pieces 0.056 and 0.167 from the point at a
/// deflection of 0.02), so it cannot be read at the point. It is read by
/// the walls instead. Where the operands overlap at the contact, every
/// sector of material about it is bounded by both walls, and a piece of the
/// result takes part when it holds a face on each wall clear of the other;
/// where they touch from outside (walls tangent from outside, fused), each
/// sector is bounded by one, and a piece takes part when it holds a face on
/// either wall clear of the other.
/// A face lies on a wall when it holds one of the wall's own samples (a
/// vertex on one of the operand's faces on the wall's carrier within the
/// linear tolerance: the tessellator puts every sample of a wall there, and
/// a body clear of the wall's faces by more than the tolerance has none,
/// even with corners on the carrier past the wall's end) and every vertex
/// of it is within the deflection (and the linear tolerance) of it (the
/// vertices where the two meshes were cut lie on their chords). It is clear
/// of the other wall when the mean of its vertices is farther than that from
/// it (a face cut out of one wall by the other has every vertex on both). The walls meet only about the
/// contact and part away from it, so a piece of the contact runs along each
/// clear of the other, while a lump beside the contact, or hovering within
/// the deflection of a wall (a slab in the gap between the walls touching
/// from outside), holds no face on either. The drill less the bar is two
/// such pieces and is kept; the bar less the drill is one and is refused,
/// as are a cut grazing a floor, the bar and drill fused where a block
/// joins them elsewhere, and any result where the material is one sector.
///
/// Only wall faces about the point take part: within a chord of the larger
/// cylinder at this deflection (`2 √(2 r δ)`, the length of a mesh facet
/// there) of the farther wall's nearest face, each face's distance read to
/// its polygon (the faces are merged coplanar facets, a strip along a wall
/// as long as the wall), so another body on a wall's carrier elsewhere (a
/// coaxial cylinder past the bar's end) is no piece of the contact. Where
/// the walls touch from outside, each sector is bounded by one wall, so a
/// piece holding faces on both holds two sectors, and is refused however
/// many other pieces take part. Where the operands overlap, another body
/// about the point holding samples of both walls' carriers, each clear of
/// the other, is read as a piece of the contact.
///
/// # Errors
///
/// Returns an error for a failed topology lookup.
pub(super) fn mesh_result_touches_itself(
    topo: &Topology,
    contacts: &[ZeroThickness],
    result: SolidId,
    deflection: f64,
    tolerance: Tolerance,
) -> Result<bool, crate::OperationsError> {
    if contacts.is_empty() {
        return Ok(false);
    }
    let slack = deflection.max(0.0) + tolerance.linear;
    let faces = remus_topology::explorer::solid_faces(topo, result)?;
    let pieces = face_pieces(topo, &faces);
    let mut read_faces = Vec::with_capacity(faces.len());
    for &face in &faces {
        read_faces.push(MeshFace::of(topo, face)?);
    }
    for contact in contacts {
        // Each face: its piece, the walls it lies on clear of the other, and
        // its distance from the point.
        let mut read = Vec::with_capacity(faces.len());
        for (index, face) in read_faces.iter().enumerate() {
            let points = &face.vertices;
            let on_wall = [0, 1].map(|side| {
                let wall = contact.walls[side];
                points.iter().all(|&vertex| wall.distance(vertex) <= slack)
                    && points.iter().any(|&vertex| {
                        wall.distance(vertex) <= tolerance.linear
                            && on_operand_face(topo, &contact.wall_faces[side], vertex, tolerance)
                    })
            });
            let clear = contact
                .walls
                .map(|wall| centroid(points).is_some_and(|middle| wall.distance(middle) > slack));
            let on = [on_wall[0] && clear[1], on_wall[1] && clear[0]];
            if on[0] || on[1] {
                read.push((pieces[index], on, face.distance(contact.point)));
            }
        }
        // Only the wall faces about the point: within a chord of the
        // coarsest wall at this deflection of the farther wall's nearest
        // face. A body elsewhere on a wall's carrier (a coaxial cylinder
        // past the bar's end) is no piece of the contact.
        let radius = contact
            .walls
            .iter()
            .filter_map(|wall| match *wall {
                Wall::Cylinder { radius, .. } => Some(radius),
                Wall::Plane { .. } => None,
            })
            .reduce(f64::max);
        let chord = radius.map_or(f64::INFINITY, |radius| 2.0 * (2.0 * radius * slack).sqrt());
        let nearest = [0, 1].map(|wall| {
            read.iter()
                .filter(|(_, on, _)| on[wall])
                .map(|&(_, _, distance)| distance)
                .reduce(f64::min)
        });
        let Some(farther) = nearest.iter().flatten().copied().reduce(f64::max) else {
            continue;
        };
        let reach = farther + chord;
        let held = held_walls(
            read.iter()
                .filter(|&&(_, _, distance)| distance <= reach)
                .map(|&(piece, on, _)| (piece, on)),
        );
        // Where the operands overlap at the contact, every sector of
        // material is bounded by both walls; where they touch from outside,
        // each by one, and a piece on both holds two.
        let met = held
            .iter()
            .filter(|on| {
                if contact.pinch.overlap {
                    on[0] && on[1]
                } else {
                    on[0] || on[1]
                }
            })
            .count();
        if touches_itself(contact.pinch, met) || one_piece_on_both_walls(contact.pinch, &held) {
            log::debug!(
                "mesh boolean result touches itself at {:?} ({} sectors of material, {met} \
                 pieces take part)",
                contact.point,
                contact.pinch.inside,
            );
            return Ok(true);
        }
    }
    Ok(false)
}
