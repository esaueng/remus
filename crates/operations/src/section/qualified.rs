//! Read-only cuts. Keep the analytic spans through clipping, assembly and
//! integration. Only the final curve export has a deflection parameter.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::chord::MAX_CHORD_SEGMENTS;
use remus_topology::BodyClass;
use remus_topology::shell::ShellId;

use super::{
    Circle3D, CompactSort, Conic, EdgeCurve, Ellipse3D, Face, FaceId, FaceSurface, HashMap,
    LoopOutline, OutlineArc, Point3, SolidId, TAU, Tolerance, Topology, Vec3, coincident_points,
    curved, cylinder, dot_normal_point, torus_circles,
};
use crate::OperationsError;

mod analytic;
mod planar;
mod spline;
#[cfg(test)]
mod tests;
mod traced;

type Result<T> = std::result::Result<T, OperationsError>;

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "solid section",
        reason: reason.into(),
    }
}

/// Material area in the plane through `origin` perpendicular to `normal`.
///
/// Supports complete four-quadrant rational ellipsoids.
/// Includes coplanar faces. A miss or isolated contact has zero area.
/// Integrates lines and conics analytically, including holes and cavities.
/// Qualified polynomial spline prisms also support area-only cuts transverse
/// to their generators, including cuts clipped by both caps.
/// Oblique cuts of capped half tori use adaptive quadrature on the quartic.
///
/// Where no single recogniser reads the cut, a general trace does: any solid
/// of planes, cylinders, cones, spheres and ring tori trimmed by lines,
/// circles, ellipses and positive-weight NURBS edges. A cut through a vertex
/// is answered when moving it off the vertex either way leaves the same
/// section.
///
/// # Errors
/// Returns an error for invalid input or an unqualified cut, including
/// unsupported carriers or trims and ambiguous or open section boundaries:
/// a freeform face that meets the plane, unless it is a profile swept straight
/// and the plane runs across the sweep, a torus without a hole, a plane
/// touching a face or a curved edge, one so close to touching that rounding
/// decides the area, and a boundary its faces contradict.
pub fn solid_section_area(
    topo: &Topology,
    solid: SolidId,
    origin: Point3,
    normal: Vec3,
) -> std::result::Result<f64, OperationsError> {
    let plane = Cut::new(origin, normal)?;
    or_traced(plane.recognised_area(topo, solid), || {
        plane.traced_area(topo, solid)
    })
}

/// The general trace where the recognisers decline. Where it declines too,
/// their own reason stands.
fn or_traced<T>(recognised: Result<T>, traced: impl FnOnce() -> Result<T>) -> Result<T> {
    match recognised {
        Err(refusal @ OperationsError::Unsupported { .. }) => traced().map_err(|error| {
            log::debug!("section trace declined: {error}");
            refusal
        }),
        answer => answer,
    }
}

/// Boundary of the material measured by [`solid_section_area`], as pieces
/// joining end to end.
///
/// A full conic repeats its first point. Each chord
/// deviates from its curve by at most `tolerance` in model units.
///
/// # Errors
/// As for [`solid_section_area`]. Also rejects nonpositive or nonfinite
/// tolerances and deflections beyond the chord or precision budget.
pub fn solid_section_curves(
    topo: &Topology,
    solid: SolidId,
    origin: Point3,
    normal: Vec3,
    tolerance: f64,
) -> std::result::Result<Vec<Vec<Point3>>, OperationsError> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: "section tolerance must be finite and positive".into(),
        });
    }
    let plane = Cut::new(origin, normal)?;
    or_traced(plane.recognised_curves(topo, solid, tolerance), || {
        plane.traced_curves(topo, solid, tolerance)
    })
}

struct Cut {
    origin: Point3,
    supplied_normal: Vec3,
    normal: Vec3,
}

impl Cut {
    fn new(origin: Point3, normal: Vec3) -> Result<Self> {
        let scale = normal.0.into_iter().map(f64::abs).fold(0.0, f64::max);
        if !origin.0.into_iter().chain(normal.0).all(f64::is_finite) || scale == 0.0 {
            return Err(OperationsError::InvalidInput {
                reason: "section requires a finite plane and nonzero normal".into(),
            });
        }
        let supplied_normal = normal;
        let normal =
            Vec3::new(normal.x() / scale, normal.y() / scale, normal.z() / scale).normalize()?;
        Ok(Self {
            origin,
            supplied_normal,
            normal,
        })
    }

    fn recognised_area(&self, topo: &Topology, solid: SolidId) -> Result<f64> {
        if let Some(section) = self.ellipsoid(topo, solid)? {
            return Ok(section.area());
        }
        if let Some(section) = self.half_torus(topo, solid)? {
            return section.area();
        }
        if let Some(area) = self.spline_prism_area(topo, solid)? {
            return Ok(area);
        }
        let loops = self.boundary(topo, solid)?.outlines()?;
        let mut area = 0.0;
        for (i, outline) in loops.iter().enumerate() {
            let depth = loops
                .iter()
                .enumerate()
                .filter(|(j, other)| *j != i && other.contains(outline.polygon[0], self.normal))
                .count();
            let value = outline.area(self.normal);
            if !value.is_finite() || value <= 0.0 {
                return Err(unsupported("degenerate section loop"));
            }
            area += if depth % 2 == 0 { value } else { -value };
        }
        if !area.is_finite() || area < 0.0 {
            return Err(unsupported("unresolved section area"));
        }
        Ok(area)
    }

    fn recognised_curves(
        &self,
        topo: &Topology,
        solid: SolidId,
        tolerance: f64,
    ) -> Result<Vec<Vec<Point3>>> {
        if let Some(section) = self.ellipsoid(topo, solid)? {
            return section.sample(tolerance);
        }
        if let Some(section) = self.half_torus(topo, solid)? {
            return section.sample(tolerance);
        }
        self.boundary(topo, solid)?.sample(tolerance)
    }

    fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.normal)
    }

    // A small nonzero height can separate two different footprints.
    // In the roundoff band only accept coplanarity if the original,
    // unnormalized plane equation vanishes exactly. Avoid rounding
    // the translated displacement before accounting for cancellation.
    fn planar_height(&self, p: Point3) -> Result<f64> {
        let h = self.height(p);
        if h.abs() > self.height_roundoff(p) {
            return Ok(h);
        }
        let residual = self.plane_residual(p)?;
        if residual == 0. {
            return Ok(0.);
        }
        // Interpolate crossing edges with the same resolved residual that
        // determined their signs, including after in-plane cancellation.
        let n = self.supplied_normal;
        let scale = n.0.into_iter().map(f64::abs).fold(0., f64::max);
        let norm = Vec3::new(n.x() / scale, n.y() / scale, n.z() / scale).length();
        let height = residual / scale / norm;
        if !height.is_finite() || height == 0. {
            return Err(unsupported("unresolved planar section vertex"));
        }
        Ok(height)
    }

    // Preserve the sign of (p-origin) dot the supplied normal, including
    // when the leading differences or products would cancel in f64.
    // Both planar edges and loft stations need this same predicate.
    fn plane_residual(&self, p: Point3) -> Result<f64> {
        let unresolved = || unsupported("unresolved section plane equation");
        let mut expansion = [0.; 12];
        let mut len = 0;
        for ((x, o), n) in
            p.0.into_iter()
                .zip(self.origin.0)
                .zip(self.supplied_normal.0)
        {
            if x.to_bits() == o.to_bits() || n == 0. {
                continue;
            }
            for value in [x, -o] {
                if value == 0. {
                    continue;
                }
                let product = value * n;
                // Same product range as the axis coplanarity predicate.
                // This keeps the FMA residue representable and reserves
                // enough exponent range to sum all six products.
                if !(2.0_f64.powi(-960)..=2.0_f64.powi(1000)).contains(&product.abs()) {
                    return Err(unresolved());
                }
                for mut q in [value.mul_add(n, -product), product] {
                    // Grow a nonoverlapping expansion with error-free TwoSum.
                    let mut next = 0;
                    for i in 0..len {
                        let e = expansion[i];
                        let sum = q + e;
                        let b = sum - q;
                        let error = (q - (sum - b)) + (e - b);
                        if error != 0. {
                            expansion[next] = error;
                            next += 1;
                        }
                        q = sum;
                    }
                    if q != 0. {
                        expansion[next] = q;
                        next += 1;
                    }
                    len = next;
                }
            }
        }
        Ok(expansion[..len].iter().sum())
    }

    fn height_roundoff(&self, p: Point3) -> f64 {
        let v = p - self.origin;
        let n = self.normal;
        8.0 * f64::EPSILON * ((v.x() * n.x()).abs() + (v.y() * n.y()).abs() + (v.z() * n.z()).abs())
    }

    fn boundary(&self, topo: &Topology, solid: SolidId) -> Result<Boundary> {
        let body = topo.solid(solid)?;
        let mut spans = Vec::new();
        for shell in std::iter::once(body.outer_shell()).chain(body.inner_shells().iter().copied())
        {
            let limits = self.shell(topo, shell)?;
            spans.extend(limits.combine(self.normal, shell != body.outer_shell())?);
        }
        for span in &spans {
            for point in [span.a, span.b, span.middle()] {
                let h = self.height(point);
                if !h.is_finite() || h.abs() > Tolerance::new().linear {
                    return Err(unsupported("section point off plane"));
                }
            }
        }
        Boundary::new(spans)
    }

    // A rigidly transformed face and an independently transformed plane
    // origin can lose exact incidence. A whole parallel polygon supplies
    // a second witness in that case. Never infer coincidence from one
    // vertex or extend it to other vertices in the same shell.
    fn planar_support(
        &self,
        topo: &Topology,
        faces: &[remus_topology::face::FaceId],
    ) -> Result<BTreeSet<remus_topology::vertex::VertexId>> {
        let mut support = BTreeSet::new();
        'face: for &id in faces {
            let face = topo.face(id)?;
            let FaceSurface::Plane { normal, .. } = face.surface() else {
                continue;
            };
            if normal.cross(self.normal).length() > 32. * f64::EPSILON {
                continue;
            }
            let mut vertices = Vec::new();
            let mut anchor = None;
            let mut span = 0_f64;
            let mut residual = 0_f64;
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wire)?;
                if !wire.is_closed() || wire.edges().len() < 3 {
                    continue 'face;
                }
                for oe in wire.edges() {
                    let edge = topo.edge(oe.edge())?;
                    if !matches!(edge.curve(), EdgeCurve::Line) {
                        continue 'face;
                    }
                    let vertex = oe.oriented_start(edge);
                    let p = topo.vertex(vertex)?.point();
                    let h = self.planar_height(p)?;
                    if !h.is_finite()
                        || h.abs() > self.height_roundoff(p).min(Tolerance::new().linear)
                    {
                        continue 'face;
                    }
                    // Bound a transformed polygon's residual from its own
                    // displacements in the directions that contribute to
                    // the plane equation. Neither the plane's origin nor
                    // the translation of the solid is a geometric length.
                    let d = p - *anchor.get_or_insert(p);
                    let n = self.normal;
                    span = span
                        .max((d.x() * n.x()).abs() + (d.y() * n.y()).abs() + (d.z() * n.z()).abs());
                    // Independent transforms round the stored coordinates of
                    // both witnesses. Charge at most half a spacing for each
                    // term before testing the remaining local residual. An
                    // unchanged component cancels exactly.
                    let storage =
                        p.0.into_iter()
                            .zip(self.origin.0)
                            .zip(n.0)
                            .map(|((x, o), w)| {
                                if w == 0. || x.to_bits() == o.to_bits() {
                                    return 0.;
                                }
                                let spacing = |v: f64| {
                                    let a = v.abs();
                                    a.next_up() - a
                                };
                                0.5 * w.abs() * (spacing(x) + spacing(o))
                            })
                            .sum::<f64>();
                    if !storage.is_finite() {
                        return Err(unsupported("unresolved plane storage spacing"));
                    }
                    residual = residual.max(h.abs() - storage);
                    vertices.push(vertex);
                }
            }
            if residual <= 8.0 * f64::EPSILON * span {
                support.extend(vertices);
            }
        }
        Ok(support)
    }

    fn shell(&self, topo: &Topology, shell: ShellId) -> Result<Limits> {
        let mut limits = Limits::default();
        let data = topo.shell(shell)?;
        if data.body_class() != BodyClass::Solid {
            return Err(OperationsError::BodyClassMeasureMismatch {
                operation: "solid section",
                expected: BodyClass::Solid.as_str(),
                actual: data.body_class().as_str(),
            });
        }
        let faces = data.faces();
        if faces.is_empty() {
            return Ok(limits);
        }
        let d = dot_normal_point(self.normal, self.origin);
        let (low, high) = crate::measure::cavity_plane_range(topo, shell, self.normal, d)?;
        if low > 0.0 || high < 0.0 {
            return Ok(limits);
        }
        crate::preflight_face_edge_domains(topo, faces, "solid section")?;
        // A sphere split across several faces has one section circle. Collect
        // its rims once and continue through all adjoining planar faces,
        // reading a disc cap whole only where the sphere's rims were read.
        let sphere = faces
            .iter()
            .find_map(|&id| match topo.face(id).ok()?.surface() {
                FaceSurface::Sphere(s) => Some(s),
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_) => None,
            });
        let disks = match sphere {
            Some(sphere) => self.sphere(topo, faces, sphere, &mut limits)?,
            None => false,
        };
        let support = self.planar_support(topo, faces)?;
        let mut on_plane = BTreeMap::new();
        for &id in faces {
            let face = topo.face(id)?;
            match face.surface() {
                FaceSurface::Plane { normal, .. } => {
                    if disks && self.sphere_disk(topo, face, &mut limits)? {
                        continue;
                    }
                    self.planar(topo, face, *normal, &mut limits, &mut on_plane, &support)?;
                }
                FaceSurface::Cylinder(cylinder) => {
                    self.cylinder(topo, face, cylinder, &mut limits)?;
                }
                FaceSurface::Cone(cone) => self.cone(topo, face, cone, &mut limits)?,
                FaceSurface::Sphere(_) => {}
                FaceSurface::Torus(torus) if faces.len() == 1 => {
                    self.torus(topo, face, torus, &mut limits)?;
                }
                FaceSurface::Nurbs(_) => return self.loft_sections(topo, faces),
                FaceSurface::Torus(_) => {
                    return Err(unsupported("unqualified surface or trim"));
                }
            }
        }
        for (edge, sides) in on_plane {
            let edge = topo.edge(edge)?;
            let a = topo.vertex(edge.start())?.point();
            let b = topo.vertex(edge.end())?.point();
            limits.push(Span::line(a, b), sides);
        }
        Ok(limits)
    }
}

#[derive(Clone)]
struct Span {
    a: Point3,
    b: Point3,
    arc: Option<OutlineArc>,
}

impl Span {
    fn line(a: Point3, b: Point3) -> Self {
        Self { a, b, arc: None }
    }

    fn middle(&self) -> Point3 {
        self.arc.as_ref().map_or_else(
            || self.a + (self.b - self.a) * 0.5,
            |arc| arc.at((arc.from + arc.to) * 0.5),
        )
    }

    fn sample(&self, a: Point3, b: Point3, tolerance: f64) -> Result<Vec<Point3>> {
        let Some(arc) = &self.arc else {
            return Ok(vec![a, b]);
        };
        // The norm of the second derivative is bounded by the major
        // semi-axis. Reserve rounding room for evaluating the displaced arc.
        let radius = arc.major.length().max(arc.minor.length());
        let scale = arc
            .center
            .0
            .into_iter()
            .map(f64::abs)
            .fold(radius, f64::max);
        let budget = tolerance - 32.0 * f64::EPSILON * scale;
        let span = arc.to - arc.from;
        let count = (span.abs() * (radius / (8.0 * budget)).sqrt())
            .ceil()
            .max(4.0);
        if budget <= 0.0 || !radius.is_finite() || count > MAX_CHORD_SEGMENTS as f64 {
            return Err(unsupported(
                "section deflection exceeds chord or precision budget",
            ));
        }
        let mut points = Vec::with_capacity(count as usize + 1);
        points.push(a);
        for i in 1..count as usize {
            points.push(arc.at(arc.from + span * (i as f64 / count)));
        }
        points.push(b);
        Ok(points)
    }
}

impl OutlineArc {
    fn at(&self, t: f64) -> Point3 {
        let (s, c) = t.sin_cos();
        self.center + self.major * c + self.minor * s
    }
}

const BELOW: u8 = 1;
const ABOVE: u8 = 2;
const BOTH: u8 = BELOW | ABOVE;

fn side(height: f64) -> u8 {
    if height > 0.0 { ABOVE } else { BELOW }
}

#[derive(Default)]
struct Limits {
    spans: Vec<(Span, u8)>,
}

impl Limits {
    fn push(&mut self, span: Span, sides: u8) {
        if sides != 0 {
            self.spans.push((span, sides));
        }
    }

    // The relative interior of a one-sided span lies entirely inside
    // or entirely outside the opposite limit on a manifold shell.
    fn combine(self, normal: Vec3, cavity: bool) -> Result<Vec<Span>> {
        if self.spans.iter().all(|(_, s)| *s == BOTH) {
            return Ok(self.spans.into_iter().map(|(span, _)| span).collect());
        }
        let limit = |mask| {
            let spans: Vec<_> = self
                .spans
                .iter()
                .filter(|(_, s)| s & mask != 0)
                .map(|(span, _)| span.clone())
                .collect();
            Boundary::new(spans)?.outlines()
        };
        let below = limit(BELOW)?;
        let above = limit(ABOVE)?;
        Ok(self
            .spans
            .into_iter()
            .filter_map(|(span, sides)| {
                if sides == BOTH {
                    return Some(span);
                }
                let other = if sides == ABOVE { &below } else { &above };
                let p = span.middle();
                let inside = other
                    .iter()
                    .filter(|outline| outline.contains(p, normal))
                    .count()
                    % 2
                    == 1;
                (inside == cavity).then_some(span)
            })
            .collect())
    }
}

// Index the endpoints before pairing them, so even a non-transitive
// tolerance match is rejected. Visit neighbours in cell coordinates:
// adding a tolerance to a point before flooring can skip a cell (the
// pointed cone's -4 mm rim and the generator one ulp beyond it).
fn partners(spans: &[Span]) -> Result<Vec<usize>> {
    let tol = Tolerance::new().linear;
    let points: Vec<_> = spans.iter().flat_map(|span| [span.a, span.b]).collect();
    let cell = |p: Point3| p.0.map(|x| (x / (2.0 * tol)).floor());
    let mut buckets = HashMap::new();
    for (i, &point) in points.iter().enumerate() {
        let key = cell(point).map(|v| (v + 0.0).to_bits());
        buckets.entry(key).or_insert_with(Vec::new).push(i);
    }
    let mut partners = Vec::with_capacity(points.len());
    for (i, &p) in points.iter().enumerate() {
        let [x, y, z] = cell(p).map(|v| [v - 1.0, v + 0.0, v + 1.0].map(f64::to_bits));
        let mut partner = None;
        for a in x {
            for b in y {
                for c in z {
                    let Some(entries) = buckets.get(&[a, b, c]) else {
                        continue;
                    };
                    for &j in entries {
                        if i != j && coincident_points(p, points[j], tol) {
                            if partner.is_some_and(|previous| previous != j) {
                                return Err(unsupported("branching section"));
                            }
                            partner = Some(j);
                        }
                    }
                }
            }
        }
        let other = partner.ok_or_else(|| unsupported("open section"))?;
        if i / 2 == other / 2
            && !spans[i / 2]
                .arc
                .as_ref()
                .is_some_and(|arc| arc.to - arc.from >= TAU)
        {
            return Err(unsupported("unresolved short section edge"));
        }
        partners.push(other);
    }
    Ok(partners)
}

struct Boundary {
    spans: Vec<Span>,
    partners: Vec<usize>,
}

impl Boundary {
    fn new(spans: Vec<Span>) -> Result<Self> {
        let partners = partners(&spans)?;
        if partners.iter().enumerate().any(|(i, &j)| partners[j] != i) {
            return Err(unsupported("inconsistent section joins"));
        }
        Ok(Self { spans, partners })
    }

    fn sample(&self, tolerance: f64) -> Result<Vec<Vec<Point3>>> {
        // Two incident faces can compute slightly different intersections.
        // Export the same endpoint on both pieces and charge both the full
        // discrepancy. Linear interpolation moves by at most the larger
        // endpoint displacement, in addition to the conic's chord error.
        let endpoint = |i: usize| {
            let span = &self.spans[i / 2];
            if i.is_multiple_of(2) { span.a } else { span.b }
        };
        let join = |i: usize| {
            let other = self.partners[i];
            let d = endpoint(i) - endpoint(other);
            (endpoint(i.min(other)), d.x().hypot(d.y()).hypot(d.z()))
        };
        self.spans
            .iter()
            .enumerate()
            .map(|(i, span)| {
                let (a, left) = join(2 * i);
                let (b, right) = join(2 * i + 1);
                let budget = tolerance - left.max(right);
                if budget <= 0.0 {
                    return Err(unsupported("section join exceeds deflection budget"));
                }
                span.sample(a, b, budget)
            })
            .collect()
    }

    // Each even endpoint starts its span, each odd endpoint ends it.
    fn outlines(&self) -> Result<Vec<LoopOutline>> {
        let Self { spans, partners } = self;
        let mut used = vec![false; spans.len()];
        let mut result = Vec::new();
        for i in 0..spans.len() {
            if used[i] {
                continue;
            }
            let mut outline = LoopOutline {
                polygon: Vec::new(),
                lines: Vec::new(),
                arcs: Vec::new(),
            };
            let start = 2 * i;
            let mut at = start;
            loop {
                if std::mem::replace(&mut used[at / 2], true) {
                    return Err(unsupported("inconsistent section joins"));
                }
                let span = &spans[at / 2];
                let forward = at.is_multiple_of(2);
                outline.polygon.push(if forward { span.a } else { span.b });
                if let Some(mut arc) = span.arc.clone() {
                    if !forward {
                        std::mem::swap(&mut arc.from, &mut arc.to);
                    }
                    outline.arcs.push(arc);
                } else {
                    outline.lines.push((span.a, span.b));
                }
                at = partners[at ^ 1];
                if at == start {
                    break;
                }
            }
            result.push(outline);
        }
        Ok(result)
    }
}
