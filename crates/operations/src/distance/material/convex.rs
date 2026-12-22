//! Certified gaps between separated convex bodies, and between a ball and
//! a complete ring torus.
//!
//! A complete ball, a certified frustum (see `revolved`) and a convex
//! polytope each have an exact nearest-point map, support function and
//! membership test. Candidate witnesses come from the nearest-point maps.
//! Contact and overlap read zero only for a point both membership tests
//! hold, each within the rounding of reading it, which must stay within a
//! quarter of the linear tolerance. An unresolved gap within the two
//! allowances can read as contact. A positive gap needs a support-function
//! bound: along any unit direction `u`, every point of `a` lies at or beyond
//! `min u·a` and every point of `b` at or below `max u·b`, so their
//! difference bounds the gap from below. It is returned only when that
//! bound is above the rounding, the witnesses hold in their own bodies and
//! their distance meets the bound within the rounding. Witnesses alone
//! prove nothing: a pair neither test settles keeps the general route,
//! which refuses it.

use super::revolved::{Frustum, ROUNDING, clamp, magnitude, meridian, witnessed};
use super::{Body, DistanceResult, FaceSurface, OperationsError, Point3, SolidId, Topology, Vec3};
use remus_math::predicates::orient3d;
use remus_math::surfaces::ToroidalSurface;
use remus_math::tolerance::Tolerance;
use remus_topology::edge::EdgeCurve;

/// A convex polytope: the intersection of its faces' outward half-spaces,
/// which is also the hull of its vertices.
struct Polytope {
    /// Unit outward normal and offset: `n·x <= d` inside.
    planes: Vec<(Vec3, f64)>,
    vertices: Vec<Point3>,
    edges: Vec<(Point3, Point3)>,
    facets: Vec<[Point3; 3]>,
    scale: f64,
}

/// The witness search projects onto every face and edge from a seed per
/// face, so it is kept to small polytopes.
const MAX_FACES: usize = 64;

enum Shape {
    Ball { centre: Point3, radius: f64 },
    Frustum(Frustum),
    Polytope(Polytope),
}

fn origin() -> Point3 {
    Point3::new(0.0, 0.0, 0.0)
}

/// Strictly above the bound; false for NaN.
fn above(x: f64, bound: f64) -> bool {
    x > bound
}

fn unit(v: Vec3) -> Option<Vec3> {
    let length = v.length();
    (length.is_finite() && length > 0.0).then(|| v * (1.0 / length))
}

impl Polytope {
    /// Certify a body as a convex polytope from its own planes.
    ///
    /// Every face is a plane bounded by straight edges, and every vertex of
    /// the body lies on the inner side of every face plane. A closed shell
    /// on the boundary of that intersection of half-spaces covers all of
    /// it, so the body is the intersection. Each plane must also leave some
    /// vertex strictly inside, so a flat or folded shell is never taken for
    /// a solid.
    fn certify(topo: &Topology, body: &Body<'_>) -> Result<Option<Self>, OperationsError> {
        if !body.supports_interior || !(4..=MAX_FACES).contains(&body.faces.len()) {
            return Ok(None);
        }
        let reach = body
            .vertices
            .iter()
            .map(|&p| magnitude(p))
            .fold(0.0, f64::max);
        let scale = 2.0 * reach;
        let band = ROUNDING * scale;
        if !band.is_finite() || scale == 0.0 {
            return Ok(None);
        }
        let mut planes = Vec::with_capacity(body.faces.len());
        let mut seen = std::collections::BTreeSet::new();
        let mut edges = Vec::new();
        for face in &body.faces {
            let FaceSurface::Plane { normal, d } = face.surface() else {
                return Ok(None);
            };
            if !face.inner_wires().is_empty() {
                return Ok(None);
            }
            let length = normal.length();
            if !length.is_finite() || length == 0.0 || !d.is_finite() {
                return Ok(None);
            }
            let (mut n, mut offset) = (*normal * (1.0 / length), d / length);
            if face.is_reversed() {
                (n, offset) = (-n, -offset);
            }
            let wire = topo.wire(face.outer_wire())?;
            if !wire.is_closed() || wire.edges().len() < 3 {
                return Ok(None);
            }
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    return Ok(None);
                }
                let (start, end) = (
                    topo.vertex(edge.start())?.point(),
                    topo.vertex(edge.end())?.point(),
                );
                // Each face's own corners lie on its plane.
                if [start, end]
                    .iter()
                    .any(|&p| (n.dot(p - origin()) - offset).abs() > band)
                {
                    return Ok(None);
                }
                if seen.insert(oe.edge().index()) {
                    edges.push((start, end));
                }
            }
            planes.push((n, offset));
        }
        for &(n, offset) in &planes {
            let mut deepest = f64::INFINITY;
            for &p in &body.vertices {
                let gap = n.dot(p - origin()) - offset;
                if !gap.is_finite() || gap > band {
                    return Ok(None);
                }
                deepest = deepest.min(gap);
            }
            if deepest >= -band {
                return Ok(None);
            }
        }
        // Use the longest edge as the base for projection. Rotate once
        // per facet, preserving the orientation for the containment test.
        let mut facets = body.triangles(topo)?;
        for facet in &mut facets {
            let [a, b, c] = *facet;
            let ab = (b - a).length_squared();
            let bc = (c - b).length_squared();
            let ca = (a - c).length_squared();
            if bc > ab && bc >= ca {
                facet.rotate_left(1);
            } else if ca > ab {
                facet.rotate_right(1);
            }
        }
        Ok(Some(Self {
            planes,
            vertices: body.vertices.clone(),
            edges,
            facets,
            scale,
        }))
    }

    /// A witness pair can round a little apart along a long edge.
    /// Even a tiny tilt in the proposed direction can cost the support
    /// bound the tilt times the whole edge length.
    /// Try the normal component too. Proximity to the line only selects
    /// directions to try; the support of the whole body still decides.
    fn edge_normals(&self, foot: Point3, radial: Vec3) -> impl Iterator<Item = Vec3> + '_ {
        let band = ROUNDING * self.scale;
        self.edges.iter().filter_map(move |&(a, b)| {
            let axis = unit(b - a)?;
            if (foot - a).cross(axis).length() > band {
                return None;
            }
            unit(axis.cross(radial).cross(axis))
        })
    }

    fn inside(&self, p: Point3, band: f64) -> bool {
        self.planes
            .iter()
            .all(|&(n, d)| n.dot(p - origin()) - d <= band)
    }

    /// Join each triangle of the boundary to a fixed vertex. These
    /// tetrahedra cover the convex body. A point lies in one if replacing
    /// any vertex by the point preserves its orientation or flattens it.
    /// Plane offsets alone cannot certify this near an acute corner.
    fn contains(&self, p: Point3) -> bool {
        let d = self.vertices[0];
        self.facets.iter().any(|&[a, b, c]| {
            let volume = orient3d(a, b, c, d);
            if !volume.is_finite() || volume == 0.0 {
                return false;
            }
            let same_side = |v: f64| v.is_finite() && v * volume.signum() >= 0.0;
            same_side(orient3d(p, b, c, d))
                && same_side(orient3d(a, p, c, d))
                && same_side(orient3d(a, b, p, d))
                && same_side(orient3d(a, b, c, p))
        })
    }

    /// A point in the material, either the point itself or a candidate
    /// on a bounded facet, edge or vertex. The support bound below checks
    /// that the selected witnesses actually attain the gap.
    fn nearest(&self, p: Point3) -> Point3 {
        if self.inside(p, 0.0) && self.contains(p) {
            return p;
        }
        let mut best = (f64::INFINITY, self.vertices[0]);
        let mut consider = |q: Point3| {
            let d = (q - p).length();
            if d < best.0 {
                best = (d, q);
            }
        };
        // Reconstruct the perpendicular foot as a convex combination
        // of actual corners. Inflating the side planes by even a rounding
        // allowance extends a thin wedge far beyond its tip.
        for &[a, b, c] in &self.facets {
            let (ab, ac, ap) = (b - a, c - a, p - a);
            let n = ab.cross(ac);
            let area2 = n.length_squared();
            if area2 <= 0.0 {
                continue;
            }
            // Independent area ratios can lose digits on a slender
            // triangle and move the foot along the long axis. Match the
            // height first, then project the remaining displacement along
            // the base. An error in the height fraction then acts over the
            // short altitude. Clamp both weights so even a foot rounding
            // across a shared fan diagonal yields a bounded candidate.
            let v = ab.cross(ap).dot(n) / area2;
            if !v.is_finite() {
                continue;
            }
            let v = v.clamp(0.0, 1.0);
            let u = (ap - ac * v).dot(ab) / ab.length_squared();
            if u.is_finite() {
                consider(a + ab * u.clamp(0.0, 1.0 - v) + ac * v);
            }
        }
        for &(s, e) in &self.edges {
            let span = e - s;
            let t = ((p - s).dot(span) / span.length_squared()).clamp(0.0, 1.0);
            consider(if t.is_finite() { s + span * t } else { s });
        }
        best.1
    }
}

impl Shape {
    fn certify(
        topo: &Topology,
        id: SolidId,
        body: &Body<'_>,
    ) -> Result<Option<Self>, OperationsError> {
        if !body.supports_interior {
            return Ok(None);
        }
        if let Some(s) = remus_check::distance::complete_sphere(topo, id)? {
            return Ok(Some(Self::Ball {
                centre: s.center(),
                radius: s.radius(),
            }));
        }
        if let Some(f) = Frustum::certify(topo, body)? {
            return Ok(Some(Self::Frustum(f)));
        }
        Ok(Polytope::certify(topo, body)?.map(Self::Polytope))
    }

    fn scale(&self) -> f64 {
        match self {
            Self::Ball { centre, radius } => magnitude(*centre) + radius,
            Self::Frustum(f) => f.scale,
            Self::Polytope(p) => p.scale,
        }
    }

    /// Whether `p` lies in the closed body by its closed form, to within
    /// `allowance`: the ball's radius, the frustum's stations and radius
    /// there (a point of the body lies at that hypotenuse), a point in the
    /// polytope's vertex hull within Euclidean distance `allowance`.
    fn holds(&self, p: Point3, allowance: f64) -> bool {
        match self {
            Self::Ball { centre, radius } => (p - *centre).length() - radius <= allowance,
            Self::Frustum(f) => {
                let v = p - f.centres[0];
                let station = v.dot(f.axis);
                let rho = (v - f.axis * station).length();
                let held = station.clamp(0.0, f.height);
                let radius = f.radii[0] + (f.radii[1] - f.radii[0]) * (held / f.height);
                (station - held).hypot((rho - radius).max(0.0)) <= allowance
            }
            Self::Polytope(body) => {
                body.inside(p, allowance) && (body.nearest(p) - p).length() <= allowance
            }
        }
    }

    /// A point of the material, to seed the witness search.
    fn hint(&self) -> Point3 {
        match self {
            Self::Ball { centre, .. } => *centre,
            Self::Frustum(f) => f.centres[0] + (f.centres[1] - f.centres[0]) * 0.5,
            Self::Polytope(p) => {
                let first = p.vertices[0];
                let sum = p
                    .vertices
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |s, &v| s + (v - first));
                first + sum * (1.0 / p.vertices.len() as f64)
            }
        }
    }

    fn nearest(&self, p: Point3) -> Point3 {
        match self {
            Self::Ball { centre, radius } => {
                let v = p - *centre;
                let length = v.length();
                if length <= *radius || !length.is_finite() {
                    p
                } else {
                    *centre + v * (radius / length)
                }
            }
            Self::Frustum(f) => {
                let v = p - f.centres[0];
                let station = v.dot(f.axis);
                let radial = v - f.axis * station;
                let rho = radial.length();
                let direction = unit(radial)
                    .or_else(|| unit(f.x_axis - f.axis * f.x_axis.dot(f.axis)))
                    .unwrap_or(f.x_axis);
                let q = clamp([station, rho], &meridian([0.0, f.height], f.radii, 0.0));
                f.centres[0] + f.axis * q[0] + direction * q[1]
            }
            Self::Polytope(body) => body.nearest(p),
        }
    }

    /// `min u·x` over the material, for a unit `u`.
    fn lowest(&self, u: Vec3) -> f64 {
        match self {
            Self::Ball { centre, radius } => u.dot(*centre - origin()) - radius,
            Self::Frustum(f) => {
                let across = (u - f.axis * u.dot(f.axis)).length();
                (0..2)
                    .map(|i| u.dot(f.centres[i] - origin()) - f.radii[i] * across)
                    .fold(f64::INFINITY, f64::min)
            }
            Self::Polytope(p) => p
                .vertices
                .iter()
                .map(|&v| u.dot(v - origin()))
                .fold(f64::INFINITY, f64::min),
        }
    }

    /// A point of the material attaining `min u·x`.
    fn lowest_point(&self, u: Vec3) -> Point3 {
        match self {
            Self::Ball { centre, radius } => *centre - u * *radius,
            Self::Frustum(f) => {
                let across = u - f.axis * u.dot(f.axis);
                let inward = unit(across).unwrap_or(Vec3::new(0.0, 0.0, 0.0));
                let at = |i: usize| f.centres[i] - inward * f.radii[i];
                if u.dot(at(0) - at(1)) <= 0.0 {
                    at(0)
                } else {
                    at(1)
                }
            }
            Self::Polytope(p) => p
                .vertices
                .iter()
                .copied()
                .min_by(|x, y| u.dot(*x - origin()).total_cmp(&u.dot(*y - origin())))
                .unwrap_or_else(origin),
        }
    }

    /// The outward normal of a frustum's wall at the azimuth of `p`, which
    /// rounding in `p` barely turns, unlike the line between witnesses a
    /// small gap apart. `None` for other shapes and on the axis.
    fn wall_normal(&self, p: Point3) -> Option<Vec3> {
        let Self::Frustum(f) = self else {
            return None;
        };
        let v = p - f.centres[0];
        // A long station can dwarf the radius. Subtracting it leaves an
        // axial error that normalization magnifies, then the support test
        // counts it over the entire height. Form the radial in the plane
        // normal to the axis even when the azimuth has rounded.
        let radial = unit(f.axis.cross(v).cross(f.axis))?;
        unit(radial * f.height - f.axis * (f.radii[1] - f.radii[0]))
    }

    /// Directions along which a face or cap may realize the gap, pointing
    /// away from this body for `sign` +1 and towards it for -1.
    fn directions(&self, sign: f64) -> Vec<Vec3> {
        match self {
            Self::Ball { .. } => Vec::new(),
            Self::Frustum(f) => vec![f.axis, -f.axis],
            Self::Polytope(p) => p.planes.iter().map(|&(n, _)| n * sign).collect(),
        }
    }
}

/// The certified gap between two convex solids, if this route covers the
/// pair. Two balls and two polytopes keep their own routes; frustums on
/// parallel axes were settled before, so a frustum pair here is skew. A
/// ball and a complete ring torus are settled in closed form.
pub(super) fn separated_pair(
    topo: &Topology,
    (id_a, a): (SolidId, &Body<'_>),
    (id_b, b): (SolidId, &Body<'_>),
) -> Result<Option<DistanceResult>, OperationsError> {
    let shape_a = Shape::certify(topo, id_a, a)?;
    let shape_b = Shape::certify(topo, id_b, b)?;
    match (&shape_a, &shape_b) {
        (Some(Shape::Ball { .. }), Some(Shape::Ball { .. }))
        | (Some(Shape::Polytope(_)), Some(Shape::Polytope(_))) => Ok(None),
        (Some(x), Some(y)) => Ok(convex_pair(x, y)),
        (Some(Shape::Ball { centre, radius }), None) => Ok(torus(b)
            .and_then(|t| ball_torus(*centre, *radius, t))
            .and_then(|(pa, pb)| witnessed(pa, pb).ok())),
        (None, Some(Shape::Ball { centre, radius })) => Ok(torus(a)
            .and_then(|t| ball_torus(*centre, *radius, t))
            .and_then(|(pb, pa)| witnessed(pa, pb).ok())),
        _ => Ok(None),
    }
}

/// A complete native ring torus, as certified when the body was prepared.
fn torus<'a>(body: &'a Body<'_>) -> Option<&'a ToroidalSurface> {
    match (body.supports_interior, body.faces.as_slice()) {
        (true, [face]) => match face.surface() {
            FaceSurface::Torus(t) => Some(t),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_) => None,
        },
        _ => None,
    }
}

/// The nearest points of a ball and a solid ring torus, ball first.
///
/// The torus is every point within its minor radius of its core circle.
/// A ball whose centre lies farther than both radii from the core misses
/// it, and the gap is that excess, along the line from the centre to its
/// nearest core point (any core point when the centre is on the axis).
fn ball_torus(centre: Point3, radius: f64, t: &ToroidalSurface) -> Option<(Point3, Point3)> {
    let core = t.center() + super::tube_offset(t, centre);
    let w = centre - core;
    let reach = w.length();
    let scale = magnitude(centre) + radius + magnitude(t.center()) + t.major_radius();
    let band = ROUNDING * scale;
    let gap = reach - t.minor_radius() - radius;
    if !band.is_finite() || !above(gap, 4.0 * band) {
        return None;
    }
    let u = unit(w)?;
    Some((centre - u * radius, core + u * t.minor_radius()))
}

/// Alternating projections per seed: they close slowly where the surfaces
/// meet at a shallow angle.
const ROUNDS: usize = 256;

/// A common normal of an edge and a frustum wall is perpendicular to
/// the edge and has a fixed component along the frustum axis. In the
/// plane normal to the edge, that fixes one coordinate of a unit vector.
/// Try both signs of the other coordinate. When a ruling nearly follows
/// the edge, rounding can put the coordinate just past one. Its clamped
/// value still proposes a direction for the whole-body support test.
fn edge_wall_normals(span: Vec3, wall: &Frustum) -> Option<[Vec3; 2]> {
    let edge = unit(span)?;
    let across = edge.cross(wall.axis);
    // The first cross product of two nearly parallel directions loses
    // digits. Rebuild the tangent in the edge's normal plane, or its tiny
    // edge component can spoil the support bound over a long edge.
    let projected = unit(across.cross(edge))?;
    let tangent = unit(edge.cross(projected))?;
    let dr = wall.radii[0] - wall.radii[1];
    let axial = dr / wall.height.hypot(dr);
    let x = (axial / across.length()).clamp(-1., 1.);
    let y = ((1. - x) * (1. + x)).sqrt();
    Some([
        unit(projected * x + tangent * y)?,
        unit(projected * x - tangent * y)?,
    ])
}

/// A point projected to the wall lies in the same axial plane as its
/// foot and the wall normal. Intersect that plane with the segment to
/// recover a witness when the distance gradient is lost to rounding.
/// This is only a proposal, including when the intersection is ill conditioned.
fn edge_wall_point(start: Point3, span: Vec3, wall: &Frustum, n: Vec3) -> Option<Point3> {
    let side = wall.axis.cross(n);
    let t = (wall.centres[0] - start).dot(side) / span.dot(side);
    (0.0..=1.0).contains(&t).then(|| start + span * t)
}

/// A short gap to a rim can lose its direction when the witnesses
/// are rounded to world coordinates. Form it relative to the rim centre
/// instead. At an interior edge foot the normal must also be perpendicular
/// to the edge. Both are only proposals for the global support bound.
fn rim_normals(p: Point3, edge: Vec3, wall: &Frustum) -> impl Iterator<Item = Vec3> + '_ {
    (0..2).flat_map(move |i| {
        let v = p - wall.centres[i];
        let axis = wall.axis;
        let tangent = axis.cross(v);
        let away = if wall.radii[i] == 0.0 {
            v
        } else {
            let radial = unit(tangent.cross(axis)).unwrap_or(wall.x_axis);
            v - radial * wall.radii[i]
        };
        [
            unit(away),
            unit(edge.cross(away).cross(edge)),
            unit(edge.cross(tangent)).map(|n| if n.dot(away) < 0.0 { -n } else { n }),
        ]
        .into_iter()
        .flatten()
    })
}

/// Minimize the squared distance to a convex body on a segment. Its
/// derivative at `p = start + t * span` is twice the dot product of the
/// displacement from the nearest point with `span`. This is monotone,
/// so bisect its sign or use a segment end. The resulting pair is a
/// candidate only, subject to the same global support and membership
/// checks as the alternating projections.
fn edge_pair(start: Point3, end: Point3, other: &Shape) -> (Point3, Point3) {
    let span = end - start;
    let q = other.nearest(start);
    if (start - q).dot(span) >= 0.0 {
        return (start, q);
    }
    let q = other.nearest(end);
    if (end - q).dot(span) <= 0.0 {
        return (end, q);
    }
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for _ in 0..60 {
        let t = lo.midpoint(hi);
        if t <= lo || t >= hi {
            break;
        }
        let p = start + span * t;
        if (p - other.nearest(p)).dot(span) > 0.0 {
            hi = t;
        } else {
            lo = t;
        }
    }
    let p = start + span * lo.midpoint(hi);
    (p, other.nearest(p))
}

/// Witnesses from the nearest-point maps, then the support-function bound.
fn convex_pair(a: &Shape, b: &Shape) -> Option<DistanceResult> {
    let band = ROUNDING * (a.scale() + b.scale());
    if !band.is_finite() {
        return None;
    }
    // Directions from `b` towards `a`.
    let mut directions: Vec<Vec3> = a.directions(-1.0);
    directions.extend(b.directions(1.0));
    // Refine a seed by alternating projections; keep the closest pair.
    let step = 16.0 * f64::EPSILON * (a.scale() + b.scale());
    let refine = |mut pa: Point3| {
        let mut pb = b.nearest(pa);
        for _ in 0..ROUNDS {
            let next_a = a.nearest(pb);
            let next_b = b.nearest(next_a);
            let moved = (next_a - pa).length() + (next_b - pb).length();
            (pa, pb) = (next_a, next_b);
            if !above(moved, step) {
                break;
            }
        }
        (pa, pb)
    };
    let mut found = Vec::new();
    match (a, b) {
        // The nearest point to a ball's centre fixes the pair exactly, and
        // the line through the centre is the well conditioned direction.
        (_, Shape::Ball { centre, .. }) => {
            let pa = a.nearest(*centre);
            directions.extend(unit(pa - *centre));
            found.push((pa, b.nearest(pa)));
        }
        (Shape::Ball { centre, .. }, _) => {
            let pb = b.nearest(*centre);
            directions.extend(unit(*centre - pb));
            found.push((a.nearest(pb), pb));
        }
        _ => {
            // Extreme points facing each other along each direction, from
            // either side: a face or cap realizing the gap closes in one
            // projection. Every refined pair proposes its own direction.
            let mut seeds = vec![a.hint()];
            for &u in &directions {
                seeds.push(a.lowest_point(u));
                seeds.push(a.nearest(b.lowest_point(-u)));
            }
            found.extend(seeds.into_iter().map(refine));
            directions.extend(found.iter().filter_map(|&(pa, pb)| unit(pa - pb)));
        }
    }
    // The rounding of reading a point against both closed forms.
    let reading = |p: Point3| 16.0 * f64::EPSILON * (2.0 * magnitude(p) + a.scale() + b.scale());
    let limit = Tolerance::new().linear * 0.25;
    // Each wall's own normal at its witness, from `b` towards `a`.
    for &(pa, pb) in &found {
        directions.extend(a.wall_normal(pa).map(|n| -n));
        directions.extend(b.wall_normal(pb));
    }
    // Along any unit `u` from `b` towards `a`, the gap is at least
    // `min u·a - max u·b`.
    let support = |u: Vec3| a.lowest(u) + b.lowest(-u);
    let mut lower = directions
        .iter()
        .copied()
        .map(support)
        .fold(f64::NEG_INFINITY, f64::max);
    // Contact or overlap: a point both bodies hold. Witnesses that merely
    // lie close prove neither. A separating support takes precedence:
    // the midpoint across a small real gap can be within the allowance
    // of both bodies.
    for &(pa, pb) in &found {
        for p in [pa + (pb - pa) * 0.5, pa, pb] {
            let allowance = reading(p);
            if lower <= allowance
                && allowance <= limit
                && a.holds(p, allowance)
                && b.holds(p, allowance)
            {
                return witnessed(p, p).ok();
            }
        }
    }
    let bounded_gap = |pa: Point3, pb: Point3, bound: f64| {
        let allowance = reading(pa).max(reading(pb));
        let error = ((pb - pa).length() - bound).abs();
        if !above(bound, allowance)
            || !error.is_finite()
            || above(error, 2.0 * allowance)
            || above(allowance, limit)
            || !a.holds(pa, allowance)
            || !b.holds(pb, allowance)
        {
            return None;
        }
        witnessed(pa, pb).ok()
    };
    let (_, pa, pb) = found
        .into_iter()
        .map(|(pa, pb)| ((pb - pa).length(), pa, pb))
        .filter(|(d, _, _)| d.is_finite())
        .min_by(|x, y| x.0.total_cmp(&y.0))?;
    if let Some(hit) = bounded_gap(pa, pb, lower) {
        return Some(hit);
    }
    let (poly, other, foot, direction, swap) = match (a, b) {
        (Shape::Polytope(poly), Shape::Ball { centre, .. }) => (poly, b, pa, pa - *centre, false),
        (Shape::Ball { centre, .. }, Shape::Polytope(poly)) => (poly, a, pb, *centre - pb, true),
        (Shape::Polytope(poly), Shape::Frustum(_)) => (poly, b, pa, pa - pb, false),
        (Shape::Frustum(_), Shape::Polytope(poly)) => (poly, a, pb, pa - pb, true),
        _ => return None,
    };
    lower = poly
        .edge_normals(foot, direction)
        .map(support)
        .fold(lower, f64::max);
    let hit = bounded_gap(pa, pb, lower);
    let Shape::Frustum(wall) = other else {
        return hit;
    };
    if hit.is_some() {
        return hit;
    }
    // Near a rim, alternating projections can creep along an edge.
    // Search the edge itself only when that pair could not prove a gap.
    for &(start, end) in &poly.edges {
        let (p, q) = edge_pair(start, end, other);
        let (x, y) = if swap { (q, p) } else { (p, q) };
        let axis = end - start;
        let facing = |n: Vec3| if swap { -n } else { n };
        let normals = edge_wall_normals(axis, wall);
        let directions = [
            unit(x - y),
            unit(axis.cross(x - y).cross(axis)),
            other.wall_normal(q).map(facing),
        ];
        lower = directions
            .into_iter()
            .flatten()
            .chain(normals.into_iter().flatten().map(facing))
            .chain(rim_normals(p, axis, wall).map(facing))
            .map(support)
            .fold(lower, f64::max);
        // The edge can provide the tighter support without providing
        // the closer pair. Recheck the original witnesses against it.
        if (pa - pb).length_squared() < (x - y).length_squared()
            && let Some(hit) = bounded_gap(pa, pb, lower)
        {
            return Some(hit);
        }
        if let Some(hit) = bounded_gap(x, y, lower) {
            return Some(hit);
        }
        for n in normals.into_iter().flatten() {
            if let Some(p) = edge_wall_point(start, axis, wall, n) {
                let q = other.nearest(p);
                let (x, y) = if swap { (q, p) } else { (p, q) };
                if let Some(hit) = bounded_gap(x, y, lower) {
                    return Some(hit);
                }
            }
        }
    }
    // When a ruling nearly follows an edge, rounding the distance
    // gradient can move its zero well past the rim. Seed at the edge's
    // crossing of each cap plane instead, then project the resulting
    // frustum point back onto the edge. These are only witnesses. The
    // support bound and both membership tests must still agree.
    for &(start, end) in &poly.edges {
        let span = end - start;
        for centre in wall.centres {
            let t = (centre - start).dot(wall.axis) / span.dot(wall.axis);
            if !(0.0..=1.0).contains(&t) {
                continue;
            }
            let q = other.nearest(start + span * t);
            let u = (q - start).dot(span) / span.length_squared();
            if !(0.0..=1.0).contains(&u) {
                continue;
            }
            let p = start + span * u;
            let (x, y) = if swap { (q, p) } else { (p, q) };
            if let Some(hit) = bounded_gap(x, y, lower) {
                return Some(hit);
            }
        }
    }
    // At an apex there is no preferred azimuth. The opposite witness
    // supplies one even when rounding the short gap to world coordinates
    // turns it across the boundary of the apex's normal cone. Try the
    // wall normal there, still subject to the whole-body support bound.
    let n = other.wall_normal(foot)?;
    let bound = support(if swap { -n } else { n });
    bounded_gap(pa, pb, lower.max(bound))
}
