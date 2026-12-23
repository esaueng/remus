//! A certified common interior point of two straight spline prisms.
//!
//! A qualified body has one closed shell, two planar caps and walls on
//! positive-weight NURBS carriers, with no inner wires anywhere. Membership
//! of a candidate `p` is decided by the segment from `p` along the first
//! cap's normal to a point beyond every control point of the body:
//!
//! * Each knot-span patch of a wall carrier, and each knot span of every
//!   edge, lies in the convex hull of its control points (strong convex hull
//!   property for positive weights). Projected across the segment, every
//!   such hull is certified clear of the segment's image by more than the
//!   body's tolerance, which covers vertices off their edges. The segment
//!   then meets no wall, edge or vertex.
//! * The segment crosses each cap plane transversally at most once. The
//!   crossing is inside the cap when the winding number of the cap's outer
//!   loop about it is nonzero. Every edge of the loop, together with its two
//!   vertices, lies in one open half-plane avoiding the crossing, so the
//!   loop has the winding number of its vertex polygon, computed exactly.
//!
//! An odd number of cap crossings then proves `p` inside the body. Every
//! separation carries the rounding of its own arithmetic and the largest
//! vertex or edge tolerance of the body. Any undecided step refuses the
//! candidate, never the pair: an unproven pair keeps the general route.

use super::Body;
use crate::OperationsError;
use remus_math::predicates::orient2d;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use std::ops::RangeInclusive;

/// Rounding allowance per operation chain, in units of the magnitudes
/// involved. Generous: it can only refuse a candidate.
const ROUND: f64 = 64.0 * f64::EPSILON;

/// Hull groups larger than this are refused rather than searched.
const MAX_GROUP: usize = 32;

/// Bound on one membership test: the separation search is cubic in a
/// group's size. A spline prism of nine cubic spans needs under 9000.
const MAX_WORK: usize = 1 << 17;

/// Candidate stations along each body's axis, and grid points per side of
/// the boxes' overlap.
const AXIS_STATIONS: usize = 8;
const GRID: usize = 5;

fn l1(v: Vec3) -> f64 {
    v.0.iter().map(|x| x.abs()).sum()
}

fn finite(p: Point3) -> bool {
    p.0.iter().all(|x| x.is_finite())
}

/// A chart across a direction: two axes and an origin. The image of a
/// point is linear in the point, so control hulls map onto control hulls.
struct Chart {
    origin: Point3,
    axes: [Vec3; 2],
}

impl Chart {
    /// Axes orthogonal to `normal` (to rounding), each of unit length.
    fn across(origin: Point3, normal: Vec3) -> Option<Self> {
        let n = normal.normalize().ok()?;
        let helper = if n.x().abs() <= n.y().abs() && n.x().abs() <= n.z().abs() {
            Vec3::new(1.0, 0.0, 0.0)
        } else if n.y().abs() <= n.z().abs() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let e1 = n.cross(helper).normalize().ok()?;
        let e2 = n.cross(e1).normalize().ok()?;
        Some(Self {
            origin,
            axes: [e1, e2],
        })
    }

    /// The computed image and a bound on its coordinate error.
    fn image(&self, p: Point3) -> (Point2, f64) {
        let v = p - self.origin;
        let [e1, e2] = self.axes;
        (Point2::new(e1.dot(v), e2.dot(v)), ROUND * l1(v))
    }
}

/// Is there a line strictly separating the computed points, each widened by
/// its error bound, from the disc of radius `reach` about the chart origin?
/// Every candidate normal is checked against all points with the rounding
/// of its own dot products, so any normal found is a certificate.
fn separated(points: &[(Point2, f64)], reach: f64) -> bool {
    if points.is_empty() || !reach.is_finite() {
        return false;
    }
    let clear = |w: [f64; 2]| {
        let norm = w[0].abs() + w[1].abs();
        norm > 0.0
            && norm.is_finite()
            && points.iter().all(|&(q, rho)| {
                let dot = w[0] * q.x() + w[1] * q.y();
                let rounding = ROUND * norm * (q.x().abs() + q.y().abs());
                dot.is_finite() && dot > norm * (rho + reach) + rounding
            })
    };
    for (i, &(a, _)) in points.iter().enumerate() {
        if clear([a.x(), a.y()]) {
            return true;
        }
        for &(b, _) in &points[i + 1..] {
            let w = [a.y() - b.y(), b.x() - a.x()];
            if clear(w) || clear([-w[0], -w[1]]) {
                return true;
            }
        }
    }
    false
}

/// Control points, and the index ranges of the knot spans in use.
type Spans = (Vec<Point3>, Vec<RangeInclusive<usize>>);

/// An edge's control points and the index ranges of the knot spans its
/// trim covers (strong convex hulls). A line is its two vertices. `None`
/// for any other carrier, an unauthoritative or out-of-domain trim, or a
/// weight that is not positive.
fn edge_spans(topo: &Topology, edge: &Edge) -> Result<Option<Spans>, OperationsError> {
    let c = match edge.curve() {
        EdgeCurve::Line => {
            let ends = vec![
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            ];
            return Ok(ends.iter().all(|&p| finite(p)).then(|| (ends, vec![0..=1])));
        }
        EdgeCurve::NurbsCurve(c) => c,
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Ok(None),
    };
    let Ok((t0, t1)) = edge.strict_domain() else {
        return Ok(None);
    };
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let (d0, d1) = c.domain();
    let bounded = lo >= d0 && hi <= d1 && lo < hi && c.degree() < MAX_GROUP;
    let positive = c.weights().iter().all(|w| w.is_finite() && *w > 0.0);
    if !(bounded && positive && c.control_points().iter().all(|&p| finite(p))) {
        return Ok(None);
    }
    let (k, p, n) = (c.knots(), c.degree(), c.control_points().len());
    let spans: Vec<_> = (p..n)
        .filter(|&i| k[i] < k[i + 1] && k[i] < hi && k[i + 1] > lo)
        .map(|i| i - p..=i)
        .collect();
    Ok((!spans.is_empty()).then(|| (c.control_points().to_vec(), spans)))
}

/// One hull for the whole trimmed edge: every control point from its first
/// covered span to its last (a superset of their union), and its two
/// vertices. A loop edge must lie in one half-plane.
fn edge_group(topo: &Topology, edge: &Edge) -> Result<Option<Vec<Point3>>, OperationsError> {
    let Some((points, spans)) = edge_spans(topo, edge)? else {
        return Ok(None);
    };
    let (Some(first), Some(last)) = (spans.first(), spans.last()) else {
        return Ok(None);
    };
    let mut group = points[*first.start()..=*last.end()].to_vec();
    group.push(topo.vertex(edge.start())?.point());
    group.push(topo.vertex(edge.end())?.point());
    Ok((group.len() <= MAX_GROUP && group.iter().all(|&p| finite(p))).then_some(group))
}

/// Strong convex hulls of a positive-weight NURBS carrier: one group of
/// control points per nonempty knot-span patch.
fn surface_groups(s: &remus_math::nurbs::NurbsSurface) -> Option<Vec<Vec<Point3>>> {
    let (pu, pv) = (s.degree_u(), s.degree_v());
    let (ku, kv) = (s.knots_u(), s.knots_v());
    let net = s.control_points();
    if !s
        .weights()
        .iter()
        .flatten()
        .all(|w| w.is_finite() && *w > 0.0)
        || (pu + 1) * (pv + 1) > MAX_GROUP
    {
        return None;
    }
    let (nu, nv) = (net.len(), net.first()?.len());
    let mut groups = Vec::new();
    for i in pu..nu {
        if ku[i] >= ku[i + 1] {
            continue;
        }
        for j in pv..nv {
            if kv[j] >= kv[j + 1] {
                continue;
            }
            let group: Vec<Point3> = net[i - pu..=i]
                .iter()
                .flat_map(|row| row[j - pv..=j].iter().copied())
                .collect();
            if !group.iter().all(|&p| finite(p)) {
                return None;
            }
            groups.push(group);
        }
    }
    (!groups.is_empty()).then_some(groups)
}

struct Cap {
    normal: Vec3,
    d: f64,
    /// Vertex polygon of the outer loop, in wire order.
    corners: Vec<Point3>,
    /// One hull group per loop edge, vertices included.
    edges: Vec<Vec<Point3>>,
}

/// A body qualified for the segment test.
pub(super) struct Prism {
    caps: [Cap; 2],
    /// Every wall patch and every edge span of the body. Vertices and
    /// edges lie within `tolerance` of these.
    hulls: Vec<Vec<Point3>>,
    /// Unit normal of the first cap: the segment direction.
    direction: Vec3,
    /// Largest vertex or edge tolerance.
    tolerance: f64,
    lo: Point3,
    hi: Point3,
    axis: [Point3; 2],
}

impl Prism {
    /// The face kinds alone: two planes, freeform walls, no inner wires.
    fn shaped(body: &Body<'_>) -> bool {
        let planes = body
            .faces
            .iter()
            .filter(|f| matches!(f.surface(), FaceSurface::Plane { .. }))
            .count();
        planes == 2
            && body.faces.len() > 2
            && body.faces.iter().all(|f| {
                f.inner_wires().is_empty()
                    && matches!(
                        f.surface(),
                        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_)
                    )
            })
    }

    /// Recognize the body, refusing cavities and any carrier, trim or
    /// weight the segment test cannot bound.
    #[allow(clippy::too_many_lines)]
    fn certify(
        topo: &Topology,
        id: SolidId,
        body: &Body<'_>,
    ) -> Result<Option<Self>, OperationsError> {
        if !Self::shaped(body) || !topo.solid(id)?.inner_shells().is_empty() {
            return Ok(None);
        }

        let mut hulls = Vec::new();
        let mut caps = Vec::with_capacity(2);
        for face in &body.faces {
            match face.surface() {
                FaceSurface::Nurbs(s) => {
                    let Some(groups) = surface_groups(s) else {
                        return Ok(None);
                    };
                    hulls.extend(groups);
                }
                FaceSurface::Plane { normal, d } => {
                    let length = normal.length();
                    if !(0.5..=2.0).contains(&length) || !d.is_finite() {
                        return Ok(None);
                    }
                    let wire = topo.wire(face.outer_wire())?;
                    if !wire.is_closed() || wire.edges().len() < 2 {
                        return Ok(None);
                    }
                    let mut corners = Vec::with_capacity(wire.edges().len());
                    let mut edges = Vec::with_capacity(wire.edges().len());
                    for oe in wire.edges() {
                        let edge = topo.edge(oe.edge())?;
                        let Some(group) = edge_group(topo, edge)? else {
                            return Ok(None);
                        };
                        let start = if oe.is_forward() {
                            edge.start()
                        } else {
                            edge.end()
                        };
                        corners.push(topo.vertex(start)?.point());
                        edges.push(group);
                    }
                    caps.push(Cap {
                        normal: *normal,
                        d: *d,
                        corners,
                        edges,
                    });
                }
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => return Ok(None),
            }
        }
        let Ok([first, second]) = <[Cap; 2]>::try_from(caps) else {
            return Ok(None);
        };

        let mut tolerance: f64 = 0.0;
        for eid in remus_topology::explorer::solid_edges(topo, id)? {
            let edge = topo.edge(eid)?;
            let Some((points, spans)) = edge_spans(topo, edge)? else {
                return Ok(None);
            };
            let vt = topo
                .vertex(edge.start())?
                .tolerance()
                .max(topo.vertex(edge.end())?.tolerance());
            tolerance = tolerance.max(edge.effective_tolerance(vt)).max(vt);
            hulls.extend(spans.into_iter().map(|r| points[r].to_vec()));
        }
        let work: usize = hulls
            .iter()
            .chain(&first.edges)
            .chain(&second.edges)
            .map(|g| g.len().pow(3))
            .sum();
        if !tolerance.is_finite() || work > MAX_WORK {
            return Ok(None);
        }

        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in hulls.iter().flatten() {
            for i in 0..3 {
                lo[i] = lo[i].min(p.0[i]);
                hi[i] = hi[i].max(p.0[i]);
            }
        }
        let Ok(direction) = first.normal.normalize() else {
            return Ok(None);
        };
        let mean = |cap: &Cap| {
            let o = cap.corners[0];
            let sum = cap
                .corners
                .iter()
                .fold(Vec3::new(0.0, 0.0, 0.0), |s, &c| s + (c - o));
            #[allow(clippy::cast_precision_loss)]
            let n = cap.corners.len() as f64;
            o + sum * (1.0 / n)
        };
        let axis = [mean(&first), mean(&second)];
        if !axis.iter().all(|&p| finite(p)) {
            return Ok(None);
        }
        Ok(Some(Self {
            caps: [first, second],
            hulls,
            direction,
            tolerance,
            lo: Point3::new(lo[0], lo[1], lo[2]),
            hi: Point3::new(hi[0], hi[1], hi[2]),
            axis,
        }))
    }

    /// `Some(true)` only for a point proven strictly inside, `Some(false)`
    /// only for a point proven outside, `None` when any step is uncertain.
    fn contains(&self, p: Point3) -> Option<bool> {
        if !finite(p) {
            return None;
        }
        let dir = self.direction;
        // Every control point lies within `reach` of `p`, so the whole body
        // lies within `reach` plus the tolerance. The segment's far end, past
        // twice that distance, is outside.
        let reach = self
            .hulls
            .iter()
            .flatten()
            .map(|&q| (q - p).length())
            .fold(0.0_f64, f64::max)
            * (1.0 + ROUND);
        if !(reach.is_finite() && reach > 0.0) {
            return None;
        }
        let length = 2.0 * (reach + self.tolerance);

        // The segment's image is within `sweep` of the chart origin.
        let across = Chart::across(p, dir)?;
        let [e1, e2] = across.axes;
        let lean = e1.dot(dir).abs() + e2.dot(dir).abs() + 4.0 * ROUND;
        let sweep = length * lean + self.tolerance;
        for group in &self.hulls {
            let images: Vec<_> = group.iter().map(|&q| across.image(q)).collect();
            if !separated(&images, sweep) {
                return None;
            }
        }

        let mut crossings = 0_usize;
        for cap in &self.caps {
            let n = cap.normal;
            let height = cap.d - n.dot(p - Point3::new(0.0, 0.0, 0.0));
            let height_error =
                ROUND * (cap.d.abs() + l1(Vec3::new(n.x() * p.x(), n.y() * p.y(), n.z() * p.z())));
            let slope = n.dot(dir);
            // Transversal, and `p` clear of the cap plane. Twice the
            // height's rounding keeps its relative error below one half.
            let transversal = slope.abs() >= 0.5 * n.length();
            let clear = height.abs() > 2.0 * height_error + 2.0 * n.length() * self.tolerance;
            if !(transversal && clear) {
                return None;
            }
            let t = height / slope;
            if t < 0.0 {
                continue;
            }
            let hit = p + dir * t;
            let hit_error = t * (2.0 * height_error / height.abs() + 4.0 * ROUND)
                + ROUND * (l1(p - Point3::new(0.0, 0.0, 0.0)) + t);
            let chart = Chart::across(hit, n)?;
            // The chart axes are unit vectors: allow both coordinates.
            let reach = 2.0 * hit_error + self.tolerance;
            let mut ring = Vec::with_capacity(cap.corners.len());
            for group in &cap.edges {
                let images: Vec<_> = group.iter().map(|&q| chart.image(q)).collect();
                if !separated(&images, reach) {
                    return None;
                }
            }
            for &c in &cap.corners {
                ring.push(chart.image(c).0);
            }
            match winding(&ring)? {
                0 => {}
                1 | -1 if t < length => crossings += 1,
                _ => return None,
            }
        }
        Some(crossings % 2 == 1)
    }
}

/// Winding number of a closed polygon about the origin, exact for the
/// given coordinates. `None` when the origin is on an edge.
#[allow(clippy::float_cmp)] // Exact predicate signs.
fn winding(ring: &[Point2]) -> Option<i32> {
    let origin = Point2::new(0.0, 0.0);
    let mut count = 0;
    for (i, &a) in ring.iter().enumerate() {
        let b = ring[(i + 1) % ring.len()];
        let side = orient2d(a, b, origin);
        if !side.is_finite() {
            return None;
        }
        if a.y() <= 0.0 && b.y() > 0.0 {
            if side == 0.0 {
                return None;
            }
            if side > 0.0 {
                count += 1;
            }
        } else if b.y() <= 0.0 && a.y() > 0.0 {
            if side == 0.0 {
                return None;
            }
            if side < 0.0 {
                count -= 1;
            }
        }
    }
    Some(count)
}

fn overlap(a: &Prism, b: &Prism) -> Option<(Point3, Point3)> {
    let mut lo = [0.0; 3];
    let mut hi = [0.0; 3];
    for i in 0..3 {
        lo[i] = a.lo.0[i].max(b.lo.0[i]);
        hi[i] = a.hi.0[i].min(b.hi.0[i]);
        if lo[i].partial_cmp(&hi[i]) != Some(std::cmp::Ordering::Less) {
            return None;
        }
    }
    Some((
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(hi[0], hi[1], hi[2]),
    ))
}

/// A point proven strictly inside both prisms, if the candidates find one.
/// `None` decides nothing about the pair.
pub(super) fn shared_interior(
    topo: &Topology,
    (id_a, a): (SolidId, &Body<'_>),
    (id_b, b): (SolidId, &Body<'_>),
) -> Result<Option<Point3>, OperationsError> {
    // Other families pay for one scan of their face kinds.
    if !Prism::shaped(a) || !Prism::shaped(b) {
        return Ok(None);
    }
    let Some(pa) = Prism::certify(topo, id_a, a)? else {
        return Ok(None);
    };
    let Some(pb) = Prism::certify(topo, id_b, b)? else {
        return Ok(None);
    };
    // Disjoint control boxes cannot share material.
    let Some((lo, hi)) = overlap(&pa, &pb) else {
        return Ok(None);
    };
    let both = |p: Point3| pa.contains(p) == Some(true) && pb.contains(p) == Some(true);

    // Common normal of the two axes, then stations along each axis.
    let [a0, a1] = pa.axis;
    let [b0, b1] = pb.axis;
    let (_, x, y) = remus_geometry::extrema::segment_segment_distance(a0, a1, b0, b1);
    for p in [x + (y - x) * 0.5, x, y] {
        if both(p) {
            return Ok(Some(p));
        }
    }
    #[allow(clippy::cast_precision_loss)]
    for k in 0..AXIS_STATIONS {
        let f = (k as f64 + 0.5) / AXIS_STATIONS as f64;
        for p in [a0 + (a1 - a0) * f, b0 + (b1 - b0) * f] {
            if both(p) {
                return Ok(Some(p));
            }
        }
    }
    // A coarse grid over the overlap of the control boxes.
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| (i as f64 + 0.5) / GRID as f64;
    let span = hi - lo;
    for i in 0..GRID {
        for j in 0..GRID {
            for k in 0..GRID {
                let p = lo + Vec3::new(span.x() * at(i), span.y() * at(j), span.z() * at(k));
                if both(p) {
                    return Ok(Some(p));
                }
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests;
