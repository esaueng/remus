//! Which side of a plane's boundary loop a point is on, whatever curves the
//! loop is made of.
//!
//! Every edge is a chord and a bound on how far the whole trimmed curve is
//! from it. A chord farther than that from the point stands for its curve:
//! the straight-line homotopy between them misses the point, so the winding
//! is the same. A nearer one is halved. No ray is cast at a curve, so a
//! tangency or a vertex far from the point decides nothing.
//!
//! The plane is projected by dropping the largest normal component. This is
//! one-to-one on the plane, never magnifies distances and keeps shared
//! vertices bit-identical.
//!
//! Tier: native.

use std::sync::{Arc, OnceLock};

use remus_math::context::OperationContext;
use remus_math::nurbs::{NurbsCurve, reuse::bound_curve_position};
use remus_math::predicates::orient2d;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::wire::WireId;

use super::edge;
use crate::CheckError;
use crate::classify::boundary::ray_distances::patches;

fn refused(message: &str) -> CheckError {
    CheckError::ClassificationFailed(message.into())
}

fn unbounded() -> CheckError {
    refused("unbounded planar ray trim")
}

/// The coordinates kept when a plane is projected.
pub fn kept_axes(normal: Vec3) -> [usize; 2] {
    let drop = (0..3).fold(0, |i, j| {
        if normal.0[i].abs() >= normal.0[j].abs() {
            i
        } else {
            j
        }
    });
    [(drop + 1) % 3, (drop + 2) % 3]
}

/// How near a loop a point counts as on it, for coordinates of size `scale`.
pub fn rounding(scale: f64) -> f64 {
    (64.0 * f64::EPSILON * scale).min(Tolerance::new().linear)
}

/// The farthest out a coordinate is read: there its rounding is a sixteenth of
/// the linear tolerance.
const FARTHEST: f64 = Tolerance::new().linear / (16.0 * f64::EPSILON);

/// Refuse a point whose coordinates are too coarse to answer within the
/// tolerance.
///
/// # Errors
/// A distance refusal, past [`FARTHEST`].
pub fn placed(point: Point3) -> Result<(), CheckError> {
    if point.0.iter().all(|x| x.abs() <= FARTHEST) {
        Ok(())
    } else {
        Err(CheckError::DistanceFailed(
            "planar trim too far out for the linear tolerance".into(),
        ))
    }
}

/// Where a point is to a closed loop.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// On the boundary itself, within rounding.
    Boundary,
    Inside(bool),
}

/// A closed boundary loop.
#[derive(Debug, Clone)]
pub struct SpanLoop {
    spans: Vec<PlanarSpan>,
    /// How far from the plane the loop may be.
    lift: f64,
}

impl SpanLoop {
    /// Read a wire on the plane `normal . p = offset`, `normal` a unit vector.
    pub fn read(
        topo: &Topology,
        wire: WireId,
        normal: Vec3,
        offset: f64,
    ) -> Result<Self, CheckError> {
        let wire = topo.wire(wire)?;
        let edges = wire.edges();
        if !wire.is_closed() || edges.is_empty() {
            return Err(refused("open planar ray trim"));
        }
        let mut spans = Vec::with_capacity(edges.len());
        let mut lift = 0.0_f64;
        let last = edges[edges.len() - 1];
        let mut previous = last.oriented_end(topo.edge(last.edge())?);
        for &oe in edges {
            let edge = topo.edge(oe.edge())?;
            if previous != oe.oriented_start(edge) {
                return Err(refused("disconnected planar ray trim"));
            }
            previous = oe.oriented_end(edge);
            let (span, off) = PlanarSpan::from_edge(topo, edge, normal, offset)?;
            spans.push(span);
            lift = lift.max(off);
        }
        if spans.len() < 3 && spans.iter().all(|span| edge::is_linear_curve(&span.curve)) {
            return Err(refused("degenerate planar ray trim"));
        }
        Ok(Self { spans, lift })
    }

    /// Whether the loop keeps to its plane within the linear tolerance, and
    /// not only within a looser one its edges state.
    pub fn is_flat(&self) -> bool {
        self.lift <= Tolerance::new().linear
    }

    /// Whether an edge is elliptic, parabolic or hyperbolic.
    pub fn has_conic(&self) -> bool {
        self.spans.iter().any(|span| match &*span.curve {
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => true,
            EdgeCurve::Line | EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_) => false,
        })
    }

    /// Bound every edge now, rather than when a query first needs it.
    pub fn bounded(self) -> Result<Self, CheckError> {
        if self.spans.iter().all(|span| span.radius().is_some()) {
            Ok(self)
        } else {
            Err(unbounded())
        }
    }

    /// The side of the loop `point` is on, `axes` the plane's kept ones.
    pub fn side(&self, point: Point3, axes: [usize; 2], rounding: f64) -> Result<Side, CheckError> {
        let mut inside = false;
        for span in &self.spans {
            let mut budget = 1024;
            match span.crossing(point, axes, rounding, 0, &mut budget)? {
                Side::Boundary => return Ok(Side::Boundary),
                Side::Inside(odd) => inside ^= odd,
            }
        }
        Ok(Side::Inside(inside))
    }
}

/// The poles of `n` whose basis functions are nonzero somewhere in
/// `(lo, hi)`: pole `j` acts exactly on `(k_j, k_{j+p+1})`. With positive
/// weights the curve over the open trim, and so its limits at both ends,
/// lies in their hull. A trim outside the knot domain keeps every pole.
fn trimmed_poles(n: &NurbsCurve, lo: f64, hi: f64) -> &[Point3] {
    let (poles, knots, p) = (n.control_points(), n.knots(), n.degree());
    let m = poles.len();
    if knots.len() != m + p + 1 || !(knots[p] <= lo && lo < hi && hi <= knots[m]) {
        return poles;
    }
    let first = knots.partition_point(|&k| k <= lo).saturating_sub(p + 1);
    let end = knots.partition_point(|&k| k < hi).min(m);
    // Nonempty: lo < hi lie in [k_p, k_m], so some span of positive
    // length meets the trim and its p + 1 poles are kept.
    poles
        .get(first..end)
        .filter(|s| !s.is_empty())
        .unwrap_or(poles)
}

/// A chord and a bound on the distance of the *whole* trimmed curve
/// from it. Children are shared between queries.
#[derive(Debug, Clone)]
struct PlanarSpan {
    curve: Arc<EdgeCurve>,
    lo: f64,
    hi: f64,
    a: Point3,
    b: Point3,
    /// Read when first needed; `None` where there is no bound.
    radius: OnceLock<Option<f64>>,
    halves: OnceLock<Option<Box<[Self; 2]>>>,
}

impl PlanarSpan {
    /// The edge, and how far it may leave the plane.
    fn from_edge(
        topo: &Topology,
        edge: &Edge,
        normal: Vec3,
        offset: f64,
    ) -> Result<(Self, f64), CheckError> {
        let (u, v) = edge
            .strict_domain()
            .map_err(crate::error::edge_domain_validation)?;
        let start = topo.vertex(edge.start())?;
        let end = topo.vertex(edge.end())?;
        let tol = edge.effective_tolerance(start.tolerance().max(end.tolerance()));
        let (a, b) = (start.point(), end.point());
        let curve = edge.curve();
        // A stored trim follows the edge's own sense. Parity is
        // independent of both that sense and the coedge orientation.
        let (lo, hi, mut p, mut q) = if u < v { (u, v, a, b) } else { (v, u, b, a) };
        if edge.is_closed() && matches!(curve, EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)) {
            // The arbitrary seam vertex need not be at parameter lo.
            p = curve.evaluate_with_endpoints(lo, a, b);
            q = p;
        }
        let height = |p: Point3| (Vec3::new(p.x(), p.y(), p.z()).dot(normal) - offset).abs();
        // The larger one, or whichever is not a number.
        let worse = |a: f64, b: f64| if a >= b || a.is_nan() { a } else { b };
        // A small angle alone can still carry a long conic well
        // outside the face tolerance. Bound the residual over the whole
        // interval by the carrier offset plus the amplitude along the
        // face normal. On an eccentric ellipse only one of the axes
        // might project onto the normal.
        let conic = |center: Point3, n: Vec3, excursion: f64| {
            if n.cross(normal).length() <= Tolerance::new().angular {
                height(center) + excursion
            } else {
                f64::INFINITY
            }
        };
        let t = lo.abs().max(hi.abs());
        let lift = match curve {
            EdgeCurve::Line => 0.0,
            EdgeCurve::Circle(c) => conic(
                c.center(),
                c.normal(),
                c.radius() * c.normal().cross(normal).length(),
            ),
            EdgeCurve::Ellipse(e) => {
                let u = e.semi_major() * e.u_axis().dot(normal);
                let v = e.semi_minor() * e.v_axis().dot(normal);
                conic(e.center(), e.normal(), u.hypot(v))
            }
            EdgeCurve::Hyperbola(h) => conic(
                h.center(),
                h.normal(),
                h.semi_major() * h.u_axis().dot(normal).abs() * t.cosh()
                    + h.semi_minor() * h.v_axis().dot(normal).abs() * t.sinh(),
            ),
            EdgeCurve::Parabola(p) => conic(
                p.vertex(),
                p.normal(),
                t * p.u_axis().dot(normal).abs()
                    + t * t * p.axis_dir().dot(normal).abs() / (4. * p.focal_length()),
            ),
            // Positive weights keep the trimmed spline inside the hull of
            // the poles whose basis functions it uses. A trim of a longer
            // carrier (one walked rail shared by several faces' edges)
            // never reaches the poles beyond it.
            EdgeCurve::NurbsCurve(n) => trimmed_poles(n, lo, hi)
                .iter()
                .copied()
                .map(height)
                .fold(0.0, worse),
        };
        let lift = worse(worse(lift, height(p)), height(q));
        if !(tol.is_finite()
            && lift <= tol
            && (curve.evaluate_with_endpoints(lo, p, q) - p).length() <= tol
            && (curve.evaluate_with_endpoints(hi, p, q) - q).length() <= tol)
        {
            return Err(refused("unresolved planar trim placement"));
        }
        Ok((Self::new(Arc::new(curve.clone()), lo, hi, p, q), lift))
    }

    fn new(curve: Arc<EdgeCurve>, lo: f64, hi: f64, a: Point3, b: Point3) -> Self {
        Self {
            curve,
            lo,
            hi,
            a,
            b,
            radius: OnceLock::new(),
            halves: OnceLock::new(),
        }
    }

    fn radius(&self) -> Option<f64> {
        *self.radius.get_or_init(|| self.bound())
    }

    fn bound(&self) -> Option<f64> {
        let (curve, lo, hi, a, b) = (&*self.curve, self.lo, self.hi, self.a, self.b);
        let t = lo.abs().max(hi.abs());
        // Linear interpolation error <= max |C''| (hi-lo)^2 / 8.
        // Include the displacement to the shared topology vertices, so
        // the chords form a closed loop even across sewn endpoints.
        let conic = |second: f64, scale: f64| {
            let gap = (curve.evaluate_with_endpoints(lo, a, b) - a)
                .length()
                .max((curve.evaluate_with_endpoints(hi, a, b) - b).length());
            let deviation = (hi - lo).powi(2) * (second / 8.0);
            let magnitude =
                a.0.into_iter()
                    .chain(b.0)
                    .map(f64::abs)
                    .fold(scale, f64::max);
            let error = 64.0 * f64::EPSILON * (magnitude + deviation);
            deviation + gap + error
        };
        let radius = match curve {
            EdgeCurve::Line => 0.0,
            EdgeCurve::Circle(c) => conic(c.radius(), c.radius()),
            EdgeCurve::Ellipse(e) => conic(e.semi_major() + e.semi_minor(), e.semi_major()),
            EdgeCurve::Hyperbola(h) => {
                let reach = (h.semi_major() + h.semi_minor()) * t.cosh();
                conic(reach, reach)
            }
            EdgeCurve::Parabola(p) => {
                conic(0.5 / p.focal_length(), t + t * t / (4.0 * p.focal_length()))
            }
            EdgeCurve::NurbsCurve(n) => {
                // The rational Bernstein comparison encloses every native
                // knot span, including partial first and last spans.
                let chord =
                    NurbsCurve::new(1, vec![lo, lo, hi, hi], vec![a, b], vec![1.0; 2]).ok()?;
                bound_curve_position(n, &chord, (lo, hi), 1_000_000, &OperationContext::new())
                    .ok()
                    .or_else(|| patches::chord_error(n, lo, hi, a, b))?
            }
        };
        (radius.is_finite() && radius >= 0.0).then_some(radius)
    }

    fn split(&self) -> Option<Box<[Self; 2]>> {
        // Split at a native knot first. Even a span only a few parameter
        // spacings wide can carry an entire feature in model space.
        let mut mid = self.lo.midpoint(self.hi);
        if let EdgeCurve::NurbsCurve(n) = &*self.curve {
            let knots = n.knots();
            let start = knots.partition_point(|&u| u <= self.lo);
            let end = knots.partition_point(|&u| u < self.hi);
            if start < end {
                mid = knots[start.midpoint(end)];
            }
        }
        if mid <= self.lo || mid >= self.hi {
            return None;
        }
        let p = self.curve.evaluate_with_endpoints(mid, self.a, self.b);
        let halves = [
            Self::new(Arc::clone(&self.curve), self.lo, mid, self.a, p),
            Self::new(Arc::clone(&self.curve), mid, self.hi, p, self.b),
        ];
        halves
            .iter()
            .all(|half| half.radius().is_some())
            .then(|| Box::new(halves))
    }

    fn crossing(
        &self,
        point: Point3,
        [x, y]: [usize; 2],
        rounding: f64,
        depth: usize,
        budget: &mut usize,
    ) -> Result<Side, CheckError> {
        let project = |p: Point3| Point2::new(p.0[x], p.0[y]);
        let (p, a, b) = (project(point), project(self.a), project(self.b));
        let chord = b - a;
        let len2 = chord.length_squared();
        if !len2.is_finite() || (len2 < f64::MIN_POSITIVE && a != b) {
            return Err(refused("unresolved planar chord length"));
        }
        let s = if len2 == 0.0 {
            0.0
        } else {
            ((p - a).dot(chord) / len2).clamp(0.0, 1.0)
        };
        let distance = ((p - a) - chord * s).length();
        if !distance.is_finite() {
            return Err(refused("unresolved planar chord distance"));
        }
        let error = 64.0 * f64::EPSILON * ((p - a).length() + len2.sqrt());
        // The straight-line homotopy to the chord misses the query.
        // Hence replacing this span preserves the winding of the loop.
        let radius = self.radius().ok_or_else(unbounded)?;
        if distance > radius + error + rounding {
            if (a.y() > p.y()) == (b.y() > p.y()) {
                return Ok(Side::Inside(false));
            }
            let side = orient2d(a, b, p);
            if !side.is_finite() || side == 0.0 {
                return Err(refused("unresolved planar chord side"));
            }
            return Ok(Side::Inside((b.y() > a.y()) == (side > 0.0)));
        }
        // A chord is never a boundary witness. Test a point of the actual
        // interval, also retaining sewn vertices on the closed rim.
        let t = (self.hi - self.lo)
            .mul_add(s, self.lo)
            .clamp(self.lo, self.hi);
        if (point - self.a).length() <= rounding
            || (point - self.b).length() <= rounding
            || (point - self.curve.evaluate_with_endpoints(t, self.a, self.b)).length() <= rounding
        {
            return Ok(Side::Boundary);
        }
        if depth >= 48 || *budget == 0 || matches!(&*self.curve, EdgeCurve::Line) {
            return Err(refused("unresolved planar ray crossing"));
        }
        *budget -= 1;
        let halves = self
            .halves
            .get_or_init(|| self.split())
            .as_ref()
            .ok_or_else(|| refused("unresolved planar ray subdivision"))?;
        let mut odd = false;
        for half in halves.iter() {
            match half.crossing(point, [x, y], rounding, depth + 1, budget)? {
                Side::Boundary => return Ok(Side::Boundary),
                Side::Inside(parity) => odd ^= parity,
            }
        }
        Ok(Side::Inside(odd))
    }
}
