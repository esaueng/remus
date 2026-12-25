//! Exact geometry behind the mesh: closest points, normals and curvature on
//! faces, and arc-length parameters on edges.

use remus_math::curvature::torus_principal_curvatures;
use remus_math::nurbs::curvature::surface_curvature;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::ConicalSurface;
use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};

use crate::MeshError;

/// The closest point of an exact surface.
#[derive(Debug, Clone, Copy)]
pub struct Foot {
    /// Surface parameters (a plane has none and reports zeros).
    pub uv: (f64, f64),
    /// The point on the surface.
    pub point: Point3,
    /// Unit normal pointing out of the solid. `None` where the surface has
    /// none: a cone apex or a collapsed NURBS row.
    pub normal: Option<Vec3>,
}

/// One exact face surface with its outward side.
#[derive(Debug, Clone)]
pub struct FaceCarrier<'a> {
    surface: &'a FaceSurface,
    reversed: bool,
    /// Start points for closest-point searches on a NURBS surface.
    grid: Vec<((f64, f64), Point3)>,
    /// Typical length of `dS/du x dS/dv` on a NURBS surface.
    stretch: f64,
}

impl<'a> FaceCarrier<'a> {
    /// Read a face.
    ///
    /// # Errors
    /// Returns an error for a face that is not in `topo`.
    pub fn new(topo: &'a Topology, face: FaceId) -> Result<Self, MeshError> {
        let face = topo.face(face)?;
        let (grid, stretch) = match face.surface() {
            FaceSurface::Nurbs(n) => start_grid(n),
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => (Vec::new(), 0.0),
        };
        Ok(Self {
            surface: face.surface(),
            reversed: face.is_reversed(),
            grid,
            stretch,
        })
    }

    /// Swap the outward side. The starting triangulation decides which side
    /// is out: a surface's own normal can point either way, for example on
    /// the lower nappe of a cone.
    pub fn turn_over(&mut self) {
        self.reversed = !self.reversed;
    }

    /// Whether the surface is a plane, where every mesh edge is exact.
    #[must_use]
    pub const fn is_planar(&self) -> bool {
        self.surface.is_planar()
    }

    /// Whether the surface is a NURBS surface, which may be a fit.
    #[must_use]
    pub const fn is_fitted(&self) -> bool {
        matches!(self.surface, FaceSurface::Nurbs(_))
    }

    /// Closest point to `point`. `seed` is a nearby parameter pair, which
    /// saves NURBS surfaces a global search.
    #[must_use]
    pub fn project(&self, point: Point3, seed: Option<(f64, f64)>) -> Option<Foot> {
        let foot = match self.surface {
            FaceSurface::Plane { normal, d } => {
                let length = normal.length();
                let unit = normal.normalize().ok()?;
                let off = unit.dot(point - Point3::new(0.0, 0.0, 0.0)) - d / length;
                Foot {
                    uv: (0.0, 0.0),
                    point: point - unit * off,
                    normal: Some(unit),
                }
            }
            FaceSurface::Cone(cone) => cone_foot(cone, point),
            FaceSurface::Nurbs(nurbs) => {
                let hit = nurbs_foot(nurbs, &self.grid, point, seed)?;
                Foot {
                    uv: hit.uv,
                    point: hit.at,
                    normal: nurbs_normal(nurbs, hit.uv, self.stretch),
                }
            }
            FaceSurface::Cylinder(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => {
                let (u, v) = self.surface.project_point(point)?;
                Foot {
                    uv: (u, v),
                    point: self.surface.evaluate(u, v)?,
                    normal: Some(self.surface.normal(u, v)),
                }
            }
        };
        if !foot.point.0.iter().all(|c| c.is_finite()) {
            return None;
        }
        Some(Foot {
            normal: foot
                .normal
                .filter(|n| n.0.iter().all(|c| c.is_finite()))
                .map(|n| if self.reversed { -n } else { n }),
            ..foot
        })
    }

    /// Largest absolute normal curvature at surface parameters `uv`.
    #[must_use]
    pub fn max_curvature(&self, (u, v): (f64, f64)) -> f64 {
        let k = match self.surface {
            FaceSurface::Plane { .. } => 0.0,
            FaceSurface::Cylinder(c) => 1.0 / c.radius(),
            FaceSurface::Sphere(s) => 1.0 / s.radius(),
            FaceSurface::Cone(c) => c.half_angle().tan() / v.abs().max(f64::MIN_POSITIVE),
            FaceSurface::Torus(t) => {
                torus_principal_curvatures(t.major_radius(), t.minor_radius(), v)
                    .map_or_else(|_| 1.0 / t.minor_radius(), |p| p.k1.abs().max(p.k2.abs()))
            }
            FaceSurface::Nurbs(n) => {
                surface_curvature(n, u, v).map_or(0.0, |c| c.k1.abs().max(c.k2.abs()))
            }
        };
        if k.is_finite() { k.abs() } else { 0.0 }
    }
}

/// Orthogonal foot on a cone, on whichever nappe is closer.
///
/// `ConicalSurface::project_point` keeps the height instead, which is not the
/// closest point and loses all accuracy on a nearly flat cone.
fn cone_foot(cone: &ConicalSurface, point: Point3) -> Foot {
    let to = point - cone.apex();
    let height = cone.axis().dot(to);
    let x = cone.x_axis().dot(to);
    let y = cone.y_axis().dot(to);
    let radius = x.hypot(y);
    let (sin, cos) = cone.half_angle().sin_cos();
    let near = radius * cos + height * sin;
    let far = height * sin - radius * cos;
    // Distance from each nappe's generator line in the meridian half-plane.
    let near_off = (radius * -sin + height * cos).abs();
    let far_off = (radius * sin + height * cos).abs();
    let angle = y.atan2(x).rem_euclid(std::f64::consts::TAU);
    let (u, v) = if near > 0.0 && (far >= 0.0 || near_off <= far_off) {
        (angle, near)
    } else if far < 0.0 {
        (
            (angle + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU),
            far,
        )
    } else {
        (angle, 0.0)
    };
    let scale = to.length().max(1e-300);
    Foot {
        uv: (u, v),
        point: cone.evaluate(u, v),
        normal: (v.abs() > 1e-9 * scale && v.abs() > 1e-9).then(|| cone.normal(u, v)),
    }
}

/// Parameters and the surface point there.
type GridPoint = ((f64, f64), Point3);

/// Most start points per direction.
const GRID_MAX: usize = 48;

/// Points of a NURBS surface spread over its knot spans, and the mean length
/// of its unnormalized normal.
fn start_grid(nurbs: &NurbsSurface) -> (Vec<GridPoint>, f64) {
    let marks = |knots: &[f64], (lo, hi): (f64, f64)| {
        let mut spans: Vec<f64> = knots
            .iter()
            .copied()
            .filter(|k| *k >= lo && *k <= hi)
            .collect();
        spans.dedup();
        let count = spans.len().saturating_sub(1).max(1);
        let per = (GRID_MAX / count).clamp(1, 4);
        let per = if count == 1 { 8 } else { per };
        let stride = count.div_ceil(GRID_MAX);
        let mut out = Vec::new();
        for i in (0..count).step_by(stride) {
            let a = spans.get(i).copied().unwrap_or(lo);
            let b = spans.get((i + stride).min(count)).copied().unwrap_or(hi);
            for k in 0..per {
                out.push((b - a) * k as f64 / per as f64 + a);
            }
        }
        out.push(hi);
        out
    };
    let us = marks(nurbs.knots_u(), nurbs.domain_u());
    let vs = marks(nurbs.knots_v(), nurbs.domain_v());
    let mut grid = Vec::with_capacity(us.len() * vs.len());
    let mut sum = 0.0;
    for &u in &us {
        for &v in &vs {
            let (p, su, sv) = nurbs.point_and_partials(u, v);
            if p.0.iter().all(|c| c.is_finite()) {
                grid.push(((u, v), p));
                let stretch = su.cross(sv).length();
                sum += if stretch.is_finite() { stretch } else { 0.0 };
            }
        }
    }
    let mean = sum / grid.len().max(1) as f64;
    (grid, mean)
}

/// Closest point on a NURBS surface.
///
/// The returned point is always the surface at the returned parameters, so an
/// unfinished search costs a small sideways shift and never leaves the
/// surface.
fn nurbs_foot(
    nurbs: &NurbsSurface,
    grid: &[GridPoint],
    point: Point3,
    seed: Option<(f64, f64)>,
) -> Option<Descent> {
    let mut best: Option<Descent> = None;
    if let Some(start) = seed {
        let from = distance(nurbs.evaluate(start.0, start.1), point);
        let hit = descend(nurbs, point, start);
        // From a neighbour, the point is far closer to the surface than to
        // the neighbour. If not, the search stopped on a border or went to
        // another part of the surface.
        let near = hit.distance <= 0.3 * from + 1e-12;
        best = Some(hit);
        if near {
            return best;
        }
    }
    keep_better(&mut best, search(nurbs, grid, point));
    best
}

fn keep_better(best: &mut Option<Descent>, other: Option<Descent>) {
    if let Some(o) = other
        && best.as_ref().is_none_or(|b| o.distance < b.distance)
    {
        *best = Some(o);
    }
}

/// Search from the closest start points.
fn search(nurbs: &NurbsSurface, grid: &[GridPoint], point: Point3) -> Option<Descent> {
    let mut near = [(f64::INFINITY, 0_usize); 3];
    for (i, (_, p)) in grid.iter().enumerate() {
        let d = (*p - point).length_squared();
        if d < near[2].0 {
            near[2] = (d, i);
            if near[2].0 < near[1].0 {
                near.swap(1, 2);
            }
            if near[1].0 < near[0].0 {
                near.swap(0, 1);
            }
        }
    }
    let mut best = None;
    for (d, i) in near {
        if d.is_finite() {
            keep_better(&mut best, Some(descend(nurbs, point, grid[i].0)));
        }
    }
    best
}

/// Where a descent ended.
struct Descent {
    uv: (f64, f64),
    at: Point3,
    distance: f64,
}

/// Levenberg-Marquardt descent of the distance to `point`, held inside the
/// parameter domain. The distance never increases, so it cannot fail.
fn descend(nurbs: &NurbsSurface, point: Point3, start: (f64, f64)) -> Descent {
    let (u0, u1) = nurbs.domain_u();
    let (v0, v1) = nurbs.domain_v();
    let (mut u, mut v) = (start.0.clamp(u0, u1), start.1.clamp(v0, v1));
    let (mut at, mut su, mut sv) = nurbs.point_and_partials(u, v);
    let mut d2 = (at - point).length_squared();
    let mut damp = 1e-6_f64;
    for _ in 0..40 {
        let r = point - at;
        let (mut a, b, mut c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (mut gu, mut gv) = (su.dot(r), sv.dot(r));
        let scale = a.max(c);
        if scale <= 0.0 || !scale.is_finite() {
            break;
        }
        a = damp * a.max(scale * 1e-12) + a;
        c = damp * c.max(scale * 1e-12) + c;
        // A coordinate pushed out of the domain stays on its border.
        let hold_u = (u <= u0 && gu < 0.0) || (u >= u1 && gu > 0.0);
        let hold_v = (v <= v0 && gv < 0.0) || (v >= v1 && gv > 0.0);
        if hold_u {
            gu = 0.0;
        }
        if hold_v {
            gv = 0.0;
        }
        let b = if hold_u || hold_v { 0.0 } else { b };
        let det = a * c - b * b;
        if det <= 0.0 {
            break;
        }
        let nu = ((c * gu - b * gv) / det + u).clamp(u0, u1);
        let nv = ((a * gv - b * gu) / det + v).clamp(v0, v1);
        let (p, pu, pv) = nurbs.point_and_partials(nu, nv);
        let e2 = (p - point).length_squared();
        let moved = (p - at).length_squared();
        if e2 <= d2 {
            let gain = d2 - e2;
            (u, v, at, su, sv, d2) = (nu, nv, p, pu, pv, e2);
            damp = (damp * 0.1).max(1e-12);
            // Moving less than a part in 10^10 of the start distance, or not
            // gaining, is as close as this needs to be.
            if moved <= 1e-20 * (1.0 + d2) || gain <= 1e-14 * d2 {
                break;
            }
        } else {
            damp = (damp * 10.0).max(1e-3);
            if damp > 1e6 {
                break;
            }
        }
    }
    Descent {
        uv: (u, v),
        at,
        distance: d2.sqrt(),
    }
}

/// Normal of a NURBS surface. Where the surface is collapsed, a pole or a
/// blend that runs out to nothing, the partials carry no direction: read the
/// normal a little further inside.
fn nurbs_normal(nurbs: &NurbsSurface, (u, v): (f64, f64), stretch: f64) -> Option<Vec3> {
    let (u0, u1) = nurbs.domain_u();
    let (v0, v1) = nurbs.domain_v();
    for step in [0.0, 1e-3, 1e-2] {
        let nu = (f64::midpoint(u0, u1) - u) * step + u;
        let nv = (f64::midpoint(v0, v1) - v) * step + v;
        let (_, su, sv) = nurbs.point_and_partials(nu, nv);
        let n = su.cross(sv);
        if n.length() > 1e-4 * stretch {
            return n.normalize().ok();
        }
    }
    None
}

/// Samples per edge used for arc length and closest-point starts.
const EDGE_SAMPLES: usize = 128;

/// One exact edge curve with an arc-length table.
#[derive(Debug, Clone)]
pub struct EdgeCarrier {
    curve: EdgeCurve,
    start: Point3,
    end: Point3,
    params: Vec<f64>,
    points: Vec<Point3>,
    lengths: Vec<f64>,
}

impl EdgeCarrier {
    /// Read an edge and sample it.
    ///
    /// # Errors
    /// Returns an error for an edge or vertex that is not in `topo`.
    pub fn new(topo: &Topology, edge: EdgeId) -> Result<Self, MeshError> {
        let data = topo.edge(edge)?;
        let start = topo.vertex(data.start())?.point();
        let end = topo.vertex(data.end())?.point();
        let (t0, t1) = data
            .strict_domain()
            .unwrap_or_else(|_| data.domain_with_endpoints(start, end));
        let curve = data.curve().clone();
        let n = match &curve {
            EdgeCurve::Line => 1,
            EdgeCurve::NurbsCurve(c) => EDGE_SAMPLES.max(c.control_points().len() * 8),
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => EDGE_SAMPLES,
        };
        let mut params = Vec::with_capacity(n + 1);
        let mut points = Vec::with_capacity(n + 1);
        let mut lengths = Vec::with_capacity(n + 1);
        let mut total = 0.0;
        for i in 0..=n {
            let t = (t1 - t0) * i as f64 / n as f64 + t0;
            let p = curve.evaluate_with_endpoints(t, start, end);
            if let Some(&last) = points.last() {
                total += distance(last, p);
            }
            params.push(t);
            points.push(p);
            lengths.push(total);
        }
        Ok(Self {
            curve,
            start,
            end,
            params,
            points,
            lengths,
        })
    }

    /// Total length of the edge.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.lengths.last().copied().unwrap_or(0.0)
    }

    /// Exact point at arc length `s`, found through the sample table.
    #[must_use]
    pub fn at(&self, s: f64) -> Point3 {
        self.curve
            .evaluate_with_endpoints(self.param_at(s), self.start, self.end)
    }

    /// Curve parameter at arc length `s`.
    fn param_at(&self, s: f64) -> f64 {
        let i = self
            .lengths
            .partition_point(|&l| l < s)
            .clamp(1, self.lengths.len() - 1);
        let (l0, l1) = (self.lengths[i - 1], self.lengths[i]);
        let f = if l1 > l0 {
            ((s - l0) / (l1 - l0)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (self.params[i] - self.params[i - 1]) * f + self.params[i - 1]
    }

    /// Arc length of the closest point to `p`, and its distance.
    #[must_use]
    pub fn locate(&self, p: Point3) -> (f64, f64) {
        let mut best = (f64::INFINITY, 0_usize, 0.0_f64);
        for i in 1..self.points.len() {
            let (a, b) = (self.points[i - 1], self.points[i]);
            let ab = b - a;
            let len2 = ab.dot(ab);
            let f = if len2 > 0.0 {
                ((p - a).dot(ab) / len2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let d = distance(a + ab * f, p);
            if d < best.0 {
                best = (d, i, f);
            }
        }
        let (_, i, f) = best;
        let guess = (self.lengths[i] - self.lengths[i - 1]) * f + self.lengths[i - 1];
        // Golden-section search over the neighbouring samples: the distance
        // to a smooth curve has one minimum there.
        let mut lo = self.lengths[i.saturating_sub(2)];
        let mut hi = self.lengths[(i + 1).min(self.lengths.len() - 1)];
        let ratio = 0.618_033_988_749_894_9_f64;
        let mut m1 = (hi - lo) * -ratio + hi;
        let mut m2 = (hi - lo) * ratio + lo;
        let (mut d1, mut d2) = (distance(self.at(m1), p), distance(self.at(m2), p));
        for _ in 0..48 {
            if d1 <= d2 {
                hi = m2;
                m2 = m1;
                d2 = d1;
                m1 = (hi - lo) * -ratio + hi;
                d1 = distance(self.at(m1), p);
            } else {
                lo = m1;
                m1 = m2;
                d1 = d2;
                m2 = (hi - lo) * ratio + lo;
                d2 = distance(self.at(m2), p);
            }
        }
        [guess, f64::midpoint(lo, hi), 0.0, self.length()]
            .into_iter()
            .map(|s| (s, distance(self.at(s), p)))
            .fold((0.0, f64::INFINITY), |a, b| if b.1 < a.1 { b } else { a })
    }

    /// Curvature samples as `(arc length, point, curvature)`, taken from the
    /// turning of consecutive table chords.
    #[must_use]
    pub fn curvatures(&self) -> Vec<(f64, Point3, f64)> {
        let mut out = Vec::new();
        for i in 1..self.points.len().saturating_sub(1) {
            let a = self.points[i] - self.points[i - 1];
            let b = self.points[i + 1] - self.points[i];
            let (la, lb) = (a.length(), b.length());
            if la > 0.0 && lb > 0.0 {
                let turn = a.cross(b).length().atan2(a.dot(b));
                out.push((self.lengths[i], self.points[i], 2.0 * turn / (la + lb)));
            }
        }
        out
    }

    /// Total turning of the tangent, in radians.
    #[must_use]
    pub fn turning(&self) -> f64 {
        (1..self.points.len().saturating_sub(1))
            .map(|i| {
                let a = self.points[i] - self.points[i - 1];
                let b = self.points[i + 1] - self.points[i];
                a.cross(b).length().atan2(a.dot(b))
            })
            .sum()
    }

    /// Whether the curve ends where it starts.
    #[must_use]
    pub fn is_closed(&self) -> bool {
        distance(self.start, self.end) <= 1e-9 * (1.0 + self.length()) && self.length() > 0.0
    }
}

/// Distance between two points.
#[must_use]
pub fn distance(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;
    use remus_topology::explorer::{solid_edges, solid_faces};

    #[test]
    fn feet_are_on_the_surface_and_normals_point_out() {
        let mut topo = Topology::new();
        let solids = [
            remus_operations::primitives::make_cylinder(&mut topo, 3.0, 10.0).unwrap(),
            remus_operations::primitives::make_cone(&mut topo, 4.0, 1.0, 6.0).unwrap(),
            remus_operations::primitives::make_sphere(&mut topo, 5.0, 16).unwrap(),
            remus_operations::primitives::make_torus(&mut topo, 8.0, 2.0, 16).unwrap(),
        ];
        for solid in solids {
            for face in solid_faces(&topo, solid).unwrap() {
                let carrier = FaceCarrier::new(&topo, face).unwrap();
                // Points just inside and outside a known surface point must
                // both come back to it, along the outward normal.
                let start = carrier.project(Point3::new(1.3, 2.1, 0.7), None).unwrap();
                let n = start.normal.unwrap();
                assert!((n.length() - 1.0).abs() < 1e-12);
                for off in [-0.2, 0.2] {
                    let back = carrier.project(start.point + n * off, None).unwrap();
                    assert!(distance(back.point, start.point) < 1e-9);
                    assert!(back.normal.unwrap().dot(n) > 1.0 - 1e-12);
                }
            }
        }
        // Outward: the side of the cylinder points away from its axis.
        let cylinder = remus_operations::primitives::make_cylinder(&mut topo, 3.0, 10.0).unwrap();
        for face in solid_faces(&topo, cylinder).unwrap() {
            let carrier = FaceCarrier::new(&topo, face).unwrap();
            let foot = carrier.project(Point3::new(2.0, 0.0, 5.0), None).unwrap();
            let inside = Point3::new(0.0, 0.0, 5.0);
            assert!(foot.normal.unwrap().dot(foot.point - inside) > 0.0);
        }
    }

    #[test]
    fn edges_measure_arc_length() {
        let mut topo = Topology::new();
        let solid = remus_operations::primitives::make_cylinder(&mut topo, 3.0, 10.0).unwrap();
        let mut circles = 0;
        for edge in solid_edges(&topo, solid).unwrap() {
            let carrier = EdgeCarrier::new(&topo, edge).unwrap();
            if !carrier.is_closed() {
                continue;
            }
            circles += 1;
            let full = 6.0 * std::f64::consts::PI;
            assert!((carrier.length() - full).abs() < 1e-3 * full);
            assert!((carrier.turning() - std::f64::consts::TAU).abs() < 0.1);
            for (_, _, k) in carrier.curvatures() {
                assert!((k - 1.0 / 3.0).abs() < 1e-3, "{k}");
            }
            let p = carrier.at(carrier.length() * 0.3);
            let (s, d) = carrier.locate(p);
            assert!(d < 1e-9 && (s - carrier.length() * 0.3).abs() < 1e-6);
        }
        assert_eq!(circles, 2);
    }
}
