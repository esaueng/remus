//! Finite ruled patches bounded by parallel circles and straight rulings.
//! A sampled UV polygon can include the opposite side of a periodic wall.
//!
//! Torus faces bounded by two parallels and two meridians: a rectangle of
//! the carrier's `(u, v)` chart, read from its own circular trims.
//!
//! The rectangle must stay on the regular part of the carrier, where the
//! parallel radius `R + r cos v` is positive. Spindle tori qualify there,
//! for example the foot of a round run past a smaller crease round.
//!
//! On a closed torus the same four trims also bound the rest of the
//! surface, so the wire's winding decides which side is the face. Faces
//! store their wires counterclockwise about the carrier's normal, reversed
//! or not, and the torus normal is `∂u × ∂v`: only a wire running
//! counterclockwise round the rectangle in the `(u, v)` chart is read.
//!
//! On that rectangle the parametrization is regular. A minimum of the
//! squared distance from `p` lies in the interior, on an edge or at a
//! corner. An interior stationary point has `∂u = 0`, which puts `p` in the
//! meridian plane `u = φ` or `u = φ + π`. Its `∂v = 0` puts it on the line
//! from that meridian's centre through `p`. Along a parallel the distance
//! depends on `u` only through `cos(u − φ)`. Along a meridian it depends on
//! `v` only through the angle to that line. The candidates of
//! `TorusRect::project` are therefore finite, closed-form and complete, and
//! the nearest of them is the nearest point of the face.

use super::{
    EdgeCurve, FaceSurface, Foot, OperationsError, Point3, Tolerance, Topology, Vec3, unsupported,
};
use remus_math::surfaces::ToroidalSurface;
use remus_topology::face::Face;
use std::f64::consts::{PI, TAU};

pub(super) struct Band {
    origin: Point3,
    axis: Vec3,
    x: Vec3,
    y: Vec3,
    axial: f64,
    radial: f64,
    lo: f64,
    hi: f64,
    mid: f64,
    half: f64,
    pub(super) rims: Vec<remus_topology::edge::EdgeId>,
}

impl Band {
    pub(super) fn read(topo: &Topology, face: &Face) -> Result<Self, OperationsError> {
        let (origin, axis, x, y, axial, radial, base) = match face.surface() {
            FaceSurface::Cylinder(c) => (
                c.origin(),
                c.axis(),
                c.x_axis(),
                c.y_axis(),
                1.0,
                0.0,
                c.radius(),
            ),
            FaceSurface::Cone(c) => {
                let (sin, cos) = c.half_angle().sin_cos();
                (c.apex(), c.axis(), c.x_axis(), c.y_axis(), sin, cos, 0.0)
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return Err(unsupported()),
        };
        let mut rims = Vec::new();
        let mut rim_ids = Vec::new();
        let mut lines = Vec::new();
        let tol = Tolerance::new();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            if !wire.is_closed() {
                return Err(unsupported());
            }
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let (a, b) = crate::authoritative_edge_domain(edge, "boundary band")?;
                match edge.curve() {
                    EdgeCurve::Circle(c) => {
                        let shift = c.center() - origin;
                        let h = shift.dot(axis);
                        let v = h * axial + (c.radius() - base) * radial;
                        let half = (a - b).abs() / 2.0;
                        let (sine, cosine) = a.midpoint(b).sin_cos();
                        let r = c.u_axis() * cosine + c.v_axis() * sine;
                        let mid = r.dot(y).atan2(r.dot(x));
                        if c.normal().cross(axis).length() > tol.angular
                            || (shift - axis * (v * axial)).length() > tol.linear
                            || (base + v * radial - c.radius()).abs() > tol.linear
                            || (radial != 0.0 && v <= 0.0)
                            || !v.is_finite()
                            || half > PI + tol.angular
                            || edge.is_closed() != ((half - PI).abs() <= tol.angular)
                        {
                            return Err(unsupported());
                        }
                        rims.push((v, mid, half));
                        rim_ids.push(oe.edge());
                    }
                    EdgeCurve::Line => lines.push(oe.edge()),
                    EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => return Err(unsupported()),
                }
            }
        }
        // A setback may divide a cylindrical stripe end between several
        // complete Bézier sides. Preparation verifies their incidence.
        #[cfg(not(target_arch = "wasm32"))]
        if rims.len() > 2 && matches!(face.surface(), FaceSurface::Cylinder(_)) {
            if !face.inner_wires().is_empty() || lines.len() != 2 {
                return Err(unsupported());
            }
            rims = joined_rims(&rims)?;
        }
        // One complete rim can close only at the apex. Two partial
        // rims must describe the same angular interval, including the
        // choice of minor/major arc. On a valid band the two remaining
        // straight edges are rulings (or the two uses of a seam).
        let &(v, mid, half) = rims.first().ok_or_else(unsupported)?;
        let full = (half - PI).abs() <= tol.angular;
        let w = match rims.as_slice() {
            [_] if full && radial > 0.0 => 0.0,
            [_, (w, other, width)]
                if (width - half).abs() <= tol.angular
                    && (full || wrap(mid - other).abs() <= tol.angular) =>
            {
                *w
            }
            _ => return Err(unsupported()),
        };
        if (v - w).abs() <= tol.linear
            || !match lines.as_slice() {
                [] => full,
                [a, b] => (*a == *b) == full,
                _ => false,
            }
        {
            return Err(unsupported());
        }
        Ok(Self {
            origin,
            axis,
            x,
            y,
            axial,
            radial,
            lo: v.min(w),
            hi: v.max(w),
            mid,
            half,
            rims: rim_ids,
        })
    }

    // At every station the radius is nonnegative, so the nearest
    // azimuth is the same across the band. Minimize on that generator.
    pub(super) fn project(&self, p: Point3) -> (f64, f64, bool) {
        let r = p - self.origin;
        let (x, y) = (r.dot(self.x), r.dot(self.y));
        let angle = y.atan2(x);
        let u = if self.half >= PI - Tolerance::new().angular {
            angle
        } else {
            self.mid + wrap(angle - self.mid).clamp(-self.half, self.half)
        };
        let (sin, cos) = u.sin_cos();
        let v = r.dot(self.axis) * self.axial + (x * cos + y * sin) * self.radial;
        let on_axis = x.hypot(y) <= 32.0 * f64::EPSILON * r.length();
        (u, v.clamp(self.lo, self.hi), on_axis)
    }
}

/// The angles from `lo` over `width` (at most a full turn) counterclockwise.
#[derive(Clone, Copy, Debug)]
struct Arc {
    lo: f64,
    width: f64,
}

impl Arc {
    /// The arc between `a` and `b` that holds `inside`.
    fn between(a: f64, b: f64, inside: f64) -> Self {
        let width = (b - a).rem_euclid(TAU);
        let arc = Self { lo: a, width };
        if arc.contains(inside) {
            arc
        } else {
            Self {
                lo: b,
                width: TAU - width,
            }
        }
    }

    fn contains(self, angle: f64) -> bool {
        (angle - self.lo).rem_euclid(TAU) <= self.width
    }

    fn ends(self) -> [f64; 2] {
        [self.lo, self.lo + self.width]
    }
}

/// One circular trim of the face in the torus chart.
struct Trim {
    /// The fixed coordinate: `v` of a parallel, `u` of a meridian.
    level: f64,
    /// The radius the free coordinate turns at, to read angles as lengths.
    radius: f64,
    /// The free coordinate at the middle of the trim and its half extent.
    mid: f64,
    half: f64,
    closed: bool,
    edge: remus_topology::edge::EdgeId,
    /// Whether the wire runs the trim towards its free coordinate's
    /// increase.
    rising: bool,
}

impl Trim {
    /// Whether the trim's two ends are the two ends of `arc`, each within
    /// the linear tolerance along the trim, and its middle lies inside.
    fn spans(&self, arc: Arc) -> bool {
        let tol = Tolerance::new().linear;
        if self.closed {
            return arc.width >= TAU;
        }
        let [a, b] = arc.ends();
        let (s, e) = (self.mid - self.half, self.mid + self.half);
        let off = |x: f64, y: f64| wrap(x - y).abs() * self.radius;
        arc.contains(self.mid)
            && arc.width < TAU
            && ((off(s, a) <= tol && off(e, b) <= tol) || (off(s, b) <= tol && off(e, a) <= tol))
    }
}

/// A regular `(u, v)` rectangle of a torus face: see the module header.
#[derive(Debug)]
pub(super) struct TorusRect {
    u: Arc,
    v: Arc,
}

impl TorusRect {
    /// Reads the rectangle a torus face's trims bound, or refuses it as
    /// unsupported: inner wires, edges other than circles, circles that are
    /// neither a parallel nor a meridian of the carrier within the linear
    /// tolerance, trims whose ends do not meet, or a rectangle that reaches
    /// the axis.
    pub(super) fn read(
        topo: &Topology,
        face: &Face,
        t: &ToroidalSurface,
    ) -> Result<Self, OperationsError> {
        let tol = Tolerance::new();
        let (big, small) = (t.major_radius(), t.minor_radius());
        let (x, y, z) = (t.x_axis(), t.y_axis(), t.z_axis());
        let wire = topo.wire(face.outer_wire())?;
        if !face.inner_wires().is_empty() || !wire.is_closed() || wire.edges().len() != 4 {
            return Err(unsupported());
        }
        let mut parallels = Vec::new();
        let mut meridians = Vec::new();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let EdgeCurve::Circle(c) = edge.curve() else {
                return Err(unsupported());
            };
            let (a, b) = crate::authoritative_edge_domain(edge, "torus rectangle")?;
            let half = (a - b).abs() / 2.0;
            let (sin, cos) = a.midpoint(b).sin_cos();
            let dir = c.u_axis() * cos + c.v_axis() * sin;
            // The way the wire runs at the middle of the trim: the circle's
            // own tangent, turned by a descending trim and a reversed use.
            let forward = (b > a) == oe.is_forward();
            let tangent = c.v_axis() * cos - c.u_axis() * sin;
            let travel = if forward { tangent } else { -tangent };
            let closed = edge.is_closed();
            if half > PI + tol.angular || closed != ((half - PI).abs() <= tol.angular) {
                return Err(unsupported());
            }
            let shift = c.center() - t.center();
            let h = shift.dot(z);
            if c.normal().cross(z).length() <= tol.angular {
                // A parallel: centred on the axis, at a level of the tube.
                let level = h.atan2(c.radius() - big);
                if (shift - z * h).length() > tol.linear
                    || ((c.radius() - big).hypot(h) - small).abs() > tol.linear
                {
                    return Err(unsupported());
                }
                parallels.push(Trim {
                    level,
                    radius: c.radius(),
                    mid: dir.dot(y).atan2(dir.dot(x)),
                    half,
                    closed,
                    edge: oe.edge(),
                    rising: rising(travel, z.cross(dir))?,
                });
            } else if c.normal().dot(z).abs() <= tol.angular {
                // A meridian: its plane holds the axis and its centre is
                // the spine point on the side of that plane it stands.
                let side = z.cross(c.normal()).normalize()?;
                let along = shift.dot(side);
                let e = if along > 0.0 { side } else { -side };
                if along.abs() <= tol.linear
                    || (shift - e * big).length() > tol.linear
                    || (c.radius() - small).abs() > tol.linear
                {
                    return Err(unsupported());
                }
                meridians.push(Trim {
                    level: e.dot(y).atan2(e.dot(x)),
                    radius: small,
                    mid: dir.dot(z).atan2(dir.dot(e)),
                    half,
                    closed,
                    edge: oe.edge(),
                    rising: rising(travel, e.cross(z).cross(dir))?,
                });
            } else {
                return Err(unsupported());
            }
        }
        let ([p, q], [m, n]) = (parallels.as_slice(), meridians.as_slice()) else {
            return Err(unsupported());
        };
        if p.edge == q.edge || wrap(p.level - q.level).abs() * small <= tol.linear {
            return Err(unsupported());
        }
        // One seam used both ways closes the rectangle round the axis.
        let u = if m.edge == n.edge {
            Arc {
                lo: m.level,
                width: TAU,
            }
        } else {
            let gap = wrap(m.level - n.level).abs() * p.radius.min(q.radius);
            if gap <= tol.linear {
                return Err(unsupported());
            }
            Arc::between(m.level, n.level, p.mid)
        };
        let v = Arc::between(p.level, q.level, m.mid);
        if ![p, q].iter().all(|trim| trim.spans(u)) || ![m, n].iter().all(|trim| trim.spans(v)) {
            return Err(unsupported());
        }
        // The least parallel radius over the rectangle, to stay clear of
        // the axis (a spindle's apices, a horn's pinch).
        let lowest = if v.contains(PI) {
            -1.0
        } else {
            v.ends().into_iter().map(f64::cos).fold(1.0, f64::min)
        };
        if small.mul_add(lowest, big) <= tol.linear {
            return Err(unsupported());
        }
        // The same four trims also bound the rest of the torus, a punctured
        // torus with the same edges. The wire's winding tells the two apart.
        // A face stores its wires the way its carrier turns, reversed or
        // not: its material lies to their left seen down the carrier's
        // normal, which is `∂u × ∂v`. So round the rectangle the wire runs
        // counterclockwise in the `(u, v)` chart: the parallel at `v.lo`
        // rises in `u`, the meridian at `u.lo` falls in `v`, and the other
        // two the other way. The seam's two uses cancel and say nothing.
        let at_lo = |level: f64, arc: Arc| {
            let [lo, hi] = arc.ends();
            wrap(level - lo).abs() < wrap(level - hi).abs()
        };
        let parallels = [p, q].iter().all(|t| t.rising == at_lo(t.level, v));
        let meridians = m.edge == n.edge || [m, n].iter().all(|t| t.rising != at_lo(t.level, u));
        if !parallels || !meridians {
            return Err(unsupported());
        }
        Ok(Self { u, v })
    }

    /// The nearest point of the rectangle, its `(u, v)` and its kind.
    pub(super) fn project(&self, t: &ToroidalSurface, p: Point3) -> (Point3, f64, f64, Foot) {
        let r = p - t.center();
        let (x, y, z) = (r.dot(t.x_axis()), r.dot(t.y_axis()), r.dot(t.z_axis()));
        let (big, small) = (t.major_radius(), t.minor_radius());
        let rho = x.hypot(y);
        let phi = y.atan2(x);
        let mut candidates: Vec<(f64, f64)> = Vec::with_capacity(20);
        // The meridian at `u` meets the line from its centre through `p`
        // at the tube angle `atan2(z, ρ cos(u − φ) − R)` and opposite it.
        let along = |u: f64, radial: f64, candidates: &mut Vec<(f64, f64)>| {
            let beta = z.atan2(radial - big);
            for v in [beta, beta + PI] {
                if self.v.contains(v) {
                    candidates.push((u, v));
                }
            }
        };
        for u in self.u.ends() {
            for v in self.v.ends() {
                candidates.push((u, v));
            }
            along(u, rho * (u - phi).cos(), &mut candidates);
        }
        for (u, radial) in [(phi, rho), (phi + PI, -rho)] {
            if self.u.contains(u) {
                for v in self.v.ends() {
                    candidates.push((u, v));
                }
                along(u, radial, &mut candidates);
            }
        }
        let scale =
            p.0.into_iter()
                .chain(t.center().0)
                .map(f64::abs)
                .fold(1.0, f64::max)
                + big
                + small;
        let rounding = 64.0 * f64::EPSILON * scale;
        let feet: Vec<(Point3, f64, f64, f64)> = candidates
            .into_iter()
            .map(|(u, v)| {
                let q = t.evaluate(u, v);
                let d: Vec3 = q - p;
                (q, d.x().hypot(d.y()).hypot(d.z()), u, v)
            })
            .collect();
        let best = feet
            .iter()
            .copied()
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap_or_else(|| (t.center(), f64::INFINITY, 0.0, 0.0));
        let uncertainty = 32.0 * f64::EPSILON * scale;
        let near: Vec<_> = feet.iter().filter(|f| f.1 <= best.1 + rounding).collect();
        let tied = near.iter().any(|f| (f.0 - best.0).length() > rounding);
        // On the axis every foot of one parallel has the same principal
        // curvatures; feet on different parallels need not.
        let levels = near
            .iter()
            .any(|f| wrap(f.3 - best.3).abs() * small > rounding);
        // The corners are always candidates; a distance lost to overflow
        // is no answer.
        let kind = if !best.1.is_finite() {
            Foot::Ambiguous
        } else if rho <= uncertainty {
            if levels {
                Foot::Ambiguous
            } else {
                Foot::MultipleNormals
            }
        } else if tied || (self.u.contains(phi) && (rho - big).hypot(z) <= uncertainty) {
            Foot::Ambiguous
        } else {
            Foot::Regular
        };
        (best.0, best.2, best.3, kind)
    }
}

/// Whether `travel` runs along `towards` or against it. Both lie along one
/// circle's tangent, so their cosine is near ±1; anything less decided is
/// refused.
fn rising(travel: Vec3, towards: Vec3) -> Result<bool, OperationsError> {
    let cosine = travel.dot(towards) / (travel.length() * towards.length());
    if cosine.abs() >= 0.5 {
        Ok(cosine > 0.0)
    } else {
        Err(unsupported())
    }
}

fn wrap(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

// Join only consecutive, disjoint pieces of a minor arc. Unwrap about
// the first arc centre at each level, so the cut at ±π is immaterial.
#[cfg(not(target_arch = "wasm32"))]
fn joined_rims(rims: &[(f64, f64, f64)]) -> Result<Vec<(f64, f64, f64)>, OperationsError> {
    use remus_math::compact_sort::CompactSort;
    let tol = Tolerance::new();
    let mut joined: Vec<(f64, f64, f64)> = Vec::new();
    let mut count = 0;
    for &(level, centre, _) in rims {
        if joined
            .iter()
            .any(|&(v, _, _)| (level - v).abs() <= tol.linear)
        {
            continue;
        }
        let mut pieces = Vec::new();
        for &(v, m, h) in rims {
            if (v - level).abs() <= tol.linear {
                let mid = wrap(m - centre);
                pieces.push((mid - h, mid + h));
            }
        }
        count += pieces.len();
        pieces.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        let lo = pieces[0].0;
        let hi = pieces[pieces.len() - 1].1;
        if hi - lo >= PI
            || pieces
                .windows(2)
                .any(|pair| (pair[0].1 - pair[1].0).abs() > tol.angular)
        {
            return Err(unsupported());
        }
        joined.push((level, centre + lo.midpoint(hi), (hi - lo) * 0.5));
    }
    if count != rims.len() || joined.len() != 2 {
        return Err(unsupported());
    }
    Ok(joined)
}

#[cfg(all(test, not(target_arch = "wasm32")))]
#[test]
fn split_rim_must_cover_a_single_arc_across_the_seam() {
    let mut arcs = [(0., PI - 0.25, 0.25), (0., -PI + 0.25, 0.25), (1., PI, 0.5)];
    assert!(joined_rims(&arcs).is_ok_and(|r| r.len() == 2 && (r[0].2 - 0.5).abs() < 1e-14));
    for shift in [-1e-6, 1e-6] {
        arcs[1].1 = -PI + 0.25 + shift;
        assert!(joined_rims(&arcs).is_err());
    }
}

#[cfg(test)]
mod torus_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn arcs_hold_their_inside_across_the_cut() {
        let arc = Arc::between(3.0, -3.0, PI);
        assert!((arc.width - (TAU - 6.0)).abs() < 1e-15);
        assert!(arc.contains(PI) && arc.contains(-PI) && !arc.contains(0.0));
        let arc = Arc::between(3.0, -3.0, 0.0);
        assert!((arc.width - 6.0).abs() < 1e-15);
        assert!(arc.contains(0.0) && !arc.contains(PI));
    }

    /// The least distance over a dense grid of the rectangle, and how far
    /// the true least distance can lie below it: half a cell along each
    /// parameter, at the largest speed `R + r` along `u` and `r` along `v`.
    fn grid(t: &ToroidalSurface, rect: &TorusRect, p: Point3) -> (f64, f64) {
        let n = 800;
        let (du, dv) = (rect.u.width / n as f64, rect.v.width / n as f64);
        let mut least = f64::INFINITY;
        for i in 0..=n {
            for j in 0..=n {
                let q = t.evaluate(rect.u.lo + du * i as f64, rect.v.lo + dv * j as f64);
                least = least.min((q - p).length());
            }
        }
        let (big, small) = (t.major_radius(), t.minor_radius());
        (least, 0.5 * ((big + small) * du + small * dv) + 1e-12)
    }

    #[test]
    fn projection_agrees_with_a_dense_grid() {
        let arc = |lo: f64, width: f64| Arc { lo, width };
        let origin = Point3::new(1.5, -2.0, 0.5);
        let cases = [
            // The crease foot: a spindle's outer sheet, a quarter turn.
            (0.2, 2.0, arc(PI, PI / 2.0), arc(0.0, PI / 2.0)),
            (2e-6, 2.0, arc(PI, PI / 2.0), arc(-PI / 2.0, PI / 2.0)),
            // A ring torus across the u cut and round its inner equator.
            (5.0, 2.0, arc(3.0, 0.5), arc(-2.5, 4.0)),
            // A full turn round the axis.
            (0.7, 1.0, arc(0.3, TAU), arc(-1.0, 1.6)),
        ];
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for (big, small, u, v) in cases {
            let t = ToroidalSurface::new(origin, big, small).unwrap();
            let rect = TorusRect { u, v };
            for _ in 0..40 {
                let reach = 1.5 * (big + small);
                let p = origin
                    + Vec3::new(
                        reach * (2.0 * next() - 1.0),
                        reach * (2.0 * next() - 1.0),
                        1.5 * small * (2.0 * next() - 1.0),
                    );
                let (q, fu, fv, kind) = rect.project(&t, p);
                assert!(matches!(kind, Foot::Regular), "{p:?}");
                assert!(rect.u.contains(fu) && rect.v.contains(fv));
                assert!((t.evaluate(fu, fv) - q).length() < 1e-14);
                let (least, slack) = grid(&t, &rect, p);
                let d = (q - p).length();
                assert!(d <= least + 1e-12, "{big} {p:?}: {d} above {least}");
                assert!(d >= least - slack, "{big} {p:?}: {d} below {least}");
            }
        }
    }

    #[test]
    fn equal_feet_and_the_axis_are_not_resolved() {
        let t = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0, 2.0).unwrap();
        let rect = TorusRect {
            u: Arc {
                lo: -0.3,
                width: 0.6,
            },
            v: Arc {
                lo: -0.5,
                width: 1.0,
            },
        };
        // Opposite the rectangle, its two meridians are equally near.
        let (_, _, _, kind) = rect.project(&t, Point3::new(-8.0, 0.0, 0.0));
        assert!(matches!(kind, Foot::Ambiguous));
        let (_, _, _, kind) = rect.project(&t, Point3::new(0.0, 0.0, 1.0));
        assert!(matches!(kind, Foot::MultipleNormals));
        // On the spine every tube angle is equally near.
        let (_, _, _, kind) = rect.project(&t, Point3::new(5.0, 0.0, 0.0));
        assert!(matches!(kind, Foot::Ambiguous));
        let (q, _, _, kind) = rect.project(&t, Point3::new(7.5, 0.1, 0.2));
        assert!(matches!(kind, Foot::Regular));
        assert!((q - Point3::new(7.5, 0.1, 0.2)).length() < 1.0);
    }

    /// On the axis the feet along one parallel share their curvatures, but
    /// feet on two parallels need not: that tie is left unresolved.
    #[test]
    fn feet_on_two_parallels_from_the_axis_are_not_resolved() {
        let t = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0, 2.0).unwrap();
        let rect = TorusRect {
            u: Arc {
                lo: -0.3,
                width: 0.6,
            },
            v: Arc {
                lo: 0.0,
                width: PI / 2.0,
            },
        };
        // `v = 0` and `v = π/2` both lie √74 away, curved 1/7 and 0 round
        // the axis.
        let p = Point3::new(0.0, 0.0, -5.0);
        let (q, _, _, kind) = rect.project(&t, p);
        assert!(((q - p).length() - 74f64.sqrt()).abs() < 1e-12);
        assert!(matches!(kind, Foot::Ambiguous));
        // Off the tie one parallel is nearer, and its feet share their
        // curvatures.
        for z in [-5.5, -4.5] {
            let (_, _, _, kind) = rect.project(&t, Point3::new(0.0, 0.0, z));
            assert!(matches!(kind, Foot::MultipleNormals), "{z}");
        }
    }
}
