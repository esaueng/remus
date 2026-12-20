//! Finite ruled patches bounded by parallel circles and straight rulings.
//! A sampled UV polygon can include the opposite side of a periodic wall.

use super::{
    EdgeCurve, FaceSurface, OperationsError, Point3, Tolerance, Topology, Vec3, unsupported,
};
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
