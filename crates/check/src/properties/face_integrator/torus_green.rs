//! Moments of a disk on a ring torus, or a complete ring with that disk removed.
//!
//! Chording a closed section in the two surface angles can give a different
//! vector area than the planar cut. The resulting volume error grows with
//! the distance to the integration reference. Use the projected spline itself.
//! For each density f including its Jacobian, Green's theorem gives
//! ∫∫ f du dv = -∮ (∫_{v0}^v f(u,s) ds) du. The primitive is periodic in u.
//! A control hull test keeps v on a single branch and excludes both windings.
//! The ordinary trimmed reading still decides the region and the work limit.
//! Both that check and the convergence check read about the torus's centre,
//! so the caller's reference never changes which path measures the face.

use std::f64::consts::{PI, TAU};

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;

use super::cylinder_green::{
    EdgeMeasure, EdgeSpan, FittedEdges, GreenReading, finish, knot_pieces, readings_agree,
};
use super::{Accumulator, FaceContribution, IntegrationRule};
use crate::CheckError;
use crate::classify::boundary::paired_torus_seams;

/// Inexpensive shape check shared with the area and reuse dispatch.
pub(super) fn has_oval_trim(topo: &Topology, face: &Face) -> bool {
    let id = match face.inner_wires() {
        [] => face.outer_wire(),
        [hole] => *hole,
        _ => return false,
    };
    let Ok(wire) = topo.wire(id) else {
        return false;
    };
    let [oe] = wire.edges() else { return false };
    topo.edge(oe.edge()).is_ok_and(|e| e.is_closed() &&
        matches!(e.curve(), EdgeCurve::NurbsCurve(c) if c.degree()==3 && c.control_points().len() % 3 == 1))
}

/// A boundary reading about the caller's reference, with the same reading
/// about the torus's centre for the checks that accept it.
pub(super) struct TorusReading {
    pub(super) reading: GreenReading,
    pub(super) central: FaceContribution,
}

pub(super) fn integrate(
    topo: &Topology,
    face: &Face,
    torus: &ToroidalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
) -> Result<Option<TorusReading>, CheckError> {
    if torus.major_radius() <= torus.minor_radius() {
        return Ok(None);
    }
    let outer = topo.wire(face.outer_wire())?;
    let (wire, complement) = match face.inner_wires() {
        [] => (outer, false),
        [hole] if paired_torus_seams(topo, torus, outer)? => (topo.wire(*hole)?, true),
        _ => return Ok(None),
    };
    let [use_] = wire.edges() else {
        return Ok(None);
    };
    let edge = topo.edge(use_.edge())?;
    let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
        return Ok(None);
    };
    let (lo, hi) = curve.domain();
    if !wire.is_closed()
        || edge.start() != edge.end()
        || !matches!(edge.trim(), Some((a, b)) if (a,b)==(lo,hi) || (b,a)==(lo,hi))
    {
        return Ok(None);
    }
    let vertex = topo.vertex(edge.start())?.point();
    let Some((v0, orientation)) = chart(torus, curve, vertex) else {
        return Ok(None);
    };
    // The disk has positive area as an outer wire, negative as a hole.
    // The face's own sense applies only at finish, as on the sampled path.
    let disk = Disk {
        torus,
        reference: rule.reference,
        v0,
        orientation: if complement {
            -orientation
        } else {
            orientation
        },
    };
    let (Some((coarse, coarse_measure)), Some((mut fine, fine_measure))) =
        (disk.read(curve, 1), disk.read(curve, 2))
    else {
        return Ok(None);
    };
    if !(fine.central.area * orientation * disk.orientation > 0.
        && readings_agree(
            &coarse.central,
            &fine.central,
            torus.major_radius() + torus.minor_radius(),
        ))
    {
        return Ok(None);
    }
    let span = EdgeSpan {
        curve: edge.curve(),
        start: vertex,
        end: vertex,
    };
    let mut fitted = FittedEdges::default();
    fitted.add(
        (&coarse.about, coarse_measure),
        (&fine.about, fine_measure),
        span.end_reach(lo, hi, rule.reference),
    );
    if complement {
        let ring = disk.complete_ring();
        fine.about.absorb(&ring.about);
        fine.central.absorb(&ring.central);
    }
    let central = fine.central.finish(sign);
    Ok(finish(fine.about, sign, &fitted).map(|reading| TorusReading { reading, central }))
}

fn wrapped(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

/// Lift the control polygon of a clamped, continuous cubic. Every active
/// span lies in the ball around its first pole containing the other three.
/// Both xy and (ρ-R,z) are nonexpanding projections, so a projected ball
/// missing the origin bounds the angle of every point of that span.
/// This also prevents a spline from making a turn unseen between poles.
#[allow(clippy::float_cmp)] // Knot multiplicity and unit weights are exact, not proximity.
fn chart(torus: &ToroidalSurface, curve: &NurbsCurve, vertex: Point3) -> Option<(f64, f64)> {
    let points = curve.control_points();
    let knots = curve.knots();
    let (a, b) = curve.domain();
    if curve.degree() != 3
        || !(4..=4096).contains(&points.len())
        || knots.len() != points.len() + 4
        || !(b > a && b.is_finite())
        || knots[..4] != [a; 4]
        || knots[points.len()..] != [b; 4]
        || knots.windows(2).any(|w| w[0] > w[1] || !w[0].is_finite())
        || !(points.len() - 1).is_multiple_of(3)
        || knots[4..points.len()].chunks_exact(3).any(|w| w[0] != w[2])
        || knots[1..knots.len() - 1].windows(4).any(|w| w[0] == w[3])
        || points.iter().any(|p| !p.0.iter().all(|x| x.is_finite()))
        || !curve.weights().iter().all(|&w| w == 1.)
        || points[0] != *points.last()?
        || (points[0] - vertex).length() > remus_math::tolerance::Tolerance::new().linear
    {
        return None;
    }
    let angles = |p: Point3| {
        let d = p - torus.center();
        let (x, y, z) = (
            d.dot(torus.x_axis()),
            d.dot(torus.y_axis()),
            d.dot(torus.z_axis()),
        );
        let rho = x.hypot(y);
        let r = rho - torus.major_radius();
        (y.atan2(x), z.atan2(r), rho, r.hypot(z))
    };
    let (u0, v0, _, _) = angles(points[0]);
    let (mut u, mut v) = (u0, v0);
    let (mut low, mut high) = (v0, v0);
    let mut signed = 0.;
    for (i, &p) in points.iter().enumerate() {
        let (longitude, latitude, rho, r) = angles(p);
        let (du, dv) = (wrapped(longitude - u), wrapped(latitude - v));
        signed += (u - u0) * dv - (v - v0) * du;
        u += du;
        v += dv;
        if i + 3 < points.len() && knots[i + 3] < knots[i + 4] {
            let radius = points[i + 1..=i + 3]
                .iter()
                .map(|&q| (q - p).length())
                .fold(0., f64::max);
            if !(radius < rho && radius < r) {
                return None;
            }
            let half_angle = (radius / r).asin();
            low = low.min(v - half_angle);
            high = high.max(v + half_angle);
        }
    }
    ((u - u0).abs() < 1e-8
        && (v - v0).abs() < 1e-8
        && high - low < TAU - 1e-8
        && signed.is_finite()
        && signed != 0.)
        .then_some(((high + low) * 0.5, signed.signum()))
}

/// The same quadrature summed about two points.
#[derive(Default)]
struct Sums {
    /// About the caller's reference.
    about: Accumulator,
    /// About the torus's centre.
    central: Accumulator,
}

struct Disk<'a> {
    torus: &'a ToroidalSurface,
    reference: Point3,
    v0: f64,
    orientation: f64,
}

impl Disk<'_> {
    fn sample(&self, sums: &mut Sums, radial: Vec3, v: f64, weight: f64) {
        let t = self.torus;
        let (s, c) = v.sin_cos();
        let rho = t.major_radius() + t.minor_radius() * c;
        let normal = radial * c + t.z_axis() * s;
        let p = t.center() + radial * rho + t.z_axis() * (t.minor_radius() * s);
        let jacobian = t.minor_radius() * rho;
        for (acc, reference) in [
            (&mut sums.about, self.reference),
            (&mut sums.central, t.center()),
        ] {
            acc.add_normal_sample::<false>(p, normal * jacobian, jacobian, weight, reference);
        }
    }

    /// Each term is trigonometric of degree at most five in either
    /// angle. Eight equally spaced nodes sum every nonconstant mode to zero.
    fn complete_ring(&self) -> Sums {
        let mut sums = Sums::default();
        let step = TAU / 8.;
        for i in 0..8 {
            let (s, c) = (f64::from(i) * step).sin_cos();
            let radial = self.torus.x_axis() * c + self.torus.y_axis() * s;
            for j in 0..8 {
                self.sample(&mut sums, radial, f64::from(j) * step, step * step);
            }
        }
        sums
    }

    fn read(&self, curve: &NurbsCurve, pieces: usize) -> Option<(Sums, EdgeMeasure)> {
        let mut sums = Sums::default();
        let mut measure = EdgeMeasure::default();
        let t = self.torus;
        let (lo, hi) = curve.domain();
        let (big, small) = (t.major_radius(), t.minor_radius());
        let inner = gauss_legendre_points(16);
        let outer = gauss_legendre_points(8);
        for (a, b) in knot_pieces(curve.knots(), lo, hi, pieces) {
            let half = (b - a) * 0.5;
            for gp in outer {
                let param = half.mul_add(gp.x, a + half);
                let p = curve.evaluate(param);
                let dp = curve.derivatives2(param)[1];
                let d = p - t.center();
                let z = d.dot(t.z_axis());
                let xy = d - t.z_axis() * z;
                let rho = xy.length();
                let h = rho - big;
                let radius = h.hypot(z);
                let offset = (radius - small).abs();
                if !(rho > 0. && radius > 0. && offset <= (1e-8 * small).min(1e-7)) {
                    return None;
                }
                let radial = xy * rho.recip();
                let du = dp.dot(t.z_axis().cross(radial)) / rho;
                let dv = (h * dp.dot(t.z_axis()) - z * dp.dot(radial)) / (radius * radius);
                let speed = ((big + small * h / radius) * du).hypot(small * dv);
                let w = gp.w * half;
                measure.add(w, offset, dp.length(), speed);
                let half_v = 0.5 * wrapped(z.atan2(h) - self.v0);
                let line_weight = -self.orientation * w * du * half_v;
                for sp in inner {
                    self.sample(
                        &mut sums,
                        radial,
                        half_v.mul_add(sp.x, self.v0 + half_v),
                        line_weight * sp.w,
                    );
                }
            }
        }
        Some((sums, measure))
    }
}
