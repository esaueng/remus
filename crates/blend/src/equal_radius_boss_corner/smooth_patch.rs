//! A smooth carrier for the equal-radius boss corner.
//!
//! The corner's true surface is the pipe of the ball radius about the
//! ball-centre spine, and that spine is where the offsets of two
//! perpendicular cylinders whose axes do not meet cross: a quartic of
//! genus one, with no rational parametrisation. No NURBS patch is exact,
//! so the corner is approximated, and the approximation is disclosed with
//! its measured error.
//!
//! Every exact section is a rational quadratic arc: boss contact, apex
//! (weighted by the cosine of the half angle) and round contact. The patch
//! keeps that arc in U and runs a cubic Hermite interpolant of the
//! section's homogeneous control net in V, through the closed-form net and
//! its derivative at each station. Neighbouring pieces share a station's
//! net and derivative (double interior knots), so the patch is C1 across
//! stations, hence G1; it holds the exact section at every station, the
//! seam cylinder's latitude at `v = 0` and the shoulder torus's meridian at
//! `v = 1`, with the exact derivative there, so it meets both bands G1 to
//! the derivative's rounding. Its two contact rows (weight one) are cubic
//! curves; the contact edges are those very curves.
//!
//! Stations are placed adaptively: a span is halved until the patch over
//! it lies within half the target of the exact sections, measured on a
//! sample grid against the closed form (each sample's distance from the
//! exact section circle at its own `v`, which bounds its distance from the
//! true surface, and each contact's distance from the exact contact). The
//! assembled patch is then measured once more on a finer grid; that value
//! is the reported deviation.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;

use crate::BlendError;
use crate::section::CircSection;
use crate::walker::section_arc;

/// Spans the fit starts from (before any required station).
const INITIAL_SPANS: usize = 8;
/// A span is accepted when its sampled deviation is at most this share of
/// the target, leaving room for the sample grid's own gaps.
const ACCEPT_SHARE: f64 = 0.5;
/// `v` samples inside each span while fitting, and `u` samples per section.
const FIT_SAMPLES: usize = 8;
/// `v` samples inside each span for the reported deviation.
const REPORT_SAMPLES: usize = 32;
/// `u` samples across each section.
const U_SAMPLES: usize = 16;
/// Finite-difference step of the net's derivative, in `t`.
const STEP: f64 = 1e-3;
/// Required stations closer than this to a uniform one replace it.
const MERGE: f64 = 1e-3;

/// Homogeneous point `(w x, w y, w z, w)`.
type Homogeneous = [f64; 4];
/// A section's homogeneous control net: boss contact, apex, round contact.
type Net = [Homogeneous; 3];

/// The fitted corner carrier.
pub(super) struct SmoothPatch {
    /// Degree (2, 3) carrier; `v` is the corner station `t`.
    pub surface: NurbsSurface,
    /// Station parameters, increasing, from 0 to 1.
    pub stations: Vec<f64>,
    /// Largest measured distance of the patch from the exact sections.
    pub deviation: f64,
    /// Largest measured distance of a contact row from the exact contact.
    pub contact_deviation: f64,
    /// The deviation the fit was held to.
    pub target: f64,
}

impl SmoothPatch {
    /// The contact curve along `u = 0` (the boss) or `u = 1` (the round):
    /// the carrier's own boundary row.
    pub fn contact(&self, boss: bool) -> Result<NurbsCurve, BlendError> {
        let row = if boss { 0 } else { 2 };
        Ok(NurbsCurve::new(
            3,
            self.surface.knots_v().to_vec(),
            self.surface.control_points()[row].clone(),
            self.surface.weights()[row].clone(),
        )?)
    }
}

#[derive(Clone, Copy)]
struct Station {
    t: f64,
    net: Net,
    slope: Net,
}

fn homogeneous(point: Point3, weight: f64) -> Homogeneous {
    [
        point.x() * weight,
        point.y() * weight,
        point.z() * weight,
        weight,
    ]
}

fn net_of(section: &CircSection) -> Net {
    let (start, apex, end, weight) = section_arc(section);
    [
        homogeneous(start, 1.0),
        homogeneous(apex, weight),
        homogeneous(end, 1.0),
    ]
}

fn combine(terms: &[(f64, &Net)]) -> Net {
    let mut out = [[0.0; 4]; 3];
    for (scale, net) in terms {
        for (row, source) in out.iter_mut().zip(net.iter()) {
            for (value, s) in row.iter_mut().zip(source) {
                *value = scale.mul_add(*s, *value);
            }
        }
    }
    out
}

fn station<F>(section: &F, t: f64) -> Result<Station, BlendError>
where
    F: Fn(f64) -> Result<CircSection, BlendError>,
{
    let at = |t: f64| section(t).map(|s| net_of(&s));
    let net = at(t)?;
    let h = STEP;
    // Fourth-order differences: central inside, one-sided at the ends, so
    // the closed form is never read outside the corner.
    let slope = if t - 2.0 * h >= 0.0 && t + 2.0 * h <= 1.0 {
        let (a, b, c, d) = (at(t - 2.0 * h)?, at(t - h)?, at(t + h)?, at(t + 2.0 * h)?);
        combine(&[(1.0, &a), (-8.0, &b), (8.0, &c), (-1.0, &d)])
    } else {
        let sign: f64 = if t - 2.0 * h < 0.0 { 1.0 } else { -1.0 };
        let f: Vec<Net> = (1..=4)
            .map(|k| at(sign.mul_add(h * f64::from(k), t)))
            .collect::<Result<_, _>>()?;
        combine(&[
            (-25.0 * sign, &net),
            (48.0 * sign, &f[0]),
            (-36.0 * sign, &f[1]),
            (16.0 * sign, &f[2]),
            (-3.0 * sign, &f[3]),
        ])
    };
    let slope = combine(&[(1.0 / (12.0 * h), &slope)]);
    Ok(Station { t, net, slope })
}

/// The span's cubic Bezier control nets (homogeneous).
fn bezier(a: &Station, b: &Station) -> [Net; 4] {
    let third = (b.t - a.t) / 3.0;
    [
        a.net,
        combine(&[(1.0, &a.net), (third, &a.slope)]),
        combine(&[(1.0, &b.net), (-third, &b.slope)]),
        b.net,
    ]
}

/// The point at `(u, s)` of a span's Bezier nets, `s` in `[0, 1]`.
fn evaluate(nets: &[Net; 4], u: f64, s: f64) -> Point3 {
    let r = 1.0 - s;
    let bv = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let q = 1.0 - u;
    let bu = [q * q, 2.0 * q * u, u * u];
    let mut sum = [0.0; 4];
    for (i, net) in nets.iter().enumerate() {
        for (k, row) in net.iter().enumerate() {
            let basis = bv[i] * bu[k];
            for (value, h) in sum.iter_mut().zip(row) {
                *value = basis.mul_add(*h, *value);
            }
        }
    }
    Point3::new(sum[0] / sum[3], sum[1] / sum[3], sum[2] / sum[3])
}

/// Distance of `point` from the exact section's circle.
fn off_circle(section: &CircSection, point: Point3) -> Result<f64, BlendError> {
    let axis = (section.p1 - section.center)
        .cross(section.p2 - section.center)
        .normalize()?;
    let d = point - section.center;
    let height = d.dot(axis);
    let planar = (d - axis * height).length();
    Ok((planar - section.radius).hypot(height))
}

/// Largest deviation of the surface `at(u, v)` over `[t0, t1]` from the
/// exact sections (whole patch) and contacts (rows), at `samples` interior
/// stations.
#[allow(clippy::cast_precision_loss)]
fn measure<F, S>(
    section: &F,
    at: S,
    (t0, t1): (f64, f64),
    samples: usize,
) -> Result<(f64, f64), BlendError>
where
    F: Fn(f64) -> Result<CircSection, BlendError>,
    S: Fn(f64, f64) -> Point3,
{
    let (mut surface, mut contact) = (0.0f64, 0.0f64);
    for j in 1..samples {
        let v = (t1 - t0).mul_add(j as f64 / samples as f64, t0);
        let exact = section(v)?;
        for i in 0..=U_SAMPLES {
            let u = i as f64 / U_SAMPLES as f64;
            surface = surface.max(off_circle(&exact, at(u, v))?);
        }
        contact = contact
            .max((at(0.0, v) - exact.p1).length())
            .max((at(1.0, v) - exact.p2).length());
    }
    Ok((surface.max(contact), contact))
}

/// Fits the corner carrier through the closed-form `section`, with a
/// station at each of `required` (strictly inside the corner), to within
/// `target` of the exact sections, in at most `max_spans` spans.
///
/// # Errors
/// A section the closed form refuses, a net whose weight is not positive,
/// or a target the span budget cannot reach.
#[allow(clippy::cast_precision_loss)]
pub(super) fn fit<F>(
    section: F,
    required: &[f64],
    target: f64,
    max_spans: usize,
) -> Result<SmoothPatch, BlendError>
where
    F: Fn(f64) -> Result<CircSection, BlendError>,
{
    let invalid = |reason: &str| BlendError::InvalidInput {
        reason: reason.into(),
    };
    if !target.is_finite() || target <= 0.0 {
        return Err(invalid("boss corner patch target must be positive"));
    }
    let mut breaks: Vec<f64> = required
        .iter()
        .copied()
        .filter(|t| *t > 0.0 && *t < 1.0)
        .collect();
    for k in 0..=INITIAL_SPANS {
        let t = k as f64 / INITIAL_SPANS as f64;
        let interior = k > 0 && k < INITIAL_SPANS;
        if !interior || breaks.iter().all(|b| (b - t).abs() >= MERGE) {
            breaks.push(t);
        }
    }
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    let mut pending: Vec<Station> = breaks
        .iter()
        .map(|&t| station(&section, t))
        .collect::<Result<_, _>>()?;
    pending.reverse();
    // Accepted stations, increasing; the pending stack's top is the next
    // span's far end.
    let mut accepted = vec![pending.pop().ok_or_else(|| invalid("no stations"))?];
    while let Some(next) = pending.pop() {
        let here = accepted[accepted.len() - 1];
        let nets = bezier(&here, &next);
        let positive = nets.iter().flatten().all(|row| row[3] > 0.0);
        let error = if positive {
            let span = next.t - here.t;
            measure(
                &section,
                |u, v| evaluate(&nets, u, (v - here.t) / span),
                (here.t, next.t),
                FIT_SAMPLES,
            )?
            .0
        } else {
            f64::INFINITY
        };
        if error <= target * ACCEPT_SHARE {
            accepted.push(next);
            continue;
        }
        let middle = f64::midpoint(here.t, next.t);
        if accepted.len() + pending.len() + 1 > max_spans || middle <= here.t || middle >= next.t {
            return Err(invalid(
                "boss corner patch cannot reach its deviation target",
            ));
        }
        pending.push(next);
        pending.push(station(&section, middle)?);
    }
    let surface = assemble(&accepted)?;
    let stations: Vec<f64> = accepted.iter().map(|s| s.t).collect();
    let (mut deviation, mut contact_deviation) = (0.0f64, 0.0f64);
    for pair in stations.windows(2) {
        let (whole, contact) = measure(
            &section,
            |u, v| surface.evaluate(u, v),
            (pair[0], pair[1]),
            REPORT_SAMPLES,
        )?;
        deviation = deviation.max(whole);
        contact_deviation = contact_deviation.max(contact);
    }
    if deviation > target {
        return Err(invalid("boss corner patch exceeds its deviation target"));
    }
    Ok(SmoothPatch {
        surface,
        stations,
        deviation,
        contact_deviation,
        target,
    })
}

/// The C1 B-spline through the stations' Hermite pieces: knots doubled at
/// interior stations, a piece's inner Bezier points as control points.
fn assemble(stations: &[Station]) -> Result<NurbsSurface, BlendError> {
    let spans = stations.len() - 1;
    let mut knots = vec![stations[0].t; 4];
    for s in &stations[1..spans] {
        knots.extend([s.t, s.t]);
    }
    knots.extend([stations[spans].t; 4]);
    let mut columns: Vec<Net> = vec![stations[0].net];
    for pair in stations.windows(2) {
        let nets = bezier(&pair[0], &pair[1]);
        columns.push(nets[1]);
        columns.push(nets[2]);
    }
    columns.push(stations[spans].net);
    let mut points: Vec<Vec<Point3>> = (0..3).map(|_| Vec::with_capacity(columns.len())).collect();
    let mut weights: Vec<Vec<f64>> = (0..3).map(|_| Vec::with_capacity(columns.len())).collect();
    for column in &columns {
        for (row, h) in column.iter().enumerate() {
            let w = h[3];
            points[row].push(Point3::new(h[0] / w, h[1] / w, h[2] / w));
            weights[row].push(w);
        }
    }
    Ok(NurbsSurface::new(
        2,
        3,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots,
        points,
        weights,
    )?)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::cast_precision_loss)]

    use super::super::{CornerFrame, section_at};
    use super::*;
    use remus_math::frame::Frame3;
    use remus_math::vec::Vec3;

    /// (boss radius, ball radius, frame origin): the issue's R12 boss under
    /// R1 rounds, the Gentle-Gecko R6 / R4, and a tiny and a huge corner.
    const CASES: [(f64, f64, [f64; 3]); 5] = [
        (12.0, 1.0, [0.0, 0.0, 23.0]),
        (6.0, 4.0, [3.0, -7.0, 2.0]),
        (3.0, 0.4, [0.0, 0.0, 0.0]),
        (0.006, 0.005, [0.01, 0.0, 0.02]),
        (6000.0, 5000.0, [0.0, 0.0, 0.0]),
    ];

    fn frame(origin: [f64; 3]) -> CornerFrame {
        Frame3::from_normal(
            Point3::new(origin[0], origin[1], origin[2]),
            Vec3::new(1.0, 2.0, 3.0),
        )
        .unwrap()
        .into()
    }

    fn target(boss: f64, radius: f64, origin: [f64; 3]) -> f64 {
        let reach = origin.iter().fold(0.0f64, |m, c| m.max(c.abs())) + 2.0 * boss + 4.0 * radius;
        1e-7f64.max(reach * 1e-11)
    }

    fn fitted(boss: f64, radius: f64, origin: [f64; 3], required: &[f64]) -> SmoothPatch {
        let frame = frame(origin);
        fit(
            |t| Ok(section_at(frame, boss, radius, t)),
            required,
            target(boss, radius, origin),
            1024,
        )
        .unwrap()
    }

    /// Distance of `point` from the true rolling-ball surface: the pipe of
    /// the ball radius about the spine, its foot found by golden section on
    /// the spine around `v`.
    fn off_pipe(frame: CornerFrame, boss: f64, radius: f64, point: Point3, v: f64) -> f64 {
        let spine = |t: f64| section_at(frame, boss, radius, t).center;
        let distance = |t: f64| (point - spine(t)).length();
        let (mut a, mut b) = ((v - 0.05).max(0.0), (v + 0.05).min(1.0));
        let phi = 0.5 * (5.0f64.sqrt() - 1.0);
        for _ in 0..200 {
            let c = b - phi * (b - a);
            let d = a + phi * (b - a);
            if distance(c) < distance(d) {
                b = d;
            } else {
                a = c;
            }
        }
        (distance(0.5 * (a + b)) - radius).abs()
    }

    /// The patch lies within its target of the true rolling-ball surface
    /// (measured independently against the pipe about the spine, on a grid
    /// four times finer than the fit's), the reported deviation bounds that,
    /// and the contacts stay on the boss and on the round.
    #[test]
    fn smooth_patch_stays_on_the_rolling_ball_surface() {
        for (boss, radius, origin) in CASES {
            let frame = frame(origin);
            let patch = fitted(boss, radius, origin, &[]);
            let goal = target(boss, radius, origin);
            assert!(
                patch.deviation <= goal,
                "R{boss}/r{radius}: {}",
                patch.deviation
            );
            // Never more stations than the ruled patch's 514.
            assert!(
                patch.stations.len() < 514,
                "R{boss}/r{radius}: {} stations",
                patch.stations.len()
            );
            let local = |p: Point3| {
                let d = p - frame.origin;
                Vec3::new(d.dot(frame.x), d.dot(frame.y), d.dot(frame.z))
            };
            let mut worst = 0.0f64;
            let mut contact = 0.0f64;
            for i in 0..=1024 {
                let v = f64::from(i) / 1024.0;
                for k in 0..=8 {
                    let p = patch.surface.evaluate(f64::from(k) / 8.0, v);
                    worst = worst.max(off_pipe(frame, boss, radius, p, v));
                }
                let p = local(patch.surface.evaluate(0.0, v));
                let q = local(patch.surface.evaluate(1.0, v));
                contact = contact
                    .max((p.x().hypot(p.y()) - boss).abs())
                    .max(((q.y() - radius).hypot(q.z()) - radius).abs());
            }
            assert!(
                worst <= patch.deviation + goal * 1e-3,
                "R{boss}/r{radius}: {worst} vs {}",
                patch.deviation
            );
            assert!(
                contact <= patch.contact_deviation + goal * 1e-3,
                "R{boss}/r{radius}: {contact}"
            );
        }
    }

    /// The patch is tangent-continuous across every station, holds the
    /// exact end sections with the true surface normal there (the seam
    /// cylinder's and the shoulder torus's), and its normal along each
    /// contact is the boss's and the round's.
    #[test]
    fn smooth_patch_is_g1_across_stations_and_at_its_boundaries() {
        for (boss, radius, origin) in CASES {
            let frame = frame(origin);
            let patch = fitted(boss, radius, origin, &[]);
            let surface = &patch.surface;
            let angle = |a: Vec3, b: Vec3| {
                let (a, b) = (a.normalize().unwrap(), b.normalize().unwrap());
                a.cross(b).length().atan2(a.dot(b))
            };
            for &t in &patch.stations[1..patch.stations.len() - 1] {
                for k in 0..=8 {
                    let u = f64::from(k) / 8.0;
                    let before = surface.normal(u, t - 1e-9).unwrap();
                    let after = surface.normal(u, t + 1e-9).unwrap();
                    assert!(angle(before, after) < 1e-6, "R{boss}/r{radius} at {t}");
                }
            }
            let mut along = 0.0f64;
            for i in 0..=256 {
                let v = f64::from(i) / 256.0;
                let exact = section_at(frame, boss, radius, v);
                for (u, contact) in [(0.0, exact.p1), (1.0, exact.p2)] {
                    let normal = surface.normal(u, v).unwrap();
                    along = along.max(
                        angle(normal, contact - exact.center)
                            .min(angle(-normal, contact - exact.center)),
                    );
                }
                if i == 0 || i == 256 {
                    for k in 0..=8 {
                        let u = f64::from(k) / 8.0;
                        let p = surface.evaluate(u, v);
                        assert!(
                            ((p - exact.center).length() - radius).abs() < radius * 1e-12 + 1e-12,
                            "R{boss}/r{radius}: end section at {v}"
                        );
                        let normal = surface.normal(u, v).unwrap();
                        let radial = p - exact.center;
                        assert!(
                            angle(normal, radial).min(angle(-normal, radial)) < 1e-7,
                            "R{boss}/r{radius}: end normal at {v}"
                        );
                    }
                }
            }
            // The contact normals' error (radians) is of the order of the
            // deviation over a span's length: under 1e-5 rad, or four
            // times the target over the radius on a corner so small that
            // the (absolute) target is loose against it.
            assert!(
                along < 1e-5f64.max(4.0 * patch.target / radius),
                "R{boss}/r{radius}: contact normal {along}"
            );
        }
    }

    /// A required station (the boss seam's crossing) is a station, its
    /// contact the exact one, and the contact curves are the carrier's
    /// boundary rows.
    #[test]
    fn smooth_patch_holds_required_stations() {
        let (boss, radius, origin) = CASES[0];
        let frame = frame(origin);
        let seam = 0.371_234_5;
        let patch = fitted(boss, radius, origin, &[seam]);
        assert!(patch.stations.contains(&seam));
        let curve = patch.contact(true).unwrap();
        let exact = section_at(frame, boss, radius, seam);
        assert!((curve.evaluate(seam) - exact.p1).length() < 1e-12);
        for i in 0..=64 {
            let v = f64::from(i) / 64.0;
            assert!((curve.evaluate(v) - patch.surface.evaluate(0.0, v)).length() < 1e-12);
            let strip = patch.contact(false).unwrap();
            assert!((strip.evaluate(v) - patch.surface.evaluate(1.0, v)).length() < 1e-12);
        }
    }
}
