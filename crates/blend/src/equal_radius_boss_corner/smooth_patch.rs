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
//! The derivative at each station is the closed form's own: the section's
//! contacts and centre come with their exact rates, and the net's rate
//! follows from the arc's construction (see [`station`]). A finite
//! difference of the net was not enough: on a boss much smaller than the
//! ball (R0.01 under R1) the spine turns so sharply at the shoulder that a
//! one-sided difference tilted the patch 0.018 degrees off the torus there,
//! and halving the span did not change the end derivative.
//!
//! Stations are placed adaptively: a span is halved until the patch over
//! it lies within half the target of the exact sections, measured on a
//! sample grid against the closed form (each sample's distance from the
//! exact section circle at its own `v`, which bounds its distance from the
//! true surface, and each contact's distance from the exact contact). The
//! largest sample over the accepted spans is the reported deviation: a
//! sampled maximum, not a bound. The gaps between samples are covered by
//! the factor two between it and the target (the dense checks below find
//! the true maximum within a few percent of the sampled one).

use remus_math::compact_sort::CompactSort;
use remus_math::fma::FusedMulAdd as _;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};

use crate::BlendError;
use crate::section::CircSection;
use crate::walker::section_arc;

/// Spans the fit starts from (before any required station).
const INITIAL_SPANS: usize = 8;
/// A span is accepted when its sampled deviation is at most this share of
/// the target, leaving room for the sample grid's own gaps.
const ACCEPT_SHARE: f64 = 0.5;
/// `v` sample intervals across each span (the samples are interior).
const V_SAMPLES: usize = 32;
/// `u` samples across each section.
const U_SAMPLES: usize = 16;
/// Required stations closer than this to a uniform one replace it.
const MERGE: f64 = 1e-3;

/// The deviation a corner carrier between these end contacts is held to:
/// the modeling tolerance, or the rounding of the patch's own coordinates
/// where that is larger.
///
/// Every point of an equal-radius corner lies within four ball radii of its
/// end contacts in each coordinate, so the reach is the end contacts'
/// largest coordinate plus that: the patch's own, not its edges' (a round
/// run out far from the corner does not loosen it). The carrier's record
/// keeps the target it was fitted to.
pub(super) fn carrier_target(contacts: &[Point3; 4], radius: f64) -> f64 {
    let reach = contacts.iter().fold(0.0f64, |m, p| {
        m.max(p.x().abs()).max(p.y().abs()).max(p.z().abs())
    }) + 4.0 * radius;
    remus_math::tolerance::Tolerance::new()
        .linear
        .max(reach * 1e-11)
}

/// Homogeneous point `(w x, w y, w z, w)`.
type Homogeneous = [f64; 4];
/// A section's homogeneous control net: boss contact, apex, round contact.
type Net = [Homogeneous; 3];

/// The fitted corner carrier.
#[derive(Clone)]
pub(super) struct SmoothPatch {
    /// Degree (2, 3) carrier; `v` is the corner station `t`.
    pub surface: NurbsSurface,
    /// Station parameters, increasing, from 0 to 1.
    pub stations: Vec<f64>,
    /// Largest sampled distance of the patch from the exact sections (a
    /// sampled maximum, at most half the target).
    pub deviation: f64,
    /// Largest sampled distance of a contact row from the exact contact.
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

/// The rates of a section's contacts and centre along the corner, `d/dt`.
#[derive(Clone, Copy, Debug)]
pub(super) struct SectionRate {
    pub p1: Vec3,
    pub p2: Vec3,
    pub center: Vec3,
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
                *value = scale.fma(*s, *value);
            }
        }
    }
    out
}

/// The station at `t`: the section's net and the net's exact rate.
///
/// The net is `section_arc`'s: the contacts at weight one and the apex
/// `c + (m - c) / w²` at weight `w = sqrt(1 - d² / 4r²)`, `m` the chord's
/// middle and `d` its length. With the radius constant, its rate is
/// `w' = -s s' / w` (`s = d / 2r`) and
/// `apex' = c' + (m' - c') / w² - 2 (m - c) w' / w³`.
fn station<F>(section: &F, t: f64) -> Result<Station, BlendError>
where
    F: Fn(f64) -> Result<(CircSection, SectionRate), BlendError>,
{
    let invalid = |reason: &str| BlendError::InvalidInput {
        reason: reason.into(),
    };
    let (exact, rate) = section(t)?;
    let net = net_of(&exact);
    let chord = exact.p1 - exact.p2;
    let d = chord.length();
    let s = d / (2.0 * exact.radius);
    let w = (1.0 - s * s).sqrt();
    if !w.is_finite() || w <= 1e-12 || d <= 0.0 {
        return Err(invalid("boss corner section is degenerate"));
    }
    let ds = chord.dot(rate.p1 - rate.p2) / (d * 2.0 * exact.radius);
    let dw = -s * ds / w;
    let o = Point3::new(0.0, 0.0, 0.0);
    let middle = exact.p1 + (exact.p2 - exact.p1) * 0.5;
    let dm = (rate.p1 + rate.p2) * 0.5;
    let offset = middle - exact.center;
    let apex = exact.center + offset * (1.0 / (w * w));
    let dapex =
        rate.center + (dm - rate.center) * (1.0 / (w * w)) - offset * (2.0 * dw / (w * w * w));
    let weighted = (apex - o) * dw + dapex * w;
    let slope = [
        [rate.p1.x(), rate.p1.y(), rate.p1.z(), 0.0],
        [weighted.x(), weighted.y(), weighted.z(), dw],
        [rate.p2.x(), rate.p2.y(), rate.p2.z(), 0.0],
    ];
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
                *value = basis.fma(*h, *value);
            }
        }
    }
    Point3::new(sum[0] / sum[3], sum[1] / sum[3], sum[2] / sum[3])
}

/// The unit axis of the exact section's circle.
fn circle_axis(section: &CircSection) -> Result<Vec3, BlendError> {
    Ok((section.p1 - section.center)
        .cross(section.p2 - section.center)
        .normalize()?)
}

/// Distance of `point` from the exact section's circle, whose axis is
/// [`circle_axis`].
fn off_circle(section: &CircSection, axis: Vec3, point: Point3) -> f64 {
    let d = point - section.center;
    let height = d.dot(axis);
    let planar = (d - axis * height).length();
    (planar - section.radius).hypot(height)
}

/// Largest deviation of the surface `at(u, v)` over `[t0, t1]` from the
/// exact sections (whole patch) and contacts (rows), at `samples` interior
/// stations.
///
/// Sampling stops at the first station past `limit`: the deviations returned
/// then only show that the limit is exceeded. Up to the limit they are the
/// largest over every sample.
#[allow(clippy::cast_precision_loss)]
fn measure<F, S>(
    section: &F,
    at: S,
    (t0, t1): (f64, f64),
    samples: usize,
    limit: f64,
) -> Result<(f64, f64), BlendError>
where
    F: Fn(f64) -> Result<(CircSection, SectionRate), BlendError>,
    S: Fn(f64, f64) -> Point3,
{
    let (mut surface, mut contact) = (0.0f64, 0.0f64);
    for j in 1..samples {
        let v = (t1 - t0).fma(j as f64 / samples as f64, t0);
        let (exact, _) = section(v)?;
        let axis = circle_axis(&exact)?;
        for i in 0..=U_SAMPLES {
            let u = i as f64 / U_SAMPLES as f64;
            surface = surface.max(off_circle(&exact, axis, at(u, v)));
        }
        contact = contact
            .max((at(0.0, v) - exact.p1).length())
            .max((at(1.0, v) - exact.p2).length());
        if surface.max(contact) > limit {
            break;
        }
    }
    Ok((surface.max(contact), contact))
}

/// Fits the corner carrier through the closed-form `section`, with a
/// station at each of `required` (strictly inside the corner), to within
/// half the `target` of the exact sections on its sample grid, in at most
/// `max_spans` spans. `section` gives each closed-form section with its
/// exact rate.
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
    F: Fn(f64) -> Result<(CircSection, SectionRate), BlendError>,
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
    let limit = target * ACCEPT_SHARE;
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
                V_SAMPLES,
                limit,
            )?
            .0
        } else {
            f64::INFINITY
        };
        if error <= limit {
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
            V_SAMPLES,
            f64::INFINITY,
        )?;
        deviation = deviation.max(whole);
        contact_deviation = contact_deviation.max(contact);
    }
    // The assembled carrier, sampled as the spans were: the same half of
    // the target, up to the rounding between the two evaluations.
    if deviation > limit * (1.0 + 1e-6) {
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

/// The carrier through the closed-form `section` at exactly `stations`
/// (increasing, from 0 to 1): the net [`fit`] assembles once it has accepted
/// those stations, bit for bit, since each station's net and rate depend on
/// its parameter alone. A recorded carrier is checked against it.
///
/// # Errors
/// A section the closed form refuses, or a net the carrier cannot hold.
pub(super) fn assemble_at<F>(section: F, stations: &[f64]) -> Result<NurbsSurface, BlendError>
where
    F: Fn(f64) -> Result<(CircSection, SectionRate), BlendError>,
{
    if stations.len() < 2 {
        return Err(BlendError::InvalidInput {
            reason: "a boss corner carrier needs two stations".into(),
        });
    }
    let stations: Vec<Station> = stations
        .iter()
        .map(|&t| station(&section, t))
        .collect::<Result<_, _>>()?;
    assemble(&stations)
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

    use super::super::{CornerFrame, rolling_section, section_at};
    use super::*;
    use remus_math::frame::Frame3;
    use remus_math::vec::Vec3;

    /// (boss radius, ball radius, frame origin): the issue's R12 boss under
    /// R1 rounds, the Gentle-Gecko R6 / R4, a tiny and a huge corner, and
    /// a boss five times smaller than the ball, about twice the smallest
    /// whose rolling-ball surface does not fold.
    const CASES: [(f64, f64, [f64; 3]); 6] = [
        (12.0, 1.0, [0.0, 0.0, 23.0]),
        (6.0, 4.0, [3.0, -7.0, 2.0]),
        (3.0, 0.4, [0.0, 0.0, 0.0]),
        (0.006, 0.005, [0.01, 0.0, 0.02]),
        (6000.0, 5000.0, [0.0, 0.0, 0.0]),
        (0.2, 1.0, [0.0, 0.0, 0.0]),
    ];
    /// A boss a hundred times smaller than the ball: the spine turns so
    /// hard at the shoulder that the rolling-ball surface folds (the corner
    /// refuses it), but the patch through its sections is still fitted G1,
    /// so the fit's own continuity is checked there too.
    const EXTREME: (f64, f64, [f64; 3]) = (0.01, 1.0, [0.0, 0.0, 0.0]);

    fn frame(origin: [f64; 3]) -> CornerFrame {
        Frame3::from_normal(
            Point3::new(origin[0], origin[1], origin[2]),
            Vec3::new(1.0, 2.0, 3.0),
        )
        .unwrap()
        .into()
    }

    /// The corner's end contacts, which its target is taken from.
    fn contacts(boss: f64, radius: f64, origin: [f64; 3]) -> [Point3; 4] {
        let frame = frame(origin);
        let (first, last) = (
            section_at(frame, boss, radius, 0.0),
            section_at(frame, boss, radius, 1.0),
        );
        [first.p1, first.p2, last.p1, last.p2]
    }

    fn target(boss: f64, radius: f64, origin: [f64; 3]) -> f64 {
        carrier_target(&contacts(boss, radius, origin), radius)
    }

    fn fitted(boss: f64, radius: f64, origin: [f64; 3], required: &[f64]) -> SmoothPatch {
        let frame = frame(origin);
        fit(
            |t| Ok(rolling_section(frame, boss, radius, t)),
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
        for (boss, radius, origin) in CASES.into_iter().chain([EXTREME]) {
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

    /// The net's rate at a station is the closed form's derivative: it
    /// agrees with a central difference of the net, step 1e-6, to that
    /// difference's own error, on every case and at both ends.
    #[test]
    fn station_rates_are_the_closed_form_derivative() {
        for (boss, radius, origin) in CASES.into_iter().chain([EXTREME]) {
            let frame = frame(origin);
            let section = |t: f64| Ok(rolling_section(frame, boss, radius, t));
            let net = |t: f64| net_of(&section_at(frame, boss, radius, t));
            let h = 1e-6;
            for t in [0.0, 0.1, 0.5, 0.9, 1.0] {
                let exact = station(&section, t).unwrap().slope;
                // Central where it fits, else second-order one-sided.
                let numeric = if t - h >= 0.0 && t + h <= 1.0 {
                    combine(&[(0.5 / h, &net(t + h)), (-0.5 / h, &net(t - h))])
                } else {
                    let s = if t < 0.5 { 1.0 } else { -1.0 };
                    combine(&[
                        (-1.5 * s / h, &net(t)),
                        (2.0 * s / h, &net(t + s * h)),
                        (-0.5 * s / h, &net(t + 2.0 * s * h)),
                    ])
                };
                let scale = exact
                    .iter()
                    .flatten()
                    .fold(0.0f64, |m, value| m.max(value.abs()));
                for (a, b) in exact.iter().flatten().zip(numeric.iter().flatten()) {
                    assert!(
                        (a - b).abs() <= 1e-4 * scale,
                        "R{boss}/r{radius} at {t}: {a} vs {b}"
                    );
                }
            }
        }
    }

    /// The reported deviation is the sampled maximum, at most half the
    /// target; a grid four times denser in both directions finds the true
    /// maximum within a few percent of it, and well within the target.
    #[test]
    fn reported_deviation_is_a_sampled_maximum_inside_the_target() {
        for (boss, radius, origin) in CASES {
            let frame = frame(origin);
            let patch = fitted(boss, radius, origin, &[]);
            let goal = target(boss, radius, origin);
            assert!(
                patch.deviation <= goal * ACCEPT_SHARE * (1.0 + 1e-6),
                "R{boss}/r{radius}: {} vs {goal}",
                patch.deviation
            );
            let mut dense = 0.0f64;
            for pair in patch.stations.windows(2) {
                for j in 1..4 * V_SAMPLES {
                    let v = (pair[1] - pair[0]).mul_add(j as f64 / (4 * V_SAMPLES) as f64, pair[0]);
                    let exact = section_at(frame, boss, radius, v);
                    let axis = circle_axis(&exact).unwrap();
                    for i in 0..=4 * U_SAMPLES {
                        let u = i as f64 / (4 * U_SAMPLES) as f64;
                        dense = dense.max(off_circle(&exact, axis, patch.surface.evaluate(u, v)));
                    }
                }
            }
            assert!(
                dense <= patch.deviation * 1.05 + goal * 1e-6,
                "R{boss}/r{radius}: dense {dense} vs sampled {}",
                patch.deviation
            );
            assert!(dense <= goal, "R{boss}/r{radius}: dense {dense} vs {goal}");
        }
    }

    /// Stopping at the limit never changes a verdict: a limited measurement
    /// passes exactly the spans a full one passes, and returns the full one's
    /// deviations, bit for bit, for each of them.
    #[test]
    fn a_limited_measurement_decides_as_the_full_one() {
        for (boss, radius, origin) in CASES.into_iter().chain([EXTREME]) {
            let frame = frame(origin);
            let section = |t: f64| Ok(rolling_section(frame, boss, radius, t));
            let limit = target(boss, radius, origin) * ACCEPT_SHARE;
            let (mut passed, mut failed) = (0, 0);
            for spans in [8_u32, 32, 128, 512] {
                for k in 0..spans {
                    let ends = [k, k + 1].map(|i| f64::from(i) / f64::from(spans));
                    let [a, b] = ends.map(|t| station(&section, t).unwrap());
                    let nets = bezier(&a, &b);
                    let measured = |limit: f64| {
                        measure(
                            &section,
                            |u, v| evaluate(&nets, u, (v - a.t) / (b.t - a.t)),
                            (a.t, b.t),
                            V_SAMPLES,
                            limit,
                        )
                        .unwrap()
                    };
                    let (full, limited) = (measured(f64::INFINITY), measured(limit));
                    if full.0 <= limit {
                        passed += 1;
                        assert_eq!(
                            [full.0, full.1].map(f64::to_bits),
                            [limited.0, limited.1].map(f64::to_bits),
                            "R{boss}/r{radius} span {k} of {spans}"
                        );
                    } else {
                        failed += 1;
                        assert!(limited.0 > limit, "R{boss}/r{radius} span {k} of {spans}");
                    }
                }
            }
            assert!(passed > 0 && failed > 0, "R{boss}/r{radius}");
        }
    }

    /// The target's reach holds: no point of the patch lies further from
    /// the origin, in any coordinate, than the end contacts plus four ball
    /// radii, so the target taken from the end contacts covers the rounding
    /// of every coordinate the patch holds.
    #[test]
    fn the_patch_stays_within_its_targets_reach() {
        for (boss, radius, origin) in CASES.into_iter().chain([EXTREME]) {
            let reach = contacts(boss, radius, origin).iter().fold(0.0f64, |m, p| {
                m.max(p.x().abs()).max(p.y().abs()).max(p.z().abs())
            }) + 4.0 * radius;
            let patch = fitted(boss, radius, origin, &[]);
            let mut far = 0.0f64;
            for j in 0..=1024 {
                for i in 0..=16 {
                    let p = patch
                        .surface
                        .evaluate(f64::from(i) / 16.0, f64::from(j) / 1024.0);
                    far = far.max(p.x().abs()).max(p.y().abs()).max(p.z().abs());
                }
            }
            assert!(far <= reach, "R{boss}/r{radius}: {far} vs {reach}");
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
