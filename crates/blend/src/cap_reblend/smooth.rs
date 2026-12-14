//! Strict reads of the equal-radius boss corner's smooth carrier.
//!
//! The corner is a degree-(2, 3) carrier: every exact section's rational
//! quadratic arc in U, joined in V by cubic Hermite pieces through the
//! exact section at each station (double interior knots). The cap
//! reconstruction works on the ruled station family (degree 2 x 1, one
//! span per station), so a strict read sees the smooth carrier through that
//! family: stations at the carrier's own stations and evenly between them,
//! each the circle of the carrier's radius through the carrier's two
//! contacts there, on the side of its apex. At the carrier's stations that
//! is the exact section; between them the carrier is within its disclosed
//! deviation of the exact section, so the circle is too. The ruled read
//! keeps the carrier's `v` (its knots are the station parameters), so a
//! point projected onto the stored face reads back at the same station.
//!
//! The read lies within the ruled family's own chord error (as the corner
//! was stored before it became smooth) of the carrier.
//!
//! The shape checks alone do not make a carrier a rolling-ball corner (a
//! quarter cone, degree-elevated to cubic in V, passes them), so the
//! carrier is verified at every station and inside every span, as densely
//! as the fit sampled it, before it is snapped: the carrier's own section
//! there must lie on the circle of the first section's radius through its
//! contacts, and the carrier's normal must pass through that circle's
//! centre at both contacts and between them, within tolerances scaled by
//! the target the carrier was fitted to. A carrier is also refused where it
//! folds, by the builder's own measure read from its derivatives, and where
//! its target is too large against its radius for these checks to tell it
//! from a cone. A carrier of one radius whose
//! normals all meet the section centres is the pipe about those centres,
//! the rolling ball's surface; anything else is refused.

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};

use super::refusal;
use crate::BlendError;
use crate::equal_radius_boss_corner::carrier_target;
use crate::section::CircSection;

/// Ruled stations a smooth carrier is read through, at least.
const STATIONS: usize = 512;
/// How far a verified section may lie off its rolling circle, in targets
/// ([`carrier_target`], the deviation the carrier was fitted to): its
/// sampled deviation is at most half of one.
const SECTION_TOLERANCE: f64 = 10.0;
/// How far (sine of the angle) the carrier's normal may lean off a verified
/// section's radius: this, or [`NORMAL_PER_TARGET`] targets over the
/// radius where larger. The carrier's normal follows the true surface's to
/// about 1e-5 near the origin (under 2e-5 on a 0.005 ball); a cone of the
/// same contacts leans by its half angle.
const NORMAL_TOLERANCE: f64 = 1e-3;
/// The normal's lean allowed per target over the radius. A carrier's
/// normal error grows with its target against its radius; an R0.005 corner
/// fitted at (1e5, 1e5, 1e5), where rounding sets the target near 1e-6,
/// leans by up to 1.7e-3, about 8 targets over its radius.
const NORMAL_PER_TARGET: f64 = 40.0;
/// The largest normal allowance a carrier may need: one whose target is so
/// large against its radius that it would need more cannot be told from a
/// cone (both checks stop discriminating as the allowance nears one), so
/// it is refused rather than read.
const NORMAL_LIMIT: f64 = 1e-2;
/// Golden-section steps refining the carrier's least fold margin.
const FOLD_REFINE: u32 = 40;
/// Points checked across each section.
const SECTION_SAMPLES: u32 = 8;
/// Interior sections verified in each carrier span, as the fit samples it:
/// a carrier exact only at its stations is refused.
const SPAN_SAMPLES: u32 = 32;

/// Whether `surface` has the smooth corner carrier's shape: degree (2, 3),
/// three rows over a clamped `[0, 1]` U domain, unit weights on both
/// contact rows, and V knots clamped with every interior knot doubled.
fn is_smooth_carrier(surface: &NurbsSurface) -> bool {
    let knots = surface.knots_v();
    let rows = surface.control_points();
    if surface.degree_u() != 2
        || surface.degree_v() != 3
        || rows.len() != 3
        || surface.knots_u().len() != 6
        || surface.knots_u()[..3]
            .iter()
            .any(|k| k.to_bits() != 0.0_f64.to_bits())
        || surface.knots_u()[3..]
            .iter()
            .any(|k| k.to_bits() != 1.0_f64.to_bits())
        || knots.len() < 8
        || surface
            .weights()
            .iter()
            .step_by(2)
            .any(|row| row.iter().any(|w| w.to_bits() != 1.0_f64.to_bits()))
    {
        return false;
    }
    let n = knots.len();
    let clamped = knots[..4].iter().all(|k| k.to_bits() == knots[0].to_bits())
        && knots[n - 4..]
            .iter()
            .all(|k| k.to_bits() == knots[n - 1].to_bits());
    let interior = &knots[4..n - 4];
    clamped
        && interior.len().is_multiple_of(2)
        && interior
            .chunks(2)
            .all(|pair| pair[0].to_bits() == pair[1].to_bits())
        && interior
            .chunks(2)
            .map(|pair| pair[0])
            .chain([knots[n - 1]])
            .try_fold(knots[0], |last, k| (k > last).then_some(k))
            .is_some()
        && rows.iter().all(|row| row.len() == n - 4)
}

/// The rows' points and the apex row's weight at `v`.
struct Rows {
    start: NurbsCurve,
    apex: NurbsCurve,
    apex_weight: NurbsCurve,
    end: NurbsCurve,
}

impl Rows {
    fn new(surface: &NurbsSurface) -> Result<Self, BlendError> {
        let knots = surface.knots_v().to_vec();
        let rows = surface.control_points();
        let weights = surface.weights();
        let curve =
            |row: usize| NurbsCurve::new(3, knots.clone(), rows[row].clone(), weights[row].clone());
        // Sum N_i w_i, read as the x of a non-rational curve through the
        // weights.
        let weight = NurbsCurve::new(
            3,
            knots.clone(),
            weights[1]
                .iter()
                .map(|&w| Point3::new(w, 0.0, 0.0))
                .collect(),
            vec![1.0; weights[1].len()],
        );
        Ok(Self {
            start: curve(0)?,
            apex: curve(1)?,
            apex_weight: weight?,
            end: curve(2)?,
        })
    }

    /// The carrier's section net at `v`: start, apex, end, apex weight.
    fn at(&self, v: f64) -> (Point3, Point3, Point3, f64) {
        (
            self.start.evaluate(v),
            self.apex.evaluate(v),
            self.end.evaluate(v),
            self.apex_weight.evaluate(v).x(),
        )
    }
}

/// The circle of `radius` through `start` and `end`, on `apex`'s side.
fn snapped(
    start: Point3,
    apex: Point3,
    end: Point3,
    radius: f64,
    v: f64,
) -> Result<CircSection, BlendError> {
    let middle = start + (end - start) * 0.5;
    let chord = end - start;
    let half = 0.5 * chord.length();
    let toward = apex - middle;
    let along = chord.normalize()?;
    let normal = (toward - along * toward.dot(along)).normalize()?;
    let depth = radius.mul_add(radius, -half * half);
    if depth <= 0.0 || !depth.is_finite() {
        return Err(refusal(
            "smooth cap corner section is wider than its radius",
        ));
    }
    Ok(CircSection {
        p1: start,
        p2: end,
        center: middle - normal * depth.sqrt(),
        radius,
        uv1: (0.0, 0.0),
        uv2: (0.0, 0.0),
        t: v,
    })
}

/// Refuses unless `surface`'s own section at `section.t` lies on `section`
/// within `tolerance` and its normal passes through `section`'s centre;
/// returns the section's fold margin.
///
/// The margin is the least of `1 - r k (d . N)` over the section's arc, the
/// pipe's regularity factor (`k` the spine's curvature, `N` its principal
/// normal, `d` the unit radius): it is the carrier's `v` rate along the
/// section's axis over that rate at the spine, affine in `d`, so its value
/// at both contacts and the middle gives it across the arc. A pipe folds
/// where it reaches zero; the builder refuses such corners by the same
/// measure in closed form.
fn verify(
    surface: &NurbsSurface,
    section: &CircSection,
    (tolerance, lean): (f64, f64),
) -> Result<f64, BlendError> {
    let axis = (section.p1 - section.center)
        .cross(section.p2 - section.center)
        .normalize()?;
    let mut rates = [(Vec3::new(0.0, 0.0, 0.0), 0.0); 3];
    for k in 0..=SECTION_SAMPLES {
        let u = f64::from(k) / f64::from(SECTION_SAMPLES);
        let offset = surface.evaluate(u, section.t) - section.center;
        let height = offset.dot(axis);
        let planar = offset - axis * height;
        let off = (planar.length() - section.radius).hypot(height);
        if off.is_nan() || off > tolerance {
            return Err(refusal(
                "smooth cap corner section leaves its rolling circle",
            ));
        }
        if k % 4 == 0 {
            let partials = surface.derivatives(u, section.t, 1);
            let normal = partials[1][0].cross(partials[0][1]).normalize()?;
            if normal.cross(offset.normalize()?).length() > lean {
                return Err(refusal(
                    "smooth cap corner normal leaves its rolling section",
                ));
            }
            rates[(k / 4) as usize] = (planar.normalize()?, partials[0][1].dot(axis));
        }
    }
    // The rate g(d) = a + b . d through the three samples, in the section's
    // plane (x along the first contact).
    let [(x_axis, g0), (d1, g1), (d2, g2)] = rates;
    let y_axis = axis.cross(x_axis);
    let (x1, y1, x2, y2) = (
        d1.dot(x_axis),
        d1.dot(y_axis),
        d2.dot(x_axis),
        d2.dot(y_axis),
    );
    // Rows (1, x, y): (1, 1, 0), (1, x1, y1), (1, x2, y2).
    let det = (x1 - 1.0).mul_add(y2, -(x2 - 1.0) * y1);
    let bx = ((g1 - g0) * y2 - (g2 - g0) * y1) / det;
    let by = ((x1 - 1.0) * (g2 - g0) - (x2 - 1.0) * (g1 - g0)) / det;
    let a = g0 - bx;
    // The least of g / a over the arc, which runs from angle 0 to `end`
    // about the axis: at `-b / a` where that points into it, else at the
    // nearer contact.
    let (bx, by) = (bx / a, by / a);
    let end = y2.atan2(x2);
    let toward = (-by).atan2(-bx);
    let margin = if (0.0..=end).contains(&toward) {
        1.0 - bx.hypot(by)
    } else {
        (g0 / a).min(g2 / a)
    };
    if margin.is_nan() {
        return Err(refusal("smooth cap corner has a degenerate section"));
    }
    Ok(margin)
}

/// The ruled station read of a smooth corner carrier, or `None` when
/// `surface` is not one.
///
/// # Errors
/// A carrier whose sections are not all circles of one radius about
/// centres its normals pass through, or that a ruled read cannot
/// represent.
#[allow(clippy::cast_precision_loss)]
pub(super) fn ruled_read(surface: &NurbsSurface) -> Result<Option<NurbsSurface>, BlendError> {
    if !is_smooth_carrier(surface) {
        return Ok(None);
    }
    let rows = Rows::new(surface)?;
    let knots = surface.knots_v();
    let n = knots.len();
    let mut stations = vec![knots[0]];
    stations.extend(knots[4..n - 4].iter().step_by(2).copied());
    stations.push(knots[n - 1]);
    // The radius is the first station's: an exact section.
    let (start, apex, end, weight) = rows.at(stations[0]);
    let middle = start + (end - start) * 0.5;
    let square = weight * weight;
    if !(0.0..1.0).contains(&square) {
        return Err(refusal("smooth cap corner has a degenerate section"));
    }
    let centre = middle + (middle - apex) * (square / (1.0 - square));
    let radius = (start - centre).length();
    if !radius.is_finite() || radius <= 0.0 {
        return Err(refusal("smooth cap corner has a degenerate section"));
    }
    // The target the carrier was fitted to, from its exact end contacts.
    let points = surface.control_points();
    let n_points = points[0].len();
    let target = carrier_target(
        &[
            points[0][0],
            points[2][0],
            points[0][n_points - 1],
            points[2][n_points - 1],
        ],
        radius,
    );
    let lean = NORMAL_TOLERANCE.max(NORMAL_PER_TARGET * target / radius);
    if lean.is_nan() || lean > NORMAL_LIMIT {
        return Err(refusal(
            "smooth cap corner is too small against its tolerance to verify",
        ));
    }
    let limits = (SECTION_TOLERANCE * target, lean);
    let margin_at = |v: f64| -> Result<f64, BlendError> {
        let (start, apex, end, _) = rows.at(v);
        verify(surface, &snapped(start, apex, end, radius, v)?, limits)
    };
    // Every span verified at its stations and inside, as the fit sampled it,
    // and the least fold margin found there refined.
    let mut least = (f64::INFINITY, 0.0, 0.0);
    for pair in stations.windows(2) {
        let step = (pair[1] - pair[0]) / f64::from(SPAN_SAMPLES);
        for k in 0..SPAN_SAMPLES {
            let v = step.mul_add(f64::from(k), pair[0]);
            let margin = margin_at(v)?;
            if margin < least.0 {
                least = (margin, v, step);
            }
        }
    }
    let (mut lo, mut hi) = (
        (least.1 - least.2).max(knots[0]),
        (least.1 + least.2).min(knots[n - 1]),
    );
    let phi = 0.5 * (5.0f64.sqrt() - 1.0);
    for _ in 0..FOLD_REFINE {
        let (c, d) = ((hi - lo).mul_add(-phi, hi), (hi - lo).mul_add(phi, lo));
        if margin_at(c)? < margin_at(d)? {
            hi = d;
        } else {
            lo = c;
        }
    }
    let least = least
        .0
        .min(margin_at(f64::midpoint(lo, hi))?)
        .min(margin_at(knots[n - 1])?);
    if least <= 0.0 {
        return Err(refusal("smooth cap corner folds"));
    }
    let spans = stations.len() - 1;
    let per_span = STATIONS.div_ceil(spans).max(1);
    let mut sections = Vec::with_capacity(spans * per_span + 1);
    for pair in stations.windows(2) {
        for step in 0..per_span {
            let v = (pair[1] - pair[0]).mul_add(step as f64 / per_span as f64, pair[0]);
            let (start, apex, end, _) = rows.at(v);
            let section = snapped(start, apex, end, radius, v)?;
            verify(surface, &section, limits)?;
            sections.push(section);
        }
    }
    let last = stations[spans];
    let (start, apex, end, _) = rows.at(last);
    let section = snapped(start, apex, end, radius, last)?;
    verify(surface, &section, limits)?;
    sections.push(section);
    let mut knots_v = Vec::with_capacity(sections.len() + 2);
    knots_v.push(sections[0].t);
    knots_v.extend(sections.iter().map(|section| section.t));
    knots_v.push(last);
    let mut points: Vec<Vec<Point3>> = (0..3).map(|_| Vec::with_capacity(sections.len())).collect();
    let mut weights: Vec<Vec<f64>> = (0..3).map(|_| Vec::with_capacity(sections.len())).collect();
    for section in &sections {
        let (p0, p1, p2, w) = crate::walker::section_arc(section);
        for (row, (point, weight)) in [(p0, 1.0), (p1, w), (p2, 1.0)].into_iter().enumerate() {
            points[row].push(point);
            weights[row].push(weight);
        }
    }
    Ok(Some(NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v,
        points,
        weights,
    )?))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::equal_radius_boss_corner::{CornerFrame, carrier_target, smooth_carrier};
    use remus_math::frame::Frame3;

    /// A smooth corner carrier reads through ruled stations that keep its
    /// `v`: at every station the ruled read meets the carrier's contacts,
    /// each station is a circle of the carrier's radius, the read stays
    /// within the ruled family's chord error of the carrier, and a ruled
    /// carrier is not read again.
    #[test]
    fn smooth_carrier_reads_through_ruled_stations() {
        let frame: CornerFrame =
            Frame3::from_normal(Point3::new(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, 3.0))
                .unwrap()
                .into();
        for (boss, radius) in [(12.0, 1.0), (6.0, 4.0), (0.006, 0.005)] {
            let carrier = smooth_carrier(frame, boss, radius).unwrap();
            let ruled = ruled_read(&carrier).unwrap().unwrap();
            let rows = ruled.control_points();
            let n = rows[0].len();
            assert!(n > STATIONS, "R{boss}/r{radius}: {n} stations");
            let knots = ruled.knots_v();
            assert_eq!(knots.len(), n + 2);
            let scale = radius * 1e-12 + 1e-15;
            for index in 0..n {
                let v = knots[index + 1];
                for u in [0.0, 1.0] {
                    let gap = (ruled.evaluate(u, v) - carrier.evaluate(u, v)).length();
                    assert!(
                        gap < 1e3 * scale,
                        "R{boss}/r{radius}: contact at {v}: {gap}"
                    );
                }
                let (start, end) = (rows[0][index], rows[2][index]);
                let weight = ruled.weights()[1][index];
                let middle = start + (end - start) * 0.5;
                let square = weight * weight;
                let centre = middle + (middle - rows[1][index]) * (square / (1.0 - square));
                assert!(
                    ((start - centre).length() - radius).abs() < 1e4 * scale
                        && ((end - centre).length() - radius).abs() < 1e4 * scale,
                    "R{boss}/r{radius}: station radius at {v}"
                );
            }
            let mut worst = 0.0f64;
            for index in 0..n - 1 {
                let v = 0.5 * (knots[index + 1] + knots[index + 2]);
                for k in 0..=8 {
                    let u = f64::from(k) / 8.0;
                    worst = worst.max((ruled.evaluate(u, v) - carrier.evaluate(u, v)).length());
                }
            }
            assert!(worst < 2e-5 * radius, "R{boss}/r{radius}: {worst}");
            assert!(ruled_read(&ruled).unwrap().is_none());
        }
    }

    /// An R0.006 boss under R0.005 rounds fitted at (1e5, 1e5, 1e5), where
    /// coordinate rounding sets the carrier's target near 1e-6 (its sampled
    /// deviation 3.9e-7), reads strictly: the reader derives the same
    /// target from the carrier's end contacts and scales its limits with
    /// it. At a fixed 1e-3 normal limit it was refused. Its normals lean
    /// off the section radii by at most a quarter of the scaled limit.
    #[test]
    fn a_tiny_corner_far_from_the_origin_reads() {
        let frame: CornerFrame =
            Frame3::from_normal(Point3::new(1e5, 1e5, 1e5), Vec3::new(1.0, 2.0, 3.0))
                .unwrap()
                .into();
        let (boss, radius) = (0.006, 0.005);
        let carrier = smooth_carrier(frame, boss, radius).unwrap();
        let points = carrier.control_points();
        let n = points[0].len();
        let target = carrier_target(
            &[
                points[0][0],
                points[2][0],
                points[0][n - 1],
                points[2][n - 1],
            ],
            radius,
        );
        assert!(target > 9e-7 && target < 2e-6, "{target}");
        let ruled = ruled_read(&carrier).unwrap().unwrap();
        assert!(ruled.control_points()[0].len() > STATIONS);
        // The carrier's own lean, measured as the reader does.
        let rows = Rows::new(&carrier).unwrap();
        let mut lean = 0.0f64;
        for i in 0..=2048 {
            let v = f64::from(i) / 2048.0;
            let (start, apex, end, _) = rows.at(v);
            let section = snapped(start, apex, end, radius, v).unwrap();
            for u in [0.0, 0.5, 1.0] {
                let normal = carrier.normal(u, v).unwrap().normalize().unwrap();
                let radial = (carrier.evaluate(u, v) - section.center)
                    .normalize()
                    .unwrap();
                lean = lean.max(normal.cross(radial).length());
            }
        }
        let limit = NORMAL_TOLERANCE.max(NORMAL_PER_TARGET * target / radius);
        assert!(
            lean > NORMAL_TOLERANCE && lean < 0.5 * limit,
            "lean {lean} vs {limit}"
        );
    }

    /// A sweep that is exact only at its knots, assembled as the fit
    /// assembles a carrier (512 cubic Hermite spans, double interior knots):
    /// every knot holds the exact unit quarter circle at height `v`, and its
    /// net's rate lifts it while turning it about its axis, one way at even
    /// knots and back at odd ones. A turn about the axis keeps each knot's
    /// section and its radial normals exact, but the span's inner columns
    /// turn by linear extrapolation, which also scales them, so inside
    /// each span the sections are circles of radius about 1.1. A reader
    /// that verified the knots alone read it as radius 1.
    #[test]
    fn a_sweep_exact_only_at_its_knots_is_refused() {
        type Net = [[f64; 4]; 3];
        let spans = 512_u32;
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let step = 1.0 / f64::from(spans);
        // The turn of a span's inner column off its knot, in radians.
        let turn: f64 = 0.6;
        let at = |k: u32| -> Net {
            let v = f64::from(k) * step;
            [[1.0, 0.0, v, 1.0], [w, w, w * v, w], [0.0, 1.0, v, 1.0]]
        };
        // The inner column `by` (+1 after, -1 before) the knot of span `k`.
        let inner = |knot: u32, span: u32, by: f64| -> Net {
            let spin = if span.is_multiple_of(2) { turn } else { -turn };
            let mut out = at(knot);
            for h in &mut out {
                let (x, y) = (h[0], h[1]);
                h[0] = spin.mul_add(-y, x);
                h[1] = spin.mul_add(x, y);
                h[2] = (by * step / 3.0).mul_add(h[3], h[2]);
            }
            out
        };
        let mut columns = vec![at(0)];
        let mut knots = vec![0.0; 4];
        for k in 0..spans {
            columns.push(inner(k, k, 1.0));
            columns.push(inner(k + 1, k, -1.0));
            if k + 1 < spans {
                let b = f64::from(k + 1) * step;
                knots.extend([b, b]);
            }
        }
        columns.push(at(spans));
        knots.extend([1.0; 4]);
        // A double knot stores no column: its section is the midpoint of
        // the inner columns either side, the exact circle (the turns cancel).
        let mut points: Vec<Vec<Point3>> = vec![Vec::new(); 3];
        let mut weights: Vec<Vec<f64>> = vec![Vec::new(); 3];
        for column in &columns {
            for (row, h) in column.iter().enumerate() {
                points[row].push(Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]));
                weights[row].push(h[3]);
            }
        }
        let sweep = NurbsSurface::new(
            2,
            3,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            knots,
            points,
            weights,
        )
        .unwrap();
        assert!(is_smooth_carrier(&sweep));
        let rows = Rows::new(&sweep).unwrap();
        let mut bulge = 0.0f64;
        for k in 0..=spans {
            let knot = f64::from(k) * step;
            // Exact at the knot, in position and normal.
            let (start, apex, end, _) = rows.at(knot);
            let section = snapped(start, apex, end, 1.0, knot).unwrap();
            verify(&sweep, &section, (1e-9, 1e-9)).unwrap();
            if k < spans {
                let p = sweep.evaluate(0.5, (0.5f64).mul_add(step, knot));
                bulge = bulge.max(p.x().hypot(p.y()) - 1.0);
            }
        }
        assert!(bulge > 0.05, "{bulge}");
        assert!(ruled_read(&sweep).is_err());
    }

    /// A quarter cone whose section radius runs from 1 to 1.2, its linear
    /// net degree-elevated to cubic in V, has the smooth carrier's shape
    /// (degree (2, 3), unit contact weights, clamped knots), and a reader
    /// that took the first section's radius for all of them snapped its
    /// last section to a circle of radius 1 about (0.2258, 0.2258, 1)
    /// instead of its own of radius 1.2 about (0, 0, 1). It is refused, and
    /// so is the same cone scaled to radius 1e-6, whose target (the 1e-7
    /// floor) would allow a normal lean of 4 and a section 1e-6 off its
    /// circle, checks no cone could fail.
    #[test]
    fn a_cone_of_carrier_shape_is_refused() {
        for scale in [1.0, 1e-6] {
            let cone = cone(scale);
            for v in [0.0, 0.5, 1.0] {
                let p = cone.evaluate(0.3, v);
                let r = scale * 0.2f64.mul_add(v, 1.0);
                assert!((p.x().hypot(p.y()) - r).abs() < 1e-12 * scale);
            }
            assert!(is_smooth_carrier(&cone));
            let refusal = ruled_read(&cone).unwrap_err();
            let reason = if scale < 1e-3 {
                "too small"
            } else {
                "normal leaves"
            };
            assert!(format!("{refusal:?}").contains(reason), "{refusal:?}");
        }
    }

    /// The quarter cone of radius `scale` at `v = 0` growing to `1.2 *
    /// scale` at `v = 1`, height `scale`, in the carrier's shape.
    fn cone(scale: f64) -> NurbsSurface {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let net = |v: f64| {
            let r = scale * 0.2f64.mul_add(v, 1.0);
            [
                Point3::new(r, 0.0, scale * v),
                Point3::new(r, r, scale * v),
                Point3::new(0.0, r, scale * v),
            ]
        };
        // A linear net's cubic Bezier points sit at thirds.
        let at = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let points: Vec<Vec<Point3>> = (0..3)
            .map(|row| at.iter().map(|&v| net(v)[row]).collect())
            .collect();
        NurbsSurface::new(
            2,
            3,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            points,
            vec![vec![1.0; 4], vec![w; 4], vec![1.0; 4]],
        )
        .unwrap()
    }

    /// A corner just past the fold threshold (an R0.099 boss under an R1
    /// ball, whose carrier's normal turns over in a sliver near the
    /// shoulder) is refused by the reader as by the builder
    /// (`equal_envelopes_fold_below_a_tenth_of_the_ball`); one just short
    /// of it (R0.1) reads.
    #[test]
    fn a_corner_past_the_fold_threshold_is_refused() {
        let frame: CornerFrame =
            Frame3::from_normal(Point3::new(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, 3.0))
                .unwrap()
                .into();
        let folded = smooth_carrier(frame, 0.099, 1.0).unwrap();
        let refusal = ruled_read(&folded).unwrap_err();
        assert!(format!("{refusal:?}").contains("folds"), "{refusal:?}");
        let regular = smooth_carrier(frame, 0.1, 1.0).unwrap();
        assert!(ruled_read(&regular).unwrap().is_some());
    }
}
