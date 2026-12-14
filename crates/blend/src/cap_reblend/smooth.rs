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
//! quarter cone, degree-elevated to cubic in V, passes them), so every
//! station is verified before it is snapped: the carrier's own section
//! there must lie on the circle of the first section's radius through its
//! contacts, and the carrier's normal must pass through that circle's
//! centre at both contacts and between them. A carrier of one radius whose
//! normals all meet the section centres is the pipe about those centres,
//! the rolling ball's surface; anything else is refused.

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;

use super::refusal;
use crate::BlendError;
use crate::section::CircSection;

/// Ruled stations a smooth carrier is read through, at least.
const STATIONS: usize = 512;
/// How far a verified section may lie off its rolling circle: ten times the
/// modeling tolerance the carrier is fitted to (or its coordinates'
/// rounding, far from the origin).
const SECTION_TOLERANCE: f64 = 1e-6;
/// How far (sine of the angle) the carrier's normal may lean off a verified
/// section's radius. The carrier's normal follows the true surface's to
/// about 1e-5 (under 2e-5 on a 0.005 ball); a cone of the same contacts
/// leans by its half angle.
const NORMAL_TOLERANCE: f64 = 1e-3;
/// Points checked across each section.
const SECTION_SAMPLES: u32 = 8;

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
/// within `tolerance` and its normal passes through `section`'s centre.
fn verify(surface: &NurbsSurface, section: &CircSection, tolerance: f64) -> Result<(), BlendError> {
    let axis = (section.p1 - section.center)
        .cross(section.p2 - section.center)
        .normalize()?;
    for k in 0..=SECTION_SAMPLES {
        let u = f64::from(k) / f64::from(SECTION_SAMPLES);
        let offset = surface.evaluate(u, section.t) - section.center;
        let height = offset.dot(axis);
        let planar = (offset - axis * height).length();
        let off = (planar - section.radius).hypot(height);
        if off.is_nan() || off > tolerance {
            return Err(refusal(
                "smooth cap corner section leaves its rolling circle",
            ));
        }
        if k % 4 == 0 {
            let normal = surface.normal(u, section.t)?.normalize()?;
            if normal.cross(offset.normalize()?).length() > NORMAL_TOLERANCE {
                return Err(refusal(
                    "smooth cap corner normal leaves its rolling section",
                ));
            }
        }
    }
    Ok(())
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
    let scale = surface
        .control_points()
        .iter()
        .flatten()
        .fold(0.0f64, |m, p| {
            m.max(p.x().abs()).max(p.y().abs()).max(p.z().abs())
        });
    let tolerance = SECTION_TOLERANCE.max(scale * 1e-10);
    let spans = stations.len() - 1;
    let per_span = STATIONS.div_ceil(spans).max(1);
    let mut sections = Vec::with_capacity(spans * per_span + 1);
    for pair in stations.windows(2) {
        for step in 0..per_span {
            let v = (pair[1] - pair[0]).mul_add(step as f64 / per_span as f64, pair[0]);
            let (start, apex, end, _) = rows.at(v);
            let section = snapped(start, apex, end, radius, v)?;
            verify(surface, &section, tolerance)?;
            sections.push(section);
        }
    }
    let last = stations[spans];
    let (start, apex, end, _) = rows.at(last);
    let section = snapped(start, apex, end, radius, last)?;
    verify(surface, &section, tolerance)?;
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
    use crate::equal_radius_boss_corner::{CornerFrame, smooth_carrier};
    use remus_math::frame::Frame3;
    use remus_math::vec::Vec3;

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

    /// A quarter cone whose section radius runs from 1 to 1.2, its linear
    /// net degree-elevated to cubic in V, has the smooth carrier's shape
    /// (degree (2, 3), unit contact weights, clamped knots), and a reader
    /// that took the first section's radius for all of them snapped its
    /// last section to a circle of radius 1 about (0.2258, 0.2258, 1)
    /// instead of its own of radius 1.2 about (0, 0, 1). It is refused.
    #[test]
    fn a_cone_of_carrier_shape_is_refused() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let net = |v: f64| {
            let r = 0.2f64.mul_add(v, 1.0);
            [
                Point3::new(r, 0.0, v),
                Point3::new(r, r, v),
                Point3::new(0.0, r, v),
            ]
        };
        // A linear net's cubic Bezier points sit at thirds.
        let at = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let points: Vec<Vec<Point3>> = (0..3)
            .map(|row| at.iter().map(|&v| net(v)[row]).collect())
            .collect();
        let cone = NurbsSurface::new(
            2,
            3,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            points,
            vec![vec![1.0; 4], vec![w; 4], vec![1.0; 4]],
        )
        .unwrap();
        for v in [0.0, 0.5, 1.0] {
            let p = cone.evaluate(0.3, v);
            assert!((p.x().hypot(p.y()) - 0.2f64.mul_add(v, 1.0)).abs() < 1e-12);
        }
        assert!(is_smooth_carrier(&cone));
        assert!(ruled_read(&cone).is_err());
    }
}
