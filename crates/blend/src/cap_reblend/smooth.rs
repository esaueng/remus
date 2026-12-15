//! Strict reads of the equal-radius boss corner's smooth carrier, from the
//! record its builder attaches.
//!
//! The corner is a degree-(2, 3) carrier: every exact section's rational
//! quadratic arc in U, joined in V by cubic Hermite pieces through the
//! exact section at each station (double interior knots). No NURBS patch is
//! the rolling-ball surface exactly, so the builder attaches the closed
//! form's parameters to the carrier ([`BossCornerBall`]), and the cap
//! reconstruction regenerates the exact sections from them instead of
//! inferring them from the fitted net. It works on the ruled station family
//! (degree 2 x 1, one span per station): stations at the carrier's own and
//! evenly between them, each the exact section there. The ruled read keeps
//! the carrier's `v` (its knots are the station parameters), so a point
//! projected onto the stored face reads back at the same station.
//!
//! The record travels with the surface: clones keep it, the arena and
//! snapshot codecs store it, rigid and uniformly scaled placements carry
//! it (checked, and storing the net it regenerates: [`placed_carrier`]),
//! and any rebuilt net (an edit, a refit, a STEP import) starts without
//! it. A persisted record is untrusted input: it is trusted only when the
//! builder's whole net, regenerated from it, is the stored net (degrees and
//! knots bit for bit; poles to 64 units of `f64` resolution at the stored
//! net's largest coordinate, which must resolve 1e-5 of the corner's own
//! size; never to anything the record states), and when its rolling-ball
//! surface passes the builder's fold guard. A smooth carrier without a
//! record, or with one that fails either check, is refused with
//! [`BlendError::UnrecordedCorner`]. Degree-1 carriers keep their own read.

use remus_math::nurbs::generator::{BossCornerBall, SurfaceGenerator};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;

use crate::BlendError;
use crate::equal_radius_boss_corner::{recorded_section, regenerated_carrier};

/// Ruled stations a smooth carrier is read through, at least.
const STATIONS: usize = 512;
/// Rounding allowed between a stored net and the net its record regenerates,
/// relative to the stored net's largest coordinate: 64 units of `f64`
/// resolution there. A carrier placed by a similarity and its placed record
/// are each rounded their own way (measured: under 8 units); a placement
/// then stores the net its placed record regenerates ([`placed_carrier`]),
/// so repeated placements do not accumulate their rounding.
const NET_ROUNDING: f64 = 64.0 * f64::EPSILON;
/// The fraction of the corner's own size (its smallest stored arc chord,
/// or its ball radius if smaller) that the check must resolve. A corner so
/// far from the origin that [`NET_ROUNDING`] there is coarser than this is
/// refused: its coordinates cannot tell the record's net from an edited
/// one. It matches the ruled read's own accuracy (2e-5 of the radius); an
/// R0.005 corner reads out to about 3.5e6 from the origin.
const VERIFIABLE: f64 = 1e-5;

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
        && rows.iter().all(|row| row.len() == n - 4)
}

/// The carrier's stations: its distinct `v` knots.
fn stations(surface: &NurbsSurface) -> Vec<f64> {
    let knots = surface.knots_v();
    let n = knots.len();
    let mut stations = vec![knots[0]];
    stations.extend(knots[4..n - 4].iter().step_by(2).copied());
    stations.push(knots[n - 1]);
    stations
}

/// Whether the stored net, its rows in `order`, is the regenerated net:
/// poles within `tolerance`, weights (dimensionless) within `weight` of
/// their value.
fn same_net(
    surface: &NurbsSurface,
    expected: &NurbsSurface,
    order: [usize; 3],
    tolerance: f64,
    weight: f64,
) -> bool {
    let (rows, weights) = (surface.control_points(), surface.weights());
    let (own_rows, own_weights) = (expected.control_points(), expected.weights());
    order.iter().enumerate().all(|(row, &source)| {
        rows[row].len() == own_rows[source].len()
            && rows[row].iter().zip(&own_rows[source]).all(|(a, b)| {
                (a.x() - b.x()).abs() <= tolerance
                    && (a.y() - b.y()).abs() <= tolerance
                    && (a.z() - b.z()).abs() <= tolerance
            })
            && weights[row]
                .iter()
                .zip(&own_weights[source])
                .all(|(a, b)| (a - b).abs() <= weight * a.abs().max(b.abs()))
    })
}

/// The net `record` regenerates, its rows the way `surface` stores them,
/// when that is `surface`'s net; refuses otherwise. The record must pass
/// the builder's fold guard, and the builder's net regenerated from it at
/// its stations must be the stored net: degrees, knots and stations bit
/// for bit; poles within [`NET_ROUNDING`] of the stored net's largest
/// coordinate; weights within that rounding over the corner's size (a
/// weight is an arc's half-angle cosine, and a small arc far from the
/// origin rounds its weight more), which [`VERIFIABLE`] keeps under 1e-5;
/// either way round in `u`, as a mirrored placement stores it. Nothing
/// the record states sets a tolerance: the corner's size only ever refuses.
fn check(surface: &NurbsSurface, record: &BossCornerBall) -> Result<NurbsSurface, BlendError> {
    let mismatch = |reason| BlendError::UnrecordedCorner { reason };
    if !is_smooth_carrier(surface) {
        return Err(mismatch("its record describes a smooth carrier"));
    }
    let own = stations(surface);
    if own.len() != record.stations.len()
        || own
            .iter()
            .zip(&record.stations)
            .any(|(a, b)| a.to_bits() != b.to_bits())
    {
        return Err(mismatch("the carrier's stations are not its record's"));
    }
    let expected = regenerated_carrier(record).map_err(|error| match error {
        BlendError::UnrecordedCorner { .. } => error,
        _ => mismatch("its record generates no carrier"),
    })?;
    let bits = |a: &[f64], b: &[f64]| {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
    };
    if expected.degree_u() != surface.degree_u()
        || expected.degree_v() != surface.degree_v()
        || !bits(expected.knots_u(), surface.knots_u())
        || !bits(expected.knots_v(), surface.knots_v())
        || expected.control_points().len() != surface.control_points().len()
    {
        return Err(mismatch("the carrier's knots are not its record's"));
    }
    let rows = surface.control_points();
    let size = rows
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(0.0f64, f64::max);
    let corner = rows[0]
        .iter()
        .zip(&rows[2])
        .map(|(a, b)| (*a - *b).length())
        .fold(record.radius, f64::min);
    let tolerance = NET_ROUNDING * size;
    // Also refuses a non-finite net, and a corner with no extent.
    let verifiable = tolerance.is_finite()
        && corner.is_finite()
        && corner > 0.0
        && tolerance <= VERIFIABLE * corner;
    if !verifiable {
        return Err(mismatch("it lies too far from the origin to verify"));
    }
    let weight = (tolerance / corner).max(NET_ROUNDING);
    if same_net(surface, &expected, [0, 1, 2], tolerance, weight) {
        return Ok(expected);
    }
    if same_net(surface, &expected, [2, 1, 0], tolerance, weight) {
        let rows: Vec<Vec<Point3>> = expected.control_points().iter().rev().cloned().collect();
        let weights: Vec<Vec<f64>> = expected.weights().iter().rev().cloned().collect();
        return Ok(NurbsSurface::new(
            expected.degree_u(),
            expected.degree_v(),
            expected.knots_u().to_vec(),
            expected.knots_v().to_vec(),
            rows,
            weights,
        )?);
    }
    Err(mismatch("the carrier's net is not its record's"))
}

/// A recorded carrier placed by a similarity, its net checked against its
/// record and stored as the record regenerates it.
///
/// `placed` is the carrier's net mapped (rows reversed for a reflection, as a transform stores it) and
/// `record` its record mapped the same way. When the placed net passes the
/// reader's check against the placed record, the result is the net that
/// record regenerates, rows the way `placed` stores them, carrying the
/// record: the two differ only by the map's rounding, and storing the
/// regenerated net keeps a chain of placements from accumulating it.
/// Otherwise (another kind of record, a stale one, or a corner too far out
/// to verify) the result is `placed` without a record, as any rebuilt net
/// is. `placed` should carry no record of its own.
#[must_use]
pub fn placed_carrier(placed: NurbsSurface, record: SurfaceGenerator) -> NurbsSurface {
    let regenerated = match &record {
        SurfaceGenerator::BossCornerBall(ball) => check(&placed, ball),
        _ => return placed,
    };
    match regenerated {
        Ok(regenerated) => regenerated.with_generator(record),
        Err(_) => placed,
    }
}

/// The ruled station read of a recorded smooth corner carrier; `None` for
/// a degree-1 carrier, which keeps its own read.
///
/// # Errors
/// [`BlendError::UnrecordedCorner`] for a smooth carrier without a record,
/// or one its record does not describe.
#[allow(clippy::cast_precision_loss)]
pub(super) fn recorded_read(surface: &NurbsSurface) -> Result<Option<NurbsSurface>, BlendError> {
    let record = match surface.generator() {
        Some(SurfaceGenerator::BossCornerBall(record)) => record,
        Some(_) => {
            return Err(BlendError::UnrecordedCorner {
                reason: "its record is not a boss corner's",
            });
        }
        None if is_smooth_carrier(surface) => {
            return Err(BlendError::UnrecordedCorner {
                reason: "imported or rebuilt since it was fitted",
            });
        }
        None => return Ok(None),
    };
    check(surface, record)?;
    let stations = &record.stations;
    let spans = stations.len() - 1;
    let per_span = STATIONS.div_ceil(spans).max(1);
    let mut sections = Vec::with_capacity(spans * per_span + 1);
    for pair in stations.windows(2) {
        for step in 0..per_span {
            let v = (pair[1] - pair[0]).mul_add(step as f64 / per_span as f64, pair[0]);
            sections.push(recorded_section(record, v));
        }
    }
    let last = stations[spans];
    sections.push(recorded_section(record, last));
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
    // The read runs its arcs the way the carrier does: a mirrored placement
    // reverses the carrier's `u`, and its mirrored record its sections' sense.
    let start = surface.evaluate(surface.domain_u().0, stations[0]);
    if (start - points[2][0]).length() < (start - points[0][0]).length() {
        points.reverse();
        weights.reverse();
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
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use crate::equal_radius_boss_corner::{
        CornerFrame, recorded_carrier, regenerated_carrier, smooth_carrier,
    };
    use remus_math::frame::Frame3;
    use remus_math::vec::Vec3;

    fn frame(origin: [f64; 3]) -> CornerFrame {
        Frame3::from_normal(
            Point3::new(origin[0], origin[1], origin[2]),
            Vec3::new(1.0, 2.0, 3.0),
        )
        .unwrap()
        .into()
    }

    fn unrecorded(surface: &NurbsSurface) -> bool {
        matches!(
            recorded_read(surface),
            Err(BlendError::UnrecordedCorner { .. })
        )
    }

    /// A recorded carrier reads through ruled stations that keep its `v`,
    /// each the exact section its record regenerates: on the carrier's
    /// contacts within its target, of the ball's radius, and within the
    /// ruled family's chord error (plus the carrier's target) of the carrier
    /// between stations. The two
    /// tiny corners the round-3 review found refused by the former
    /// geometric reader's tolerance cap read too, and a ruled carrier keeps
    /// its own read.
    #[test]
    fn a_recorded_carrier_reads_through_its_exact_sections() {
        for (boss, radius, origin) in [
            (12.0, 1.0, [3.0, -7.0, 2.0]),
            (6.0, 4.0, [3.0, -7.0, 2.0]),
            (0.006, 0.005, [3.0, -7.0, 2.0]),
            (0.0036, 0.0003, [0.0, 0.0, 0.0]),
            (0.006, 0.005, [2e5, 2e5, 2e5]),
        ] {
            let what = format!("R{boss}/r{radius} at {origin:?}");
            let carrier = recorded_carrier(frame(origin), boss, radius).unwrap();
            let Some(SurfaceGenerator::BossCornerBall(record)) = carrier.generator() else {
                panic!("{what}: no record");
            };
            let ruled = recorded_read(&carrier).unwrap().unwrap();
            let rows = ruled.control_points();
            let n = rows[0].len();
            assert!(n > STATIONS, "{what}: {n} stations");
            let knots = ruled.knots_v();
            assert_eq!(knots.len(), n + 2);
            let rounding = 1e-12 * (origin[0].abs() + 4.0 * radius);
            for index in 0..n {
                let v = knots[index + 1];
                for u in [0.0, 1.0] {
                    let gap = (ruled.evaluate(u, v) - carrier.evaluate(u, v)).length();
                    assert!(
                        gap <= record.target + rounding,
                        "{what}: contact at {v}: {gap}"
                    );
                }
                let (start, end) = (rows[0][index], rows[2][index]);
                let weight = ruled.weights()[1][index];
                let middle = start + (end - start) * 0.5;
                let square = weight * weight;
                let centre = middle + (middle - rows[1][index]) * (square / (1.0 - square));
                let tolerance = radius * 1e-9 + rounding;
                assert!(
                    ((start - centre).length() - radius).abs() < tolerance
                        && ((end - centre).length() - radius).abs() < tolerance,
                    "{what}: station radius at {v}"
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
            assert!(
                worst < 2e-5f64.mul_add(radius, record.target + rounding),
                "{what}: {worst}"
            );
            assert!(recorded_read(&ruled).unwrap().is_none(), "{what}");
        }
    }

    /// A carrier placed by a similarity, its record placed with it, reads
    /// as the placed corner: rotated and scaled, and mirrored, whose
    /// carrier runs its `u` the other way (as a reflecting transform
    /// stores it). The read follows the carrier's `u`.
    #[test]
    fn a_placed_record_reads_its_placed_carrier() {
        let carrier = recorded_carrier(frame([3.0, -7.0, 2.0]), 6.0, 4.0).unwrap();
        let record = carrier.generator().unwrap();
        let (c, s) = (0.6f64, 0.8f64);
        for (linear, shift) in [
            (
                [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]],
                [5.0, 1.0, -2.0],
            ),
            (
                [[-2.5, 0.0, 0.0], [0.0, 2.5, 0.0], [0.0, 0.0, 2.5]],
                [0.0, 0.0, 0.0],
            ),
            (
                [[0.0, 0.5, 0.0], [0.5, 0.0, 0.0], [0.0, 0.0, 0.5]],
                [-1e3, 2e3, 7.0],
            ),
        ] {
            let vector = |v: Vec3| {
                let row = |r: [f64; 3]| r[0] * v.x() + r[1] * v.y() + r[2] * v.z();
                Vec3::new(row(linear[0]), row(linear[1]), row(linear[2]))
            };
            let point = |p: Point3| {
                let image = vector(Vec3::new(p.x(), p.y(), p.z()));
                Point3::new(
                    image.x() + shift[0],
                    image.y() + shift[1],
                    image.z() + shift[2],
                )
            };
            let a = vector(Vec3::new(1.0, 0.0, 0.0));
            let b = vector(Vec3::new(0.0, 1.0, 0.0));
            let mirrored = a.cross(b).dot(vector(Vec3::new(0.0, 0.0, 1.0))) < 0.0;
            let mut rows: Vec<Vec<Point3>> = carrier
                .control_points()
                .iter()
                .map(|row| row.iter().map(|&p| point(p)).collect())
                .collect();
            let mut weights = carrier.weights().to_vec();
            if mirrored {
                rows.reverse();
                weights.reverse();
            }
            let placed = NurbsSurface::new(
                carrier.degree_u(),
                carrier.degree_v(),
                carrier.knots_u().to_vec(),
                carrier.knots_v().to_vec(),
                rows,
                weights,
            )
            .unwrap();
            // Without its record, or with the unplaced one, it is refused.
            assert!(unrecorded(&placed));
            let stale = placed.clone().with_generator(record.clone());
            assert!(unrecorded(&stale));
            let moved = record.placed(point, vector).unwrap();
            let SurfaceGenerator::BossCornerBall(ball) = &moved else {
                panic!("a boss corner record")
            };
            let placed = placed.with_generator(moved.clone());
            let ruled = recorded_read(&placed).unwrap().unwrap();
            let rounding = NET_ROUNDING * 1e4;
            // At the stations the read holds the exact sections.
            for &v in &ball.stations {
                for u in [0.0, 1.0] {
                    let gap = (ruled.evaluate(u, v) - placed.evaluate(u, v)).length();
                    assert!(
                        gap <= ball.target + rounding,
                        "mirrored {mirrored}: ({u}, {v}) {gap}"
                    );
                }
            }
        }
    }

    /// The net a placed record regenerates is the placed net to rounding
    /// far inside [`NET_ROUNDING`] (measured worst 1.6e-15 of the net's
    /// size), over rotations, uniform scales from 1e-3 to 3.7, mirrors and
    /// far placements; and a carrier placed 64 times in a row, its record
    /// with it, still reads.
    #[test]
    fn placed_nets_match_their_regenerated_nets_to_rounding() {
        let mut worst = 0.0f64;
        for (boss, radius, origin) in [
            (12.0, 1.0, [3.0, -7.0, 2.0]),
            (6.0, 4.0, [3.0, -7.0, 2.0]),
            (0.006, 0.005, [2e5, 2e5, 2e5]),
            (0.0036, 0.0003, [0.0, 0.0, 0.0]),
            (6000.0, 5000.0, [1e3, 0.0, 0.0]),
        ] {
            let carrier = recorded_carrier(frame(origin), boss, radius).unwrap();
            let record = carrier.generator().unwrap();
            for angle in [0.3f64, 1.1, 2.9, -0.7] {
                for scale in [1.0f64, 0.25, 3.7, 1e-3, -1.0, -2.5] {
                    let (placed, _) = place(&carrier, record, angle, scale);
                    let expected = regenerated_carrier(placed_ball(&placed)).unwrap();
                    worst = worst.max(net_gap(&placed, &expected));
                    assert!(recorded_read(&placed).unwrap().is_some());
                }
            }
        }
        assert!(worst < NET_ROUNDING / 4.0, "{worst:e}");
        // Placing raw nets, the rounding accumulates (measured: 100 units
        // after 250 placements, 770 after 2000); `placed_carrier` stores the
        // regenerated net each time, so it never does.
        for (boss, radius, origin) in [
            (6.0, 4.0, [3.0, -7.0, 2.0]),
            (0.006, 0.005, [2e5, 2e5, 2e5]),
        ] {
            let mut carrier = recorded_carrier(frame(origin), boss, radius).unwrap();
            for step in 0..400u32 {
                let record = carrier.generator().unwrap().clone();
                let angle = 0.37 * f64::from(step);
                let scale = [-1.0, 1.1, 1.0 / 1.1, 1.0][step as usize % 4];
                let (placed, moved) = place(&carrier, &record, angle, scale);
                let raw = placed.with_control_points(placed.control_points().to_vec());
                carrier = placed_carrier(raw.unwrap(), moved);
                let expected = regenerated_carrier(placed_ball(&carrier)).unwrap();
                assert!(net_gap(&carrier, &expected) == 0.0, "{step}");
            }
            assert!(recorded_read(&carrier).unwrap().is_some());
        }
    }

    /// `carrier` and its record placed by a rotation about two axes, a
    /// uniform scale (a negative one mirrors) and a shift.
    fn place(
        carrier: &NurbsSurface,
        record: &SurfaceGenerator,
        angle: f64,
        scale: f64,
    ) -> (NurbsSurface, SurfaceGenerator) {
        let (s, c) = angle.sin_cos();
        let shift = [137.0 * scale, -41.0, 73.0 * scale];
        let vector = |v: Vec3| {
            let a = Vec3::new(c * v.x() - s * v.y(), s * v.x() + c * v.y(), v.z());
            let b = Vec3::new(a.x(), c * a.y() - s * a.z(), s * a.y() + c * a.z());
            Vec3::new(b.x() * scale, b.y() * scale.abs(), b.z() * scale.abs())
        };
        let point = |p: Point3| {
            let image = vector(Vec3::new(p.x(), p.y(), p.z()));
            Point3::new(
                image.x() + shift[0],
                image.y() + shift[1],
                image.z() + shift[2],
            )
        };
        let mut rows: Vec<Vec<Point3>> = carrier
            .control_points()
            .iter()
            .map(|row| row.iter().map(|&p| point(p)).collect())
            .collect();
        let mut weights = carrier.weights().to_vec();
        if scale < 0.0 {
            // A mirror reverses the carrier's `u`, as a transform stores it.
            rows.reverse();
            weights.reverse();
        }
        let moved = record.placed(point, vector).unwrap();
        let placed = NurbsSurface::new(
            carrier.degree_u(),
            carrier.degree_v(),
            carrier.knots_u().to_vec(),
            carrier.knots_v().to_vec(),
            rows,
            weights,
        )
        .unwrap()
        .with_generator(moved.clone());
        (placed, moved)
    }

    fn placed_ball(surface: &NurbsSurface) -> &BossCornerBall {
        let Some(SurfaceGenerator::BossCornerBall(ball)) = surface.generator() else {
            panic!("a boss corner record")
        };
        ball
    }

    /// The largest pole gap between `surface` and `expected`, either way
    /// round in `u`, over the surface's largest coordinate.
    fn net_gap(surface: &NurbsSurface, expected: &NurbsSurface) -> f64 {
        let rows = surface.control_points();
        let size = rows
            .iter()
            .flatten()
            .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
            .fold(0.0f64, f64::max);
        let gap = |order: [usize; 3]| {
            let mut gap = 0.0f64;
            for (row, &source) in order.iter().enumerate() {
                for (a, b) in rows[row].iter().zip(&expected.control_points()[source]) {
                    gap = gap.max((*a - *b).length());
                }
            }
            gap / size
        };
        gap([0, 1, 2]).min(gap([2, 1, 0]))
    }

    /// A persisted record is untrusted: it cannot widen its own check. A
    /// valid corner's record with its origin moved 1 along the boss axis
    /// and a target of 2 (so the former reader, which took its tolerance
    /// from the target, accepted it and returned ball centres 1 off the
    /// carrier) is refused: the net it regenerates is not the carrier's.
    #[test]
    fn a_record_cannot_set_its_own_tolerance() {
        let carrier = recorded_carrier(frame([3.0, -7.0, 2.0]), 12.0, 1.0).unwrap();
        let mut ball = placed_ball(&carrier).clone();
        ball.origin = ball.origin + ball.z * 1.0;
        ball.target = 2.0;
        let lying = SurfaceGenerator::BossCornerBall(ball);
        assert!(SurfaceGenerator::from_values(&lying.to_values()).is_some());
        let surface = carrier.with_generator(lying);
        assert!(matches!(
            recorded_read(&surface),
            Err(BlendError::UnrecordedCorner {
                reason: "the carrier's net is not its record's"
            })
        ));
    }

    /// A local edit between any sampled sections is seen: the middle-row
    /// pole whose support is the second and third spans only (well clear of
    /// the first, middle and last stations and spans the former reader
    /// spot-checked, there being more than eight) moved by 1e-3 and handed
    /// its old record back is refused, and so is its weight nudged on its
    /// own.
    #[test]
    fn a_local_net_edit_under_an_old_record_is_refused() {
        let carrier = recorded_carrier(frame([0.0, 0.0, 0.0]), 12.0, 1.0).unwrap();
        let record = carrier.generator().unwrap().clone();
        assert!(stations(&carrier).len() > 9);
        let knots = carrier.knots_v();
        assert!(knots[5] > knots[3] && knots[9] < knots[4 + 2 * 4]);
        let mut net = carrier.control_points().to_vec();
        net[1][5] = net[1][5] + Vec3::new(0.0, 0.0, 1e-3);
        let edited = carrier.with_control_points(net).unwrap();
        assert!(matches!(
            recorded_read(&edited.with_generator(record.clone())),
            Err(BlendError::UnrecordedCorner {
                reason: "the carrier's net is not its record's"
            })
        ));
        // A middle weight alone, nudged 1e-6, is seen too.
        let mut weights = carrier.weights().to_vec();
        weights[1][5] *= 1.0 + 1e-6;
        let reweighted = NurbsSurface::new(
            carrier.degree_u(),
            carrier.degree_v(),
            carrier.knots_u().to_vec(),
            carrier.knots_v().to_vec(),
            carrier.control_points().to_vec(),
            weights,
        )
        .unwrap();
        assert!(matches!(
            recorded_read(&reweighted.with_generator(record)),
            Err(BlendError::UnrecordedCorner {
                reason: "the carrier's net is not its record's"
            })
        ));
    }

    /// A middle weight is dimensionless: one set to 100 under its old record
    /// is refused near the origin, and for the tiny corner at (2e5, 2e5,
    /// 2e5), where pole rounding is largest against the corner's size.
    #[test]
    fn a_weight_set_to_a_hundred_is_refused_near_and_far() {
        for (boss, radius, origin) in [
            (12.0, 1.0, [0.0, 0.0, 0.0]),
            (0.006, 0.005, [2e5, 2e5, 2e5]),
        ] {
            let carrier = recorded_carrier(frame(origin), boss, radius).unwrap();
            let record = carrier.generator().unwrap().clone();
            let mut weights = carrier.weights().to_vec();
            weights[1][5] = 100.0;
            let reweighted = NurbsSurface::new(
                carrier.degree_u(),
                carrier.degree_v(),
                carrier.knots_u().to_vec(),
                carrier.knots_v().to_vec(),
                carrier.control_points().to_vec(),
                weights,
            )
            .unwrap();
            assert!(matches!(
                recorded_read(&reweighted.with_generator(record)),
                Err(BlendError::UnrecordedCorner {
                    reason: "the carrier's net is not its record's"
                })
            ));
        }
    }

    /// Pole rounding grows with the distance from the origin, the corner's
    /// size does not: an R0.006 / R0.005 corner near (2e9, 2e9, 2e9), where
    /// `f64` resolves its coordinates to about 4e-7 (a former tolerance of
    /// 1e-11 of the coordinate let a pole move by the whole ball radius),
    /// is refused as it is, with a pole moved by its ball radius and with a
    /// middle weight set to 100, and a placement there keeps no record. At (2e5, 2e5, 2e5) it reads.
    #[test]
    fn a_corner_too_far_out_to_verify_is_refused() {
        let far = |origin: f64| {
            let near = recorded_carrier(frame([0.0, 0.0, 0.0]), 0.006, 0.005).unwrap();
            let record = near.generator().unwrap();
            let shift = Vec3::new(origin, origin, origin);
            let rows = near
                .control_points()
                .iter()
                .map(|row| row.iter().map(|&p| p + shift).collect())
                .collect();
            let moved = record.placed(|p| p + shift, |v| v).unwrap();
            (near.with_control_points(rows).unwrap(), moved)
        };
        let (placed, moved) = far(2e5);
        let carrier = placed_carrier(placed, moved);
        assert!(carrier.generator().is_some());
        assert!(recorded_read(&carrier).unwrap().is_some());
        let (placed, moved) = far(2e9);
        assert!(
            placed_carrier(placed.clone(), moved.clone())
                .generator()
                .is_none()
        );
        let too_far = |read| {
            matches!(
                read,
                Err(BlendError::UnrecordedCorner {
                    reason: "it lies too far from the origin to verify"
                })
            )
        };
        let stored = placed.clone().with_generator(moved.clone());
        assert!(too_far(recorded_read(&stored)));
        let mut net = placed.control_points().to_vec();
        net[1][5] = net[1][5] + Vec3::new(0.005, 0.0, 0.0);
        let edited = placed.with_control_points(net).unwrap();
        assert!(too_far(recorded_read(
            &edited.with_generator(moved.clone())
        )));
        // ...and with a middle weight set to 100, which the former weight
        // bound (that tolerance over a chord of 1e-2) let through.
        let mut weights = placed.weights().to_vec();
        weights[1][5] = 100.0;
        let reweighted = NurbsSurface::new(
            placed.degree_u(),
            placed.degree_v(),
            placed.knots_u().to_vec(),
            placed.knots_v().to_vec(),
            placed.control_points().to_vec(),
            weights,
        )
        .unwrap();
        assert!(too_far(recorded_read(&reweighted.with_generator(moved))));
    }

    /// A placement does not launder a stale record: a net edited under its
    /// old record, placed with it, keeps no record.
    #[test]
    fn a_placement_drops_a_record_its_net_does_not_match() {
        let carrier = recorded_carrier(frame([3.0, -7.0, 2.0]), 12.0, 1.0).unwrap();
        let record = carrier.generator().unwrap().clone();
        let mut net = carrier.control_points().to_vec();
        net[1][5] = net[1][5] + Vec3::new(0.0, 0.0, 1e-3);
        let edited = carrier.with_control_points(net).unwrap();
        let (placed, moved) = place(&edited, &record, 0.7, -1.5);
        let raw = placed.with_control_points(placed.control_points().to_vec());
        assert!(placed_carrier(raw.unwrap(), moved).generator().is_none());
    }

    /// Restored provenance passes the builder's fold guard: the R0.000495481
    /// / R0.005 fit, which the builder refuses because its rolling-ball
    /// surface folds, stored with a record that regenerates it exactly, is
    /// refused rather than read as a folded family.
    #[test]
    fn a_restored_record_of_a_folding_corner_is_refused() {
        let (boss, radius) = (0.000_495_481, 0.005);
        let frame3 =
            Frame3::from_normal(Point3::new(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, 3.0)).unwrap();
        assert!(recorded_carrier(frame3.into(), boss, radius).is_err());
        let folded = smooth_carrier(frame3.into(), boss, radius).unwrap();
        let record = SurfaceGenerator::BossCornerBall(BossCornerBall {
            origin: frame3.origin,
            x: frame3.x,
            y: frame3.y,
            z: frame3.z,
            boss_radius: boss,
            radius,
            target: 1e-7,
            stations: stations(&folded),
        });
        let record = SurfaceGenerator::from_values(&record.to_values()).unwrap();
        assert!(matches!(
            recorded_read(&folded.with_generator(record)),
            Err(BlendError::UnrecordedCorner {
                reason: "its record describes a folding corner"
            })
        ));
    }

    /// A record is checked against the face it travels with: a carrier
    /// whose net moved, or that holds another corner's record, is refused.
    #[test]
    fn a_record_that_does_not_describe_its_carrier_is_refused() {
        let carrier = recorded_carrier(frame([0.0, 0.0, 0.0]), 12.0, 1.0).unwrap();
        let record = carrier.generator().unwrap().clone();
        // A moved net drops the record itself...
        let mut net = carrier.control_points().to_vec();
        let n = net[1].len();
        net[1][n / 2] = net[1][n / 2] + Vec3::new(0.0, 0.0, 1e-3);
        let moved = carrier.with_control_points(net).unwrap();
        assert!(moved.generator().is_none());
        assert!(unrecorded(&moved));
        // ...and handed it back, the regenerated net sees the move.
        assert!(unrecorded(&moved.with_generator(record)));
        // Another corner's record on this carrier.
        let other = recorded_carrier(frame([0.0, 0.0, 0.0]), 12.0, 1.1).unwrap();
        let foreign = carrier
            .with_control_points(carrier.control_points().to_vec())
            .unwrap()
            .with_generator(other.generator().unwrap().clone());
        assert!(unrecorded(&foreign));
    }

    /// Carriers no builder qualified carry no record and are refused, the
    /// reader no longer judging their shape: the smooth fit of a valid
    /// corner rebuilt without its record (as a STEP import is), the R0.099
    /// / R1 and R0.000495481 / R0.005 corners that fold (the builder
    /// refuses them before fitting), and the bad surfaces of earlier review
    /// rounds below.
    #[test]
    fn carriers_without_a_record_are_refused() {
        let frame = frame([3.0, -7.0, 2.0]);
        assert!(unrecorded(&smooth_carrier(frame, 12.0, 1.0).unwrap()));
        for (boss, radius) in [(0.099, 1.0), (0.000_495_481, 0.005)] {
            assert!(
                recorded_carrier(frame, boss, radius).is_err(),
                "R{boss}/r{radius}"
            );
            let folded = smooth_carrier(frame, boss, radius).unwrap();
            assert!(unrecorded(&folded), "R{boss}/r{radius}");
        }
    }

    /// A quarter cone whose section radius runs from `scale` to `1.2 *
    /// scale`, its linear net degree-elevated to cubic in V, has the smooth
    /// carrier's shape (degree (2, 3), unit contact weights, clamped knots).
    /// The former reader snapped it to one radius at scale 1, and at scale
    /// 1e-6 its scaled tolerances accepted it. Without a record it is
    /// refused at both.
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
            assert!(unrecorded(&cone), "scale {scale}");
        }
    }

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

    /// The exact unit quarter cylinder along Z whose height runs back on
    /// itself (`z' = (v - 0.2)(v - 0.4)`), so it folds over at `v = 0.2`
    /// and `v = 0.4`: the former reader's fold margin flipped sign with its
    /// divisor and read it. Without a record it is refused.
    #[test]
    fn a_cylinder_folding_back_on_itself_is_refused() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        // z(v) = v³/3 - 0.3 v² + 0.08 v as one cubic Bezier piece.
        let z = [
            0.0,
            0.08 / 3.0,
            0.08 * 2.0 / 3.0 - 0.1,
            1.0 / 3.0 - 0.3 + 0.08,
        ];
        let row = |x: f64, y: f64| z.iter().map(|&h| Point3::new(x, y, h)).collect::<Vec<_>>();
        let folded = NurbsSurface::new(
            2,
            3,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![row(1.0, 0.0), row(1.0, 1.0), row(0.0, 1.0)],
            vec![vec![1.0; 4], vec![w; 4], vec![1.0; 4]],
        )
        .unwrap();
        let height = |v: f64| folded.evaluate(0.5, v).z();
        let exact = |v: f64| (v * v * v) / 3.0 - 0.3 * v * v + 0.08 * v;
        for v in [0.1, 0.3, 0.7] {
            assert!((height(v) - exact(v)).abs() < 1e-14, "{v}");
        }
        assert!(height(0.3) < height(0.2) && height(0.4) < height(0.3));
        assert!(is_smooth_carrier(&folded));
        assert!(unrecorded(&folded));
    }

    /// A sweep assembled as the fit assembles a carrier (512 cubic Hermite
    /// spans, double interior knots), exact unit quarter circles at every
    /// knot but swelling to radius 1.1 inside its spans: the former reader,
    /// checking knots alone, read it as radius 1. Without a record it is
    /// refused.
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
        let mut bulge = 0.0f64;
        for k in 0..spans {
            let knot = f64::from(k) * step;
            let p = sweep.evaluate(0.5, knot);
            assert!((p.x().hypot(p.y()) - 1.0).abs() < 1e-12, "knot {k}");
            let p = sweep.evaluate(0.5, (0.5f64).mul_add(step, knot));
            bulge = bulge.max(p.x().hypot(p.y()) - 1.0);
        }
        assert!(bulge > 0.05, "{bulge}");
        assert!(unrecorded(&sweep));
    }
}
