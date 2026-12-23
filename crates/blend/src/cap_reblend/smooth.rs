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
//! it while it verifies ([`placed_carrier`]; the placed net is always the
//! transformed one), STEP export writes it as a Remus property of the
//! surface while it verifies ([`verified_corner_record`]) and STEP import
//! attaches it again only when it verifies against the imported net,
//! and any rebuilt net (an edit, a refit, an import from a file that does
//! not carry it) starts without it. A persisted record is untrusted input: it is trusted only when the
//! builder's whole net, regenerated from it, is the stored net (degrees and
//! knots bit for bit; every pole within 64 units in the last place of the
//! stored net's largest coordinate, as a 3D distance; weights within what
//! moves the surface by 64 more; each widened for earlier placements'
//! rounding to 1e-6 of the corner's size, that widening capped at 1e-8, a
//! tenth of the linear tolerance; the stored surface so bounded
//! within 1e-5 of the corner's own size, or the corner is refused; never to
//! anything the record states), and when its rolling-ball surface passes
//! the builder's fold guard. A placement checks the record at the source
//! first, without that allowance, then the placed net against the placed
//! record, and drops a record that fails either. A smooth carrier without a
//! record, or with one that fails either check, is refused with
//! [`BlendError::UnrecordedCorner`]. Degree-1 carriers keep their own read.

use remus_math::nurbs::generator::{BossCornerBall, SurfaceGenerator};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;

use crate::BlendError;
use crate::equal_radius_boss_corner::{recorded_section, regenerated_carrier};

/// Ruled stations a smooth carrier is read through, at least.
const STATIONS: usize = 512;
/// Distance allowed between a stored pole and the pole its record
/// regenerates, in units in the last place (`ulp`) of the coordinates the
/// net was rounded at: a carrier placed by a similarity and its placed
/// record are each rounded their own way (measured: under 10 units).
const POLE_ULPS: f64 = 64.0;
/// The surface displacement a weight's rounding may cause, in the same
/// units. A weight comes from a section's chord in world coordinates, so a
/// small arc far from the origin rounds it most (measured: under 8 units).
const WEIGHT_ULPS: f64 = 64.0;
/// The fraction of the corner's own size (its smallest stored arc chord,
/// or its ball radius if smaller) within which the check must bound the
/// stored surface: a corner whose coordinates are too coarse for that
/// ([`POLE_ULPS`] plus [`WEIGHT_ULPS`] past it) is refused, since they
/// cannot tell its record's surface from an edited one. It matches the
/// ruled read's own accuracy (2e-5 of the radius); an R0.005 corner reads
/// out to about 2e6 from the origin.
const VERIFIABLE: f64 = 1e-5;
/// The rounding a stored corner may carry from earlier placements, as a
/// fraction of the corner's size, beyond its own coordinates' rounding
/// (each of poles and weights), and never more than [`HISTORY_CAP`]. A
/// corner moved toward the origin keeps the rounding of the coordinates it
/// came from: measured 9.3e-12 for a corner moved from (2e5, 2e5, 2e5) to
/// the origin, 1e-9 for one scaled in from 2e6.
const HISTORY: f64 = 1e-6;
/// The most [`HISTORY`] widens the reader's allowance by, in model units: a
/// tenth of the kernel's 1e-7 linear tolerance. It caps only that extra
/// widening: the ordinary allowance of [`POLE_ULPS`] and [`WEIGHT_ULPS`]
/// units at the stored coordinates still applies on top, and far from the
/// origin it is the larger (9.5e-7 near x = 2^27, so a corner there whose
/// every pole is moved 34 units, 5.07e-7, still reads). Near the origin,
/// where those units are tiny, a record whose origin alone is shifted 5e-7
/// with no move is refused. The whole allowance, the ordinary one plus
/// this widening (at most `min(1e-6 * size, 1e-8)`), stays within
/// [`VERIFIABLE`] of the corner's size, so every kept record bounds the
/// stored surface within that of its own.
const HISTORY_CAP: f64 = 1e-8;

/// The spacing of `f64` values at `x`.
fn ulp(x: f64) -> f64 {
    let x = x.abs();
    x.next_up() - x
}

/// The largest coordinate of `surface`'s poles.
fn net_size(surface: &NurbsSurface) -> f64 {
    surface
        .control_points()
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(0.0f64, f64::max)
}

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

/// Whether the surface of `surface`'s net, its rows in `order`, lies
/// within `pole + moved` of the surface of `expected`'s: every pole within
/// `pole` (3D distance) of `expected`'s, and every weight close enough
/// that it moves the surface by at most `moved`.
///
/// A point of either surface is a convex combination of its poles whose
/// coefficients (non-negative basis values times positive weights,
/// normalized) differ between the two by at most `2e / (1 - e)` in sum,
/// where `e` is the largest relative weight difference: the weights move
/// the surface by at most that times `reach`, which bounds every expected
/// pole's distance from the stored net's box centre.
fn same_surface(
    surface: &NurbsSurface,
    expected: &NurbsSurface,
    order: [usize; 3],
    pole: f64,
    moved: f64,
    reach: f64,
) -> bool {
    // `2e / (1 - e) * reach <= moved` exactly when `e` is at most this.
    let weight = moved / (2.0 * reach + moved);
    let (rows, weights) = (surface.control_points(), surface.weights());
    let (own_rows, own_weights) = (expected.control_points(), expected.weights());
    order.iter().enumerate().all(|(row, &source)| {
        rows[row].len() == own_rows[source].len()
            && weights[row].len() == own_weights[source].len()
            && rows[row]
                .iter()
                .zip(&own_rows[source])
                .all(|(a, b)| (*a - *b).length() <= pole)
            && weights[row]
                .iter()
                .zip(&own_weights[source])
                .all(|(a, b)| *b > 0.0 && (a - b).abs() <= weight * b)
    })
}

/// Refuses unless `surface` is the carrier `record` generates, to the
/// rounding of coordinates whose spacing is `unit` (and, with `history`,
/// earlier placements' rounding: [`HISTORY`], at most [`HISTORY_CAP`]).
///
/// The record must pass the builder's fold guard, and the builder's net
/// regenerated from it at its stations must be the stored net: degrees,
/// knots and stations bit for bit; every pole within [`POLE_ULPS`] units
/// (3D distance); every weight within what moves the surface by
/// [`WEIGHT_ULPS`] units ([`same_surface`]); either way round in `u`, as a
/// mirrored placement stores it. The stored surface then lies within those
/// two allowances of the record's, and the units must be within
/// [`VERIFIABLE`] of the corner's size. Nothing the record states sets a
/// tolerance: the corner's size only ever refuses, or bounds [`HISTORY`].
fn check(
    surface: &NurbsSurface,
    record: &BossCornerBall,
    unit: f64,
    history: bool,
) -> Result<(), BlendError> {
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
    let corner = rows[0]
        .iter()
        .zip(&rows[2])
        .map(|(a, b)| (*a - *b).length())
        .fold(record.radius, f64::min);
    let (mut pole, mut moved) = (POLE_ULPS * unit, WEIGHT_ULPS * unit);
    let verifiable = (pole + moved).is_finite()
        && corner.is_finite()
        && corner > 0.0
        && pole + moved <= VERIFIABLE * corner;
    if !verifiable {
        return Err(mismatch("it lies too far from the origin to verify"));
    }
    if history {
        let extra = (HISTORY * corner).min(HISTORY_CAP);
        pole = pole.max(extra);
        moved = moved.max(extra);
    }
    let (low, high) = rows.iter().flatten().fold(
        ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
        |(low, high), p| {
            (
                [low[0].min(p.x()), low[1].min(p.y()), low[2].min(p.z())],
                [high[0].max(p.x()), high[1].max(p.y()), high[2].max(p.z())],
            )
        },
    );
    let centre = Point3::new(
        f64::midpoint(low[0], high[0]),
        f64::midpoint(low[1], high[1]),
        f64::midpoint(low[2], high[2]),
    );
    let reach = rows
        .iter()
        .flatten()
        .map(|p| (*p - centre).length())
        .fold(0.0f64, f64::max)
        + pole;
    if same_surface(surface, &expected, [0, 1, 2], pole, moved, reach)
        || same_surface(surface, &expected, [2, 1, 0], pole, moved, reach)
    {
        Ok(())
    } else {
        Err(mismatch("the carrier's net is not its record's"))
    }
}

/// A recorded carrier placed by a similarity: `placed`, with `record` kept
/// only while it verifies.
///
/// `source` is the carrier before the map, with its record; `placed` its
/// net mapped (rows reversed for a reflection, as a transform stores it),
/// without a record; `record` the source's record mapped the same way; and
/// `scale` the map's scale factor. The placed net is always the one
/// returned, so the face moves exactly as its edges do. The record is kept
/// only when
///
/// 1. it describes the source's net to the source's own rounding (no
///    earlier placement's): a stale record is dropped, never carried on;
/// 2. the placed record describes the placed net to the rounding of the
///    source's coordinates as the map scales it, or the placed net's own,
///    whichever is coarser (a map rounds at both ends);
/// 3. and the reader accepts it where it now stands.
///
/// A dropped record makes the next cap edit through the corner refuse
/// (`UnrecordedCorner`), which is the safe outcome: after a long chain of
/// placements, a record whose net has drifted is dropped. Rounding can add
/// up over such a chain; a kept record still bounds the stored surface
/// within 1e-5 of the corner's size: 64 units at its coordinates (poles
/// and weights each) plus a widening for earlier placements of at most
/// `min(1e-6 * size, 1e-8)`.
#[must_use]
pub fn placed_carrier(
    source: &NurbsSurface,
    placed: NurbsSurface,
    record: SurfaceGenerator,
    scale: f64,
) -> NurbsSurface {
    let (Some(SurfaceGenerator::BossCornerBall(own)), SurfaceGenerator::BossCornerBall(ball)) =
        (source.generator(), &record)
    else {
        return placed;
    };
    let own_unit = ulp(net_size(source));
    let placed_unit = ulp(net_size(&placed));
    let verified = check(source, own, own_unit, false).is_ok()
        && check(
            &placed,
            ball,
            (scale.abs() * own_unit).max(placed_unit),
            false,
        )
        .is_ok()
        && check(&placed, ball, placed_unit, true).is_ok();
    if verified {
        placed.with_generator(record)
    } else {
        placed
    }
}

/// The boss-corner record `surface` carries, when the reader trusts it.
///
/// The record must regenerate the stored carrier under the same check
/// `recorded_read` makes before it reads the corner (the fold guard, then
/// the whole regenerated net against the stored one, with the same
/// allowances). `None` for a surface without a boss-corner record, or one
/// whose record does not describe it (a stale or edited record, which the
/// codecs keep as stored).
#[must_use]
pub fn verified_corner_record(surface: &NurbsSurface) -> Option<&BossCornerBall> {
    let Some(SurfaceGenerator::BossCornerBall(record)) = surface.generator() else {
        return None;
    };
    check(surface, record, ulp(net_size(surface)), true)
        .is_ok()
        .then_some(record)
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
    check(surface, record, ulp(net_size(surface)), true)?;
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
            let scale = vector(Vec3::new(1.0, 0.0, 0.0)).length();
            let placed = placed_carrier(&carrier, placed, moved.clone(), scale);
            assert!(placed.generator().is_some(), "mirrored {mirrored}");
            let ruled = recorded_read(&placed).unwrap().unwrap();
            let rounding = 1e-12;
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
    /// well inside [`POLE_ULPS`] and [`WEIGHT_ULPS`], counted in units of the
    /// larger of the two placements' coordinates (measured worst: 9.5 and
    /// 7.1 units), over rotations, uniform scales from 1e-3 to 3.7,
    /// mirrors and far placements, and every placement keeps its record.
    /// A chain of 400 placements keeps the transformed net every time (the
    /// face moves as its edges do) and keeps its record only while it
    /// verifies: once the chain's rounding outgrows the check, the record
    /// is dropped, never left stale.
    #[test]
    fn placed_nets_match_their_regenerated_nets_to_rounding() {
        let (mut poles, mut weights) = (0.0f64, 0.0f64);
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
                    let (placed, moved) = place(&carrier, record, angle, scale);
                    let (pole, weight) = rounding_units(&carrier, &placed, &moved, scale);
                    poles = poles.max(pole);
                    weights = weights.max(weight);
                    let stored = placed_carrier(&carrier, placed, moved, scale.abs());
                    assert!(stored.generator().is_some(), "{radius} {angle} {scale}");
                    assert!(recorded_read(&stored).unwrap().is_some());
                }
            }
        }
        assert!(
            poles < POLE_ULPS / 4.0 && weights < WEIGHT_ULPS / 4.0,
            "{poles} {weights}"
        );
        for (boss, radius, origin) in [
            (6.0, 4.0, [3.0, -7.0, 2.0]),
            (0.006, 0.005, [2e5, 2e5, 2e5]),
        ] {
            let mut carrier = recorded_carrier(frame(origin), boss, radius).unwrap();
            let mut kept = 0u32;
            for step in 0..400u32 {
                let Some(record) = carrier.generator().cloned() else {
                    break;
                };
                let angle = 0.37 * f64::from(step);
                let scale = [-1.0, 1.1, 1.0 / 1.1, 1.0][step as usize % 4];
                let (placed, moved) = place(&carrier, &record, angle, scale);
                carrier = placed_carrier(&carrier, placed.clone(), moved, scale.abs());
                assert_eq!(carrier.control_points(), placed.control_points());
                assert_eq!(carrier.weights(), placed.weights());
                if carrier.generator().is_some() {
                    assert!(recorded_read(&carrier).unwrap().is_some(), "{step}");
                    kept += 1;
                } else {
                    assert!(unrecorded(&carrier));
                }
            }
            // The first placements are always within the check.
            assert!(kept >= 16, "{radius}: {kept}");
        }
    }

    /// How far `placed` (without a record) is from the net `moved`
    /// regenerates, in units in the last place of the larger of `source`'s
    /// and `placed`'s coordinates: the largest pole distance, and the
    /// surface displacement its weights' differences bound.
    fn rounding_units(
        source: &NurbsSurface,
        placed: &NurbsSurface,
        moved: &SurfaceGenerator,
        scale: f64,
    ) -> (f64, f64) {
        let SurfaceGenerator::BossCornerBall(ball) = moved else {
            panic!("a boss corner record")
        };
        let unit = (scale.abs() * ulp(net_size(source))).max(ulp(net_size(placed)));
        let expected = regenerated_carrier(ball).unwrap();
        let rows = placed.control_points();
        let measure = |order: [usize; 3]| {
            let (mut pole, mut relative) = (0.0f64, 0.0f64);
            for (row, &from) in order.iter().enumerate() {
                for (a, b) in rows[row].iter().zip(&expected.control_points()[from]) {
                    pole = pole.max((*a - *b).length());
                }
                for (a, b) in placed.weights()[row].iter().zip(&expected.weights()[from]) {
                    relative = relative.max((a - b).abs() / b);
                }
            }
            (pole, relative)
        };
        let ((pole, relative), _) = [[0, 1, 2], [2, 1, 0]]
            .map(|order| (measure(order), order))
            .into_iter()
            .min_by(|a, b| a.0.0.total_cmp(&b.0.0))
            .unwrap();
        let (low, high) = rows.iter().flatten().fold(
            ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
            |(low, high), p| {
                (
                    [low[0].min(p.x()), low[1].min(p.y()), low[2].min(p.z())],
                    [high[0].max(p.x()), high[1].max(p.y()), high[2].max(p.z())],
                )
            },
        );
        let middle = Point3::new(
            f64::midpoint(low[0], high[0]),
            f64::midpoint(low[1], high[1]),
            f64::midpoint(low[2], high[2]),
        );
        let reach = rows
            .iter()
            .flatten()
            .map(|p| (*p - middle).length())
            .fold(0.0f64, f64::max);
        (
            pole / unit,
            2.0 * relative / (1.0 - relative) * reach / unit,
        )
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
        .unwrap();
        (placed, moved)
    }

    fn placed_ball(surface: &NurbsSurface) -> &BossCornerBall {
        let Some(SurfaceGenerator::BossCornerBall(ball)) = surface.generator() else {
            panic!("a boss corner record")
        };
        ball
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
            (near.with_control_points(rows).unwrap(), moved, near)
        };
        let (placed, moved, near) = far(2e5);
        let carrier = placed_carrier(&near, placed, moved, 1.0);
        assert!(carrier.generator().is_some());
        assert!(recorded_read(&carrier).unwrap().is_some());
        let (placed, moved, near) = far(2e9);
        assert!(
            placed_carrier(&near, placed.clone(), moved.clone(), 1.0)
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

    /// `carrier`'s net translated by `shift`, without a record, and its
    /// record translated with it.
    fn translated(carrier: &NurbsSurface, shift: Vec3) -> (NurbsSurface, SurfaceGenerator) {
        let rows = carrier
            .control_points()
            .iter()
            .map(|row| row.iter().map(|&p| p + shift).collect())
            .collect();
        let net = carrier.with_control_points(rows).unwrap();
        let moved = carrier.generator().unwrap().placed(|p| p + shift, |v| v);
        (net, moved.unwrap())
    }

    /// A placement rounds at both ends: an R0.006 / R0.005 corner at
    /// (2e5, 2e5, 2e5) translated to the origin carries rounding of 2e5's
    /// coordinates (the review found a contact pole's z at
    /// 0.010000000009313226 against the regenerated 0.01), far past what the
    /// origin's own resolution allows. Checked to the larger of the two, it keeps its record, and
    /// reads at the origin.
    #[test]
    fn a_corner_moved_back_to_the_origin_keeps_its_record() {
        let far = recorded_carrier(frame([2e5, 2e5, 2e5]), 0.006, 0.005).unwrap();
        let (net, moved) = translated(&far, Vec3::new(-2e5, -2e5, -2e5));
        let SurfaceGenerator::BossCornerBall(ball) = &moved else {
            panic!("a boss corner record")
        };
        // The destination alone would refuse it.
        assert!(check(&net, ball, ulp(net_size(&net)), false).is_err());
        let stored = placed_carrier(&far, net, moved.clone(), 1.0);
        assert!(stored.generator().is_some());
        assert!(recorded_read(&stored).unwrap().is_some());
    }

    /// The record is checked where it was: a corner near the origin whose
    /// record's frame stands 1e-9 high is refused there, and moving it out
    /// to (2e5, 2e5, 2e5), where 1e-9 is within the coordinates' rounding,
    /// does not launder it. The record is dropped and the placed net kept
    /// as the transform made it, so the face still meets its edges.
    #[test]
    fn a_stale_record_moved_away_from_the_origin_is_dropped() {
        let near = recorded_carrier(frame([0.0, 0.0, 0.0]), 0.006, 0.005).unwrap();
        let mut ball = placed_ball(&near).clone();
        ball.origin = ball.origin + Vec3::new(0.0, 0.0, 1e-9);
        let stale = near.with_generator(SurfaceGenerator::BossCornerBall(ball.clone()));
        // Its own coordinates' rounding refuses it (the reader's history
        // allowance, 5e-9 here, is not extended to a placement's source).
        assert!(check(&stale, &ball, ulp(net_size(&stale)), false).is_err());
        let (net, moved) = translated(&stale, Vec3::new(2e5, 2e5, 2e5));
        let SurfaceGenerator::BossCornerBall(moved_ball) = &moved else {
            panic!("a boss corner record")
        };
        // At the destination alone, the stale record would pass.
        assert!(check(&net, moved_ball, ulp(net_size(&net)), false).is_ok());
        let stored = placed_carrier(&stale, net.clone(), moved, 1.0);
        assert!(stored.generator().is_none());
        assert_eq!(stored.control_points(), net.control_points());
    }

    /// The bound is a 3D distance true to the corner's size. The R0.006 /
    /// R0.005 corner at (3e6, 3e6, 3e6), where 90 units on every coordinate
    /// moved the surface by 1.45e-5 of its size and still read, is refused:
    /// its coordinates cannot resolve 1e-5 of it. An R12 / R1 corner there
    /// reads; 90 units on every coordinate of every pole (156 units in 3D,
    /// 7.3e-8) is past its own coordinates' rounding, so a placement drops
    /// its record, and the reader, whose allowance for earlier placements
    /// is 1e-8 here, refuses a move of 2e-6.
    #[test]
    fn ninety_units_on_every_coordinate_are_bounded_by_the_corners_size() {
        let tiny = recorded_carrier(frame([3e6, 3e6, 3e6]), 0.006, 0.005).unwrap();
        assert!(matches!(
            recorded_read(&tiny),
            Err(BlendError::UnrecordedCorner {
                reason: "it lies too far from the origin to verify"
            })
        ));
        let carrier = recorded_carrier(frame([3e6, 3e6, 3e6]), 12.0, 1.0).unwrap();
        assert!(recorded_read(&carrier).unwrap().is_some());
        let record = carrier.generator().unwrap().clone();
        let ball = placed_ball(&carrier).clone();
        let moved = |nudge: &dyn Fn(f64) -> f64| {
            let rows = carrier
                .control_points()
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|p| Point3::new(nudge(p.x()), nudge(p.y()), nudge(p.z())))
                        .collect()
                })
                .collect();
            carrier.with_control_points(rows).unwrap()
        };
        let ninety = moved(&|x: f64| (0..90).fold(x, |x, _| x.next_up()));
        assert!(check(&ninety, &ball, ulp(net_size(&ninety)), false).is_err());
        let (placed, again) = translated(
            &ninety.clone().with_generator(record.clone()),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let source = ninety.with_generator(record.clone());
        assert!(
            placed_carrier(&source, placed, again, 1.0)
                .generator()
                .is_none()
        );
        let far = moved(&|x: f64| x + 2e-6);
        assert!(matches!(
            recorded_read(&far.with_generator(record)),
            Err(BlendError::UnrecordedCorner {
                reason: "the carrier's net is not its record's"
            })
        ));
    }

    /// The source's rounding counts as the map scales it: an R0.006 /
    /// R0.005 corner at (2e6, 2e6, 2e6) moved to the origin and scaled by
    /// 1.06 keeps its record and reads there. Taking the units of the
    /// scaled coordinates instead (2.12e6, past a power of two, twice the
    /// spacing) found it too far out to verify and dropped it, though its
    /// largest pole gap is 1e-9.
    #[test]
    fn a_corner_scaled_in_from_far_keeps_its_record() {
        let o = 2e6;
        let far = recorded_carrier(frame([o, o, o]), 0.006, 0.005).unwrap();
        let vector = |v: Vec3| v * 1.06;
        let point =
            |p: Point3| Point3::new((p.x() - o) * 1.06, (p.y() - o) * 1.06, (p.z() - o) * 1.06);
        let rows = far
            .control_points()
            .iter()
            .map(|row| row.iter().map(|&p| point(p)).collect())
            .collect();
        let net = far.with_control_points(rows).unwrap();
        let moved = far.generator().unwrap().placed(point, vector).unwrap();
        let SurfaceGenerator::BossCornerBall(ball) = &moved else {
            panic!("a boss corner record")
        };
        assert!(check(&net, ball, ulp(net_size(&far) * 1.06), false).is_err());
        let stored = placed_carrier(&far, net, moved.clone(), 1.06);
        assert!(stored.generator().is_some());
        assert!(recorded_read(&stored).unwrap().is_some());
    }

    /// The reader's allowance for earlier placements is at most a tenth of
    /// the 1e-7 linear tolerance: an R12 / R1 corner near the origin whose
    /// record's origin alone is shifted 5e-7 along the boss axis, with no
    /// move to account for it (as a hand-edited file would store it), is
    /// refused. At 1e-6 of the corner's size the allowance accepted it. A
    /// shift of 5e-9, within the cap, still reads.
    #[test]
    fn a_record_shifted_off_its_net_with_no_move_is_refused() {
        let carrier = recorded_carrier(frame([0.0, 0.0, 0.0]), 12.0, 1.0).unwrap();
        let shifted = |by: f64| {
            let mut ball = placed_ball(&carrier).clone();
            ball.origin = ball.origin + ball.z * by;
            carrier
                .clone()
                .with_generator(SurfaceGenerator::BossCornerBall(ball))
        };
        assert!(matches!(
            recorded_read(&shifted(5e-7)),
            Err(BlendError::UnrecordedCorner {
                reason: "the carrier's net is not its record's"
            })
        ));
        assert!(recorded_read(&shifted(5e-9)).unwrap().is_some());
    }

    /// Placements can add their rounding up: an R3 / R0.25 corner whose
    /// record's origin stands at x = 2^27, its poles just below it,
    /// translated 60 times by 3 * 2^-28 along x. Each move rounds the
    /// record's origin back to 2^27 (under half its spacing there) and
    /// carries every pole one unit on (over half the spacing below 2^27),
    /// so the net ends 60 units (8.94e-7, 3.58e-6 of the corner's size)
    /// from the net its record regenerates. Each step stays within the
    /// poles' own rounding allowance there (64 units, 9.54e-7), so the
    /// record may be kept; either way the stored surface stays within
    /// [`VERIFIABLE`] of the corner's size of its record's, or the record
    /// is dropped.
    #[test]
    fn rounding_added_up_over_placements_stays_within_the_floor() {
        let o = 2f64.powi(27);
        let frame3 = Frame3::from_normal_and_ref(
            Point3::new(o, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut carrier = recorded_carrier(frame3.into(), 3.0, 0.25).unwrap();
        assert!(
            carrier
                .control_points()
                .iter()
                .flatten()
                .all(|p| p.x() < o - 1.0 && p.x() > o / 2.0)
        );
        let step = Vec3::new(3.0 * 2f64.powi(-28), 0.0, 0.0);
        for _ in 0..60 {
            let (net, moved) = translated(&carrier, step);
            carrier = placed_carrier(&carrier, net, moved, 1.0);
            if carrier.generator().is_none() {
                break;
            }
        }
        if carrier.generator().is_none() {
            assert!(unrecorded(&carrier));
            return;
        }
        let ball = placed_ball(&carrier);
        assert_eq!(ball.origin.x().to_bits(), o.to_bits());
        let expected = regenerated_carrier(ball).unwrap();
        let gap = carrier
            .control_points()
            .iter()
            .flatten()
            .zip(expected.control_points().iter().flatten())
            .map(|(a, b)| (*a - *b).length())
            .fold(0.0f64, f64::max);
        // The witness drift, measured.
        assert!(gap > 8e-7, "{gap:e}");
        assert!(gap <= VERIFIABLE * 0.25, "{gap:e}");
        assert!(recorded_read(&carrier).unwrap().is_some());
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
        let source = edited.with_generator(record);
        assert!(
            placed_carrier(&source, placed, moved, 1.5)
                .generator()
                .is_none()
        );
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
    /// corner rebuilt without its record (as an import is that does not
    /// carry it), the R0.099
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
