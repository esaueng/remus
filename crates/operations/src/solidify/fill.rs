//! A surface through the edges of an opening that lies in no plane.
//!
//! The opening is read as four sides, and the surface is the one between
//! them that is ruled both ways less the twisted plane through its corners.
//! It is one exact rational patch whose own boundary is the opening's
//! edges, curve for curve. An opening with three corners has one side of no
//! length, and one with fewer is ruled from one half of it to the other.

use remus_geometry::convert::curve_to_nurbs::{circle_to_nurbs, ellipse_to_nurbs, line_to_nurbs};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::decompose::{curve_degree_elevate, curve_to_bezier_segments};
use remus_math::nurbs::knot_ops::{curve_knot_refine, curve_split};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;

use super::CloseRefusal;
use super::openings::Opening;
use super::soup::{Patch, Soup, Use};

/// Two edges that meet at less than this cosine turn a corner: 25 degrees.
const CORNER: f64 = 0.906;

/// Corners an opening may have to be cut into flat parts.
pub(super) const MAX_CORNERS: usize = 16;

/// Knots nearer than this, on a side from 0 to 1, are one.
const SAME_KNOT: f64 = 1e-9;

fn refused(reason: &str) -> CloseRefusal {
    CloseRefusal::OpeningNotCovered {
        reason: reason.to_string(),
    }
}

/// The patch that covers `opening`. An edge that goes all the way round is
/// split in two first.
pub(super) fn fill(soup: &mut Soup, mut opening: Opening) -> Result<Patch, CloseRefusal> {
    if let [(ring, forward)] = opening[..] {
        let (from, to) = soup.strands[ring].trim;
        soup.split_in_use(ring, f64::midpoint(from, to));
        let first = soup.strands.len() - 2;
        opening = if forward {
            vec![(first, true), (first + 1, true)]
        } else {
            vec![(first + 1, false), (first, false)]
        };
    }
    let curves: Vec<NurbsCurve> = opening
        .iter()
        .map(|&(strand, forward)| curve(soup, strand, forward))
        .collect::<Option<_>>()
        .ok_or_else(|| refused("one of its edges has no exact rational form"))?;
    let sides = sides(soup, &opening);
    let start = *sides
        .first()
        .ok_or_else(|| refused("it has more than four corners, and no straight edge parts it"))?;
    opening.rotate_left(start);
    let count = curves.len();
    let side = |from: usize, to: usize| {
        let to = if to <= from { to + count } else { to };
        let pieces: Vec<&NurbsCurve> = (from..to).map(|index| &curves[index % count]).collect();
        joined(&pieces, length)
    };
    let at = |index: usize| soup.corner_before(&opening, (index + count - start) % count);
    let surface = match sides[..] {
        [a, b, c, d] => coons(
            side(a, b),
            side(b, c),
            side(c, d).map(|top| top.reversed()),
            side(d, a).map(|left| left.reversed()),
            [at(a), at(b), at(c), at(d)],
        ),
        [a, b, c] => coons(
            side(a, b),
            side(b, c),
            still(at(c)),
            side(c, a).map(|left| left.reversed()),
            [at(a), at(b), at(c), at(c)],
        ),
        [a, b] => coons(
            side(a, b),
            still(at(b)),
            side(b, a).map(|top| top.reversed()),
            still(at(a)),
            [at(a), at(b), at(b), at(a)],
        ),
        _ => None,
    };
    Ok(Patch {
        surface: FaceSurface::Nurbs(
            surface.ok_or_else(|| refused("no rational patch has its edges as its sides"))?,
        ),
        reversed: false,
        loops: vec![
            opening
                .iter()
                .map(|&(strand, forward)| Use {
                    strand,
                    forward,
                    image: None,
                })
                .collect(),
        ],
        source: None,
    })
}

impl Soup {
    /// The point the edge `index` of `opening` starts at.
    fn corner_before(&self, opening: &Opening, index: usize) -> Point3 {
        let (strand, forward) = opening[index];
        let [start, end] = self.strands[strand].ends;
        self.corners[if forward { start } else { end }].point
    }
}

/// The edges of `opening` that start in a corner.
pub(super) fn corners(soup: &Soup, opening: &Opening) -> Vec<usize> {
    let count = opening.len();
    let direction = |index: usize, at_end: bool| {
        let (strand, forward) = opening[index];
        let along = soup.direction(strand, if at_end == forward { 1.0 } else { 0.0 });
        if forward { along } else { -along }
    };
    (0..count)
        .filter(|&index| {
            let before = direction((index + count - 1) % count, true);
            before.dot(direction(index, false)) < CORNER
        })
        .collect()
}

/// The edges of `opening` its sides start with: two, three or four, or none
/// where it has more corners.
fn sides(soup: &Soup, opening: &Opening) -> Vec<usize> {
    let corners = corners(soup, opening);
    let lengths: Vec<f64> = opening
        .iter()
        .map(|&(strand, _)| {
            (0..16)
                .map(|step| {
                    let at = |step: i32| soup.at(strand, f64::from(step) / 16.0);
                    (at(step + 1) - at(step)).length()
                })
                .sum()
        })
        .collect();
    match corners.len() {
        3 | 4 => corners,
        0..=2 => halves(&lengths, &corners).map_or_else(Vec::new, Vec::from),
        _ => Vec::new(),
    }
}

/// Two edges that part a loop of edges of these `lengths` in halves as even
/// as can be: its `corners` where it has two, and one of them where it has
/// one. Of several as even the first.
fn halves(lengths: &[f64], corners: &[usize]) -> Option<[usize; 2]> {
    let count = lengths.len();
    let firsts = match *corners {
        [a, b] => return Some([a, b]),
        [a] => a..a + 1,
        _ => 0..count,
    };
    // The way from the first edge to each, twice round.
    let mut ways = vec![0.0; 2 * count + 1];
    for index in 0..2 * count {
        ways[index + 1] = ways[index] + lengths[index % count];
    }
    let whole = ways[count];
    let mut best: Option<(f64, [usize; 2])> = None;
    for a in firsts {
        // The ways only grow, so the most even parts are on either side of
        // where they pass the half.
        let half = ways[a].midpoint(ways[a] + whole);
        let past = ways.partition_point(|&way| way < half);
        let last = if corners.is_empty() { count } else { a + count };
        for b in [past.saturating_sub(1), past] {
            let b = b.min(last - 1).max(a + 1);
            if b >= last {
                continue;
            }
            let uneven = (2.0 * (ways[b] - ways[a]) - whole).abs();
            if best.is_none_or(|(least, _)| uneven < 1e-9_f64.mul_add(-whole, least)) {
                best = Some((uneven, [a, b % count]));
            }
        }
    }
    best.map(|(_, parts)| parts)
}

/// The part of a strand's curve it runs over, from its start to its end the
/// way it is used.
fn curve(soup: &Soup, strand: usize, forward: bool) -> Option<NurbsCurve> {
    let used = &soup.strands[strand];
    let (from, to) = used.trim;
    let [start, end] = used.ends.map(|corner| soup.corners[corner].point);
    let curve = match &used.curve {
        EdgeCurve::Line => line_to_nurbs(start, end).ok()?,
        EdgeCurve::Circle(circle) => circle_to_nurbs(circle, from, to).ok()?,
        EdgeCurve::Ellipse(ellipse) => ellipse_to_nurbs(ellipse, from, to).ok()?,
        EdgeCurve::NurbsCurve(whole) => {
            let part = stretch(whole, from.min(to), from.max(to))?;
            if to < from { part.reversed() } else { part }
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
    };
    // Its ends to the last digit, so that sides meet in their corners.
    let mut points = curve.control_points().to_vec();
    let last = points.len() - 1;
    points[0] = start;
    points[last] = end;
    let curve = NurbsCurve::new(
        curve.degree(),
        curve.knots().to_vec(),
        points,
        curve.weights().to_vec(),
    )
    .ok()?;
    Some(if forward { curve } else { curve.reversed() })
}

/// `curve` between two parameters, clamped at both.
fn stretch(curve: &NurbsCurve, low: f64, high: f64) -> Option<NurbsCurve> {
    let (first, last) = curve.domain();
    let is_clamped = curve.knots()[0] >= first && *curve.knots().last()? <= last;
    let whole = if is_clamped {
        curve.clone()
    } else {
        let segments = curve_to_bezier_segments(curve).ok()?;
        let clamped = joined(&segments.iter().collect::<Vec<_>>(), |piece| {
            piece.domain().1 - piece.domain().0
        })?;
        let knots = clamped
            .knots()
            .iter()
            .map(|knot| (last - first).mul_add(*knot, first))
            .collect();
        NurbsCurve::new(
            clamped.degree(),
            knots,
            clamped.control_points().to_vec(),
            clamped.weights().to_vec(),
        )
        .ok()?
    };
    let room = (last - first) * SAME_KNOT;
    let whole = if low > first + room {
        curve_split(&whole, low).ok()?.1
    } else {
        whole
    };
    if high < last - room {
        Some(curve_split(&whole, high).ok()?.0)
    } else {
        Some(whole)
    }
}

/// How long a curve is, by its control points.
fn length(curve: &NurbsCurve) -> f64 {
    curve
        .control_points()
        .windows(2)
        .map(|pair| (pair[1] - pair[0]).length())
        .sum()
}

/// Curves one after the other as one from 0 to 1, each over its `share` of
/// that.
fn joined(pieces: &[&NurbsCurve], share: impl Fn(&NurbsCurve) -> f64) -> Option<NurbsCurve> {
    let degree = pieces.iter().map(|piece| piece.degree()).max()?;
    let total: f64 = pieces.iter().map(|piece| share(piece)).sum();
    let mut knots = vec![0.0; degree + 1];
    let mut points: Vec<Point3> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();
    let mut from = 0.0;
    for (index, piece) in pieces.iter().enumerate() {
        let piece = curve_degree_elevate(piece, degree - piece.degree()).ok()?;
        let to = if index + 1 == pieces.len() {
            1.0
        } else {
            from + share(&piece) / total
        };
        let (low, high) = piece.domain();
        let own = piece.knots();
        knots.extend(
            own[degree + 1..own.len() - degree - 1]
                .iter()
                .map(|knot| (to - from).mul_add((knot - low) / (high - low), from)),
        );
        knots.extend(std::iter::repeat_n(to, degree));
        let scale = weights.last().copied().unwrap_or(1.0) / piece.weights().first()?;
        let skip = usize::from(index > 0);
        points.extend(&piece.control_points()[skip..]);
        weights.extend(piece.weights()[skip..].iter().map(|weight| weight * scale));
        from = to;
    }
    knots.push(1.0);
    NurbsCurve::new(degree, knots, points, weights).ok()
}

/// A side of no length.
fn still(point: Point3) -> Option<NurbsCurve> {
    NurbsCurve::new(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![point, point],
        vec![1.0, 1.0],
    )
    .ok()
}

/// Both curves over the same knots, in the same degree.
fn alike(a: &NurbsCurve, b: &NurbsCurve) -> Option<(NurbsCurve, NurbsCurve)> {
    let degree = a.degree().max(b.degree());
    let a = curve_degree_elevate(a, degree - a.degree()).ok()?;
    let b = curve_degree_elevate(b, degree - b.degree()).ok()?;
    // Knots that rounding alone keeps apart become the same first.
    let near = |knot: f64, others: &NurbsCurve| {
        others
            .knots()
            .iter()
            .copied()
            .find(|other| (other - knot).abs() <= SAME_KNOT)
            .unwrap_or(knot)
    };
    let knots = b.knots().iter().map(|&knot| near(knot, &a)).collect();
    let b = NurbsCurve::new(
        degree,
        knots,
        b.control_points().to_vec(),
        b.weights().to_vec(),
    )
    .ok()?;
    let missing = |from: &NurbsCurve, into: &NurbsCurve| {
        let mut own = into.knots().iter().copied().peekable();
        let mut missing = Vec::new();
        for &knot in from.knots() {
            while own.next_if(|&other| other < knot).is_some() {}
            if own.next_if(|&other| other <= knot).is_none() {
                missing.push(knot);
            }
        }
        missing
    };
    let (for_a, for_b) = (missing(&b, &a), missing(&a, &b));
    let a = curve_knot_refine(&a, &for_a).ok()?;
    let b = curve_knot_refine(&b, &for_b).ok()?;
    (a.control_points().len() == b.control_points().len()).then_some((a, b))
}

/// Where along a side each of its control points stands for: a straight
/// line's control points lie at these parameters.
fn stations(curve: &NurbsCurve) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    let share = 1.0 / curve.degree() as f64;
    (0..curve.control_points().len())
        .map(|index| {
            curve.knots()[index + 1..=index + curve.degree()]
                .iter()
                .sum::<f64>()
                * share
        })
        .collect()
}

/// The patch with these sides: `bottom` and `top` from left to right, `left`
/// and `right` from bottom to top, and its corners counter-clockwise.
fn coons(
    bottom: Option<NurbsCurve>,
    right: Option<NurbsCurve>,
    top: Option<NurbsCurve>,
    left: Option<NurbsCurve>,
    corners: [Point3; 4],
) -> Option<NurbsSurface> {
    let (bottom, top) = alike(&bottom?, &top?)?;
    let (left, right) = alike(&left?, &right?)?;
    // The sides must meet in weight as they do in place.
    let ends_alike = [&bottom, &top, &left, &right].iter().all(|side| {
        let weights = side.weights();
        (weights[0] - 1.0).abs() <= 1e-12 && (weights[weights.len() - 1] - 1.0).abs() <= 1e-12
    });
    if !ends_alike {
        return None;
    }
    // About one corner, so that a part far away keeps its digits.
    let origin = corners[0];
    let lifted = |curve: &NurbsCurve, index: usize| {
        let weight = curve.weights()[index];
        let [x, y, z] = (curve.control_points()[index] - origin).0;
        [x * weight, y * weight, z * weight, weight]
    };
    let corners = corners.map(|corner| {
        let [x, y, z] = (corner - origin).0;
        [x, y, z, 1.0]
    });
    let (across, up) = (stations(&bottom), stations(&left));
    let mut points = Vec::with_capacity(across.len());
    let mut weights = Vec::with_capacity(across.len());
    for (i, &u) in across.iter().enumerate() {
        let mut row = Vec::with_capacity(up.len());
        let mut row_weights = Vec::with_capacity(up.len());
        for (j, &v) in up.iter().enumerate() {
            let (b, t) = (lifted(&bottom, i), lifted(&top, i));
            let (l, r) = (lifted(&left, j), lifted(&right, j));
            let [x, y, z, weight]: [f64; 4] = std::array::from_fn(|k| {
                let [c0, c1, c2, c3] = corners.map(|corner| corner[k]);
                let ruled = (1.0 - v).mul_add(b[k], v * t[k]) + (1.0 - u).mul_add(l[k], u * r[k]);
                let twisted = (1.0 - v).mul_add(
                    (1.0 - u).mul_add(c0, u * c1),
                    v * (1.0 - u).mul_add(c3, u * c2),
                );
                ruled - twisted
            });
            if weight.is_nan() || weight <= 0.05 {
                return None;
            }
            let offset = remus_math::vec::Vec3::new(x, y, z) * weight.recip();
            row.push(origin + offset);
            row_weights.push(weight);
        }
        points.push(row);
        weights.push(row_weights);
    }
    NurbsSurface::new(
        bottom.degree(),
        left.degree(),
        bottom.knots().to_vec(),
        left.knots().to_vec(),
        points,
        weights,
    )
    .ok()
}
