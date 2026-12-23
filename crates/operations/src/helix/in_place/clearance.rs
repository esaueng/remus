//! Clearance for a profile in a radial half-plane.
//!
//! At a shared azimuth the two sections differ only by an axial translation.
//! It suffices to separate their *outer boundaries*. Disjoint Jordan curves
//! bound disjoint or nested interiors, and neither bounded region can contain
//! a nonzero translate of itself (compare the two axial extrema). Holes
//! remove interior material but leave every outer boundary contact in place.
//! This works for concave profiles too, without assuming a single chord at
//! each radius.

use remus_math::{aabb::Aabb2, vec::Point2};

use super::{EdgeCurve, Loop, NurbsCurve, OperationsError, Piece, Point3, Screw, Vec3, invalid};

fn uncertain() -> OperationsError {
    invalid("helical sweep coils would overlap or clearance cannot be certified")
}

// Charge every pair visit and every blossom, including the initial spans.
// Exhaustion, a stalled split or an unresolved contact always refuses.
struct Budget(usize);

impl Budget {
    fn charge(&mut self, cost: usize) -> Result<(), OperationsError> {
        self.0 = self.0.checked_sub(cost).ok_or_else(uncertain)?;
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub(super) struct Chart {
    origin: Point3,
    radial: Vec3,
    axis: Vec3,
    off_plane: f64,
    placement_error: f64,
    axial_error: f64,
    control_radius: f64,
}

/// Include the rounding of a rigid placement, but never classify an
/// offset larger than the geometric margin as radial. Carry the residual
/// into the clearance test, since it can change both radius and azimuth.
pub(super) fn radial_chart(
    outer: &Loop,
    screw: &Screw,
    normal: Vec3,
    radial: Vec3,
    margin: f64,
) -> Option<Chart> {
    let (origin, axis) = (screw.origin, screw.axis);
    if axis.dot(normal).abs() > super::Tolerance::new().angular {
        return None;
    }
    let tangent = axis.cross(radial);
    let placement = (origin - Point3::new(0., 0., 0.)).length();
    let mut control_radius = f64::INFINITY;
    let mut off_plane = 0.0_f64;
    for &p in outer
        .pieces
        .iter()
        .flat_map(|piece| piece.nurbs.control_points())
    {
        let d = p - origin;
        let scale = d.length().max(1.);
        let offset = d.dot(tangent).abs();
        if offset > (f64::EPSILON * (64. * scale + 4. * placement)).min(margin) {
            return None;
        }
        let local_error = 16. * f64::EPSILON * scale;
        off_plane = off_plane.max(offset + local_error);
        control_radius = control_radius.min(d.dot(radial) - local_error);
    }
    // The two cap planes are stored as n·p = d in world coordinates.
    // Even an exactly radial start can have its rotated points round
    // back onto the start plane. Charge the placement along each actual
    // normal: three rounded terms in d (at most 2 eps), plus two world
    // additions at the end (one more eps). Local terms are covered by
    // the projection allowance above. Split the total over both sections.
    let projected = |n: Vec3| {
        (n.x() * origin.x()).abs() + (n.y() * origin.y()).abs() + (n.z() * origin.z()).abs()
    };
    let end_normal = screw.end_vector(normal);
    off_plane += f64::EPSILON * (projected(normal) + 1.5 * projected(end_normal));
    Some(Chart {
        origin,
        radial,
        axis,
        off_plane,
        // A radial displacement can point in any direction during the
        // sweep. Only its projection on the fixed axis perturbs height.
        placement_error: 4. * f64::EPSILON * placement,
        axial_error: 4. * f64::EPSILON * projected(axis),
        control_radius,
    })
}

#[derive(Clone, Copy)]
struct Span<'a> {
    curve: &'a NurbsCurve,
    knot: usize,
    lo: f64,
    hi: f64,
    r_min: f64,
    r_max: f64,
    z_min: f64,
    z_max: f64,
}

impl<'a> Span<'a> {
    /// Bound a subinterval of one knot span by its rational Bézier hull.
    /// Bézier control j is the blossom at p-j left and j right arguments.
    /// Re-extract from the original controls on every split, so rounding
    /// doesn't accumulate with depth or merge nearby distinct knots.
    fn bound(
        curve: &'a NurbsCurve,
        knot: usize,
        lo: f64,
        hi: f64,
        chart: Chart,
        budget: &mut Budget,
    ) -> Result<Self, OperationsError> {
        let p = curve.degree();
        budget.charge((p + 1).saturating_pow(3))?;
        let knots = curve.knots();
        let mut span = Self {
            curve,
            knot,
            lo,
            hi,
            r_min: f64::INFINITY,
            r_max: f64::NEG_INFINITY,
            z_min: f64::INFINITY,
            z_max: f64::NEG_INFINITY,
        };
        let mut controls = Vec::with_capacity(p + 1);
        let mut scale = 1.0_f64;
        // A common weight factor cancels in the perspective divide.
        // Normalize only the active controls so that distant knots cannot
        // set the range. Reject a ratio so small that an underflow in the
        // blends could exceed the relative error allowed by the hull pad.
        let weight_scale = curve.weights()[knot - p..=knot]
            .iter()
            .copied()
            .fold(0.0_f64, f64::max);
        for i in knot - p..=knot {
            let v = curve.control_points()[i] - chart.origin;
            let w = curve.weights()[i] / weight_scale;
            // Keep homogeneous products and their divisions far from
            // overflow, even on platforms without extended precision.
            let size = v.length();
            if !(f64::MIN_POSITIVE / f64::EPSILON..=1.).contains(&w)
                || !size.is_finite()
                || size > 1e100
            {
                return Err(uncertain());
            }
            scale = scale.max(size);
            controls.push(Vec3::new(v.dot(chart.radial) * w, v.dot(chart.axis) * w, w));
        }
        let mut row = controls.clone();
        for j in 0..=p {
            row.copy_from_slice(&controls);
            for level in 1..=p {
                let t = if level <= p - j { lo } else { hi };
                for i in (level..=p).rev() {
                    let a = knots[knot - p + i];
                    let b = knots[knot + i + 1 - level];
                    let width = b - a;
                    if !width.is_normal() || !(a..=b).contains(&t) {
                        return Err(uncertain());
                    }
                    // Compute both nonnegative factors independently: forming
                    // 1-alpha could erase a small factor on a large weight.
                    row[i] = row[i - 1] * ((b - t) / width) + row[i] * ((t - a) / width);
                }
            }
            let h = row[p];
            let r = h.x() / h.z();
            let z = h.y() / h.z();
            if !r.is_finite() || !z.is_finite() || h.z() <= 0. {
                return Err(uncertain());
            }
            span.r_min = span.r_min.min(r);
            span.r_max = span.r_max.max(r);
            span.z_min = span.z_min.min(z);
            span.z_max = span.z_max.max(z);
        }
        // Each path through the positive homogeneous blends incurs two
        // differences, a division, a product and an addition per level.
        // Bound signed numerator errors by the same blends of |coordinate|
        // <= scale, then divide by the positive weight. Allow also for the
        // projection, denominator error and final comparison.
        let pad =
            64. * f64::EPSILON * f64::from(u32::try_from(p + 1).map_err(|_| uncertain())?) * scale;
        span.r_min -= pad;
        span.r_max += pad;
        span.z_min -= pad;
        span.z_max += pad;
        Ok(span)
    }

    fn size(self) -> f64 {
        (self.r_max - self.r_min).max(self.z_max - self.z_min)
    }

    const fn bounds(self) -> Aabb2 {
        Aabb2 {
            min: Point2::new(self.r_min, self.z_min),
            max: Point2::new(self.r_max, self.z_max),
        }
    }

    fn halves(self, chart: Chart, budget: &mut Budget) -> Result<[Self; 2], OperationsError> {
        let mid = self.lo.midpoint(self.hi);
        if !(self.lo < mid && mid < self.hi) {
            return Err(uncertain());
        }
        Ok([
            Self::bound(self.curve, self.knot, self.lo, mid, chart, budget)?,
            Self::bound(self.curve, self.knot, mid, self.hi, chart, budget)?,
        ])
    }
}

#[derive(Clone, Copy)]
struct Margins {
    radial: f64,
    axial: f64,
}

fn apart(a: Aabb2, b: Aabb2, shift: f64, margin: Margins) -> bool {
    a.min.x() - b.max.x() > margin.radial
        || b.min.x() - a.max.x() > margin.radial
        || a.min.y() - b.max.y() - shift > margin.axial
        || shift - (a.max.y() - b.min.y()) > margin.axial
}

fn separate(
    a: Span<'_>,
    b: Span<'_>,
    shift: f64,
    margin: Margins,
    chart: Chart,
    budget: &mut Budget,
) -> Result<(), OperationsError> {
    budget.charge(1)?;
    let mut stack = vec![(a, b)];
    while let Some((left, right)) = stack.pop() {
        if apart(left.bounds(), right.bounds(), shift, margin) {
            continue;
        }
        if left.size().max(right.size()) <= margin.axial.min(margin.radial) / 16. {
            return Err(uncertain());
        }
        if left.size() >= right.size() {
            for half in left.halves(chart, budget)? {
                stack.push((half, right));
            }
        } else {
            for half in right.halves(chart, budget)? {
                stack.push((left, half));
            }
        }
    }
    Ok(())
}

/// The side uses snapped endpoints, the cap keeps the native curve.
/// Moving just the end controls moves the whole positive-weight curve
/// by at most the larger move.
fn snap_error(piece: &Piece) -> f64 {
    let Some((a, b)) = piece.trim else {
        return 0.;
    };
    let points = piece.nurbs.control_points();
    let last = points.len() - 1;
    let (start, end) = (points[0], points[last]);
    let (u, v) = if let EdgeCurve::NurbsCurve(n) = &piece.cap {
        (n.control_points()[0], n.control_points()[last])
    } else {
        (
            piece.cap.evaluate_with_endpoints(a, start, end),
            piece.cap.evaluate_with_endpoints(b, start, end),
        )
    };
    (u - start).length().max((v - end).length())
}

/// Return work charged across hull extraction, pruning and refinement.
pub(super) fn check(
    outer: &Loop,
    chart: Chart,
    pitch: f64,
    turns: f64,
    margin: f64,
    drift: f64,
) -> Result<usize, OperationsError> {
    const LIMIT: usize = 4_000_000;
    let mut radius = f64::INFINITY;
    let mut budget = Budget(LIMIT);
    let mut spans = Vec::new();
    // Positive weights put every curve inside its control hull. A
    // strictly positive radial lower bound is enough to prove the sweep
    // cannot bridge the remaining angle, without any knot extraction.
    let mut snap = 0.0_f64;
    for piece in &outer.pieces {
        let knots = piece.nurbs.knots();
        budget.charge(knots.len())?;
        if knots.windows(2).any(|k| k[0] > k[1]) {
            return Err(uncertain());
        }
        snap = snap.max(snap_error(piece));
    }
    let offset = chart.off_plane + snap;
    let extra = |radius: f64| {
        // |atan(y/r)| <= |y|/r; each section may shift either way.
        let lower = radius - chart.placement_error - offset;
        if lower > margin {
            2. * offset / lower / super::TAU
        } else {
            f64::INFINITY
        }
    };
    if turns + extra(chart.control_radius) < 1. {
        return Ok(LIMIT - budget.0);
    }
    let mut bottom = f64::INFINITY;
    let mut top = f64::NEG_INFINITY;
    for piece in &outer.pieces {
        let curve = &piece.nurbs;
        let knots = curve.knots();
        for i in curve.degree()..curve.control_points().len() {
            if knots[i] < knots[i + 1] {
                let span = Span::bound(curve, i, knots[i], knots[i + 1], chart, &mut budget)?;
                let mut pending = vec![span];
                while let Some(part) = pending.pop() {
                    // Prove the radial half-plane assumption even between
                    // the preliminary transversality samples.
                    if part.r_min <= margin {
                        if part.r_max <= margin {
                            return Err(uncertain());
                        }
                        pending.extend(part.halves(chart, &mut budget)?);
                        continue;
                    }
                    radius = radius.min(part.r_min);
                    bottom = bottom.min(part.z_min);
                    top = top.max(part.z_max);
                    spans.push(part);
                }
            }
        }
    }
    let extra_turns = extra(radius);
    let common = margin + drift + 2. * offset + pitch.abs() * extra_turns;
    let margin = Margins {
        radial: common + 2. * chart.placement_error,
        axial: common + 2. * chart.axial_error,
    };
    if !margin.radial.is_finite() || !margin.axial.is_finite() || spans.is_empty() {
        return Err(uncertain());
    }
    let reach = turns + extra_turns;
    if reach < 1. || pitch.abs() > top - bottom + margin.axial {
        return Ok(LIMIT - budget.0);
    }

    // A complete binary tree over consecutive spans. Adjacent pieces
    // usually stay close in space. Every parent encloses both children,
    // independent of wire order, so pruning never relies on that locality.
    let leaves = spans.len() - 1;
    budget.charge(leaves + spans.len())?;
    let mut tree = vec![spans[0].bounds(); leaves];
    tree.extend(spans.iter().map(|s| s.bounds()));
    for i in (0..leaves).rev() {
        tree[i] = tree[2 * i + 1].union(tree[2 * i + 2]);
    }
    // Ordered pairs cover either pitch sign. Include cap contact exactly
    // at a whole turn and all reachable nonadjacent turns.
    let mut k = 1.;
    let mut stack = Vec::new();
    while k <= reach && k * pitch.abs() <= top - bottom + margin.axial {
        let shift = k * pitch.abs();
        stack.push((0, 0));
        while let Some((a, b)) = stack.pop() {
            budget.charge(1)?;
            if apart(tree[a], tree[b], shift, margin) {
                continue;
            }
            // Split the shallower node (smaller heap index) first.
            if a.min(b) >= leaves {
                separate(
                    spans[a - leaves],
                    spans[b - leaves],
                    shift,
                    margin,
                    chart,
                    &mut budget,
                )?;
            } else if a <= b {
                stack.extend([(2 * a + 1, b), (2 * a + 2, b)]);
            } else {
                stack.extend([(a, 2 * b + 1), (a, 2 * b + 2)]);
            }
        }
        k += 1.;
    }
    Ok(LIMIT - budget.0)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn a_reachable_second_turn_is_checked_even_when_the_first_pair_clears() {
        // Isolate the pair search with two horizontal spans. These are
        // candidates from a boundary, not a complete face to be swept.
        let mut outer = Loop {
            pieces: Vec::new(),
            points: Vec::new(),
            outer: true,
        };
        for z in [0., 4.] {
            let nurbs = NurbsCurve::new(
                1,
                vec![0., 0., 1., 1.],
                vec![Point3::new(5., 0., z), Point3::new(6., 0., z)],
                vec![1., 1.],
            )
            .unwrap();
            outer.pieces.push(Piece {
                cap: EdgeCurve::Line,
                trim: None,
                nurbs,
                forward: true,
            });
        }
        let chart = Chart {
            origin: Point3::new(0., 0., 0.),
            radial: Vec3::new(1., 0., 0.),
            axis: Vec3::new(0., 0., 1.),
            off_plane: 0.,
            placement_error: 0.,
            axial_error: 0.,
            control_radius: 0.,
        };
        let margin = super::super::Tolerance::new().linear;
        check(&outer, chart, 2., 1.99, margin, 0.).unwrap();
        assert!(check(&outer, chart, 2., 2., margin, 0.).is_err());
        // With the first comparison paid for but no subdivision budget,
        // a pair of coincident hulls must still be refused.
        let margin = Margins {
            radial: margin,
            axial: margin,
        };
        let mut budget = Budget(17);
        let a = Span::bound(&outer.pieces[0].nurbs, 1, 0., 1., chart, &mut budget).unwrap();
        let b = Span::bound(&outer.pieces[1].nurbs, 1, 0., 1., chart, &mut budget).unwrap();
        assert!(separate(b, a, 4., margin, chart, &mut budget).is_err());
    }
    #[test]
    fn review_coil_refinement_must_finish_inside_its_budget() {
        // At shift 1.5 the initial hulls overlap, but the diagonal
        // translated along Z is clear. One split costs two line hulls.
        let chart = Chart {
            origin: Point3::new(0., 0., 0.),
            radial: Vec3::new(1., 0., 0.),
            axis: Vec3::new(0., 0., 1.),
            off_plane: 0.,
            placement_error: 0.,
            axial_error: 0.,
            control_radius: 0.,
        };
        let diagonal = NurbsCurve::new(
            1,
            vec![0., 0., 1., 1.],
            vec![Point3::new(6., 0., 0.), Point3::new(14., 0., 2.)],
            vec![1., 1.],
        )
        .unwrap();
        let a = Span::bound(&diagonal, 1, 0., 1., chart, &mut Budget(8)).unwrap();
        let margin = super::super::Tolerance::new().linear;
        let margin = Margins {
            radial: margin,
            axial: margin,
        };
        let mut short = Budget(16);
        assert!(separate(a, a, 1.5, margin, chart, &mut short).is_err());
        assert_eq!(short.0, 7);
        separate(a, a, 1.5, margin, chart, &mut Budget(1000)).unwrap();
    }
}
