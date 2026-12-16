//! Clearance for a profile in a radial half-plane.
//!
//! At a shared azimuth the two sections differ only by an axial translation.
//! It suffices to separate their *outer boundaries*. Disjoint Jordan curves
//! bound disjoint or nested interiors, and neither bounded region can contain
//! a nonzero translate of itself (compare the two axial extrema). Holes
//! remove interior material but leave every outer boundary contact in place.
//! This works for concave profiles too, without assuming a single chord at
//! each radius.

use super::{EdgeCurve, Loop, NurbsCurve, OperationsError, Piece, Point3, Vec3, invalid};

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
}

/// Include the rounding of a rigid placement, but never classify an
/// offset larger than the geometric margin as radial. Carry the residual
/// into the clearance test, since it can change both radius and azimuth.
pub(super) fn radial_chart(
    outer: &Loop,
    origin: Point3,
    axis: Vec3,
    normal: Vec3,
    radial: Vec3,
    margin: f64,
) -> Option<Chart> {
    if axis.dot(normal).abs() > super::Tolerance::new().angular {
        return None;
    }
    let tangent = axis.cross(radial);
    let placement = (origin - Point3::new(0., 0., 0.)).length();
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
        off_plane = off_plane.max(offset + 16. * f64::EPSILON * scale);
    }
    Some(Chart {
        origin,
        radial,
        axis,
        off_plane,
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
        for i in knot - p..=knot {
            let v = curve.control_points()[i] - chart.origin;
            let w = curve.weights()[i];
            // Keep homogeneous products and their divisions far from
            // overflow, even on platforms without extended precision.
            let size = v.length();
            if !(1e-100..=1e100).contains(&w) || !size.is_finite() || size > 1e100 {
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

    fn apart(self, other: Self, shift: f64, margin: f64) -> bool {
        self.r_min - other.r_max > margin
            || other.r_min - self.r_max > margin
            || self.z_min - other.z_max - shift > margin
            || shift - (self.z_max - other.z_min) > margin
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

fn separate(
    a: Span<'_>,
    b: Span<'_>,
    shift: f64,
    margin: f64,
    chart: Chart,
    budget: &mut Budget,
) -> Result<(), OperationsError> {
    budget.charge(1)?;
    if a.apart(b, shift, margin) {
        return Ok(());
    }
    let mut stack = vec![(a, b)];
    while let Some((left, right)) = stack.pop() {
        if left.apart(right, shift, margin) {
            continue;
        }
        if left.size().max(right.size()) <= margin / 16. {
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

pub(super) fn check(
    outer: &Loop,
    chart: Chart,
    pitch: f64,
    turns: f64,
    margin: f64,
    drift: f64,
) -> Result<(), OperationsError> {
    let mut radius = f64::INFINITY;
    // At most four million pair visits, or 148k quadratic hulls,
    // shared across the entire sweep.
    let mut budget = Budget(4_000_000);
    let mut spans = Vec::new();
    let mut snap = 0.0_f64;
    let mut bottom = f64::INFINITY;
    let mut top = f64::NEG_INFINITY;
    for piece in &outer.pieces {
        snap = snap.max(snap_error(piece));
        let curve = &piece.nurbs;
        let knots = curve.knots();
        budget.charge(knots.len())?;
        if knots.windows(2).any(|k| k[0] > k[1]) {
            return Err(uncertain());
        }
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
    // |atan(y/r)| <= |y|/r; each section may shift either way.
    let offset = chart.off_plane + snap;
    if radius <= offset {
        return Err(uncertain());
    }
    let extra_turns = 2. * offset / (radius - offset) / super::TAU;
    let margin = margin + drift + 2. * offset + pitch.abs() * extra_turns;
    if !margin.is_finite() || spans.is_empty() {
        return Err(uncertain());
    }
    // Ordered pairs cover either pitch sign. Include cap contact exactly
    // at a whole turn and all reachable nonadjacent turns.
    let mut k = 1.;
    while k <= turns + extra_turns && k * pitch.abs() <= top - bottom + margin {
        for &a in &spans {
            for &b in &spans {
                separate(a, b, k * pitch.abs(), margin, chart, &mut budget)?;
            }
        }
        k += 1.;
    }
    Ok(())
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
        };
        let margin = super::super::Tolerance::new().linear;
        check(&outer, chart, 2., 1.99, margin, 0.).unwrap();
        assert!(check(&outer, chart, 2., 2., margin, 0.).is_err());
        // With the first comparison paid for but no subdivision budget,
        // a pair of coincident hulls must still be refused.
        let mut budget = Budget(17);
        let a = Span::bound(&outer.pieces[0].nurbs, 1, 0., 1., chart, &mut budget).unwrap();
        let b = Span::bound(&outer.pieces[1].nurbs, 1, 0., 1., chart, &mut budget).unwrap();
        assert!(separate(b, a, 4., margin, chart, &mut budget).is_err());
    }
}
