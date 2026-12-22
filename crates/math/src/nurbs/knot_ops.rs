// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Knot insertion, refinement, and curve splitting.
//!
//! Algorithm numbers refer to Piegl & Tiller, *The NURBS Book*.

use crate::MathError;
use crate::nurbs::basis;
use crate::nurbs::curve::NurbsCurve;
use crate::nurbs::surface::NurbsSurface;
use crate::vec::Point3;

/// Tolerance for knot-value and related parametric-space equality comparisons.
///
/// Set near machine epsilon — knot vectors are dimensionless parameters in
/// [0, 1] (or similar small ranges), so a tolerance of 1e-15 catches
/// floating-point coincidence without false positives.
const KNOT_EPS: f64 = 1e-15;

/// Insert knot `u` into the curve `r` times (Boehm's algorithm, A5.1).
///
/// # Errors
///
/// Returns an error if the resulting curve cannot be constructed.
pub fn curve_knot_insert(curve: &NurbsCurve, u: f64, r: usize) -> Result<NurbsCurve, MathError> {
    // Count existing multiplicity of u.
    let s = curve
        .knots()
        .iter()
        .filter(|&&kv| (kv - u).abs() < KNOT_EPS)
        .count();
    insert_with_multiplicity(curve, u, r, s)
}

/// [`curve_knot_insert`] with the existing multiplicity `s` of `u` supplied
/// by the caller.
fn insert_with_multiplicity(
    curve: &NurbsCurve,
    u: f64,
    r: usize,
    s: usize,
) -> Result<NurbsCurve, MathError> {
    if r == 0 {
        return Ok(curve.clone());
    }

    let p = curve.degree();
    let knots = curve.knots();
    let cps = curve.control_points();
    let ws = curve.weights();

    let r = r.min(p.saturating_sub(s)); // Can't insert beyond full multiplicity
    if r == 0 {
        return Ok(curve.clone());
    }

    // Homogeneous control points.
    let lift = blending_lift(cps, ws);
    let qw: Vec<[f64; 4]> = cps
        .iter()
        .zip(ws.iter())
        .map(|(pt, &w)| (pt, w * lift))
        .map(|(pt, w)| [pt.x() * w, pt.y() * w, pt.z() * w, w])
        .collect();

    // Iterative single-knot insertion.
    let mut current_qw = qw;
    let mut current_knots: Vec<f64> = knots.to_vec();

    for _ins in 0..r {
        let cn = current_qw.len();
        let ck = basis::find_span(cn, p, u, &current_knots);

        let mut new_qw = Vec::with_capacity(cn + 1);

        // Copy unaffected points at the beginning.
        new_qw.extend_from_slice(&current_qw[..=ck.saturating_sub(p)]);

        // Compute new points in the affected region.
        for i in (ck - p + 1)..=ck {
            // However short the interval, its knots are distinct and the blend
            // is exact to rounding: only an empty one has no blend.
            let denom = current_knots[i + p] - current_knots[i];
            let alpha = if denom > 0.0 {
                (u - current_knots[i]) / denom
            } else {
                0.0
            };
            let prev = current_qw[i - 1];
            let curr = current_qw[i];
            new_qw.push([
                alpha * curr[0] + (1.0 - alpha) * prev[0],
                alpha * curr[1] + (1.0 - alpha) * prev[1],
                alpha * curr[2] + (1.0 - alpha) * prev[2],
                alpha * curr[3] + (1.0 - alpha) * prev[3],
            ]);
        }

        // Copy unaffected points at the end.
        new_qw.extend_from_slice(&current_qw[ck..cn]);

        // Update knot vector.
        let mut new_kv = Vec::with_capacity(current_knots.len() + 1);
        new_kv.extend_from_slice(&current_knots[..=ck]);
        new_kv.push(u);
        new_kv.extend_from_slice(&current_knots[ck + 1..]);

        current_qw = new_qw;
        current_knots = new_kv;
    }

    // Convert back from homogeneous.
    let new_cps: Vec<Point3> = current_qw
        .iter()
        .map(|h| {
            if h[3] == 0.0 {
                Point3::new(h[0], h[1], h[2])
            } else {
                Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
            }
        })
        .collect();
    let new_ws: Vec<f64> = current_qw.iter().map(|h| h[3] / lift).collect();

    NurbsCurve::new(p, current_knots, new_cps, new_ws)
}

/// The power of two that lifts a net's weights to where they blend.
///
/// Weights near the smallest number round off when they are blended, down to
/// none at all. Lifted they blend as any others do, and as a blend lies between
/// its weights, it is no lighter than the lighter one once set down again. One
/// for every other net, and for one whose heaviest poles could not be lifted.
fn blending_lift(poles: &[Point3], weights: &[f64]) -> f64 {
    let lift = 2_f64.powi(600);
    let reach = poles.iter().zip(weights).fold(0.0_f64, |reach, (p, &w)| {
        let far = p.x().abs().max(p.y().abs()).max(p.z().abs()).max(1.0);
        reach.max(far * w.abs())
    });
    let light = weights.iter().any(|&w| w.abs() < lift.recip());
    if light && (reach * lift).is_finite() {
        lift
    } else {
        1.0
    }
}

/// Insert knot `u` in the u-direction of a surface `r` times.
///
/// # Errors
///
/// Returns an error if the resulting surface cannot be constructed.
#[allow(clippy::similar_names)]
pub fn surface_knot_insert_u(
    surface: &NurbsSurface,
    u: f64,
    r: usize,
) -> Result<NurbsSurface, MathError> {
    let pu = surface.degree_u();
    let pv = surface.degree_v();
    let n_cols = surface.control_points()[0].len();

    // Treat each column of control points as a curve in u, insert knot.
    let mut new_rows: Option<Vec<Vec<Point3>>> = None;
    let mut new_wrows: Option<Vec<Vec<f64>>> = None;
    let mut new_knots_u = Vec::new();

    for col in 0..n_cols {
        let col_cps: Vec<Point3> = surface
            .control_points()
            .iter()
            .map(|row| row[col])
            .collect();
        let col_ws: Vec<f64> = surface.weights().iter().map(|row| row[col]).collect();
        let col_curve = NurbsCurve::new(pu, surface.knots_u().to_vec(), col_cps, col_ws)?;
        let inserted = curve_knot_insert(&col_curve, u, r)?;

        if new_knots_u.is_empty() {
            new_knots_u = inserted.knots().to_vec();
        }

        let n_new_rows = inserted.control_points().len();
        let rows = new_rows.get_or_insert_with(|| vec![Vec::with_capacity(n_cols); n_new_rows]);
        let wrows = new_wrows.get_or_insert_with(|| vec![Vec::with_capacity(n_cols); n_new_rows]);

        for (i, (pt, &w)) in inserted
            .control_points()
            .iter()
            .zip(inserted.weights().iter())
            .enumerate()
        {
            rows[i].push(*pt);
            wrows[i].push(w);
        }
    }

    let rows = new_rows.ok_or(MathError::EmptyInput)?;
    let wrows = new_wrows.ok_or(MathError::EmptyInput)?;

    NurbsSurface::new(pu, pv, new_knots_u, surface.knots_v().to_vec(), rows, wrows)
}

/// Insert knot `v` in the v-direction of a surface `r` times.
///
/// # Errors
///
/// Returns an error if the resulting surface cannot be constructed.
#[allow(clippy::similar_names)]
pub fn surface_knot_insert_v(
    surface: &NurbsSurface,
    v: f64,
    r: usize,
) -> Result<NurbsSurface, MathError> {
    let pu = surface.degree_u();
    let pv = surface.degree_v();

    // Treat each row of control points as a curve in v, insert knot.
    let mut new_rows = Vec::with_capacity(surface.control_points().len());
    let mut new_wrows = Vec::with_capacity(surface.weights().len());
    let mut new_knots_v = Vec::new();

    for (row_cps, row_ws) in surface
        .control_points()
        .iter()
        .zip(surface.weights().iter())
    {
        let row_curve = NurbsCurve::new(
            pv,
            surface.knots_v().to_vec(),
            row_cps.clone(),
            row_ws.clone(),
        )?;
        let inserted = curve_knot_insert(&row_curve, v, r)?;

        if new_knots_v.is_empty() {
            new_knots_v = inserted.knots().to_vec();
        }

        new_rows.push(inserted.control_points().to_vec());
        new_wrows.push(inserted.weights().to_vec());
    }

    NurbsSurface::new(
        pu,
        pv,
        surface.knots_u().to_vec(),
        new_knots_v,
        new_rows,
        new_wrows,
    )
}

/// Remove one occurrence of knot `u` from the curve (Piegl-Tiller A5.8).
///
/// If the knot does not exist in the knot vector the curve is returned
/// unchanged. The removal is accepted only when the deviation between the
/// two trial control-point sequences (computed from each end toward the
/// middle) is within `tolerance`. At degree 1 the sequences do not overlap,
/// so the dropped control point's distance from its neighbours' chord at `u`
/// is held to `tolerance` instead.
///
/// # Errors
///
/// Returns [`MathError::ConvergenceFailure`] when the knot cannot be removed
/// within the requested tolerance (the curve geometry depends on that knot
/// too strongly).
///
/// Returns [`MathError::ParameterOutOfRange`] unless `u` lies strictly inside
/// the curve's domain. Only interior knots are removable: the clamped end
/// knots carry the multiplicity that makes the curve interpolate its end
/// control points, and dropping one would unclamp it.
///
/// Returns an error if the resulting curve cannot be constructed.
pub fn curve_knot_remove(
    curve: &NurbsCurve,
    u: f64,
    tolerance: f64,
) -> Result<NurbsCurve, MathError> {
    knot_remove(curve, u, tolerance, true)
}

/// The removal [`curve_knot_remove`] would make, without holding it to a
/// tolerance: a candidate for the certified reduction, which certifies the
/// result over the whole domain itself. At degree 1 the deviation bound is
/// skipped, so a knot whose bound is unavailable still yields a candidate.
pub(crate) fn curve_knot_remove_candidate(
    curve: &NurbsCurve,
    u: f64,
) -> Result<NurbsCurve, MathError> {
    knot_remove(curve, u, f64::MAX, false)
}

#[allow(
    clippy::similar_names,
    clippy::too_many_lines,
    clippy::many_single_char_names,
    clippy::suboptimal_flops
)]
fn knot_remove(
    curve: &NurbsCurve,
    u: f64,
    tolerance: f64,
    bound_degree_one: bool,
) -> Result<NurbsCurve, MathError> {
    let p = curve.degree();
    let knots = curve.knots();
    let cps = curve.control_points();
    let ws = curve.weights();
    let n = cps.len();

    // Only interior knots are removable. Without this the end knots reach the
    // reconstruction below with a span index outside the control-point array
    // (`k < p` at the upper end, `k + 1 == n` at the lower), which indexes out
    // of bounds — and on wasm32, where the panic strategy is `abort`, that
    // takes the whole kernel instance with it.
    let (u_min, u_max) = curve.domain();
    if u <= u_min + KNOT_EPS || u >= u_max - KNOT_EPS {
        return Err(MathError::ParameterOutOfRange {
            value: u,
            min: u_min,
            max: u_max,
        });
    }

    // Find the last index of knot u in the knot vector.
    let mut r_last: Option<usize> = None;
    for (i, &kv) in knots.iter().enumerate() {
        if (kv - u).abs() < KNOT_EPS {
            r_last = Some(i);
        }
    }

    // Knot not found — return unchanged.
    let Some(r) = r_last else {
        return Ok(curve.clone());
    };

    // Homogeneous control points [x*w, y*w, z*w, w].
    let pw: Vec<[f64; 4]> = cps
        .iter()
        .zip(ws.iter())
        .map(|(pt, &w)| [pt.x() * w, pt.y() * w, pt.z() * w, w])
        .collect();

    // The exact inverse of single knot insertion. When curve_knot_insert
    // inserts u into the curve, it finds span k = find_span(n_old, p, u, knots_old),
    // then for each i in (k-p+1)..=k computes:
    //   Q[i] = alpha_i * P_old[i] + (1-alpha_i) * P_old[i-1]
    // where alpha_i = (u - knots_old[i]) / (knots_old[i+p] - knots_old[i]).
    //
    // The new knot vector has u inserted after knots_old[k], and the new
    // control points are: P_old[0..=k-p], Q[k-p+1..=k], P_old[k..].
    //
    // To reverse: we have the CURRENT (post-insert) knot vector and CPs.
    // We want to remove one copy of u. The removed knot vector is obtained
    // by deleting one u. Using the removed knot vector, we can compute
    // what alpha values were used, then solve for P_old.
    //
    // The span k in the REMOVED knot vector corresponds to the span where
    // u sits. In the current knot vector, the first occurrence of u is at
    // index r_first. In the removed knot vector (one fewer u), the span k
    // satisfies: removed_knots[k] <= u < removed_knots[k+1], which means
    // k = r_first - 1 if we remove the first occurrence, or more precisely
    // the span is the last knot index < u.

    // Build removed knot vector first (remove the LAST occurrence of u,
    // which is what we'll reconstruct from).
    let mut removed_knots: Vec<f64> = Vec::with_capacity(knots.len() - 1);
    {
        let mut skipped = false;
        for (idx, &kv) in knots.iter().enumerate() {
            if !skipped && idx == r {
                skipped = true;
                continue;
            }
            removed_knots.push(kv);
        }
    }

    // Find the span k in the removed knot vector.
    let n_old = n - 1; // number of old control points
    let k = basis::find_span(n_old, p, u, &removed_knots);

    // The affected range in the NEW (current) CP array is (k-p+1)..=k+1
    // (p+1 new CPs replaced p old CPs), but the unaffected prefix is 0..=k-p
    // and unaffected suffix is k+1.. (with +1 shift). Let me trace through
    // curve_knot_insert to be precise.
    //
    // In curve_knot_insert (single iteration):
    //   new_qw[0..=k-p]           = current_qw[0..=k-p]        (prefix copy)
    //   new_qw[k-p+1..=k]         = blended points              (p points)
    //   new_qw[k+1..=n_old+1]     = current_qw[k..=n_old-1]   (suffix copy, note k not k+1!)
    //
    // Wait, looking at the actual code:
    //   new_qw.extend_from_slice(&current_qw[..=ck.saturating_sub(p)]);  // 0..=k-p
    //   for i in (ck - p + 1)..=ck { ... blend ... }                     // p new points
    //   new_qw.extend_from_slice(&current_qw[ck..cn]);                   // k..=n_old-1
    //
    // So new has: (k-p+1) + p + (n_old - k) = n_old + 1 points. Correct.
    // new[0..=k-p] = old[0..=k-p]
    // new[k-p+1..=k] = blended
    // new[k+1..=n_old] = old[k..=n_old-1]
    //
    // The blend formula for new[i] where i in (k-p+1)..=k:
    //   alpha = (u - removed_knots[i]) / (removed_knots[i+p] - removed_knots[i])
    //   new[i] = alpha * old[i] + (1-alpha) * old[i-1]
    //
    // But note: in the old indexing, old[i] for i in (k-p+1)..=k corresponds to
    // the same as new[i] for i <= k-p, and old[i] = new[i+1] for i >= k.
    //
    // To recover old[i] from new, we work from both ends:
    //   From left:  old[i] = (new[i] - (1-alpha_i) * old[i-1]) / alpha_i
    //   From right: old[i-1] = (new[i] - alpha_i * old[i]) / (1-alpha_i)
    //
    // The prefix gives us old[0..=k-p] = new[0..=k-p] directly.
    // The suffix gives us old[k..=n_old-1] = new[k+1..=n_old] directly.
    // We need to recover old[k-p+1..=k-1] — that's p-1 unknowns from p equations.

    // Recover from the left: starting with old[k-p] = new[k-p] (known).
    let num_affected = p; // indices k-p+1 ..= k in the new array
    let mut left_pts = Vec::with_capacity(num_affected);
    let mut right_pts = Vec::with_capacity(num_affected);

    // From the left: recover old[k-p+1], old[k-p+2], ...
    {
        let mut prev = pw[k - p]; // old[k-p] = new[k-p]
        for idx in (k - p + 1)..=(k) {
            let denom = removed_knots[idx + p] - removed_knots[idx];
            let alpha = if denom.abs() < KNOT_EPS {
                0.0
            } else {
                (u - removed_knots[idx]) / denom
            };
            let qi = pw[idx]; // new[idx]
            let old_i = if alpha.abs() < KNOT_EPS {
                qi
            } else {
                [
                    (qi[0] - (1.0 - alpha) * prev[0]) / alpha,
                    (qi[1] - (1.0 - alpha) * prev[1]) / alpha,
                    (qi[2] - (1.0 - alpha) * prev[2]) / alpha,
                    (qi[3] - (1.0 - alpha) * prev[3]) / alpha,
                ]
            };
            left_pts.push(old_i);
            prev = old_i;
        }
    }

    // From the right: recover old[k-1], old[k-2], ...
    {
        let mut next = pw[k + 1]; // old[k] = new[k+1]
        for idx in ((k - p + 1)..=(k)).rev() {
            let denom = removed_knots[idx + p] - removed_knots[idx];
            let alpha = if denom.abs() < KNOT_EPS {
                0.0
            } else {
                (u - removed_knots[idx]) / denom
            };
            let qi = pw[idx]; // new[idx]
            let old_im1 = if (1.0 - alpha).abs() < KNOT_EPS {
                qi
            } else {
                [
                    (qi[0] - alpha * next[0]) / (1.0 - alpha),
                    (qi[1] - alpha * next[1]) / (1.0 - alpha),
                    (qi[2] - alpha * next[2]) / (1.0 - alpha),
                    (qi[3] - alpha * next[3]) / (1.0 - alpha),
                ]
            };
            right_pts.push(old_im1);
            next = old_im1;
        }
    }
    right_pts.reverse();
    // left_pts[i] = recovered old[k-p+1+i] from left sweep
    // right_pts[i] = recovered old[k-p+i] from right sweep (shifted by 1)
    // Actually right_pts recovers old[i-1] for each equation index i.
    // For idx = k: recovers old[k-1]. For idx = k-1: old[k-2]. etc.
    // After reverse: right_pts[0] = old[k-p], right_pts[1] = old[k-p+1], ..., right_pts[p-1] = old[k-1]
    // So right_pts[j] = old[k-p+j] for j in 0..p.
    // And left_pts[j] = old[k-p+1+j] for j in 0..p.
    //
    // Overlap: left_pts[j] should equal right_pts[j+1] for j in 0..p-1.
    // The tolerance check: compare them in the middle.

    // Check tolerance: compare left and right in the middle of the overlap.
    // left_pts[j] = old[k-p+1+j], right_pts[j+1] = old[k-p+1+j]
    // They should be identical for a perfectly removable knot.
    // Check all overlapping points.
    for idx in 0..p.saturating_sub(1) {
        let lp = left_pts[idx];
        let rp = right_pts[idx + 1];
        let dist = if lp[3].abs() > KNOT_EPS && rp[3].abs() > KNOT_EPS {
            let dx = lp[0] / lp[3] - rp[0] / rp[3];
            let dy = lp[1] / lp[3] - rp[1] / rp[3];
            let dz = lp[2] / lp[3] - rp[2] / rp[3];
            (dx * dx + dy * dy + dz * dz).sqrt()
        } else {
            let dx = lp[0] - rp[0];
            let dy = lp[1] - rp[1];
            let dz = lp[2] - rp[2];
            let dw = lp[3] - rp[3];
            (dx * dx + dy * dy + dz * dz + dw * dw).sqrt()
        };
        if dist > tolerance {
            return Err(MathError::ConvergenceFailure { iterations: 0 });
        }
    }

    // At degree 1 the sweeps have no overlap: no unknown survives, so the
    // loop above checks nothing. A5.8's odd-count branch applies instead:
    // the dropped point pw[k] is compared with the homogeneous chord of its
    // fixed neighbours at `u`, chord = (1-α)·pw[k-1] + α·pw[k+1].
    //
    // With the excess E = pw[k] - chord = (e, ε), the old curve is the new
    // one plus N(t)·E, where N is the dropped hat function, so
    //   C_old(t) - C_new(t) = N(t)·(e - ε·C_new(t)) / W_old(t).
    // C_new(t) runs along the segment pw[k-1]..pw[k+1], so |e - ε·C_new| is
    // at most its value at one of those two points, and N/W_old ≤ 1/w_k on
    // both spans (all weights positive). That bounds the whole parametric
    // deviation, not just the one at `u`; for ε = 0 (the non-rational case
    // and every exactly inserted knot) it is |P_k - Q|, attained at `u`.
    if p == 1 {
        let denom = removed_knots[k + 1] - removed_knots[k];
        // The stored knot, not the caller's `u`: they may differ by up to
        // KNOT_EPS, and that roundoff must not count as spatial deviation.
        let alpha = if denom.abs() < KNOT_EPS {
            0.0
        } else {
            (knots[r] - removed_knots[k]) / denom
        };
        let at = |i: usize| (cps[i], ws[i]);
        if bound_degree_one
            && degree_one_deviation_bound(at(k - 1), at(k), at(k + 1), alpha) > tolerance
        {
            return Err(MathError::ConvergenceFailure { iterations: 0 });
        }
    }

    // Build new control points (n_old = n-1 points).
    let mut new_pw: Vec<[f64; 4]> = Vec::with_capacity(n_old);

    // Prefix: old[0..=k-p] = new[0..=k-p].
    new_pw.extend_from_slice(&pw[..=k - p]);

    // Affected region: old[k-p+1..=k-1]. Use average of left and right.
    for idx in 0..(p - 1) {
        let lp = left_pts[idx];
        let rp = right_pts[idx + 1];
        new_pw.push([
            (lp[0] + rp[0]) * 0.5,
            (lp[1] + rp[1]) * 0.5,
            (lp[2] + rp[2]) * 0.5,
            (lp[3] + rp[3]) * 0.5,
        ]);
    }

    // Suffix: old[k..=n_old-1] = new[k+1..=n].
    new_pw.extend_from_slice(&pw[k + 1..]);

    // Build new knot vector.
    let new_knots = removed_knots;

    // Convert back from homogeneous.
    let new_cps: Vec<Point3> = new_pw
        .iter()
        .map(|h| {
            if h[3] == 0.0 {
                Point3::new(h[0], h[1], h[2])
            } else {
                Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
            }
        })
        .collect();
    let new_ws: Vec<f64> = new_pw.iter().map(|h| h[3]).collect();

    NurbsCurve::new(p, new_knots, new_cps, new_ws)
}

/// Upper bound on the parametric deviation caused by removing the middle
/// control point `mid` of a degree-1 curve, `alpha` being the knot's
/// position between its neighbours (see the derivation in
/// [`curve_knot_remove`]). Each point is `(position, weight)`.
///
/// Infinite when there is no usable bound: a weight that is not positive, a
/// weight ratio outside the normal range, or a bound that is not
/// representable. Every tolerance then refuses the removal; the certified
/// reduction, which certifies its candidates itself, takes them from
/// [`curve_knot_remove_candidate`] instead.
///
/// The bound `max(|e − ε·P|) / w_k` is invariant under translation and under
/// a common weight scale, so it is evaluated relative to `prev` and already
/// divided by `w_k`: with ρ = w/w_k,
///   e/w_k = Δ_mid − α·ρ_next·Δ_next,
///   ε/w_k = (1 − α)·(w_k − w_prev)/w_k + α·(w_k − w_next)/w_k.
/// Forming e itself would underflow for a tiny middle weight and a tiny
/// offset together.
///
/// The returned bound includes a forward error allowance for its own
/// floating-point evaluation. The terms of e and ε can cancel, so their few
/// roundings are relative to the terms, not to the result. Each computed
/// component is within about 6u of `‖Δ_mid‖ + ρ_next·‖Δ_next‖ +
/// (|w_k − w_prev| + |w_k − w_next|)/w_k·‖Δ_next‖`, counting the rounding of
/// α from the knots, and the norm adds a few u relative to the bound
/// (u = 2⁻⁵³). The allowance is 32u times that sum plus the bound, about
/// twice the analysis. A removal is therefore only accepted when the true
/// deviation is certainly within the tolerance, and a tolerance below the
/// allowance (tolerance 0 included) refuses even an exactly removable knot.
#[allow(clippy::suboptimal_flops)]
fn degree_one_deviation_bound(
    prev: (Point3, f64),
    mid: (Point3, f64),
    next: (Point3, f64),
    alpha: f64,
) -> f64 {
    let finite_positive = |w: f64| w > 0.0 && w.is_finite();
    if !(finite_positive(prev.1) && finite_positive(mid.1) && finite_positive(next.1)) {
        return f64::INFINITY;
    }
    let (rho_prev, rho_next) = (prev.1 / mid.1, next.1 / mid.1);
    // A ratio that leaves the normal range has lost its relative precision
    // (or, at zero, a contribution ρ·dn the coordinates can still carry), so
    // the bound would not be one.
    if !(rho_prev.is_normal() && rho_next.is_normal()) {
        return f64::INFINITY;
    }
    let dm = mid.0 - prev.0;
    let dn = next.0 - prev.0;
    // ε/w_k from weight differences: each term then carries a relative
    // error, where `1 − α·ρ_next − …` cancels to an absolute one (α = 1e-100
    // lost a 9e-100 excess that, times a 1e200 offset, is the whole bound).
    let eps = (1.0 - alpha) * ((mid.1 - prev.1) / mid.1) + alpha * ((mid.1 - next.1) / mid.1);
    let e = [
        dm.x() - alpha * rho_next * dn.x(),
        dm.y() - alpha * rho_next * dn.y(),
        dm.z() - alpha * rho_next * dn.z(),
    ];
    // At `prev` (the origin now) the excess is |e|; at `next` it is
    // |e − ε·dn|.
    let at_prev = scaled_norm(e);
    let at_next = scaled_norm([
        e[0] - eps * dn.x(),
        e[1] - eps * dn.y(),
        e[2] - eps * dn.z(),
    ]);
    let bound = at_prev.max(at_next);
    let spread = ((mid.1 - prev.1).abs() + (mid.1 - next.1).abs()) / mid.1;
    let terms = scaled_norm([dm.x(), dm.y(), dm.z()])
        + (rho_next + spread) * scaled_norm([dn.x(), dn.y(), dn.z()]);
    let certain = bound + 16.0 * f64::EPSILON * (terms + bound);
    if certain.is_finite() {
        certain
    } else {
        f64::INFINITY
    }
}

/// Euclidean norm that neither underflows nor overflows in its squares.
/// A non-finite component (an overflowed difference, or ∞ − ∞) makes it
/// infinite: `f64::max` would drop a NaN and report a smaller norm.
fn scaled_norm(v: [f64; 3]) -> f64 {
    if v.iter().any(|c| !c.is_finite()) {
        return f64::INFINITY;
    }
    let m = v[0].abs().max(v[1].abs()).max(v[2].abs());
    if m == 0.0 || !m.is_finite() {
        return m;
    }
    let (x, y, z) = (v[0] / m, v[1] / m, v[2] / m);
    m * (x * x + y * y + z * z).sqrt()
}

/// Refine a curve by inserting multiple knots at once (A5.4).
///
/// `knots_to_insert` should be sorted in non-decreasing order.
///
/// # Errors
///
/// Returns an error if the resulting curve cannot be constructed.
pub fn curve_knot_refine(
    curve: &NurbsCurve,
    knots_to_insert: &[f64],
) -> Result<NurbsCurve, MathError> {
    if knots_to_insert.is_empty() {
        return Ok(curve.clone());
    }

    let mut result = curve.clone();
    for &u in knots_to_insert {
        result = curve_knot_insert(&result, u, 1)?;
    }
    Ok(result)
}

/// Split a curve at parameter `u` into two curves.
///
/// Inserts the knot to full multiplicity (degree + 1) at `u`, then
/// partitions the control polygon.
///
/// # Errors
///
/// Returns [`MathError::ParameterOutOfRange`] unless `u` lies strictly
/// inside the curve's domain. A split at either end has no second half:
/// the clamped end knot already carries multiplicity `degree + 1`, so
/// nothing is inserted and one side of the partition is empty.
///
/// Returns an error if the resulting curves cannot be constructed.
pub fn curve_split(curve: &NurbsCurve, u: f64) -> Result<(NurbsCurve, NurbsCurve), MathError> {
    let p = curve.degree();

    // Compared with the same epsilon `curve_knot_insert` uses to count
    // existing multiplicity: a `u` that close to an end is indistinguishable
    // from the end itself once insertion runs, and would partition the same
    // degenerate way.
    let (u_min, u_max) = curve.domain();
    if u <= u_min + KNOT_EPS || u >= u_max - KNOT_EPS {
        return Err(MathError::ParameterOutOfRange {
            value: u,
            min: u_min,
            max: u_max,
        });
    }

    // A `u` within `KNOT_EPS` of an existing knot is the nearest such knot:
    // splitting at the raw `u` appended a copy of it after a distinct knot
    // just above, leaving the left half's knot vector decreasing at its end.
    // From here on knots are compared exactly. Two distinct knots both within
    // `KNOT_EPS` of `u` are two knots: counted as one multiplicity, the split
    // inserted too few copies and partitioned a left half ending `[k0, k1]`.
    let u = curve
        .knots()
        .iter()
        .copied()
        .filter(|&k| (k - u).abs() < KNOT_EPS)
        .min_by(|a, b| (a - u).abs().total_cmp(&(b - u).abs()))
        .unwrap_or(u);
    #[allow(clippy::float_cmp)]
    let existing = curve.knots().iter().filter(|&&k| k == u).count();

    // Insert knot to multiplicity p (C^0 continuity = interpolatory).
    let refined = insert_with_multiplicity(curve, u, p, existing)?;
    let knots = refined.knots();
    let cps = refined.control_points();
    let ws = refined.weights();

    // Find the first and last indices of u in the knot vector.
    #[allow(clippy::float_cmp)]
    let first_u = knots
        .iter()
        .position(|&k| k == u)
        .ok_or(MathError::EmptyInput)?;

    let mut last_u = first_u;
    #[allow(clippy::float_cmp)]
    while last_u + 1 < knots.len() && knots[last_u + 1] == u {
        last_u += 1;
    }

    // The split control point index: with multiplicity p, the curve passes
    // through the CP at index (last_u - p). Both halves share this point.
    //
    // The domain guard above rules out the boundary cases that make these
    // subtractions underflow, but an interior knot already at multiplicity
    // `p + 1` (a legal C^-1 break) can still land `split_cp` past the end.
    // Refuse rather than index out of bounds: on wasm32 the panic strategy
    // is `abort`, so an out-of-range index there is unrecoverable.
    let mult = last_u - first_u + 1;
    if last_u < p || mult > p + 1 {
        return Err(MathError::ParameterOutOfRange {
            value: u,
            min: u_min,
            max: u_max,
        });
    }
    let split_cp = last_u - p;
    if split_cp >= cps.len() || split_cp >= ws.len() {
        return Err(MathError::ParameterOutOfRange {
            value: u,
            min: u_min,
            max: u_max,
        });
    }

    // Left curve: CPs 0..=split_cp, knots up to first_u then add p+1-mult
    // copies of u to form a proper clamped end.
    let mut left_knots: Vec<f64> = knots[..=last_u].to_vec();
    // Need p+1 copies of u at the end; we have `mult` already.
    for _ in 0..(p + 1 - mult) {
        left_knots.push(u);
    }
    let left_cps: Vec<Point3> = cps[..=split_cp].to_vec();
    let left_ws: Vec<f64> = ws[..=split_cp].to_vec();

    // Right curve: p+1 copies of u, then remaining knots. CPs from split_cp onward.
    let mut right_knots: Vec<f64> = Vec::new();
    for _ in 0..(p + 1 - mult) {
        right_knots.push(u);
    }
    right_knots.extend_from_slice(&knots[first_u..]);
    let right_cps: Vec<Point3> = cps[split_cp..].to_vec();
    let right_ws: Vec<f64> = ws[split_cp..].to_vec();

    let left = NurbsCurve::new(p, left_knots, left_cps, left_ws)?;
    let right = NurbsCurve::new(p, right_knots, right_cps, right_ws)?;

    Ok((left, right))
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::cast_lossless, clippy::suboptimal_flops)]
mod tests {
    use super::*;

    fn cubic_bezier() -> NurbsCurve {
        NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(3.0, 2.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
            ],
            vec![1.0, 1.0, 1.0, 1.0],
        )
        .expect("valid")
    }

    fn multi_span_curve() -> NurbsCurve {
        NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
                Point3::new(3.0, 1.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
            ],
            vec![1.0, 1.0, 1.0, 1.0, 1.0],
        )
        .expect("valid")
    }

    #[test]
    fn knot_insert_preserves_shape() {
        let c = multi_span_curve();
        let inserted = curve_knot_insert(&c, 0.25, 1).expect("valid");

        assert_eq!(
            inserted.control_points().len(),
            c.control_points().len() + 1
        );
        assert_eq!(inserted.knots().len(), c.knots().len() + 1);

        for i in 0..=10 {
            let u = i as f64 / 10.0;
            let p1 = c.evaluate(u);
            let p2 = inserted.evaluate(u);
            assert!(
                (p1.x() - p2.x()).abs() < 1e-12
                    && (p1.y() - p2.y()).abs() < 1e-12
                    && (p1.z() - p2.z()).abs() < 1e-12,
                "shape mismatch at u={u}"
            );
        }
    }

    #[test]
    fn knot_insert_multiple() {
        let c = multi_span_curve();
        let inserted = curve_knot_insert(&c, 0.25, 2).expect("valid");

        for i in 0..=10 {
            let u = i as f64 / 10.0;
            let p1 = c.evaluate(u);
            let p2 = inserted.evaluate(u);
            assert!(
                (p1.x() - p2.x()).abs() < 1e-11
                    && (p1.y() - p2.y()).abs() < 1e-11
                    && (p1.z() - p2.z()).abs() < 1e-11,
                "shape mismatch at u={u}"
            );
        }
    }

    #[test]
    fn knot_refine_preserves_shape() {
        let c = cubic_bezier();
        let refined = curve_knot_refine(&c, &[0.25, 0.5, 0.75]).expect("valid");

        for i in 0..=20 {
            let u = i as f64 / 20.0;
            let p1 = c.evaluate(u);
            let p2 = refined.evaluate(u);
            assert!(
                (p1.x() - p2.x()).abs() < 1e-11 && (p1.y() - p2.y()).abs() < 1e-11,
                "shape mismatch at u={u}"
            );
        }
    }

    #[test]
    fn curve_split_basic() {
        let c = cubic_bezier();
        let (left, right) = curve_split(&c, 0.5).expect("valid split");

        let pl = left.evaluate(0.0);
        let pc_start = c.evaluate(0.0);
        assert!((pl.x() - pc_start.x()).abs() < 1e-12);

        let pr = right.evaluate(1.0);
        let pc_end = c.evaluate(1.0);
        assert!((pr.x() - pc_end.x()).abs() < 1e-12);
    }

    #[test]
    fn knot_insert_zero_times_returns_clone() {
        let c = cubic_bezier();
        let inserted = curve_knot_insert(&c, 0.5, 0).expect("valid");
        assert_eq!(inserted.knots().len(), c.knots().len());
    }

    #[test]
    fn surface_knot_insert_u_preserves_shape() {
        // Bilinear surface
        let surf = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("valid surface");

        let refined = surface_knot_insert_u(&surf, 0.5, 1).expect("valid insert");

        // The shape should be preserved at sample points
        for i in 0..=4 {
            for j in 0..=4 {
                let u = i as f64 / 4.0;
                let v = j as f64 / 4.0;
                let p1 = surf.evaluate(u, v);
                let p2 = refined.evaluate(u, v);
                assert!(
                    (p1.x() - p2.x()).abs() < 1e-10
                        && (p1.y() - p2.y()).abs() < 1e-10
                        && (p1.z() - p2.z()).abs() < 1e-10,
                    "shape mismatch at ({u}, {v})"
                );
            }
        }
    }

    #[test]
    fn surface_knot_insert_v_preserves_shape() {
        let surf = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                vec![Point3::new(0.0, 1.0, 0.5), Point3::new(1.0, 1.0, 0.5)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("valid surface");

        let refined = surface_knot_insert_v(&surf, 0.5, 1).expect("valid insert");

        for i in 0..=4 {
            for j in 0..=4 {
                let u = i as f64 / 4.0;
                let v = j as f64 / 4.0;
                let p1 = surf.evaluate(u, v);
                let p2 = refined.evaluate(u, v);
                assert!(
                    (p1.x() - p2.x()).abs() < 1e-10
                        && (p1.y() - p2.y()).abs() < 1e-10
                        && (p1.z() - p2.z()).abs() < 1e-10,
                    "shape mismatch at ({u}, {v})"
                );
            }
        }
    }

    #[test]
    fn curve_split_preserves_endpoints() {
        let c = cubic_bezier();
        let (left, right) = curve_split(&c, 0.5).expect("valid split");

        // Left half should start where original starts
        let l_start = left.evaluate(0.0);
        let c_start = c.evaluate(0.0);
        assert!(
            (l_start.x() - c_start.x()).abs() < 1e-10,
            "left start should match original start"
        );

        // Right half should end where original ends
        let r_end = right.evaluate(1.0);
        let c_end = c.evaluate(1.0);
        assert!(
            (r_end.x() - c_end.x()).abs() < 1e-10,
            "right end should match original end"
        );
    }

    /// A split two ulps below an interior knot: insertion counts the knot
    /// toward the multiplicity, and the halves once ended `[k−, k−, k, k−]`,
    /// a decreasing knot vector the chart certificate refused to decompose.
    #[test]
    fn curve_split_beside_a_knot_keeps_both_halves_monotone() {
        let knot = 0.746_227_541_261_496_8;
        let u = knot - 2.0 * f64::EPSILON * knot;
        assert!(u < knot && knot - u < KNOT_EPS);
        let c = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.4, knot, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(2.0, 2.0, 1.0),
                Point3::new(3.0, 0.0, 1.0),
                Point3::new(4.0, -1.0, 0.0),
                Point3::new(5.0, 0.0, 0.0),
            ],
            vec![1.0; 6],
        )
        .expect("valid curve");
        let (left, right) = curve_split(&c, u).expect("interior split");
        for half in [&left, &right] {
            assert!(
                half.knots().windows(2).all(|w| w[0] <= w[1]),
                "knots stay non-decreasing: {:?}",
                half.knots()
            );
        }
        // The halves meet at the knot, on the original curve.
        assert_eq!(left.domain().1.to_bits(), knot.to_bits());
        assert_eq!(right.domain().0.to_bits(), knot.to_bits());
        let joint = c.evaluate(knot);
        for p in [left.evaluate(knot), right.evaluate(knot)] {
            assert!((p - joint).length() < 1e-12);
        }
    }

    /// A split at a knot whose neighbours stand closer than `KNOT_EPS` blends
    /// between them all the same. The blend used to be left out, and the
    /// halves ended at the pole before the split point.
    #[test]
    fn curve_split_at_a_knot_among_close_ones_ends_on_the_curve() {
        for h in [1e-3, 1e-14, 2_f64.powi(-52), 1e-20, 1e-200] {
            let ends = [1.0; 4];
            let mut knots = ends.map(|k: f64| -k).to_vec();
            knots.extend([-2.0 * h, -h, 0.0, h, 2.0 * h]);
            knots.extend(ends);
            let poles = [
                (0.0, 0.0),
                (1.0, 2.0),
                (3.0, 3.0),
                (5.0, -1.0),
                (7.0, 4.0),
                (8.0, 0.0),
                (9.0, 1.0),
                (9.0, 5.0),
                (6.0, 6.0),
            ];
            let poles = poles.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec();
            let weights = vec![1.0, 2.0, 1.0, 3.0, 1.0, 2.0, 1.0, 2.0, 1.0];
            let c = NurbsCurve::new(3, knots, poles, weights).expect("valid curve");
            let (left, right) = curve_split(&c, 0.0).expect("interior split");
            let on = c.evaluate(0.0);
            let last = left.control_points().last().expect("poles");
            for end in [last, &right.control_points()[0]] {
                assert!((*end - on).length() < 1e-12, "{h:e}: {end:?}, not {on:?}");
            }
            for (half, far) in [(&left, -1.0), (&right, 1.0)] {
                for t in [0.25 * h, h, 1.5 * h, 2.0 * h, 0.01, 0.5, 1.0] {
                    let t = far * t;
                    let off = (half.evaluate(t) - c.evaluate(t)).length();
                    assert!(off < 1e-12, "{h:e}: {off:e} off at {t:e}");
                }
            }
        }
    }

    /// Weights as small as numbers get blend like any others, whether the
    /// knots stand close or apart. A blend of theirs used to round to no
    /// weight, which refused the split.
    #[test]
    fn curve_split_blends_the_smallest_weights() {
        let poles = [(0.0, 0.0), (1.4, 2.0), (3.0, 3.1), (5.0, -1.0), (7.0, 4.0)];
        let poles = poles.map(|(x, y)| Point3::new(x, y, 0.3)).to_vec();
        for h in [0.25, 2_f64.powi(-52)] {
            for weights in [[1.0; 5], [1.0, 2.0, 1.0, 3.0, 1.0]] {
                let split = |unit: f64| {
                    let knots = vec![-1.0, -1.0, -1.0, 0.0, h, 1.0, 1.0, 1.0];
                    let weights = weights.map(|w| w * unit).to_vec();
                    let c = NurbsCurve::new(2, knots, poles.clone(), weights).expect("curve");
                    curve_split(&c, h).expect("interior split")
                };
                let (plain, _) = split(1.0);
                for unit in [1e-200, 1e-310, 5e-324] {
                    let (left, right) = split(unit);
                    assert!(
                        left.weights()
                            .iter()
                            .chain(right.weights())
                            .all(|&w| w > 0.0)
                    );
                    let ends = [left.control_points().last(), right.control_points().first()];
                    let on = plain.control_points().last().expect("poles");
                    for end in ends.map(|end| end.expect("poles")) {
                        assert!((*end - *on).length() < 1e-12, "{h:e}, {unit:e}: {end:?}");
                    }
                }
            }
        }
    }

    /// Two distinct knots 8 ULPs apart, both within `KNOT_EPS` of a split
    /// 10 ULPs above the first: snapping onto the nearer knot and counting
    /// multiplicity by `KNOT_EPS` read both knots as one, inserted nothing
    /// and partitioned a left half ending `[k0, k1]` (`InvalidKnotVector`).
    /// Both halves must be monotone, clamped, evaluable, and on the curve.
    #[test]
    fn curve_split_between_two_close_distinct_knots() {
        let k0 = 0.5_f64;
        let k1 = f64::from_bits(k0.to_bits() + 8);
        let u = f64::from_bits(k0.to_bits() + 10);
        let c = NurbsCurve::new(
            1,
            vec![0.0, 0.0, k0, k1, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(2.0, 2.0, 1.0),
                Point3::new(3.0, 0.0, 1.0),
            ],
            vec![1.0; 4],
        )
        .expect("valid curve");
        let (left, right) = curve_split(&c, u).expect("interior split");
        for half in [&left, &right] {
            let k = half.knots();
            assert!(k.windows(2).all(|w| w[0] <= w[1]), "monotone: {k:?}");
            assert_eq!(k[0].to_bits(), k[1].to_bits(), "clamped start: {k:?}");
            assert_eq!(
                k[k.len() - 1].to_bits(),
                k[k.len() - 2].to_bits(),
                "clamped end: {k:?}"
            );
        }
        assert_eq!(left.domain().1.to_bits(), right.domain().0.to_bits());
        for (half, (a, b)) in [(&left, left.domain()), (&right, right.domain())] {
            for i in 0..=64 {
                let t = (b - a).mul_add(f64::from(i) / 64.0, a);
                assert!(
                    (half.evaluate(t) - c.evaluate(t)).length() < 1e-12,
                    "on the curve at {t}"
                );
            }
        }
    }

    #[test]
    fn knot_refine_empty_list() {
        let c = cubic_bezier();
        let refined = curve_knot_refine(&c, &[]).expect("valid");
        assert_eq!(refined.knots().len(), c.knots().len());
    }

    #[test]
    fn knot_remove_roundtrip() {
        let c = multi_span_curve();
        let u_ins = 0.25;
        let inserted = curve_knot_insert(&c, u_ins, 1).expect("insert valid");
        let removed = curve_knot_remove(&inserted, u_ins, 1e-6).expect("remove valid");

        assert_eq!(
            removed.control_points().len(),
            c.control_points().len(),
            "control point count should match original"
        );
        assert_eq!(
            removed.knots().len(),
            c.knots().len(),
            "knot count should match original"
        );

        for i in 0..=20 {
            let u = i as f64 / 20.0;
            let p1 = c.evaluate(u);
            let p2 = removed.evaluate(u);
            assert!(
                (p1.x() - p2.x()).abs() < 1e-6
                    && (p1.y() - p2.y()).abs() < 1e-6
                    && (p1.z() - p2.z()).abs() < 1e-6,
                "shape mismatch at u={u}: original=({},{},{}), removed=({},{},{})",
                p1.x(),
                p1.y(),
                p1.z(),
                p2.x(),
                p2.y(),
                p2.z()
            );
        }
    }

    #[test]
    fn knot_remove_nonexistent_is_noop() {
        let c = multi_span_curve();
        let result = curve_knot_remove(&c, 0.123_456, 1e-6).expect("should succeed");

        assert_eq!(result.knots().len(), c.knots().len());
        assert_eq!(result.control_points().len(), c.control_points().len());

        for i in 0..=10 {
            let u = i as f64 / 10.0;
            let p1 = c.evaluate(u);
            let p2 = result.evaluate(u);
            assert!(
                (p1.x() - p2.x()).abs() < 1e-14
                    && (p1.y() - p2.y()).abs() < 1e-14
                    && (p1.z() - p2.z()).abs() < 1e-14,
                "noop should preserve shape exactly at u={u}"
            );
        }
    }

    use proptest::prelude::*;

    proptest! {
        #[test]
        fn prop_knot_insert_preserves_shape(u_insert in 0.01f64..0.99) {
            let c = multi_span_curve();
            let inserted = curve_knot_insert(&c, u_insert, 1).expect("valid");

            for i in 0..=10 {
                let u = i as f64 / 10.0;
                let p1 = c.evaluate(u);
                let p2 = inserted.evaluate(u);
                prop_assert!(
                    (p1.x() - p2.x()).abs() < 1e-10
                        && (p1.y() - p2.y()).abs() < 1e-10,
                    "mismatch at u={}: ({},{}) vs ({},{})",
                    u, p1.x(), p1.y(), p2.x(), p2.y()
                );
            }
        }

        #[test]
        fn prop_knot_insert_remove_roundtrip(u_insert in 0.01f64..0.99) {
            let c = multi_span_curve();
            let inserted = curve_knot_insert(&c, u_insert, 1).expect("insert valid");
            let removed = curve_knot_remove(&inserted, u_insert, 1e-4).expect("remove valid");

            for i in 0..=10 {
                let u = i as f64 / 10.0;
                let p1 = c.evaluate(u);
                let p2 = removed.evaluate(u);
                prop_assert!(
                    (p1.x() - p2.x()).abs() < 1e-4
                        && (p1.y() - p2.y()).abs() < 1e-4
                        && (p1.z() - p2.z()).abs() < 1e-4,
                    "roundtrip mismatch at u={}: ({},{},{}) vs ({},{},{})",
                    u, p1.x(), p1.y(), p1.z(), p2.x(), p2.y(), p2.z()
                );
            }
        }
    }
}
