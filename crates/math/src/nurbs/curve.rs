// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! NURBS curve evaluation via De Boor's algorithm.

use crate::MathError;
use crate::aabb::Aabb3;
use crate::nurbs::PlainCache;
use crate::nurbs::basis;
use crate::vec::{Point3, Vec3};

/// A Non-Uniform Rational B-Spline (NURBS) curve in 3D space.
///
/// The curve is defined by its degree, a knot vector, control points, and
/// per-control-point weights (1.0 for non-rational curves).
#[derive(Debug)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct NurbsCurve {
    /// Polynomial degree of the basis functions.
    degree: usize,
    /// Knot vector (non-decreasing, length = n + degree + 1).
    knots: std::sync::Arc<Vec<f64>>,
    /// Control points in 3D.
    control_points: std::sync::Arc<Vec<Point3>>,
    /// Weights for rational curves (same length as `control_points`).
    weights: std::sync::Arc<Vec<f64>>,
    /// Largest weight, cached: `derivatives` divides every weight by it so a
    /// common factor cannot destabilize the perspective divide. The curve is
    /// immutable after construction, so the cache never goes stale; it is
    /// filled in `new` and lazily after deserialization.
    /// Never dropped: it owns no memory (see [`PlainCache`]).
    #[cfg_attr(feature = "serde", serde(skip))]
    max_weight: PlainCache<f64>,
}

impl PartialEq for NurbsCurve {
    fn eq(&self, other: &Self) -> bool {
        self.degree == other.degree
            && self.knots == other.knots
            && self.control_points == other.control_points
            && self.weights == other.weights
    }
}

impl Clone for NurbsCurve {
    // Keep shared-allocation bookkeeping in one place across topology clones.
    #[inline(never)]
    fn clone(&self) -> Self {
        Self {
            degree: self.degree,
            knots: self.knots.clone(),
            control_points: self.control_points.clone(),
            weights: self.weights.clone(),
            max_weight: self.max_weight.clone(),
        }
    }
}

impl NurbsCurve {
    /// The largest control-point weight (cached; computed once per curve).
    #[must_use]
    pub fn max_weight(&self) -> f64 {
        *self
            .max_weight
            .get_or_init(|| self.weights.iter().copied().fold(0.0_f64, f64::max))
    }

    /// Construct a new NURBS curve with validation.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::InvalidDegree`] if `degree` is zero or not
    /// smaller than the number of control points.
    ///
    /// Returns [`MathError::InvalidKnotVector`] if the knot vector length is
    /// not equal to `control_points.len() + degree + 1`, or
    /// [`MathError::InvalidKnotValue`] if a knot is non-finite or the vector
    /// is not non-decreasing.
    ///
    /// Returns [`MathError::InvalidWeights`] if the weights vector length does
    /// not match the number of control points, or
    /// [`MathError::InvalidWeightValue`] if a weight is non-finite or
    /// non-positive.
    pub fn new(
        degree: usize,
        knots: Vec<f64>,
        control_points: Vec<Point3>,
        weights: Vec<f64>,
    ) -> Result<Self, MathError> {
        validate_data(degree, &knots, &control_points, &weights)?;
        let curve = Self {
            degree,
            knots: knots.into(),
            control_points: control_points.into(),
            weights: weights.into(),
            max_weight: PlainCache::default(),
        };
        let _ = curve.max_weight();
        Ok(curve)
    }

    /// The polynomial degree of the curve.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.degree
    }

    /// Whether the curve is rational (any weight differs from 1.0).
    #[must_use]
    #[allow(clippy::float_cmp)]
    pub fn is_rational(&self) -> bool {
        self.weights.iter().any(|&w| w != 1.0)
    }

    /// Return the valid parameter domain `[u_min, u_max]`.
    #[must_use]
    pub fn domain(&self) -> (f64, f64) {
        let u_min = self.knots[self.degree];
        let u_max = self.knots[self.knots.len() - self.degree - 1];
        (u_min, u_max)
    }

    /// Approximate the arc length of the curve by numerical integration.
    ///
    /// Uses Simpson's rule with `n_samples` intervals.
    #[must_use]
    pub fn arc_length(&self, n_samples: usize) -> f64 {
        let (u_min, u_max) = self.domain();
        let n = n_samples.max(4);
        #[allow(clippy::cast_precision_loss)]
        let dt = (u_max - u_min) / (n as f64);
        let mut length = 0.0;

        for i in 0..n {
            #[allow(clippy::cast_precision_loss)]
            let t0 = u_min + dt * (i as f64);
            let t1 = t0 + dt;
            #[allow(clippy::manual_midpoint)]
            let t_mid = (t0 + t1) / 2.0;

            let v0 = self.derivatives(t0, 1)[1].length();
            let v_mid = self.derivatives(t_mid, 1)[1].length();
            let v1 = self.derivatives(t1, 1)[1].length();

            length += (dt / 6.0) * v_mid.mul_add(4.0, v0 + v1);
        }

        length
    }

    /// Compute the curvature at parameter `u`.
    ///
    /// Curvature κ = |C' × C''| / |C'|³
    ///
    /// # Errors
    ///
    /// Returns an error if derivatives cannot be computed or the tangent
    /// is zero-length (degenerate point).
    pub fn curvature(&self, u: f64) -> Result<f64, MathError> {
        let derivs = self.derivatives(u, 2);
        if derivs.len() < 3 {
            return Err(MathError::EmptyInput);
        }

        let d1 = derivs[1]; // First derivative (tangent)
        let d2 = derivs[2]; // Second derivative

        let speed = d1.length();
        if speed < 1e-15 {
            return Err(MathError::ZeroVector);
        }

        let cross = d1.cross(d2);
        Ok(cross.length() / (speed * speed * speed))
    }

    /// Reference to the knot vector.
    #[must_use]
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// Reference to the control points.
    #[must_use]
    pub fn control_points(&self) -> &[Point3] {
        &self.control_points
    }

    /// Reference to the weights.
    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Visit immutable shared allocations for process-local memory accounting.
    /// Identities are runtime addresses, never persistent geometry keys.
    pub fn visit_shared_storage(&self, mut visit: impl FnMut(usize, usize)) {
        visit(
            std::sync::Arc::as_ptr(&self.knots) as usize,
            std::mem::size_of::<Vec<f64>>() + self.knots.capacity() * std::mem::size_of::<f64>(),
        );
        visit(
            std::sync::Arc::as_ptr(&self.control_points) as usize,
            std::mem::size_of::<Vec<Point3>>()
                + self.control_points.capacity() * std::mem::size_of::<Point3>(),
        );
        visit(
            std::sync::Arc::as_ptr(&self.weights) as usize,
            std::mem::size_of::<Vec<f64>>() + self.weights.capacity() * std::mem::size_of::<f64>(),
        );
    }

    /// The same curve traced the other way round.
    ///
    /// Control points and weights are reversed and the knot vector is
    /// mirrored inside its own span (`kᵢ′ = k_first + k_last − k_{m−i}`), so
    /// the domain endpoints are unchanged and
    /// `reversed().evaluate(u₀ + u₁ − t)` equals `evaluate(t)`. The point set,
    /// degree, knot multiplicities and rationality all survive intact — only
    /// the direction of travel flips.
    #[must_use]
    pub fn reversed(&self) -> Self {
        // Non-empty by construction: `new` requires
        // `knots.len() == control_points.len() + degree + 1`, and a curve with
        // no control points cannot satisfy that for any degree.
        let span = match (self.knots.first(), self.knots.last()) {
            (Some(&first), Some(&last)) => first + last,
            _ => return self.clone(),
        };
        let mut knots: Vec<f64> = self.knots.iter().rev().map(|&k| span - k).collect();
        // Mirroring is exact for the ends; clamp them back so an accumulated
        // rounding wobble cannot shrink or grow the reported domain.
        if let (Some(first), Some(&original_first)) = (knots.first_mut(), self.knots.first()) {
            *first = original_first;
        }
        if let (Some(last), Some(&original_last)) = (knots.last_mut(), self.knots.last()) {
            *last = original_last;
        }
        Self {
            degree: self.degree,
            knots: knots.into(),
            control_points: self
                .control_points
                .iter()
                .rev()
                .copied()
                .collect::<Vec<_>>()
                .into(),
            weights: self
                .weights
                .iter()
                .rev()
                .copied()
                .collect::<Vec<_>>()
                .into(),
            max_weight: self.max_weight.clone(),
        }
    }

    /// Validate the stored rational weights.
    ///
    /// This is useful after deserialization, which reconstructs private fields
    /// without going through [`Self::new`].
    ///
    /// # Errors
    ///
    /// Returns [`MathError::InvalidWeightValue`] for a non-finite or
    /// non-positive weight.
    pub fn validate_weights(&self) -> Result<(), MathError> {
        validate_weight_values(&self.weights)
    }

    /// Validate all structural invariants normally enforced by [`Self::new`].
    ///
    /// This is intended for serialization formats that populate the private
    /// fields directly in order to preserve their exact floating-point values.
    ///
    /// # Errors
    ///
    /// Returns the same validation errors as [`Self::new`].
    pub fn validate(&self) -> Result<(), MathError> {
        validate_data(
            self.degree,
            &self.knots,
            &self.control_points,
            &self.weights,
        )
    }

    /// Evaluate the curve at parameter `u` using De Boor's algorithm.
    ///
    /// For rational curves this performs the perspective divide automatically.
    #[must_use]
    pub fn evaluate(&self, u: f64) -> Point3 {
        let p = self.degree;
        let n = self.control_points.len();
        let u = u.clamp(self.knots[p], self.knots[n]);
        let span = basis::find_span(n, p, u, &self.knots);
        // Sized to `basis_funs_into`'s own stack bound: a degree it serves
        // without allocating must not pay for a heap buffer here.
        let mut bf_stack = [0.0f64; basis::MAX_STACK_DEGREE + 1];
        let mut bf_heap;
        let bf: &mut [f64] = if p <= basis::MAX_STACK_DEGREE {
            &mut bf_stack[..=p]
        } else {
            bf_heap = vec![0.0; p + 1];
            &mut bf_heap
        };
        basis::basis_funs_into(span, u, p, &self.knots, bf);

        // Scale homogeneous terms before summation. NURBS weights are
        // projective, so this preserves the point while preventing a common
        // factor such as 1e-300 from making the perspective divide unstable.
        let (scale, needs_scaling, tiny_terms) = bf
            .iter()
            .enumerate()
            .take(p + 1)
            .map(|(j, &basis_val)| {
                let term = (basis_val * self.weights[span - p + j]).abs();
                (
                    term,
                    basis_val != 0.0 && self.weights[span - p + j].is_subnormal(),
                    basis_val != 0.0 && term < f64::MIN_POSITIVE,
                )
            })
            .fold(
                (0.0_f64, false, false),
                |(scale, lost, tiny), (term, subnormal, small)| {
                    (scale.max(term), lost || subnormal, tiny || small)
                },
            );
        let compensated = tiny_terms
            && super::evaluator::has_compensated_coordinate(p + 1, |j| {
                let index = span - p + j;
                (
                    bf[j] * self.weights[index],
                    [bf[j], 1.0, self.weights[index]],
                    self.control_points[index],
                )
            });
        let stable_position = || {
            if !bf.iter().all(|value| value.is_finite())
                || !self.control_points[span - p..=span]
                    .iter()
                    .all(|point| point.0.iter().all(|value| value.is_finite()))
            {
                return None;
            }
            Some(super::evaluator::scaled_rational_position(p + 1, |j| {
                let index = span - p + j;
                (
                    [bf[j], 1.0, self.weights[index]],
                    self.control_points[index],
                )
            }))
        };
        if (needs_scaling || scale < f64::MIN_POSITIVE)
            && let Some(point) = stable_position()
        {
            return point.0;
        }
        let mut wx = 0.0;
        let mut wy = 0.0;
        let mut wz = 0.0;
        let mut ww = 0.0;
        for (j, &basis_val) in bf.iter().enumerate().take(p + 1) {
            let idx = span - p + j;
            let pt = &self.control_points[idx];
            let w = self.weights[idx];
            let bw = basis_val * w / scale;
            wx += bw * pt.x();
            wy += bw * pt.y();
            wz += bw * pt.z();
            ww += bw;
        }

        if [wx, wy, wz, ww]
            .iter()
            .any(|value| !value.is_finite() || value.abs() > f64::MAX / 4.0)
            && let Some(point) = stable_position()
        {
            return point.0;
        }
        debug_assert!(scale.is_finite() && scale > 0.0);
        debug_assert!(ww.is_finite() && ww > 0.0);
        let point = Point3::new(wx / ww, wy / ww, wz / ww);
        if compensated
            && let Some(candidate) = stable_position()
            && super::evaluator::exceeds_position_roundoff(point, candidate, p + 1)
        {
            return candidate.0;
        }
        point
    }

    /// Compute curve derivatives up to order `d` at parameter `u`.
    ///
    /// Returns a vector of length `d + 1` where element `k` is the `k`-th
    /// derivative. Element 0 is the curve point itself (as a `Vec3`).
    ///
    /// Uses NURBS Book Algorithm A3.2 + A4.2 (rational quotient rule).
    #[must_use]
    pub fn derivatives(&self, u: f64, d: usize) -> Vec<Vec3> {
        let mut ck = vec![Vec3::new(0.0, 0.0, 0.0); d + 1];
        self.derivatives_into(u, &mut ck);
        ck
    }

    /// The point and its first two derivatives at `u`: bit-identical to
    /// [`Self::derivatives`] at order 2, without its heap allocations.
    ///
    /// Point projection calls this once per Newton step, so the allocations
    /// of the general form would otherwise dominate small-degree curves.
    #[must_use]
    pub fn derivatives2(&self, u: f64) -> [Vec3; 3] {
        let mut ck = [Vec3::new(0.0, 0.0, 0.0); 3];
        self.derivatives_into(u, &mut ck);
        ck
    }

    /// [`Self::derivatives`] into `ck`, of order `ck.len() - 1`. Every entry
    /// is overwritten; entry `k` reads only entries before it.
    #[allow(clippy::many_single_char_names)]
    fn derivatives_into(&self, u: f64, ck: &mut [Vec3]) {
        debug_assert!(!ck.is_empty());
        let d = ck.len() - 1;
        let p = self.degree;
        let n = self.control_points.len();
        let u = u.clamp(self.knots[p], self.knots[n]);
        let span = basis::find_span(n, p, u, &self.knots);
        let du = d.min(p);
        let stride = p + 1;
        let required = (du + 1) * stride;
        let mut ders_bf_stack =
            [0.0f64; (basis::MAX_STACK_OUTPUT + 1) * (basis::MAX_STACK_OUTPUT + 1)];
        let mut ders_bf_heap;
        let ders_bf: &mut [f64] = if required <= ders_bf_stack.len() {
            &mut ders_bf_stack[..required]
        } else {
            ders_bf_heap = vec![0.0; required];
            &mut ders_bf_heap
        };
        if du == 1 {
            basis::ders_basis_funs_first_into(span, u, p, &self.knots, ders_bf);
        } else {
            basis::ders_basis_funs_into(span, u, p, du, &self.knots, ders_bf);
        }

        // Compute homogeneous derivatives: Aw[k] = (Aw_x, Aw_y, Aw_z, w) for k-th deriv.
        // Homogeneous derivatives vanish above the polynomial degree, but
        // derivatives of the rational quotient need not vanish there.
        let mut low_orders = [[0.0f64; 4]; 3];
        let mut higher_orders;
        let aw: &mut [[f64; 4]] = if d <= 2 {
            &mut low_orders[..=d]
        } else {
            higher_orders = vec![[0.0f64; 4]; d + 1];
            &mut higher_orders
        };
        let weight_scale = self.max_weight();
        debug_assert!(weight_scale.is_finite() && weight_scale > 0.0);
        for (k, aw_k) in aw.iter_mut().enumerate().take(du + 1) {
            for j in 0..=p {
                let db = ders_bf[k * stride + j];
                let idx = span - p + j;
                let pt = &self.control_points[idx];
                let w = self.weights[idx] / weight_scale;
                aw_k[0] += db * pt.x() * w;
                aw_k[1] += db * pt.y() * w;
                aw_k[2] += db * pt.z() * w;
                aw_k[3] += db * w;
            }
        }

        // Apply rational quotient rule (A4.2).
        for k in 0..=d {
            let mut v = [aw[k][0], aw[k][1], aw[k][2]];
            for i in 1..=k.min(du) {
                let bin = binomial_f64(k, i);
                v[0] -= bin * aw[i][3] * ck[k - i].x();
                v[1] -= bin * aw[i][3] * ck[k - i].y();
                v[2] -= bin * aw[i][3] * ck[k - i].z();
            }
            let w0 = aw[0][3];
            debug_assert!(w0.is_finite() && w0 > 0.0);
            ck[k] = Vec3::new(v[0] / w0, v[1] / w0, v[2] / w0);
        }
    }

    /// Compute the unit tangent vector at parameter `u`.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::ZeroVector`] if the first derivative is zero
    /// (degenerate point).
    pub fn tangent(&self, u: f64) -> Result<Vec3, MathError> {
        let d = self.derivatives(u, 1);
        d[1].normalize()
    }

    /// Compute an axis-aligned bounding box from control point extrema.
    ///
    /// This is a conservative bound — the curve lies inside it but it may
    /// not be tight. For rational curves the control polygon hull property
    /// guarantees containment.
    #[must_use]
    pub fn aabb(&self) -> Aabb3 {
        Aabb3::from_points(self.control_points.iter().copied())
    }
}

// Borrow the complete input so construction and later validation share
// the same invariant and error ordering without copying geometry storage.
fn validate_data(
    degree: usize,
    knots: &[f64],
    control_points: &[Point3],
    weights: &[f64],
) -> Result<(), MathError> {
    let n = control_points.len();
    if degree == 0 || degree >= n {
        return Err(MathError::InvalidDegree {
            degree,
            control_points: n,
        });
    }
    let expected_knots = n + degree + 1;
    if knots.len() != expected_knots {
        return Err(MathError::InvalidKnotVector {
            expected: expected_knots,
            got: knots.len(),
        });
    }
    super::validate_knot_values(knots)?;
    super::validate_knot_domain(knots, degree, n)?;
    super::validate_control_point_values(control_points.iter().copied())?;
    if weights.len() != n {
        return Err(MathError::InvalidWeights {
            expected: n,
            got: weights.len(),
        });
    }
    validate_weight_values(weights)?;
    Ok(())
}

fn validate_weight_values(weights: &[f64]) -> Result<(), MathError> {
    for (index, &value) in weights.iter().enumerate() {
        if !value.is_finite() || value <= 0.0 {
            return Err(MathError::InvalidWeightValue { index, value });
        }
    }
    Ok(())
}

use super::basis::binomial_f64;

#[cfg(test)]
#[allow(clippy::expect_used, clippy::cast_lossless, clippy::suboptimal_flops)]
mod tests {
    use super::*;
    use crate::nurbs::basis::checked_binomial;

    #[test]
    fn rejects_degree_zero() {
        assert!(matches!(
            NurbsCurve::new(
                0,
                vec![0.0, 0.5, 1.0],
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0),],
                vec![1.0, 1.0],
            ),
            Err(MathError::InvalidDegree { degree: 0, .. })
        ));
    }

    #[test]
    fn rejects_degree_without_enough_control_points() {
        let result = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![1.0, 1.0],
        );

        assert!(matches!(
            result,
            Err(MathError::InvalidDegree {
                degree: 2,
                control_points: 2
            })
        ));
    }

    #[test]
    fn rejects_nonfinite_control_points() {
        let make = |control_points| {
            NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], control_points, vec![1.0, 1.0])
        };
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for point in [
                Point3::new(bad, 0.0, 0.0),
                Point3::new(0.0, bad, 0.0),
                Point3::new(0.0, 0.0, bad),
            ] {
                assert!(
                    matches!(
                        make(vec![Point3::new(0.0, 0.0, 0.0), point]),
                        Err(MathError::InvalidControlPointValue { index: 1, .. })
                    ),
                    "expected rejection for {point:?}"
                );
            }
        }
    }

    #[test]
    fn accepts_finite_control_points_at_extreme_magnitude() {
        // The gate rejects only non-finite values: a legitimately huge but
        // representable coordinate must still construct.
        assert!(
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(f64::MAX, -f64::MAX, f64::MIN_POSITIVE),
                ],
                vec![1.0, 1.0],
            )
            .is_ok()
        );
    }

    #[test]
    fn rejects_nonpositive_and_nonfinite_weights() {
        let make = |weights| {
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)],
                weights,
            )
        };
        for weights in [vec![1.0, 0.0], vec![1.0, -1.0], vec![1.0, f64::NAN]] {
            assert!(matches!(
                make(weights),
                Err(MathError::InvalidWeightValue { .. })
            ));
        }
    }

    #[test]
    fn rejects_nonfinite_and_decreasing_knots() {
        let make = |knots| {
            NurbsCurve::new(
                1,
                knots,
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                vec![1.0, 1.0],
            )
        };

        for knots in [vec![0.0, 0.0, f64::NAN, 1.0], vec![1.0, 1.0, 0.0, 0.0]] {
            assert!(matches!(
                make(knots),
                Err(MathError::InvalidKnotValue { .. })
            ));
        }
    }

    #[test]
    fn rejects_tolerated_decreases_that_reverse_the_domain() {
        let epsilon = f64::EPSILON;
        for knots in [
            vec![
                1.0,
                1.0,
                1.0 - 4.0 * epsilon,
                1.0 - 8.0 * epsilon,
                1.0 - 12.0 * epsilon,
            ],
            vec![
                1.0,
                1.0,
                1.0 - 4.0 * epsilon,
                1.0 - 4.0 * epsilon,
                1.0 - 4.0 * epsilon,
            ],
        ] {
            let curve = NurbsCurve::new(
                1,
                knots,
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(2.0, 0.0, 0.0),
                ],
                vec![1.0; 3],
            );

            assert!(matches!(curve, Err(MathError::InvalidKnotValue { .. })));
        }
    }

    #[test]
    fn common_tiny_weight_scale_evaluates_stably() {
        let curve = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)],
            vec![1e-300, 1e-300],
        )
        .expect("tiny positive weights are projectively valid");
        let point = curve.evaluate(0.5);
        assert!((point.x() - 1.0).abs() < 1e-12);
        assert!(
            curve
                .derivatives(0.5, 1)
                .iter()
                .all(|v| v.x().is_finite() && v.y().is_finite() && v.z().is_finite())
        );
    }

    #[test]
    fn reversed_traces_the_same_points_backwards() {
        // A non-uniform, rational, multi-span curve, so the knot mirroring and
        // the weight reversal both have to be right for this to pass.
        let curve = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 2.5, 4.0, 4.0, 4.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.5),
                Point3::new(3.0, 2.0, -1.0),
                Point3::new(4.0, 0.0, 0.25),
                Point3::new(6.0, 1.0, 2.0),
            ],
            vec![1.0, 0.5, 2.0, 1.0, 3.0],
        )
        .expect("valid curve");

        let reversed = curve.reversed();
        let (u0, u1) = curve.domain();
        assert!((reversed.domain().0 - u0).abs() < 1e-12);
        assert!((reversed.domain().1 - u1).abs() < 1e-12);
        assert_eq!(reversed.degree(), curve.degree());
        assert!(reversed.is_rational());

        for i in 0..=20 {
            let t = u0 + (u1 - u0) * f64::from(i) / 20.0;
            let mirrored = u0 + u1 - t;
            assert!(
                (reversed.evaluate(mirrored) - curve.evaluate(t)).length() < 1e-9,
                "sample {i} diverges"
            );
        }
        // Endpoints swap exactly.
        assert!((reversed.evaluate(u0) - curve.evaluate(u1)).length() < 1e-12);
        assert!((reversed.evaluate(u1) - curve.evaluate(u0)).length() < 1e-12);
        // Reversing twice is the identity.
        let round_trip = reversed.reversed();
        for i in 0..=10 {
            let t = u0 + (u1 - u0) * f64::from(i) / 10.0;
            assert!((round_trip.evaluate(t) - curve.evaluate(t)).length() < 1e-12);
        }
    }

    /// A cubic Bezier curve (single span): control points form a simple shape.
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
        .expect("valid bezier")
    }

    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn degree_nine_curve_evaluates_without_panicking() {
        let degree = 9;
        let control_points: Vec<_> = (0..=degree)
            .map(|i| Point3::new(i as f64, 0.0, 0.0))
            .collect();
        let mut knots = vec![0.0; degree + 1];
        knots.extend(std::iter::repeat_n(1.0, degree + 1));
        let curve = NurbsCurve::new(degree, knots, control_points, vec![1.0; degree + 1])
            .expect("valid degree-nine Bezier curve");

        let point = curve.evaluate(0.5);
        let derivatives = curve.derivatives(0.5, degree);

        assert!((point.x() - 4.5).abs() < 1e-12);
        assert!(derivatives.iter().all(|derivative| {
            derivative.x().is_finite() && derivative.y().is_finite() && derivative.z().is_finite()
        }));
    }

    /// Quarter circle arc as a rational NURBS (degree 2).
    fn quarter_circle() -> NurbsCurve {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            vec![1.0, w, 1.0],
        )
        .expect("valid quarter circle")
    }

    #[test]
    fn endpoint_interpolation() {
        let c = cubic_bezier();
        let p0 = c.evaluate(0.0);
        let p1 = c.evaluate(1.0);
        assert!((p0.x() - 0.0).abs() < 1e-14);
        assert!((p0.y() - 0.0).abs() < 1e-14);
        assert!((p1.x() - 4.0).abs() < 1e-14);
        assert!((p1.y() - 0.0).abs() < 1e-14);
    }

    #[test]
    fn cubic_bezier_midpoint() {
        // For Bezier: C(0.5) = (1/8)(P0 + 3*P1 + 3*P2 + P3)
        let c = cubic_bezier();
        let mid = c.evaluate(0.5);
        let expected_x = (0.0 + 3.0 * 1.0 + 3.0 * 3.0 + 4.0) / 8.0; // 2.0
        let expected_y = (0.0 + 3.0 * 2.0 + 3.0 * 2.0 + 0.0) / 8.0; // 1.5
        assert!((mid.x() - expected_x).abs() < 1e-14);
        assert!((mid.y() - expected_y).abs() < 1e-14);
    }

    #[test]
    fn quarter_circle_midpoint() {
        let c = quarter_circle();
        let mid = c.evaluate(0.5);
        // At u=0.5, a quarter circle should give (cos(45°), sin(45°), 0)
        let expected = std::f64::consts::FRAC_1_SQRT_2;
        assert!(
            (mid.x() - expected).abs() < 1e-14,
            "x: {} != {}",
            mid.x(),
            expected
        );
        assert!(
            (mid.y() - expected).abs() < 1e-14,
            "y: {} != {}",
            mid.y(),
            expected
        );
    }

    #[test]
    fn quarter_circle_on_unit_circle() {
        let c = quarter_circle();
        // Points on a quarter circle should have radius 1
        for i in 0..=10 {
            let u = i as f64 / 10.0;
            let p = c.evaluate(u);
            let r = (p.x() * p.x() + p.y() * p.y()).sqrt();
            assert!((r - 1.0).abs() < 1e-13, "radius at u={u}: {r}");
        }
    }

    #[test]
    fn derivatives_zeroth_is_point() {
        let c = cubic_bezier();
        let d = c.derivatives(0.5, 2);
        let p = c.evaluate(0.5);
        assert!((d[0].x() - p.x()).abs() < 1e-14);
        assert!((d[0].y() - p.y()).abs() < 1e-14);
    }

    #[test]
    fn cubic_bezier_first_derivative() {
        // For a cubic Bezier, C'(u) = 3[(1-u)^2(P1-P0) + 2u(1-u)(P2-P1) + u^2(P3-P2)]
        let c = cubic_bezier();
        let d = c.derivatives(0.5, 1);
        // At u=0.5: C'(0.5) = 3[0.25*(1,2,0) + 0.5*(2,0,0) + 0.25*(1,-2,0)]
        //                    = 3[0.25+1.0+0.25, 0.5+0-0.5, 0] = 3[1.5, 0, 0] = (4.5, 0, 0)
        let expected_x = 3.0 * (0.25 * 1.0 + 0.5 * 2.0 + 0.25 * 1.0);
        let expected_y = 3.0 * (0.25 * 2.0 + 0.5 * 0.0 + 0.25 * (-2.0));
        assert!(
            (d[1].x() - expected_x).abs() < 1e-12,
            "dx: {} != {}",
            d[1].x(),
            expected_x
        );
        assert!(
            (d[1].y() - expected_y).abs() < 1e-12,
            "dy: {} != {}",
            d[1].y(),
            expected_y
        );
    }

    #[test]
    fn tangent_at_start() {
        let c = cubic_bezier();
        let t = c.tangent(0.0).expect("non-degenerate");
        // At u=0, tangent direction is P1 - P0 = (1, 2, 0), normalized.
        let expected = Vec3::new(1.0, 2.0, 0.0).normalize().expect("non-zero");
        assert!((t.x() - expected.x()).abs() < 1e-12);
        assert!((t.y() - expected.y()).abs() < 1e-12);
    }

    #[test]
    fn aabb_contains_all_control_points() {
        let c = cubic_bezier();
        let bb = c.aabb();
        for pt in c.control_points() {
            assert!(bb.contains_point(*pt));
        }
    }

    #[test]
    fn binomial_values() {
        assert_eq!(checked_binomial(0, 0), Some(1));
        assert_eq!(checked_binomial(4, 2), Some(6));
        assert_eq!(checked_binomial(5, 0), Some(1));
        assert_eq!(checked_binomial(5, 5), Some(1));
        assert_eq!(checked_binomial(3, 4), Some(0));
        assert_eq!(checked_binomial(62, 31), Some(465_428_353_255_261_088));
        assert_eq!(checked_binomial(70, 35), None);
    }

    use proptest::prelude::*;

    proptest! {
        #[test]
        fn prop_evaluate_equals_derivatives_zeroth(u in 0.0f64..=1.0) {
            let c = cubic_bezier();
            let p = c.evaluate(u);
            let d = c.derivatives(u, 0);
            prop_assert!((d[0].x() - p.x()).abs() < 1e-12);
            prop_assert!((d[0].y() - p.y()).abs() < 1e-12);
            prop_assert!((d[0].z() - p.z()).abs() < 1e-12);
        }
    }

    #[test]
    fn domain_returns_correct_range() {
        let c = cubic_bezier();
        let (u_min, u_max) = c.domain();
        assert!((u_min - 0.0).abs() < 1e-14);
        assert!((u_max - 1.0).abs() < 1e-14);
    }

    #[test]
    fn arc_length_quarter_circle() {
        let c = quarter_circle();
        let len = c.arc_length(100);
        // Quarter circle of radius 1: arc length = π/2 ≈ 1.5708
        let expected = std::f64::consts::FRAC_PI_2;
        assert!(
            (len - expected).abs() < 0.01,
            "quarter circle arc length should be ~{expected}, got {len}"
        );
    }

    #[test]
    fn arc_length_straight_line() {
        let line = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 4.0, 0.0)],
            vec![1.0, 1.0],
        )
        .expect("valid line");

        let len = line.arc_length(10);
        assert!(
            (len - 5.0).abs() < 0.01,
            "3-4-5 line should have length ~5.0, got {len}"
        );
    }

    #[test]
    fn curvature_quarter_circle() {
        let c = quarter_circle();
        // For rational NURBS, curvature() uses parameter-space derivatives
        // which don't directly give geometric curvature. The returned value
        // is still useful for relative comparisons (higher curvature = sharper).
        let k = c.curvature(0.5).expect("curvature should compute");
        assert!(
            k > 0.0,
            "quarter circle should have positive curvature, got {k}"
        );
    }

    #[test]
    fn curvature_straight_line_is_zero() {
        let line = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![1.0, 1.0],
        )
        .expect("valid line");

        let k = line.curvature(0.5).expect("curvature should compute");
        assert!(k < 1e-10, "straight line curvature should be ~0, got {k}");
    }
}

#[cfg(test)]
mod weight_cache_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;

    fn rational_arc(factor: f64) -> NurbsCurve {
        NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
            vec![
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(-1.0, 1.0, 0.0),
                Point3::new(-1.0, 0.0, 0.0),
            ],
            vec![
                factor,
                factor * 0.5_f64.sqrt(),
                factor,
                factor * 0.5_f64.sqrt(),
                factor,
            ],
        )
        .unwrap()
    }

    /// Degree `p` with `p + 4` control points, a repeated interior knot and
    /// uneven weights scaled by `factor`.
    fn rational_wave(p: usize, factor: f64) -> NurbsCurve {
        let count = p + 4;
        let control_points = (0..count)
            .map(|i| {
                let t = i as f64;
                Point3::new(t, (1.3 * t).sin() * 2.0, (0.6 * t).cos())
            })
            .collect();
        let weights = (0..count)
            .map(|i| factor * (1.0 + 0.25 * (i as f64).sin().abs()))
            .collect();
        let mut knots = vec![0.0; p + 1];
        knots.extend([0.75, 1.5, 1.5]);
        knots.extend(vec![3.0; p + 1]);
        NurbsCurve::new(p, knots, control_points, weights).expect("valid curve")
    }

    /// `derivatives` as it was before it shared `derivatives_into` with
    /// `derivatives2`, verbatim, so the comparison below does not test the
    /// shared body against itself.
    #[allow(clippy::many_single_char_names)]
    fn reference_derivatives(curve: &NurbsCurve, u: f64, d: usize) -> Vec<Vec3> {
        let p = curve.degree;
        let n = curve.control_points.len();
        let u = u.clamp(curve.knots[p], curve.knots[n]);
        let span = basis::find_span(n, p, u, &curve.knots);
        let du = d.min(p);
        let stride = p + 1;
        let required = (du + 1) * stride;
        let mut ders_bf_stack =
            [0.0f64; (basis::MAX_STACK_OUTPUT + 1) * (basis::MAX_STACK_OUTPUT + 1)];
        let mut ders_bf_heap;
        let ders_bf: &mut [f64] = if required <= ders_bf_stack.len() {
            &mut ders_bf_stack[..required]
        } else {
            ders_bf_heap = vec![0.0; required];
            &mut ders_bf_heap
        };
        if du == 1 {
            basis::ders_basis_funs_first_into(span, u, p, &curve.knots, ders_bf);
        } else {
            basis::ders_basis_funs_into(span, u, p, du, &curve.knots, ders_bf);
        }
        let mut first_order = [[0.0f64; 4]; 2];
        let mut higher_orders;
        let aw: &mut [[f64; 4]] = if d <= 1 {
            &mut first_order[..=d]
        } else {
            higher_orders = vec![[0.0f64; 4]; d + 1];
            &mut higher_orders
        };
        let weight_scale = curve.max_weight();
        for (k, aw_k) in aw.iter_mut().enumerate().take(du + 1) {
            for j in 0..=p {
                let db = ders_bf[k * stride + j];
                let idx = span - p + j;
                let pt = &curve.control_points[idx];
                let w = curve.weights[idx] / weight_scale;
                aw_k[0] += db * pt.x() * w;
                aw_k[1] += db * pt.y() * w;
                aw_k[2] += db * pt.z() * w;
                aw_k[3] += db * w;
            }
        }
        let mut ck = vec![Vec3::new(0.0, 0.0, 0.0); d + 1];
        for k in 0..=d {
            let mut v = [aw[k][0], aw[k][1], aw[k][2]];
            for i in 1..=k.min(du) {
                let bin = binomial_f64(k, i);
                v[0] -= bin * aw[i][3] * ck[k - i].x();
                v[1] -= bin * aw[i][3] * ck[k - i].y();
                v[2] -= bin * aw[i][3] * ck[k - i].z();
            }
            let w0 = aw[0][3];
            ck[k] = Vec3::new(v[0] / w0, v[1] / w0, v[2] / w0);
        }
        ck
    }

    #[test]
    fn second_order_derivatives_match_the_general_solve_bitwise() {
        // `derivatives2` and `derivatives` at orders 0 through 4 must equal
        // the pre-sharing implementation bit for bit, for every degree
        // including those past the basis routines' stack bound, and on both
        // sides of the homogeneous table's stack/heap boundary.
        for p in 1..=12 {
            for factor in [1.0, 1.0e-200, 3.0e150] {
                let curve = rational_wave(p, factor);
                for u in [
                    -1.0,
                    -0.0,
                    0.0,
                    0.31,
                    0.75,
                    1.5_f64.next_down(),
                    1.5,
                    1.5_f64.next_up(),
                    2.2,
                    3.0,
                    4.0,
                ] {
                    let bits = |values: &[Vec3]| -> Vec<[u64; 3]> {
                        values.iter().map(|v| v.0.map(f64::to_bits)).collect()
                    };
                    assert_eq!(
                        bits(&curve.derivatives2(u)),
                        bits(&reference_derivatives(&curve, u, 2)),
                        "p={p} u={u}"
                    );
                    for d in 0..=4 {
                        assert_eq!(
                            bits(&curve.derivatives(u, d)),
                            bits(&reference_derivatives(&curve, u, d)),
                            "p={p} u={u} d={d}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn short_derivative_requests_match_the_general_solve_bitwise() {
        for scale in [1.0, 1.0e-200] {
            let curve = rational_arc(scale);
            for u in [
                -1.0,
                -0.0,
                0.13,
                0.5_f64.next_down(),
                0.5,
                0.5_f64.next_up(),
                0.93,
                1.0,
                2.0,
            ] {
                let general = curve.derivatives(u, 2);
                for order in 0..=1 {
                    let short = curve.derivatives(u, order);
                    assert_eq!(short.len(), order + 1);
                    for (actual, expected) in short.iter().zip(&general) {
                        assert_eq!(actual.0.map(f64::to_bits), expected.0.map(f64::to_bits));
                    }
                }
            }
        }
    }

    #[test]
    fn max_weight_is_the_global_maximum_and_is_cached_once() {
        let c = rational_arc(1e-200);
        let expected = c.weights().iter().copied().fold(0.0_f64, f64::max);
        assert_eq!(c.max_weight().to_bits(), expected.to_bits());
        let before = c.max_weight.get().copied();
        for k in 0..25 {
            let _ = c.derivatives(f64::from(k) / 24.0, 2);
        }
        assert_eq!(c.max_weight.get().copied(), before);
        assert!(before.is_some());
    }

    #[test]
    fn reversed_curve_keeps_the_cache_and_equality_ignores_it() {
        let a = rational_arc(2.0);
        let r = a.reversed();
        assert_eq!(r.max_weight().to_bits(), a.max_weight().to_bits());
        let mut b = a.clone();
        b.max_weight = PlainCache::default();
        assert_eq!(a, b);
        let d_a = a.derivatives(0.3, 2);
        let d_b = b.derivatives(0.3, 2);
        for (x, y) in d_a.iter().zip(&d_b) {
            assert_eq!(x.x().to_bits(), y.x().to_bits());
            assert_eq!(x.y().to_bits(), y.y().to_bits());
            assert_eq!(x.z().to_bits(), y.z().to_bits());
        }
    }
}

#[cfg(test)]
mod eval_stack_oracle_tests;

#[cfg(test)]
mod borrowed_validation_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use std::sync::Arc;

    fn raw() -> NurbsCurve {
        NurbsCurve {
            degree: 1,
            knots: Arc::new(vec![0., 0., 1., 1.]),
            control_points: Arc::new(vec![Point3::new(0., 0., 0.), Point3::new(1., 2., 3.)]),
            weights: Arc::new(vec![1., 2.]),
            max_weight: PlainCache::default(),
        }
    }

    fn assert_error(curve: &NurbsCurve, expected: impl Fn(&MathError) -> bool) {
        let borrowed = curve.validate().expect_err("malformed borrowed curve");
        let owned = NurbsCurve::new(
            curve.degree,
            curve.knots.as_ref().clone(),
            curve.control_points.as_ref().clone(),
            curve.weights.as_ref().clone(),
        )
        .expect_err("malformed constructor input");
        assert!(expected(&borrowed), "{borrowed:?}");
        assert!(expected(&owned), "{owned:?}");
    }

    #[test]
    fn malformed_curve_errors_keep_constructor_precedence_and_payloads() {
        let mut curve = raw();
        curve.degree = 0;
        curve.knots = Arc::new(vec![]);
        Arc::make_mut(&mut curve.control_points)[1] = Point3::new(f64::NAN, 0., 0.);
        curve.weights = Arc::new(vec![]);
        assert_error(&curve, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 0,
                    control_points: 2
                }
            )
        });
        curve.degree = 2;
        assert_error(&curve, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 2,
                    control_points: 2
                }
            )
        });
        curve.degree = 1;
        assert_error(&curve, |e| {
            matches!(
                e,
                MathError::InvalidKnotVector {
                    expected: 4,
                    got: 0
                }
            )
        });
        curve.knots = Arc::new(vec![0., 0., f64::NAN, 1.]);
        assert_error(
            &curve,
            |e| matches!(e, MathError::InvalidKnotValue { index: 2, value } if value.is_nan()),
        );
        curve.knots = Arc::new(vec![0.; 4]);
        assert_error(
            &curve,
            |e| matches!(e, MathError::InvalidKnotValue { index: 2, value } if value.to_bits() == 0.0_f64.to_bits()),
        );
        curve.knots = Arc::new(vec![0., 0., 1., 0.5]);
        assert_error(
            &curve,
            |e| matches!(e, MathError::InvalidKnotValue { index: 3, value } if value.to_bits() == 0.5_f64.to_bits()),
        );
        curve.knots = Arc::new(vec![0., 0., 1., 1.]);
        assert_error(
            &curve,
            |e| matches!(e, MathError::InvalidControlPointValue { index: 1, x, .. } if x.is_nan()),
        );
        Arc::make_mut(&mut curve.control_points)[1] = Point3::new(1., 2., 3.);
        assert_error(&curve, |e| {
            matches!(
                e,
                MathError::InvalidWeights {
                    expected: 2,
                    got: 0
                }
            )
        });
        for value in [
            0.,
            -0.,
            -1.,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::from_bits(0x7ff8_0000_0000_0042),
        ] {
            curve.weights = Arc::new(vec![1., value]);
            assert_error(
                &curve,
                |e| matches!(e, MathError::InvalidWeightValue { index: 1, value: bad } if bad.to_bits() == value.to_bits()),
            );
        }
        curve.control_points = Arc::new(vec![]);
        assert_error(&curve, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 1,
                    control_points: 0
                }
            )
        });
    }

    #[test]
    fn borrowed_curve_validation_keeps_storage_caches_and_extreme_values() {
        let mut curve = raw();
        Arc::make_mut(&mut curve.control_points)[1] = Point3::new(f64::MAX, -f64::MAX, -0.);
        curve.weights = Arc::new(vec![f64::from_bits(1), f64::from_bits(2)]);
        let knots = Arc::clone(&curve.knots);
        let points = Arc::clone(&curve.control_points);
        let weights = Arc::clone(&curve.weights);
        curve
            .validate()
            .expect("finite extreme input remains valid");
        assert!(Arc::ptr_eq(&knots, &curve.knots));
        assert!(Arc::ptr_eq(&points, &curve.control_points));
        assert!(Arc::ptr_eq(&weights, &curve.weights));
        assert!(curve.max_weight.get().is_none());
        assert_eq!(curve.control_points[1].z().to_bits(), (-0.0_f64).to_bits());
        let owned = NurbsCurve::new(
            curve.degree,
            knots.as_ref().clone(),
            points.as_ref().clone(),
            weights.as_ref().clone(),
        )
        .unwrap();
        assert_eq!(owned.max_weight.get().copied(), Some(f64::from_bits(2)));
    }

    #[cfg(feature = "serde")]
    #[test]
    fn deserialized_curve_validation_keeps_roundtrip_and_cache_behavior() {
        let encoded = serde_json::to_string(&raw()).unwrap();
        let curve: NurbsCurve = serde_json::from_str(&encoded).unwrap();
        curve.validate().unwrap();
        assert!(curve.max_weight.get().is_none());
        assert_eq!(serde_json::to_string(&curve).unwrap(), encoded);
        let mut malformed: serde_json::Value = serde_json::from_str(&encoded).unwrap();
        malformed["degree"] = 0.into();
        let curve: NurbsCurve = serde_json::from_value(malformed).unwrap();
        assert_error(&curve, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 0,
                    control_points: 2
                }
            )
        });
    }
}
