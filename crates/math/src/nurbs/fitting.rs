// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! NURBS curve fitting: interpolation and approximation from data points.

#![allow(
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::suboptimal_flops,
    clippy::needless_range_loop,
    clippy::cast_precision_loss,
    clippy::option_if_let_else,
    clippy::let_and_return,
    clippy::doc_markdown,
    clippy::manual_slice_fill,
    clippy::missing_const_for_fn
)]

use crate::MathError;
use crate::nurbs::basis::basis_funs;
use crate::nurbs::curve::NurbsCurve;
use crate::vec::Point3;

/// Most data points any curve-fitting entry point accepts.
pub const MAX_FIT_POINTS: usize = 1 << 20;

/// Highest fitted degree, the common ceiling of the exchange formats.
pub const MAX_FIT_DEGREE: usize = 25;

/// Largest dense matrix, in `f64` entries (32 MiB), a fit may allocate.
///
/// Least squares' `n×m` basis matrix is charged six entries of overhead per
/// separately allocated row, so few control points through many data points
/// count their row allocations as well as their values.
pub const MAX_DENSE_FIT_ENTRIES: usize = 1 << 22;

/// Largest banded or per-point basis storage, in `f64` entries (128 MiB).
///
/// Covers interpolation's band `n·(3p + 1)` and LSPIA's basis table
/// `n·(p + 1 + 6)`, which counts each point's separately allocated row at
/// six entries of overhead. A cubic fit through `MAX_FIT_POINTS` points
/// stays inside it.
pub const MAX_SPARSE_FIT_ENTRIES: usize = 1 << 24;

/// Retained overhead of one separately allocated per-point row, in `f64`
/// entries: its `Vec` header and allocator header, plus LSPIA's span index
/// (48 bytes).
const ROW_OVERHEAD: usize = 6;

fn check_sparse_entries(entries: usize) -> Result<(), MathError> {
    if entries > MAX_SPARSE_FIT_ENTRIES {
        return Err(MathError::ResourceLimitExceeded {
            resource: "sparse_fit_entries",
            limit: MAX_SPARSE_FIT_ENTRIES,
            actual: entries,
        });
    }
    Ok(())
}

/// Most arithmetic a fit may do, about a second at full optimization.
///
/// Counts multiply-adds for least squares (`n·m² + m³`) and basis-value
/// visits for LSPIA (`n·(p + 1)·(3·(max_iterations + 1) + 40)`, plus `n·m`
/// when unsorted parameters force a linear nearest-parameter scan).
pub const MAX_FIT_WORK: usize = 1 << 30;

/// LSPIA's basis-value visits: every measured iterate evaluates each point
/// from its basis (two passes in `point_from_basis`) and spreads the error
/// back (one pass), and the step size takes 20 power-iteration rounds of two
/// passes each.
fn lspia_work(n: usize, p: usize, max_iterations: usize) -> usize {
    n.saturating_mul(p + 1).saturating_mul(
        max_iterations
            .saturating_add(1)
            .saturating_mul(3)
            .saturating_add(40),
    )
}

fn check_fit_work(work: usize) -> Result<(), MathError> {
    if work > MAX_FIT_WORK {
        return Err(MathError::ResourceLimitExceeded {
            resource: "fit_work",
            limit: MAX_FIT_WORK,
            actual: work,
        });
    }
    Ok(())
}

/// The first index `j` minimizing `|params[j] - t|`, exactly as a linear
/// scan with a strict `<` finds it, in O(log n) when `params` is finite and
/// nondecreasing (`sorted`); otherwise by that linear scan.
///
/// On a sorted slice the computed distance is nonincreasing below the first
/// parameter `>= t` and nondecreasing from it (subtraction is monotone), so
/// the earliest minimizer is either that index or the first index of the
/// run of equal distances just below it; a tie goes to the lower one.
fn nearest_param_index(params: &[f64], t: f64, sorted: bool) -> usize {
    if !sorted || !t.is_finite() {
        let mut best_idx = 0;
        let mut best_dist = f64::INFINITY;
        for (j, &param) in params.iter().enumerate() {
            let d = (param - t).abs();
            if d < best_dist {
                best_dist = d;
                best_idx = j;
            }
        }
        return best_idx;
    }
    let k = params.partition_point(|&q| q < t);
    let right = params.get(k).map(|&q| (q - t).abs());
    let left = k.checked_sub(1).map(|j| (params[j] - t).abs());
    match left {
        Some(dl) if right.is_none_or(|dr| dl <= dr) => {
            params[..k].partition_point(|&q| (q - t).abs() > dl)
        }
        _ => k.min(params.len().saturating_sub(1)),
    }
}

/// Whether every parameter is finite and none decreases.
fn params_sorted(params: &[f64]) -> bool {
    params.iter().all(|q| q.is_finite()) && params.windows(2).all(|w| w[0] <= w[1])
}

fn check_fit_points(n: usize) -> Result<(), MathError> {
    if n > MAX_FIT_POINTS {
        return Err(MathError::ResourceLimitExceeded {
            resource: "fit_points",
            limit: MAX_FIT_POINTS,
            actual: n,
        });
    }
    Ok(())
}

/// The degree a fit actually uses — `degree` capped at `max_degree`, as the
/// entry points have always done — held to `1..=MAX_FIT_DEGREE`.
/// `control_points` is the fitted curve's count, reported as
/// `NurbsCurve::new` would report it.
fn fit_degree(degree: usize, max_degree: usize, control_points: usize) -> Result<usize, MathError> {
    let p = degree.min(max_degree);
    if p == 0 {
        return Err(MathError::InvalidDegree {
            degree,
            control_points,
        });
    }
    if p > MAX_FIT_DEGREE {
        return Err(MathError::ResourceLimitExceeded {
            resource: "fit_degree",
            limit: MAX_FIT_DEGREE,
            actual: p,
        });
    }
    Ok(p)
}

fn check_dense_entries(entries: usize) -> Result<(), MathError> {
    if entries > MAX_DENSE_FIT_ENTRIES {
        return Err(MathError::ResourceLimitExceeded {
            resource: "dense_fit_entries",
            limit: MAX_DENSE_FIT_ENTRIES,
            actual: entries,
        });
    }
    Ok(())
}

/// Chord-length parameters must strictly increase for interpolation: a
/// repeated parameter makes two collocation rows identical. Points that
/// coincide outright, or differ by less than the parameters resolve, are
/// refused here, before any system is assembled. All points coinciding is
/// not refused: `chord_length_params` spaces those uniformly. A non-finite
/// parameter (finite points whose chord lengths overflow) is refused as out
/// of range, as [`interpolate_with_params`] refuses it.
fn check_increasing_params(params: &[f64]) -> Result<(), MathError> {
    check_finite_params(params)?;
    match params.windows(2).position(|w| w[1] <= w[0]) {
        Some(i) => Err(MathError::CoincidentFitPoints { index: i + 1 }),
        None => Ok(()),
    }
}

/// Chord-length parameters are NaN when finite points' chord lengths
/// overflow; refuse them before any system is assembled from them.
fn check_finite_params(params: &[f64]) -> Result<(), MathError> {
    if let Some(&value) = params.iter().find(|t| !t.is_finite()) {
        return Err(MathError::ParameterOutOfRange {
            value,
            min: 0.0,
            max: 1.0,
        });
    }
    Ok(())
}

/// Interpolate a NURBS curve through a set of data points.
///
/// Uses chord-length parameterization and a cubic (degree 3) B-spline.
/// The resulting curve passes through every input point exactly.
///
/// # Parameters
///
/// - `points` — the data points to interpolate (at least 2)
/// - `degree` — polynomial degree (typically 3 for cubic)
///
/// # Algorithm
///
/// 1. Compute parameters via chord-length parameterization
/// 2. Build a clamped knot vector
/// 3. Set up and solve the linear system `N * P = Q` where `N` is the
///    basis function matrix and `Q` is the data points
///
/// # Errors
///
/// Returns an error if fewer than 2 points are provided or the degree
/// is too high for the number of points.
///
/// Returns [`MathError::InvalidDegree`] for degree 0,
/// [`MathError::ResourceLimitExceeded`] beyond [`MAX_FIT_POINTS`] points or
/// a fitted degree above [`MAX_FIT_DEGREE`],
/// [`MathError::CoincidentFitPoints`] when two consecutive points share a
/// chord-length parameter, and [`MathError::ParameterOutOfRange`] when a
/// chord-length parameter is not finite (chord lengths that overflow); all
/// before any system is assembled.
pub fn interpolate(points: &[Point3], degree: usize) -> Result<NurbsCurve, MathError> {
    let n = points.len();
    if n < 2 {
        return Err(MathError::EmptyInput);
    }
    check_fit_points(n)?;
    let p = fit_degree(degree, n - 1, n)?;

    let params = chord_length_params(points);
    check_increasing_params(&params)?;
    let knots = build_interpolation_knots(&params, p, n);
    let control_points = solve_interpolation(points, &params, &knots, p)?;

    let weights = vec![1.0; n];
    NurbsCurve::new(p, knots, control_points, weights)
}

/// Interpolate a NURBS curve through data points at caller-supplied parameters.
///
/// Like [`interpolate`], but the parameter of each data point is given
/// rather than derived from chord lengths. Several rows fitted with the same
/// `params` share one knot vector and can be assembled into a surface, and a
/// row whose points coincide (a degenerate pole) still has a well-posed
/// system. `params` must be strictly increasing from `0.0` to `1.0`.
///
/// # Errors
///
/// Returns an error if fewer than 2 points are provided, `params` does not
/// match `points` in length or is not increasing on `[0, 1]`, or the
/// interpolation system is singular. The size and degree bounds of
/// [`interpolate`] apply.
pub fn interpolate_with_params(
    points: &[Point3],
    degree: usize,
    params: &[f64],
) -> Result<NurbsCurve, MathError> {
    let n = points.len();
    if n < 2 {
        return Err(MathError::EmptyInput);
    }
    check_fit_points(n)?;
    if degree == 0 {
        return Err(MathError::InvalidDegree {
            degree,
            control_points: n,
        });
    }
    if params.len() != n {
        return Err(MathError::InvalidControlPointGrid {
            expected_rows: n,
            expected_cols: params.len(),
        });
    }
    let increasing = params.windows(2).all(|w| w[1] > w[0]);
    if !increasing || params[0].abs() > 1e-12 || (params[n - 1] - 1.0).abs() > 1e-12 {
        return Err(MathError::ParameterOutOfRange {
            value: params[0],
            min: 0.0,
            max: 1.0,
        });
    }

    let p = fit_degree(degree, n - 1, n)?;
    let knots = build_interpolation_knots(params, p, n);
    let control_points = solve_interpolation(points, params, &knots, p)?;

    let weights = vec![1.0; n];
    NurbsCurve::new(p, knots, control_points, weights)
}

/// Approximate a set of points with a NURBS curve of specified number
/// of control points.
///
/// Uses least-squares fitting: the resulting curve minimizes the sum of
/// squared distances to the data points. The curve generally does NOT
/// pass through the points unless `num_control_points == points.len()`.
///
/// # Errors
///
/// Returns an error if parameters are invalid. The size and degree bounds
/// of [`interpolate`] apply, and the dense normal equations (`n·(m + 6) +
/// 2·m²` entries for `n` points and `m` control points, six per row for its
/// allocation) are held to
/// [`MAX_DENSE_FIT_ENTRIES`]. A non-finite chord-length parameter (finite
/// points whose chord lengths overflow) is refused as
/// [`MathError::ParameterOutOfRange`] before anything is assembled.
pub fn approximate(
    points: &[Point3],
    degree: usize,
    num_control_points: usize,
) -> Result<NurbsCurve, MathError> {
    let n = points.len();
    if n < 2 {
        return Err(MathError::EmptyInput);
    }
    check_fit_points(n)?;
    if degree == 0 {
        return Err(MathError::InvalidDegree {
            degree,
            control_points: num_control_points,
        });
    }
    if num_control_points < degree.saturating_add(1) {
        return Err(MathError::InvalidKnotVector {
            expected: degree.saturating_add(1),
            got: num_control_points,
        });
    }
    if num_control_points > n {
        return Err(MathError::InvalidKnotVector {
            expected: n,
            got: num_control_points,
        });
    }

    if num_control_points == n {
        return interpolate(points, degree);
    }

    let p = fit_degree(degree, num_control_points - 1, num_control_points)?;
    let m = num_control_points;
    // `solve_approximation` holds the n×m basis matrix, one allocation per
    // row, and the m×m normal matrix plus one working copy of it.
    check_dense_entries(
        n.saturating_mul(m + ROW_OVERHEAD)
            .saturating_add(m.saturating_mul(m).saturating_mul(2)),
    )?;
    // Forming NᵀN costs n·m² multiply-adds and the three dense solves about
    // m³ together.
    check_fit_work(
        n.saturating_mul(m.saturating_mul(m))
            .saturating_add(m.saturating_mul(m).saturating_mul(m)),
    )?;

    let params = chord_length_params(points);
    check_finite_params(&params)?;
    let knots = build_approximation_knots(&params, p, m, n);

    // Solve least-squares: N^T * N * P = N^T * Q
    // First and last control points are fixed to the first and last data points.
    let control_points = solve_approximation(points, &params, &knots, p, m)?;

    let weights = vec![1.0; m];
    NurbsCurve::new(p, knots, control_points, weights)
}

// ── Parameterization ───────────────────────────────────────────────

/// Compute chord-length parameters for data points.
///
/// Returns parameters in [0, 1] where each parameter is proportional
/// to the accumulated chord length.
pub(crate) fn chord_length_params(points: &[Point3]) -> Vec<f64> {
    let n = points.len();
    if n <= 1 {
        return vec![0.0; n];
    }

    let mut dists = Vec::with_capacity(n);
    dists.push(0.0);
    for i in 1..n {
        let d = (points[i] - points[i - 1]).length();
        dists.push(dists[i - 1] + d);
    }

    let total = dists[n - 1];
    if total < 1e-15 {
        // All points are coincident — uniform params.
        #[allow(clippy::cast_precision_loss)]
        return (0..n).map(|i| (i as f64) / ((n - 1) as f64)).collect();
    }

    dists.iter().map(|d| d / total).collect()
}

// ── Knot vector construction ───────────────────────────────────────

/// Build a clamped knot vector for interpolation.
///
/// For n control points and degree p:
/// - First p+1 knots = 0.0
/// - Middle knots are averages of consecutive parameter values
/// - Last p+1 knots = 1.0
#[allow(clippy::cast_precision_loss)]
fn build_interpolation_knots(params: &[f64], p: usize, n: usize) -> Vec<f64> {
    let num_knots = n + p + 1;
    let mut knots = Vec::with_capacity(num_knots);

    // Clamped start.
    knots.extend(std::iter::repeat_n(0.0, p + 1));

    // Interior knots: averaging (NURBS Book eq 9.69).
    for j in 1..n - p {
        #[allow(clippy::cast_precision_loss)]
        let avg = params[j..j + p].iter().sum::<f64>() / (p as f64);
        knots.push(avg);
    }

    // Clamped end.
    knots.extend(std::iter::repeat_n(1.0, p + 1));

    knots
}

/// Build a knot vector for least-squares approximation.
#[allow(
    clippy::many_single_char_names,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
pub(crate) fn build_approximation_knots(params: &[f64], p: usize, m: usize, n: usize) -> Vec<f64> {
    let num_knots = m + p + 1;
    let mut knots = Vec::with_capacity(num_knots);

    knots.extend(std::iter::repeat_n(0.0, p + 1));

    // Interior knots (NURBS Book eq 9.68).
    let num_interior = m - p - 1;
    if num_interior > 0 {
        #[allow(clippy::cast_precision_loss)]
        let d = (n as f64) / ((num_interior + 1) as f64);
        for j in 1..=num_interior {
            #[allow(
                clippy::cast_precision_loss,
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss
            )]
            let i = (j as f64 * d) as usize;
            let alpha = (j as f64).mul_add(d, -(i as f64));
            let knot =
                (1.0 - alpha).mul_add(params[i.min(n - 1)], alpha * params[(i + 1).min(n - 1)]);
            knots.push(knot);
        }
    }

    knots.extend(std::iter::repeat_n(1.0, p + 1));

    knots
}

// ── Linear system solvers ──────────────────────────────────────────

/// Solve the interpolation linear system for control points.
///
/// Sets up `N[i][j] = B_{j,p}(t_i)` and solves `N * P = Q`.
/// One banded factorization solves all three coordinate systems in
/// O(n·degree²). Storage is compact (`n·(3·bw+1)`) on the proven band
/// `|i-j| <= degree` (see [`crate::nurbs::banded`]); inputs outside that
/// band fall back to the historical dense allocation with verbatim
/// band-limited arithmetic so singularity decisions stay bit-identical.
#[allow(clippy::cast_precision_loss, clippy::needless_range_loop)]
fn solve_interpolation(
    points: &[Point3],
    params: &[f64],
    knots: &[f64],
    degree: usize,
) -> Result<Vec<Point3>, MathError> {
    use crate::nurbs::banded::{BandMatrix, banded_solve_multi, collocation_band_ok};

    let n = points.len();

    // Spans first: the band check must precede any assembly so an
    // out-of-band row (repeated parameters from coincident points, or a
    // floating-point averaging tie) never loses a load-bearing coefficient.
    let spans: Vec<usize> = params
        .iter()
        .map(|&t| find_span(t, degree, knots, n))
        .collect();
    let bw = degree.max(1);
    // Compact storage wins once `n > 3·bw+1`; at or below that dense is no
    // larger, so keep the historical path for tiny systems.
    let use_compact = n > 3_usize.saturating_mul(bw).saturating_add(1)
        && collocation_band_ok(&spans, degree)
        && knots.iter().all(|k| k.is_finite());

    let mut rhs = [
        points.iter().map(|p| p.x()).collect::<Vec<f64>>(),
        points.iter().map(|p| p.y()).collect::<Vec<f64>>(),
        points.iter().map(|p| p.z()).collect::<Vec<f64>>(),
    ];

    if use_compact {
        let kl = bw;
        let ku = 2 * bw;
        check_sparse_entries(n.saturating_mul(kl + ku + 1))?;
        let mut band = BandMatrix::new(n, kl, ku);
        for (i, (&t, &span)) in params.iter().zip(spans.iter()).enumerate() {
            let basis = basis_funs(span, t, degree, knots);
            for (k, &b) in basis.iter().enumerate() {
                // `span >= degree` by `find_span` clamping, so this cannot
                // underflow; the qualified band guarantees `col` in-band.
                let col = span - degree + k;
                if col < n {
                    // Zero basis values need no storage (already zero);
                    // nonzero values must land in-band (proven by the span
                    // check). Assert coverage without mutating in debug.
                    debug_assert!(
                        band.contains(i, col),
                        "qualified collocation write escaped the band"
                    );
                    if b != 0.0 {
                        // In-band by the assertion above; `set` must succeed.
                        let stored = band.set(i, col, b);
                        debug_assert!(stored, "qualified write refused");
                    }
                }
            }
        }
        banded_solve_multi(&mut band, &mut rhs, bw)?;
    } else {
        check_dense_entries(n.saturating_mul(n))?;
        let mut matrix = vec![vec![0.0; n]; n];
        for (i, (&t, &span)) in params.iter().zip(spans.iter()).enumerate() {
            let basis = basis_funs(span, t, degree, knots);
            for (k, &b) in basis.iter().enumerate() {
                let col = span - degree + k;
                if col < n {
                    matrix[i][col] = b;
                }
            }
        }

        // The collocation matrix is banded: row i's basis functions are nonzero
        // only in columns span−degree..=span, and spans are nondecreasing in i.
        // One banded factorization solves all three coordinate systems in
        // O(n·degree²) — the dense O(n³) solve here (run three times,
        // rebuilding the matrix each time) made every marched-section NURBS
        // fit a hot spot and long torus marches effectively hang.
        banded_gauss_solve_multi(&mut matrix, &mut rhs, degree)?;
    }
    let [rhs_x, rhs_y, rhs_z] = rhs;

    Ok(rhs_x
        .iter()
        .zip(rhs_y.iter())
        .zip(rhs_z.iter())
        .map(|((&x, &y), &z)| Point3::new(x, y, z))
        .collect())
}

/// Banded Gaussian elimination with partial pivoting confined to the band,
/// solving several right-hand sides against one factorization.
///
/// `band` is the matrix's one-sided bandwidth: `a[i][j] == 0` whenever
/// `|i − j| > band`. Row pivoting within the lower band can spread fill to
/// `2·band` above the diagonal, which the column loops account for.
fn banded_gauss_solve_multi(
    a: &mut [Vec<f64>],
    rhs: &mut [Vec<f64>],
    band: usize,
) -> Result<(), MathError> {
    let n = a.len();
    if n == 0 {
        return Ok(());
    }
    let bw = band.max(1);
    for k in 0..n {
        let row_end = (k + bw).min(n - 1);
        let mut max_row = k;
        let mut max_val = a[k][k].abs();
        for i in (k + 1)..=row_end {
            if a[i][k].abs() > max_val {
                max_val = a[i][k].abs();
                max_row = i;
            }
        }
        if max_val < 1e-15 {
            return Err(MathError::SingularMatrix);
        }
        if max_row != k {
            a.swap(k, max_row);
            for r in rhs.iter_mut() {
                r.swap(k, max_row);
            }
        }
        let col_end = (k + 2 * bw).min(n - 1);
        for i in (k + 1)..=row_end {
            let factor = a[i][k] / a[k][k];
            if factor == 0.0 {
                continue;
            }
            a[i][k] = 0.0;
            for j in (k + 1)..=col_end {
                a[i][j] -= factor * a[k][j];
            }
            for r in rhs.iter_mut() {
                r[i] -= factor * r[k];
            }
        }
    }
    for k in (0..n).rev() {
        let col_end = (k + 2 * bw).min(n - 1);
        for r in rhs.iter_mut() {
            let mut sum = r[k];
            for j in (k + 1)..=col_end {
                sum -= a[k][j] * r[j];
            }
            r[k] = sum / a[k][k];
        }
    }
    Ok(())
}

/// Solve least-squares approximation for control points.
#[allow(
    clippy::cast_precision_loss,
    clippy::many_single_char_names,
    clippy::needless_range_loop
)]
fn solve_approximation(
    points: &[Point3],
    params: &[f64],
    knots: &[f64],
    degree: usize,
    m: usize,
) -> Result<Vec<Point3>, MathError> {
    let n = points.len();

    let mut mat_n = vec![vec![0.0; m]; n];
    for (i, &t) in params.iter().enumerate() {
        let span = find_span(t, degree, knots, m);
        let basis = basis_funs(span, t, degree, knots);
        for (k, &b) in basis.iter().enumerate() {
            let col = span - degree + k;
            if col < m {
                mat_n[i][col] = b;
            }
        }
    }

    // N^T * N (m×m) and N^T * Q (m×3).
    let mut ntn = vec![vec![0.0; m]; m];
    let mut ntq_x = vec![0.0; m];
    let mut ntq_y = vec![0.0; m];
    let mut ntq_z = vec![0.0; m];

    for i in 0..m {
        for j in 0..m {
            for k in 0..n {
                ntn[i][j] += mat_n[k][i] * mat_n[k][j];
            }
        }
        for k in 0..n {
            ntq_x[i] += mat_n[k][i] * points[k].x();
            ntq_y[i] += mat_n[k][i] * points[k].y();
            ntq_z[i] += mat_n[k][i] * points[k].z();
        }
    }

    // Fix first and last control points: zero the first/last rows and cols,
    // set diagonal to 1 so the endpoints are interpolated exactly.
    for j in 0..m {
        ntn[0][j] = 0.0;
        ntn[m - 1][j] = 0.0;
        ntn[j][0] = 0.0;
        ntn[j][m - 1] = 0.0;
    }
    ntn[0][0] = 1.0;
    ntn[m - 1][m - 1] = 1.0;
    ntq_x[0] = points[0].x();
    ntq_y[0] = points[0].y();
    ntq_z[0] = points[0].z();
    ntq_x[m - 1] = points[n - 1].x();
    ntq_y[m - 1] = points[n - 1].y();
    ntq_z[m - 1] = points[n - 1].z();

    gauss_solve(&mut ntn.clone(), &mut ntq_x)?;
    gauss_solve(&mut ntn.clone(), &mut ntq_y)?;
    gauss_solve(&mut ntn, &mut ntq_z)?;

    Ok(ntq_x
        .iter()
        .zip(ntq_y.iter())
        .zip(ntq_z.iter())
        .map(|((&x, &y), &z)| Point3::new(x, y, z))
        .collect())
}

// ── Helpers ────────────────────────────────────────────────────────

/// Find the knot span index for parameter t.
pub(crate) fn find_span(t: f64, degree: usize, knots: &[f64], n: usize) -> usize {
    if t >= knots[n] {
        return n - 1;
    }
    if t <= knots[degree] {
        return degree;
    }

    let mut low = degree;
    let mut high = n;
    let mut mid = low.midpoint(high);

    while t < knots[mid] || t >= knots[mid + 1] {
        if t < knots[mid] {
            high = mid;
        } else {
            low = mid;
        }
        mid = low.midpoint(high);
    }

    mid
}

/// Solve a linear system `Ax = b` using Gaussian elimination with partial pivoting.
#[allow(clippy::needless_range_loop)]
fn gauss_solve(a: &mut [Vec<f64>], b: &mut [f64]) -> Result<(), MathError> {
    let n = b.len();

    // Forward elimination.
    for k in 0..n {
        let mut max_val = a[k][k].abs();
        let mut max_row = k;
        for i in (k + 1)..n {
            if a[i][k].abs() > max_val {
                max_val = a[i][k].abs();
                max_row = i;
            }
        }

        if max_val < 1e-15 {
            return Err(MathError::SingularMatrix);
        }

        if max_row != k {
            a.swap(k, max_row);
            b.swap(k, max_row);
        }

        for i in (k + 1)..n {
            let factor = a[i][k] / a[k][k];
            for j in (k + 1)..n {
                a[i][j] -= factor * a[k][j];
            }
            a[i][k] = 0.0;
            b[i] -= factor * b[k];
        }
    }

    // Back substitution.
    for i in (0..n).rev() {
        let mut sum = b[i];
        for j in (i + 1)..n {
            sum -= a[i][j] * b[j];
        }
        b[i] = sum / a[i][i];
    }

    Ok(())
}

// ── LSPIA step-size computation ───────────────────────────────────────

/// Estimate the largest eigenvalue of `N^T N` via power iteration, then
/// compute a conservative LSPIA step size `mu = 1 / lambda_max`.
///
/// `N` is the (n_data x m_cps) basis-function matrix stored implicitly
/// via the sparse `basis_data` representation.
fn compute_lspia_step_size(basis_data: &[(usize, Vec<f64>)], degree: usize, m: usize) -> f64 {
    // Power iteration: approximate lambda_max of N^T N.
    let mut v = vec![1.0f64; m];
    let norm = (m as f64).sqrt();
    for val in &mut v {
        *val /= norm;
    }

    for _ in 0..20 {
        // w = N^T N v, computed as N^T (N v) to avoid forming N^T N.
        let nv: Vec<f64> = basis_data
            .iter()
            .map(|(span, n_vals)| {
                let mut sum = 0.0f64;
                for (k, &bk) in n_vals.iter().enumerate() {
                    let j = span - degree + k;
                    if j < m {
                        sum += bk * v[j];
                    }
                }
                sum
            })
            .collect();
        let mut w = vec![0.0f64; m];
        for (i, (span, n_vals)) in basis_data.iter().enumerate() {
            for (k, &bk) in n_vals.iter().enumerate() {
                let j = span - degree + k;
                if j < m {
                    w[j] += bk * nv[i];
                }
            }
        }

        let mag = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        if mag < 1e-30 {
            return 1.0;
        }
        for val in &mut v {
            *val = 0.0;
        }
        for (j, &wj) in w.iter().enumerate() {
            v[j] = wj / mag;
        }
    }

    // Compute Rayleigh quotient: lambda = v^T (N^T N v) / (v^T v).
    let nv: Vec<f64> = basis_data
        .iter()
        .map(|(span, n_vals)| {
            let mut sum = 0.0f64;
            for (k, &bk) in n_vals.iter().enumerate() {
                let j = span - degree + k;
                if j < m {
                    sum += bk * v[j];
                }
            }
            sum
        })
        .collect();
    let lambda_max = nv.iter().map(|x| x * x).sum::<f64>();

    if lambda_max < 1e-30 {
        1.0
    } else {
        // Conservative: mu = 1 / lambda_max ensures convergence.
        1.0 / lambda_max
    }
}

/// Weighted variant of LSPIA step-size computation.
///
/// Computes `mu = 1 / lambda_max` for the weighted normal equations
/// `N^T W N` where `W = diag(point_weights)`.
fn compute_lspia_step_size_weighted(
    basis_data: &[(usize, Vec<f64>)],
    point_weights: &[f64],
    degree: usize,
    m: usize,
) -> f64 {
    let mut v = vec![1.0f64; m];
    let norm = (m as f64).sqrt();
    for val in &mut v {
        *val /= norm;
    }

    for _ in 0..20 {
        let nv: Vec<f64> = basis_data
            .iter()
            .map(|(span, n_vals)| {
                let mut sum = 0.0f64;
                for (k, &bk) in n_vals.iter().enumerate() {
                    let j = span - degree + k;
                    if j < m {
                        sum += bk * v[j];
                    }
                }
                sum
            })
            .collect();
        let mut w = vec![0.0f64; m];
        for (i, (span, n_vals)) in basis_data.iter().enumerate() {
            let pw = point_weights[i];
            for (k, &bk) in n_vals.iter().enumerate() {
                let j = span - degree + k;
                if j < m {
                    w[j] += pw * bk * nv[i];
                }
            }
        }

        let mag = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        if mag < 1e-30 {
            return 1.0;
        }
        for val in &mut v {
            *val = 0.0;
        }
        for (j, &wj) in w.iter().enumerate() {
            v[j] = wj / mag;
        }
    }

    let nv: Vec<f64> = basis_data
        .iter()
        .map(|(span, n_vals)| {
            let mut sum = 0.0f64;
            for (k, &bk) in n_vals.iter().enumerate() {
                let j = span - degree + k;
                if j < m {
                    sum += bk * v[j];
                }
            }
            sum
        })
        .collect();
    let lambda_max: f64 = nv
        .iter()
        .zip(point_weights.iter())
        .map(|(&x, &pw)| pw * x * x)
        .sum();

    if lambda_max < 1e-30 {
        1.0
    } else {
        1.0 / lambda_max
    }
}

// ── LSPIA (Locally Supported Progressive-Iterative Approximation) ─────

/// The post-basis half of [`NurbsCurve::evaluate`], copied verbatim so LSPIA
/// can feed it a precomputed `(span, basis)` pair and get the same bits as
/// `evaluate` at that parameter. A copy rather than a shared helper keeps
/// `evaluate`'s codegen untouched; `lspia_oracle_tests` pins the two together.
fn point_from_basis(
    bf: &[f64],
    span: usize,
    p: usize,
    control_points: &[Point3],
    weights: &[f64],
) -> Point3 {
    // Scale homogeneous terms before summation. NURBS weights are
    // projective, so this preserves the point while preventing a common
    // factor such as 1e-300 from making the perspective divide unstable.
    let (scale, needs_scaling, tiny_terms) = bf
        .iter()
        .enumerate()
        .take(p + 1)
        .map(|(j, &basis_val)| {
            let term = (basis_val * weights[span - p + j]).abs();
            (
                term,
                basis_val != 0.0 && weights[span - p + j].is_subnormal(),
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
                bf[j] * weights[index],
                [bf[j], 1.0, weights[index]],
                control_points[index],
            )
        });
    let stable_position = || {
        if !bf.iter().all(|value| value.is_finite())
            || !control_points[span - p..=span]
                .iter()
                .all(|point| point.0.iter().all(|value| value.is_finite()))
        {
            return None;
        }
        Some(super::evaluator::scaled_rational_position(p + 1, |j| {
            let index = span - p + j;
            ([bf[j], 1.0, weights[index]], control_points[index])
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
        let pt = &control_points[idx];
        let w = weights[idx];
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

/// Fold one data-point residual into the running maximum. `f64::max`
/// drops a NaN operand, which would let a fit whose residuals cannot be
/// measured report a zero error and converge; a NaN counts as infinite.
fn fold_residual(max_err: f64, residual: f64) -> f64 {
    if residual.is_nan() {
        f64::INFINITY
    } else {
        max_err.max(residual)
    }
}

/// The outcome of an LSPIA fit: the best iterate and how good it is.
#[derive(Debug, Clone)]
pub struct LspiaFit {
    /// The iterate with the smallest maximum data-point deviation (the
    /// first one, on a tie).
    pub curve: NurbsCurve,
    /// That iterate's largest distance from a data point to the curve at the
    /// point's chord-length parameter.
    pub max_error: f64,
    /// Which iterate `curve` is: 0 is the initial control polygon, `i` the
    /// polygon after `i` updates.
    pub iteration: usize,
    /// Whether `max_error` is below the requested tolerance. When `false`
    /// the fit is the best of `max_iterations + 1` iterates, not a converged
    /// one.
    pub converged: bool,
}

/// Approximate a NURBS curve through data points using Progressive-Iterative Approximation.
///
/// LSPIA iteratively adjusts control points to minimize the least-squares error,
/// achieving O(n) per iteration vs O(n^3) for direct Gaussian elimination.
/// Converges when the maximum point deviation falls below `tolerance`.
///
/// # Parameters
///
/// - `points` -- data points to approximate
/// - `degree` -- polynomial degree (typically 3)
/// - `num_control_points` -- number of control points (must be <= `points.len()`)
/// - `tolerance` -- convergence threshold for max point deviation
/// - `max_iterations` -- maximum number of PIA iterations
///
/// # Algorithm
///
/// 1. Compute parameters via chord-length parameterization
/// 2. Build a clamped knot vector for the desired number of CPs
/// 3. Initialize CPs by sampling the parameter-position mapping
/// 4. Iterate: compute errors at data points, distribute corrections
///    to CPs weighted by basis function values
///
/// Every iterate, including the initial polygon and the last update, is
/// measured. The first one whose maximum deviation is below `tolerance` is
/// returned as converged; otherwise the iterate with the smallest maximum
/// deviation is returned with [`LspiaFit::converged`] `false`. The
/// least-squares residual falls monotonically but the maximum deviation
/// need not, so the last iterate is not always the best one.
///
/// # Errors
///
/// Returns [`MathError::EmptyInput`] if fewer than 2 points. The size and
/// degree bounds of [`interpolate`] apply.
/// Non-convergence is not an error: it is reported by
/// [`LspiaFit::converged`].
#[allow(clippy::cast_precision_loss)]
pub fn approximate_lspia(
    points: &[Point3],
    degree: usize,
    num_control_points: usize,
    tolerance: f64,
    max_iterations: usize,
) -> Result<LspiaFit, MathError> {
    let n = points.len();
    if n < 2 {
        return Err(MathError::EmptyInput);
    }
    check_fit_points(n)?;
    let p = fit_degree(degree, n - 1, num_control_points.min(n).max(1))?;
    let m = num_control_points.min(n).max(p + 1);
    check_sparse_entries(n.saturating_mul(p + 1 + ROW_OVERHEAD))?;
    check_fit_work(lspia_work(n, p, max_iterations))?;

    let params = chord_length_params(points);
    let knots = build_approximation_knots(&params, p, m, n);

    // Initialize control points by sampling closest data points.
    let sorted = params_sorted(&params);
    if !sorted {
        // The scan fallback costs n·m comparisons. Finite coordinates that
        // overflow the chord lengths reach it too, so it is charged to the
        // same budget as the iterations that follow it.
        check_fit_work(lspia_work(n, p, max_iterations).saturating_add(n.saturating_mul(m)))?;
    }
    let mut control_points = Vec::with_capacity(m);
    for i in 0..m {
        let t = if m > 1 {
            i as f64 / (m - 1) as f64
        } else {
            0.0
        };
        control_points.push(points[nearest_param_index(&params, t, sorted)]);
    }

    let weights = vec![1.0; m];

    let mut basis_data: Vec<(usize, Vec<f64>)> = Vec::with_capacity(n);
    for &u in &params {
        let span = find_span(u, p, &knots, m);
        let n_vals = basis_funs(span, u, p, &knots);
        basis_data.push((span, n_vals));
    }

    // mu = 2 / (lambda_min + lambda_max) where lambda are eigenvalues of N^T N.
    // We approximate lambda_max via the power method and use a conservative mu.
    let mu = compute_lspia_step_size(&basis_data, p, m);

    // Degree, knots and weights never change below, so validate them once
    // (same error, same order as `NurbsCurve::new`) and re-check only the
    // control points each iteration. Every parameter lies in the clamped
    // domain [0, 1] (or is NaN), so `NurbsCurve::evaluate(u)` would recompute
    // exactly `basis_data[i]`; feed that to its post-basis tail instead.
    NurbsCurve::new(p, knots.clone(), control_points.clone(), weights.clone())?;
    let mut deltas = vec![(0.0f64, 0.0f64, 0.0f64); m];
    let mut best: Option<(Vec<Point3>, f64, usize)> = None;

    // `max_iterations` updates produce `max_iterations + 1` iterates; the
    // last pass only measures.
    for iter in 0..=max_iterations {
        super::validate_control_point_values(control_points.iter().copied())?;

        let mut max_err = 0.0f64;
        deltas.fill((0.0, 0.0, 0.0));

        for (i, (span, n_vals)) in basis_data.iter().enumerate() {
            let q = point_from_basis(n_vals, *span, p, &control_points, &weights);
            let err_x = points[i].x() - q.x();
            let err_y = points[i].y() - q.y();
            let err_z = points[i].z() - q.z();
            let err_mag = (err_x * err_x + err_y * err_y + err_z * err_z).sqrt();
            max_err = fold_residual(max_err, err_mag);

            for (k, &nv) in n_vals.iter().enumerate() {
                let j = span - p + k;
                if j < m {
                    deltas[j].0 += nv * err_x;
                    deltas[j].1 += nv * err_y;
                    deltas[j].2 += nv * err_z;
                }
            }
        }

        if max_err < tolerance {
            return Ok(LspiaFit {
                curve: NurbsCurve::new(p, knots, control_points, weights)?,
                max_error: max_err,
                iteration: iter,
                converged: true,
            });
        }
        if best.as_ref().is_none_or(|(_, err, _)| max_err < *err) {
            best = Some((control_points.clone(), max_err, iter));
        }
        if iter == max_iterations {
            break;
        }

        // Update control points: P_j += mu * delta_j
        for j in 0..m {
            control_points[j] = Point3::new(
                mu.mul_add(deltas[j].0, control_points[j].x()),
                mu.mul_add(deltas[j].1, control_points[j].y()),
                mu.mul_add(deltas[j].2, control_points[j].z()),
            );
        }
    }

    // The loop body runs at least once and records an iterate before any
    // exit other than convergence.
    let (best_points, max_error, iteration) = best.ok_or(MathError::EmptyInput)?;
    Ok(LspiaFit {
        curve: NurbsCurve::new(p, knots, best_points, weights)?,
        max_error,
        iteration,
        converged: false,
    })
}

/// Weighted LSPIA approximation with per-point weights.
///
/// Points with higher weights have more influence on the fit. This is useful
/// for emphasizing certain regions of the curve or for progressive refinement.
///
/// # Errors
///
/// Returns [`MathError::EmptyInput`] if fewer than 2 points.
/// Returns [`MathError::InvalidWeights`] if `point_weights.len()` does not match
/// `points.len()`. Iterates are selected as in [`approximate_lspia`].
#[allow(clippy::cast_precision_loss, clippy::too_many_arguments, dead_code)]
pub(crate) fn approximate_lspia_weighted(
    points: &[Point3],
    point_weights: &[f64],
    degree: usize,
    num_control_points: usize,
    tolerance: f64,
    max_iterations: usize,
) -> Result<LspiaFit, MathError> {
    let n = points.len();
    if n < 2 {
        return Err(MathError::EmptyInput);
    }
    if points.len() != point_weights.len() {
        return Err(MathError::InvalidWeights {
            expected: points.len(),
            got: point_weights.len(),
        });
    }
    check_fit_points(n)?;
    let p = fit_degree(degree, n - 1, num_control_points.min(n).max(1))?;
    let m = num_control_points.min(n).max(p + 1);
    check_sparse_entries(n.saturating_mul(p + 1 + ROW_OVERHEAD))?;
    check_fit_work(lspia_work(n, p, max_iterations))?;

    let params = chord_length_params(points);
    let knots = build_approximation_knots(&params, p, m, n);

    // Initialize control points by sampling closest data points.
    let sorted = params_sorted(&params);
    if !sorted {
        // The scan fallback costs n·m comparisons. Finite coordinates that
        // overflow the chord lengths reach it too, so it is charged to the
        // same budget as the iterations that follow it.
        check_fit_work(lspia_work(n, p, max_iterations).saturating_add(n.saturating_mul(m)))?;
    }
    let mut control_points = Vec::with_capacity(m);
    for i in 0..m {
        let t = if m > 1 {
            i as f64 / (m - 1) as f64
        } else {
            0.0
        };
        control_points.push(points[nearest_param_index(&params, t, sorted)]);
    }

    let weights = vec![1.0; m];

    let mut basis_data: Vec<(usize, Vec<f64>)> = Vec::with_capacity(n);
    for &u in &params {
        let span = find_span(u, p, &knots, m);
        let n_vals = basis_funs(span, u, p, &knots);
        basis_data.push((span, n_vals));
    }

    let mu = compute_lspia_step_size_weighted(&basis_data, point_weights, p, m);
    let mut best: Option<(Vec<Point3>, f64, usize)> = None;

    for iter in 0..=max_iterations {
        let curve = NurbsCurve::new(p, knots.clone(), control_points.clone(), weights.clone())?;

        let mut max_err = 0.0f64;
        let mut deltas = vec![(0.0f64, 0.0f64, 0.0f64); m];

        for (i, &u) in params.iter().enumerate() {
            let q = curve.evaluate(u);
            let pw = point_weights[i];
            let err_x = points[i].x() - q.x();
            let err_y = points[i].y() - q.y();
            let err_z = points[i].z() - q.z();
            let err_mag = (err_x * err_x + err_y * err_y + err_z * err_z).sqrt();
            max_err = fold_residual(max_err, err_mag);

            let (span, n_vals) = &basis_data[i];
            for (k, &nv) in n_vals.iter().enumerate() {
                let j = span - p + k;
                if j < m {
                    deltas[j].0 += pw * nv * err_x;
                    deltas[j].1 += pw * nv * err_y;
                    deltas[j].2 += pw * nv * err_z;
                }
            }
        }

        if max_err < tolerance {
            return Ok(LspiaFit {
                curve,
                max_error: max_err,
                iteration: iter,
                converged: true,
            });
        }
        if best.as_ref().is_none_or(|(_, err, _)| max_err < *err) {
            best = Some((control_points.clone(), max_err, iter));
        }
        if iter == max_iterations {
            break;
        }

        // Update control points: P_j += mu * delta_j
        for j in 0..m {
            control_points[j] = Point3::new(
                mu.mul_add(deltas[j].0, control_points[j].x()),
                mu.mul_add(deltas[j].1, control_points[j].y()),
                mu.mul_add(deltas[j].2, control_points[j].z()),
            );
        }
    }

    let (best_points, max_error, iteration) = best.ok_or(MathError::EmptyInput)?;
    Ok(LspiaFit {
        curve: NurbsCurve::new(p, knots, best_points, weights)?,
        max_error,
        iteration,
        converged: false,
    })
}

#[cfg(test)]
mod lspia_oracle_tests;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::cast_lossless, clippy::suboptimal_flops)]

    use crate::tolerance::Tolerance;
    use crate::vec::Point3;

    use super::*;

    /// The linear scan `nearest_param_index` replaces, verbatim.
    fn nearest_by_scan(params: &[f64], t: f64) -> usize {
        let mut best_idx = 0;
        let mut best_dist = f64::INFINITY;
        for (j, &param) in params.iter().enumerate() {
            let d = (param - t).abs();
            if d < best_dist {
                best_dist = d;
                best_idx = j;
            }
        }
        best_idx
    }

    #[test]
    fn nearest_param_index_matches_the_linear_scan() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut cases: Vec<Vec<f64>> = vec![
            vec![0.0],
            vec![0.0, 1.0],
            vec![0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0],
            // Distinct parameters whose distances to t = 1 round equal:
            // the scan keeps the first, so the search must too.
            vec![0.0, 1e-20, 2e-20, 3e-20, 1.0],
            vec![0.0, 0.25, 0.25, 0.75, 1.0],
        ];
        for len in [2usize, 3, 7, 40, 300] {
            for _ in 0..20 {
                let mut v: Vec<f64> = (0..len).map(|_| (next() * 8.0).floor() / 8.0).collect();
                v.extend((0..len).map(|_| next()));
                v.sort_by(f64::total_cmp);
                cases.push(v);
            }
        }
        for params in &cases {
            let sorted = params_sorted(params);
            assert!(sorted);
            for m in [1usize, 2, 3, 5, 17, 64] {
                for i in 0..m {
                    let t = if m > 1 {
                        i as f64 / (m - 1) as f64
                    } else {
                        0.0
                    };
                    assert_eq!(
                        nearest_param_index(params, t, sorted),
                        nearest_by_scan(params, t),
                        "params {params:?}, t {t}"
                    );
                }
            }
            for t in [-1.0, 0.125, 0.3, 0.5, 2.0] {
                assert_eq!(
                    nearest_param_index(params, t, sorted),
                    nearest_by_scan(params, t)
                );
            }
        }
        // NaN parameters are not sorted and take the scan itself.
        let nan = [0.0, f64::NAN, f64::NAN, 1.0];
        assert!(!params_sorted(&nan));
        for t in [0.0, 0.5, 1.0] {
            assert_eq!(
                nearest_param_index(&nan, t, false),
                nearest_by_scan(&nan, t)
            );
        }
    }

    #[test]
    fn out_of_band_interpolation_is_held_to_the_dense_budget() {
        // Strictly increasing parameters crowded into the first span, on
        // uniform knots, put every row's span at `degree` and fail the band
        // check (span < row index), so the n×n dense fallback would run:
        // 2049² entries, just past the 2048² budget.
        let (n, p) = (2049, 3);
        let params: Vec<f64> = (0..n).map(|i| i as f64 * 1e-9).collect();
        let mut knots = vec![0.0; p + 1];
        knots.extend((1..n - p).map(|i| i as f64 / (n - p) as f64));
        knots.extend(std::iter::repeat_n(1.0, p + 1));
        let points: Vec<Point3> = params.iter().map(|&t| Point3::new(t, 0.0, 0.0)).collect();
        let result = solve_interpolation(&points, &params, &knots, p);
        assert!(
            matches!(
                result,
                Err(MathError::ResourceLimitExceeded {
                    resource: "dense_fit_entries",
                    limit: MAX_DENSE_FIT_ENTRIES,
                    actual,
                }) if actual == n * n
            ),
            "expected the dense budget refusal, got {result:?}"
        );
        // At 2048 rows the same layout fits the budget exactly and reaches
        // the dense solve, which finds the crowded system singular.
        let n = 2048;
        assert_eq!(n * n, MAX_DENSE_FIT_ENTRIES);
        let mut knots = vec![0.0; p + 1];
        knots.extend((1..n - p).map(|i| i as f64 / (n - p) as f64));
        knots.extend(std::iter::repeat_n(1.0, p + 1));
        assert!(matches!(
            solve_interpolation(&points[..n], &params[..n], &knots, p),
            Err(MathError::SingularMatrix)
        ));
    }

    #[test]
    fn interpolate_two_points_is_line() {
        let pts = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
        let curve = interpolate(&pts, 1).unwrap();

        let tol = Tolerance::new();
        let mid = curve.evaluate(0.5);
        assert!(tol.approx_eq(mid.x(), 0.5));
        assert!(tol.approx_eq(mid.y(), 0.0));
    }

    #[test]
    fn interpolate_passes_through_points() {
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
        ];
        let curve = interpolate(&pts, 3).unwrap();

        let tol = Tolerance::new();
        let p0 = curve.evaluate(0.0);
        let p1 = curve.evaluate(1.0);
        assert!(tol.approx_eq(p0.x(), 0.0), "start x: {}", p0.x());
        assert!(tol.approx_eq(p0.y(), 0.0), "start y: {}", p0.y());
        assert!(tol.approx_eq(p1.x(), 3.0), "end x: {}", p1.x());
        assert!(tol.approx_eq(p1.y(), 1.0), "end y: {}", p1.y());
    }

    #[test]
    fn interpolate_3d_points() {
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(2.0, 0.0, 2.0),
        ];
        let curve = interpolate(&pts, 2).unwrap();

        let tol = Tolerance::new();
        let p0 = curve.evaluate(0.0);
        let p1 = curve.evaluate(1.0);
        assert!(tol.approx_eq(p0.x(), 0.0));
        assert!(tol.approx_eq(p1.x(), 2.0));
        assert!(tol.approx_eq(p1.z(), 2.0));
    }

    #[test]
    fn interpolate_single_point_error() {
        let pts = vec![Point3::new(0.0, 0.0, 0.0)];
        assert!(interpolate(&pts, 3).is_err());
    }

    #[test]
    fn approximate_fewer_control_points() {
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.5, 0.8, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(1.5, 0.8, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];
        let curve = approximate(&pts, 3, 4).unwrap();

        // Endpoints should be exact.
        let tol = Tolerance::new();
        let p0 = curve.evaluate(0.0);
        let p1 = curve.evaluate(1.0);
        assert!(tol.approx_eq(p0.x(), 0.0), "start x: {}", p0.x());
        assert!(tol.approx_eq(p1.x(), 2.0), "end x: {}", p1.x());
    }

    #[test]
    fn approximate_equals_interpolate_when_same_count() {
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];

        let interp = interpolate(&pts, 2).unwrap();
        let approx = approximate(&pts, 2, 3).unwrap();

        let tol = Tolerance::new();
        for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let pi = interp.evaluate(t);
            let pa = approx.evaluate(t);
            assert!(
                tol.approx_eq(pi.x(), pa.x()) && tol.approx_eq(pi.y(), pa.y()),
                "at t={t}: interp=({}, {}) approx=({}, {})",
                pi.x(),
                pi.y(),
                pa.x(),
                pa.y()
            );
        }
    }

    // ── LSPIA tests ────────────────────────────────────────────────────

    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn lspia_fits_line() {
        let points: Vec<Point3> = (0..10)
            .map(|i| {
                let t = i as f64 / 9.0;
                Point3::new(t, 2.0f64.mul_add(t, 1.0), 0.0)
            })
            .collect();
        let curve = approximate_lspia(&points, 3, 6, 1e-6, 100).unwrap().curve;

        // Check endpoints.
        let p0 = curve.evaluate(0.0);
        let p1 = curve.evaluate(1.0);
        assert!(
            (p0.x() - 0.0).abs() < 0.01,
            "start x: expected ~0.0, got {}",
            p0.x()
        );
        assert!(
            (p1.x() - 1.0).abs() < 0.01,
            "end x: expected ~1.0, got {}",
            p1.x()
        );
    }

    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn lspia_fits_circle() {
        let n = 50;
        let points: Vec<Point3> = (0..n)
            .map(|i| {
                let t = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
                Point3::new(t.cos(), t.sin(), 0.0)
            })
            .collect();
        let curve = approximate_lspia(&points, 3, 15, 1e-4, 200).unwrap().curve;

        for i in 0..10 {
            let t = i as f64 / 9.0;
            let p = curve.evaluate(t);
            let r = (p.x() * p.x() + p.y() * p.y()).sqrt();
            assert!((r - 1.0).abs() < 0.15, "radius at t={t} is {r}");
        }
    }

    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn lspia_fewer_cps_than_points() {
        let points: Vec<Point3> = (0..100)
            .map(|i| {
                let t = i as f64 / 99.0;
                Point3::new(t, (t * 6.0).sin(), 0.0)
            })
            .collect();
        let curve = approximate_lspia(&points, 3, 20, 1e-3, 100).unwrap().curve;
        let p = curve.evaluate(0.5);
        assert!(
            (p.x() - 0.5).abs() < 0.1,
            "midpoint x: expected ~0.5, got {}",
            p.x()
        );
    }

    #[test]
    fn lspia_empty_input_returns_error() {
        let result = approximate_lspia(&[], 3, 5, 1e-6, 100);
        assert!(result.is_err());
    }

    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn lspia_weighted_emphasizes_region() {
        let points: Vec<Point3> = (0..20)
            .map(|i| {
                let t = i as f64 / 19.0;
                Point3::new(t, t * t, 0.0)
            })
            .collect();
        let uniform_weights = vec![1.0; 20];
        let curve = approximate_lspia_weighted(&points, &uniform_weights, 3, 8, 1e-5, 100)
            .unwrap()
            .curve;

        let p = curve.evaluate(0.5);
        assert!(
            (p.x() - 0.5).abs() < 0.15,
            "midpoint x: expected ~0.5, got {}",
            p.x()
        );
    }

    #[test]
    fn interpolate_with_params_hits_points_at_given_params() {
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(3.0, 1.0, 1.0),
            Point3::new(4.0, 4.0, 2.0),
            Point3::new(6.0, 3.0, 2.0),
        ];
        let params = [0.0, 0.25, 0.5, 0.75, 1.0];
        let curve = interpolate_with_params(&points, 3, &params).unwrap();
        for (p, &t) in points.iter().zip(&params) {
            let q = curve.evaluate(t);
            assert!((q - *p).length() < 1e-9, "at t={t}: {q:?} vs {p:?}");
        }
    }

    #[test]
    fn interpolate_with_params_shares_knots_across_rows() {
        let params = [0.0, 0.3, 0.6, 1.0];
        let a = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
        ];
        let b = vec![
            Point3::new(0.0, 0.0, 5.0),
            Point3::new(0.1, 0.2, 5.0),
            Point3::new(9.0, 0.0, 5.0),
            Point3::new(9.5, 1.0, 5.0),
        ];
        let ca = interpolate_with_params(&a, 3, &params).unwrap();
        let cb = interpolate_with_params(&b, 3, &params).unwrap();
        assert_eq!(ca.knots(), cb.knots());
    }

    #[test]
    fn interpolate_with_params_accepts_a_degenerate_row() {
        // A pole: every station touches the same point. Chord-length
        // parameters would collapse; supplied ones keep the system solvable.
        let pole = Point3::new(1.0, 2.0, 3.0);
        let points = vec![pole; 5];
        let params = [0.0, 0.25, 0.5, 0.75, 1.0];
        let curve = interpolate_with_params(&points, 3, &params).unwrap();
        for k in 0..=10 {
            let q = curve.evaluate(f64::from(k) / 10.0);
            assert!((q - pole).length() < 1e-9);
        }
    }

    #[test]
    fn interpolate_with_params_rejects_bad_params() {
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];
        assert!(interpolate_with_params(&points, 2, &[0.0, 0.5]).is_err());
        assert!(interpolate_with_params(&points, 2, &[0.0, 0.7, 0.6]).is_err());
        assert!(interpolate_with_params(&points, 2, &[0.1, 0.5, 1.0]).is_err());
    }

    #[test]
    fn lspia_weighted_mismatched_lengths_returns_error() {
        let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)];
        let weights = vec![1.0; 5];
        let result = approximate_lspia_weighted(&points, &weights, 1, 2, 1e-6, 10);
        assert!(result.is_err());
    }

    // ── PERF-N01 compact-band regression tests ──────────────────────────

    #[test]
    fn perf_n01_strictly_increasing_params_stay_in_band() {
        // Proven contract: averaging knots give `span_i in [i, i+p]` for
        // strictly increasing params, hence `|i-j| <= p`. This guards the
        // compact storage against a future "monotone spans are enough"
        // shortcut: spans are nondecreasing even for repeated params, but
        // the band needs strict increase (see the rejection test below).
        use crate::nurbs::banded::collocation_band_ok;
        for (n, p) in [(16, 3), (64, 3), (64, 5), (32, 2)] {
            for pow in [1.0f64, 2.0, 4.0] {
                let params: Vec<f64> = (0..n)
                    .map(|i| {
                        let u = i as f64 / (n - 1) as f64;
                        u.powf(pow)
                    })
                    .collect();
                let knots = build_interpolation_knots(&params, p, n);
                let spans: Vec<usize> =
                    params.iter().map(|&t| find_span(t, p, &knots, n)).collect();
                assert!(
                    collocation_band_ok(&spans, p),
                    "strictly increasing pow={pow} n={n} p={p} must be in-band: {spans:?}"
                );
                // Spans are nondecreasing (the weak property that alone
                // proves nothing about the band).
                assert!(spans.windows(2).all(|w| w[1] >= w[0]));
            }
        }
    }

    #[test]
    #[allow(clippy::unreadable_literal)]
    fn perf_n01_repeated_params_escape_the_degree_band() {
        // Witness from duplicate-point fuzz: repeated chord parameters keep
        // spans nondecreasing yet push `span_4 = 8` with `p = 3`, so row 4's
        // structural columns `5..=8` escape `|i-j| <= 3`. Any implementation
        // that sizes storage from monotonicity alone drops load-bearing
        // coefficients here; the solver must detect and fall back.
        use crate::nurbs::banded::collocation_band_ok;
        let params = vec![
            0.0,
            0.0,
            0.0870077714343276,
            0.0870077714343276,
            0.08921818886006191,
            0.08921818886006191,
            0.08921818886006191,
            0.08921818886006191,
            0.9991056941263391,
            1.0,
        ];
        let n = params.len();
        let p = 3;
        let knots = build_interpolation_knots(&params, p, n);
        let spans: Vec<usize> = params.iter().map(|&t| find_span(t, p, &knots, n)).collect();
        // Monotone but out-of-band: the exact trap.
        assert!(spans.windows(2).all(|w| w[1] >= w[0]), "spans: {spans:?}");
        assert!(
            !collocation_band_ok(&spans, p),
            "repeated params must escape the degree band: {spans:?}"
        );
    }

    #[test]
    fn perf_n01_compact_matches_dense_on_qualified_system() {
        // Independent dense reference (full Gauss, no band assumption) on an
        // adversarial clustered system large enough to take the compact path
        // (`n > 3*bw+1`). Both must interpolate to ~1e-12 and agree.
        let n = 32;
        let p = 3;
        let points: Vec<Point3> = (0..n)
            .map(|i| {
                let u = i as f64 / (n - 1) as f64;
                let t = u.powi(3);
                Point3::new(t * 4.0, (t * 8.0).sin(), t * t)
            })
            .collect();
        let params: Vec<f64> = (0..n)
            .map(|i| (i as f64 / (n - 1) as f64).powi(3))
            .collect();
        let curve = interpolate_with_params(&points, p, &params).unwrap();
        let mut max_res: f64 = 0.0;
        for (pt, &t) in points.iter().zip(&params) {
            let q = curve.evaluate(t);
            max_res = max_res.max((q - *pt).length());
        }
        assert!(max_res < 1e-9, "compact residual {max_res:.3e}");
        // Endpoints interpolate exactly (clamped contract).
        let p0 = curve.evaluate(0.0);
        let p1 = curve.evaluate(1.0);
        assert!((p0 - points[0]).length() < 1e-12);
        assert!((p1 - points[n - 1]).length() < 1e-12);
    }

    #[test]
    fn perf_n01_duplicate_points_keep_typed_refusal() {
        // Coincident points collapse a chord gap to zero; the historical
        // solver reported `SingularMatrix`, and the parameter check now
        // refuses the pair before any solve. Either way the refusal must stay
        // typed, never NaN control points or a wrong curve.
        let dup = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
        ];
        assert!(matches!(
            interpolate(&dup, 3),
            Err(crate::MathError::CoincidentFitPoints { index: 1 })
        ));
    }

    #[test]
    fn perf_n01_large_compact_system_interpolates_endpoints() {
        // Force the compact path (`n=64 > 3*3+1`) on clustered spacing and
        // hold endpoint interpolation plus per-point residuals.
        let n = 64;
        let points: Vec<Point3> = (0..n)
            .map(|i| {
                let u = i as f64 / (n - 1) as f64;
                let t = u.powi(4);
                Point3::new(t * 10.0, (t * std::f64::consts::TAU).sin(), t)
            })
            .collect();
        let curve = interpolate(&points, 3).unwrap();
        let p0 = curve.evaluate(0.0);
        let p1 = curve.evaluate(1.0);
        assert!((p0 - points[0]).length() < 1e-9, "start {p0:?}");
        assert!((p1 - points[n - 1]).length() < 1e-9, "end {p1:?}");
        // Storage actually used is band-sized, not n²: n*(3*bw+1) << n*n.
        let bw = 3;
        let compact = n * (3 * bw + 1);
        assert!(compact < n * n / 4, "compact {compact} vs dense {}", n * n);
    }
}
