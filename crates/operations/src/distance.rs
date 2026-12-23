// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Distance measurement between shapes.
//!
//! Computes minimum distance between solids and point-to-solid distance.
//! Supports planar, NURBS, and analytic (cylinder, cone, sphere, torus) faces
//! with conservative branch-and-bound acceleration.
//! Point queries involving NURBS surfaces or trims are local numerical
//! projection estimates.
//! Solid-pair minima require supported global certificates; unsupported
//! curved pairs return a typed error.

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

pub use remus_check::distance::maximum::{MaximumDistanceError, MaximumDistanceResult};

/// Global maximum-distance witnesses for qualified planar polyhedra and
/// complete native spheres, including mixed pairs. Reads every cavity shell.
///
/// Planar faces include certified affine degree-one NURBS patches with
/// whole-edge finite-domain and stored pcurve-use proofs.
///
/// Inputs require valid BReps with closed shells and simple, nested trim loops.
///
/// # Errors
/// Refuses unsupported/invalid geometry, unresolved finite arithmetic,
/// cancellation or exhausted work budgets; never substitutes sampled extrema.
pub fn solid_to_solid_maximum_distance(
    topo: &Topology,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<MaximumDistanceResult, MaximumDistanceError> {
    remus_check::distance::maximum::solid_to_solid(topo, solid_a, solid_b)
}

/// Context-aware maximum-distance query. The existing vertex-pair budget
/// bounds candidate comparisons; preparation is bounded separately.
///
/// # Errors
/// Returns the same errors as [`solid_to_solid_maximum_distance`].
pub fn solid_to_solid_maximum_distance_with_context(
    topo: &Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    context: &remus_math::context::OperationContext,
) -> Result<MaximumDistanceResult, MaximumDistanceError> {
    remus_check::distance::maximum::solid_to_solid_with_context(topo, solid_a, solid_b, context)
}

/// Result of a distance computation.
#[derive(Debug, Clone)]
pub struct DistanceResult {
    /// The minimum distance found.
    pub distance: f64,
    /// The closest point on the first shape.
    pub point_a: Point3,
    /// The closest point on the second shape.
    pub point_b: Point3,
}

/// Compute the minimum distance from a point to a solid.
///
/// Uses the shared best-first traversal over certified conservative face
/// bounds. NURBS surfaces and trims retain local numerical projection estimates,
/// including NURBS trims sewn onto analytic faces.
///
/// # Errors
///
/// Returns an error if the solid is invalid.
#[allow(clippy::too_many_lines)]
pub fn point_to_solid_distance(
    topo: &Topology,
    point: Point3,
    solid_id: SolidId,
) -> Result<DistanceResult, crate::OperationsError> {
    let (result, stats) = remus_check::distance::point_to_solid_with_stats(topo, point, solid_id)?;
    for _ in 0..stats.faces_evaluated {
        remus_algo::perf::bump_distance_face_probe();
    }
    Ok(DistanceResult {
        distance: result.distance,
        point_a: result.point_a,
        point_b: result.point_b,
    })
}

/// Query several points against one frozen boundary preparation.
///
/// Output order and the all-or-nothing error contract match individual calls;
/// preparation and scratch storage are shared across the batch.
///
/// # Errors
/// Returns an error for invalid topology, failed projection, or unsupported
/// extrema that conservative bounds cannot exclude from the final minimum.
pub fn point_to_solid_batch(
    topo: &Topology,
    points: &[Point3],
    solid: SolidId,
) -> Result<Vec<DistanceResult>, crate::OperationsError> {
    let prepared = remus_check::distance::PreparedDistanceSolid::prepare(topo, solid)?;
    let mut scratch = remus_check::distance::DistanceScratch::new();
    let mut results = Vec::with_capacity(points.len());
    for &point in points {
        let (result, stats) = prepared.query_with_stats(point, &mut scratch)?;
        for _ in 0..stats.faces_evaluated {
            remus_algo::perf::bump_distance_face_probe();
        }
        results.push(DistanceResult {
            distance: result.distance,
            point_a: result.point_a,
            point_b: result.point_b,
        });
    }
    Ok(results)
}

/// Compute the minimum distance between two solid boundaries.
///
/// Complete native sphere pairs and straight-edged planar boundaries (including
/// certified affine NURBS planes) have global minimum certificates. Unsupported
/// curved pairs return a typed error instead of a sampled/chord approximation.
/// Nested bodies measure the separation of their boundaries.
///
/// # Errors
/// Returns an error for missing topology or an unsupported minimum certificate.
pub fn solid_to_solid_distance(
    topo: &Topology,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<DistanceResult, crate::OperationsError> {
    let result = remus_check::distance::solid_to_solid_with_face_probe(
        topo,
        solid_a,
        solid_b,
        remus_algo::perf::bump_distance_face_probe,
    )?;
    Ok(DistanceResult {
        distance: result.distance,
        point_a: result.point_a,
        point_b: result.point_b,
    })
}

/// Compute the minimum distance from a point to a face.
/// NURBS surfaces and trims retain local numerical estimates, not a global
/// minimum certificate.
///
/// # Errors
///
/// Returns an error if the face lookup fails.
pub fn point_to_face(
    topo: &Topology,
    point: Point3,
    face_id: FaceId,
) -> Result<DistanceResult, crate::OperationsError> {
    let Some((distance, closest)) =
        point_to_face_distance(topo, None, point, face_id, Tolerance::new())?
    else {
        return Err(crate::OperationsError::Check(
            remus_check::CheckError::DistanceFailed(
                "no point-to-face distance witness was found".into(),
            ),
        ));
    };
    Ok(DistanceResult {
        distance,
        point_a: point,
        point_b: closest,
    })
}

/// Compute the minimum distance to an authoritative edge interval, including
/// its sewn vertices.
///
/// Native queries additionally support trimmed ellipses
/// and continuous positive-weight NURBS through degree twelve. These return
/// a rounded witness within the model linear tolerance of the global minimum.
/// The returned distance is not a lower bound for clearance decisions.
///
/// # Errors
/// Returns an error for missing topology, invalid trims or unsupported carriers.
pub fn point_to_edge(
    topo: &Topology,
    point: Point3,
    edge_id: remus_topology::edge::EdgeId,
) -> Result<DistanceResult, crate::OperationsError> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        use remus_topology::edge::EdgeCurve;
        let edge = topo.edge(edge_id)?;
        if let EdgeCurve::NurbsCurve(c) = edge.curve() {
            // Validate before strict_domain can index deserialized knot data.
            edge_extrema::validate(c)?;
        }
        if matches!(
            edge.curve(),
            EdgeCurve::Ellipse(_) | EdgeCurve::NurbsCurve(_)
        ) {
            // Retain the analytic answer for an affine line in spline form.
            if let Ok((distance, point_b)) =
                remus_check::distance::point_to_edge(topo, point, edge_id)
            {
                return Ok(DistanceResult {
                    distance,
                    point_a: point,
                    point_b,
                });
            }
            let (a, b) = crate::authoritative_edge_domain(edge, "edge minimum")?;
            let vertices = [
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            ];
            let (distance, point_b) =
                edge_extrema::minimum(edge.curve(), point, a.min(b), a.max(b), vertices)?;
            return Ok(DistanceResult {
                distance,
                point_a: point,
                point_b,
            });
        }
    }
    let (distance, closest) = remus_check::distance::point_to_edge(topo, point, edge_id)?;
    Ok(DistanceResult {
        distance,
        point_a: point,
        point_b: closest,
    })
}

// Tier: native. Work in homogeneous coordinates relative to the query, so
// large translations do not enter every step of the subdivision.
#[cfg(not(target_arch = "wasm32"))]
mod edge_extrema {
    #![allow(
        clippy::many_single_char_names,
        clippy::similar_names,
        clippy::suboptimal_flops
    )]
    use remus_math::curves::Ellipse3D;
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::tolerance::Tolerance;

    use super::Point3;
    use remus_check::CheckError;
    use remus_topology::edge::EdgeCurve;

    fn unresolved() -> CheckError {
        CheckError::DistanceFailed("could not bound the trimmed edge minimum".into())
    }

    const MAX_DEGREE: usize = 12;

    pub(super) fn validate(curve: &NurbsCurve) -> Result<(), CheckError> {
        let p = curve.degree();
        let n = curve.control_points().len();
        let k = curve.knots();
        if !(1..=MAX_DEGREE).contains(&p)
            || n <= p
            || n.checked_add(p + 1) != Some(k.len())
            || k.iter().any(|x| !x.is_finite())
            || k.windows(2).any(|w| w[0] > w[1])
            || k[p] >= k[n]
            // No disconnected pieces: a left limit at a discontinuity need
            // not be an attained point. C0 joins (multiplicity p) are fine.
            || k.windows(p + 1).any(|w| w[0] > k[p] && w[0] < k[n] && w[0] >= w[p])
            || curve.weights().len() != n
            || curve.weights().iter().any(|w| !w.is_finite() || *w <= 0.0)
            || curve.control_points().iter().any(|q| !finite(*q))
        {
            return Err(unresolved());
        }
        Ok(())
    }

    fn finite(q: Point3) -> bool {
        q.0.iter().all(|x| x.is_finite())
    }

    // Outward rounding at each operation, including span extraction. A
    // failed operation poisons its descendants, never a NaN silently elided
    // by a min/max reduction.
    #[derive(Clone, Copy)]
    struct I(f64, f64);

    impl I {
        const fn exact(x: f64) -> Self {
            Self(x, x)
        }

        fn valid(self) -> bool {
            self.0.is_finite() && self.1.is_finite() && self.0 <= self.1
        }

        fn mid(self) -> f64 {
            self.0.midpoint(self.1)
        }

        fn reciprocal(self) -> Self {
            if self.0 > 0.0 && self.valid() {
                Self((1.0 / self.1).next_down(), (1.0 / self.0).next_up())
            } else {
                Self::exact(f64::NAN)
            }
        }
    }

    impl std::ops::Add for I {
        type Output = Self;
        fn add(self, rhs: Self) -> Self {
            Self((self.0 + rhs.0).next_down(), (self.1 + rhs.1).next_up())
        }
    }

    impl std::ops::Sub for I {
        type Output = Self;
        fn sub(self, rhs: Self) -> Self {
            Self((self.0 - rhs.1).next_down(), (self.1 - rhs.0).next_up())
        }
    }

    impl std::ops::Mul for I {
        type Output = Self;
        fn mul(self, rhs: Self) -> Self {
            if !self.valid() || !rhs.valid() {
                return Self::exact(f64::NAN);
            }
            let a = self.0 * rhs.0;
            let b = self.0 * rhs.1;
            let c = self.1 * rhs.0;
            let d = self.1 * rhs.1;
            Self(
                a.min(b).min(c).min(d).next_down(),
                a.max(b).max(c).max(d).next_up(),
            )
        }
    }

    type Control = [I; 4];
    const ONE: I = I::exact(1.0);
    const HALF: I = I::exact(0.5);

    fn blend(a: Control, b: Control, s: I, t: I) -> Control {
        std::array::from_fn(|i| s * a[i] + t * b[i])
    }

    // The j-th Bezier control is the B-spline blossom evaluated at p-j
    // copies of lo and j copies of hi. Both may lie strictly inside a span.
    fn extract(curve: &NurbsCurve, query: Point3, span: usize, lo: f64, hi: f64) -> Vec<Control> {
        let p = curve.degree();
        let k = curve.knots();
        let mut work = [[ONE; 4]; MAX_DEGREE + 1];
        // Direct division also handles a common subnormal weight scale.
        let scale = curve.weights()[span - p..=span]
            .iter()
            .copied()
            .fold(0.0, f64::max);
        for (j, h) in work[..=p].iter_mut().enumerate() {
            let i = span - p + j;
            let ratio = curve.weights()[i] / scale;
            let w = I(ratio.next_down(), ratio.next_up());
            for d in 0..3 {
                h[d] = (I::exact(curve.control_points()[i].0[d]) - I::exact(query.0[d])) * w;
            }
            h[3] = w;
        }
        (0..=p)
            .map(|j| {
                let mut row = work;
                for r in 1..=p {
                    let t = if r <= p - j { lo } else { hi };
                    for i in (r..=p).rev() {
                        let a = k[span - p + i];
                        let b = k[span + i + 1 - r];
                        let inv = (I::exact(b) - I::exact(a)).reciprocal();
                        let s = (I::exact(b) - I::exact(t)) * inv;
                        let u = (I::exact(t) - I::exact(a)) * inv;
                        row[i] = blend(row[i - 1], row[i], s, u);
                    }
                }
                row[p]
            })
            .collect()
    }

    // Bound sin and cos without assuming any particular libm error. The
    // nearest binary64 pi/2 rounds down. With |x| <= 1 the Taylor remainders
    // through degrees 21 and 20 are both smaller than 1/21! < 1e-19.
    fn trig(angle: I) -> Result<(I, I), CheckError> {
        use std::f64::consts::FRAC_PI_2;
        let n = (angle.mid() / FRAC_PI_2).round();
        let x = angle - I::exact(n) * I(FRAC_PI_2, FRAC_PI_2.next_up());
        if !x.valid() || x.0 < -1.0 || x.1 > 1.0 || n.abs() > 1e12 {
            return Err(unresolved());
        }
        let xx = x * x;
        let (mut c, mut s) = (ONE, ONE);
        for j in (1..=10).rev() {
            let k = f64::from(2 * j);
            c = ONE - xx * c * I::exact(k * (k - 1.0)).reciprocal();
            s = ONE - xx * s * I::exact(k * (k + 1.0)).reciprocal();
        }
        let error = I(-1e-19, 1e-19);
        let (c, s) = (c + error, x * s + error);
        let neg = |a: I| I(-a.1, -a.0);
        Ok(match (n as i64).rem_euclid(4) {
            0 => (c, s),
            1 => (neg(s), c),
            2 => (neg(c), neg(s)),
            _ => (s, neg(c)),
        })
    }

    // The middle control is the tangent intersection with weight cos(delta/2).
    // Homogeneous form avoids dividing by that weight. An affine image of
    // the unit arc handles even non-orthogonal stored axes.
    fn arc(e: &Ellipse3D, query: Point3, lo: I, hi: I) -> Result<Vec<Control>, CheckError> {
        let w = trig((hi - lo) * HALF)?.0;
        let control = |t, weight| {
            let (c, s) = trig(t)?;
            let mut h = [weight; 4];
            for i in 0..3 {
                h[i] = (I::exact(e.center().0[i]) - I::exact(query.0[i])) * weight
                    + I::exact(e.u_axis().0[i]) * I::exact(e.semi_major()) * c
                    + I::exact(e.v_axis().0[i]) * I::exact(e.semi_minor()) * s;
            }
            Ok::<_, CheckError>(h)
        };
        Ok(vec![
            control(lo, ONE)?,
            control((lo + hi) * HALF, w)?,
            control(hi, ONE)?,
        ])
    }

    // For homogeneous H=(X,w), distance squared is (X.X)/(w*w).
    // Group Bernstein products by total index i+j. The common degree-2p
    // binomial cancels in each ratio, and positive denominator coefficients
    // make the function a convex combination of those ratios. Grouping also
    // resolves constant-distance arcs without subdividing the whole circle.
    fn lower(net: &[Control]) -> Result<f64, CheckError> {
        let p = net.len() - 1;
        let mut bin = [1_u32; MAX_DEGREE + 1];
        for i in 1..=p {
            bin[i] = bin[i - 1] * (p + 1 - i) as u32 / i as u32;
        }
        let mut bound = f64::INFINITY;
        for k in 0..=2 * p {
            let mut num = I::exact(0.0);
            let mut den = I::exact(0.0);
            for i in k.saturating_sub(p)..=k.min(p) {
                let j = k - i;
                let (a, b) = (net[i], net[j]);
                let scale = I::exact(f64::from(bin[i] * bin[j]));
                num = num + scale * (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
                den = den + scale * a[3] * b[3];
            }
            if !num.valid() || !den.valid() || den.0 <= 0.0 {
                return Err(unresolved());
            }
            bound = bound.min((num.0.max(0.0) / den.1).next_down());
        }
        Ok(bound.max(0.0).sqrt().next_down().max(0.0))
    }

    // Bisect an apparent stationary point to improve the *position* even
    // when the distance bound is already sharp. This is only a proposal:
    // use the original span for the derivative (short subarcs lose digits),
    // and re-evaluate the proposed witness with intervals.
    fn polish(net: &[Control], mut a: f64, mut b: f64) -> Option<Control> {
        let p = net.len() - 1;
        let slope = |t: f64| {
            let mut row = [[0.0; 4]; MAX_DEGREE + 1];
            for (r, h) in row.iter_mut().zip(net) {
                *r = h.map(I::mid);
            }
            for n in (2..=p).rev() {
                for i in 0..n {
                    for d in 0..4 {
                        row[i][d] = (1.0 - t) * row[i][d] + t * row[i + 1][d];
                    }
                }
            }
            let (l, r) = (row[0], row[1]);
            (0..3)
                .map(|d| ((1.0 - t) * l[d] + t * r[d]) * (r[d] * l[3] - l[d] * r[3]))
                .sum::<f64>()
        };
        if slope(a) >= 0.0 || slope(b) <= 0.0 {
            return None;
        }
        for _ in 0..54 {
            let mid = a.midpoint(b);
            if slope(mid) < 0.0 {
                a = mid;
            } else {
                b = mid;
            }
        }
        let t = I::exact(a.midpoint(b));
        let mut row = net.to_vec();
        for n in (1..=p).rev() {
            for i in 0..n {
                row[i] = blend(row[i], row[i + 1], ONE - t, t);
            }
        }
        Some(row[0])
    }

    struct Search {
        query: Point3,
        best: (f64, Point3),
        upper: f64,
        floor: f64,
        remaining: usize,
    }

    impl Search {
        // Certify both the distance to an attained point and its separation
        // from the rounded witness we will return. Never use the rounded
        // coordinates themselves as proof of a point on the edge.
        fn consider(&mut self, h: Control, vertex: Option<Point3>) -> Result<(), CheckError> {
            let inv = h[3].reciprocal();
            let mut witness = vertex.unwrap_or(self.query);
            let mut sq = I::exact(0.0);
            let mut error = I::exact(0.0);
            for i in 0..3 {
                let offset = h[i] * inv;
                if vertex.is_none() {
                    witness.0[i] += offset.mid();
                }
                let diff = I::exact(witness.0[i]) - I::exact(self.query.0[i]) - offset;
                error = error + diff * diff;
                sq = sq + offset * offset;
            }
            if !sq.valid() || !error.valid() {
                return Err(unresolved());
            }
            if vertex.is_some() {
                self.floor = self.floor.min(sq.0.max(0.0).sqrt().next_down());
            }
            let distance = (witness - self.query).length();
            let upper = sq.1.sqrt().next_up().max(distance);
            if distance.is_finite()
                && error.1.sqrt().next_up() <= Tolerance::new().linear
                && distance <= self.best.0
                && upper.is_finite()
            {
                self.best = (distance, witness);
                self.upper = upper;
            }
            Ok(())
        }

        fn span(&mut self, net: Vec<Control>) -> Result<(), CheckError> {
            let p = net.len() - 1;
            if net.iter().any(|h| !h[3].valid() || h[3].0 <= 0.0) {
                return Err(unresolved());
            }
            self.consider(net[0], None)?;
            self.consider(net[p], None)?;
            let mut stack = vec![(lower(&net)?, 0.0_f64, 1.0_f64, net.clone())];
            while let Some((bound, a, b, mut left)) = stack.pop() {
                self.remaining = self.remaining.checked_sub(1).ok_or_else(unresolved)?;
                // Usually resolve to tight precision. Allow wider rounding
                // intervals at scale, still subject to the final absolute gate.
                let target = (2.0 * (self.upper - self.best.0))
                    .max(Tolerance::tight().linear * 0.25)
                    .min(Tolerance::new().linear * 0.5);
                if (self.upper - bound).next_up() <= target {
                    self.floor = self.floor.min(bound);
                    if bound <= self.upper
                        && let Some(h) = polish(&net, a, b)
                    {
                        self.consider(h, None)?;
                    }
                    continue;
                }
                let mid = a.midpoint(b);
                if mid <= a || mid >= b || b - a <= f64::EPSILON {
                    return Err(unresolved());
                }
                // de Casteljau subdivision covers both closed halves exactly.
                let mut right = vec![left[p]; p + 1];
                for r in 1..=p {
                    for i in (r..=p).rev() {
                        left[i] = blend(left[i - 1], left[i], HALF, HALF);
                    }
                    right[p - r] = left[p];
                }
                self.consider(left[p], None)?;
                let l = (lower(&left)?, a, mid, left);
                let r = (lower(&right)?, mid, b, right);
                if l.0 <= r.0 {
                    stack.extend([r, l]);
                } else {
                    stack.extend([l, r]);
                }
            }
            Ok(())
        }
    }

    pub(super) fn minimum(
        curve: &EdgeCurve,
        query: Point3,
        lo: f64,
        hi: f64,
        vertices: [Point3; 2],
    ) -> Result<(f64, Point3), CheckError> {
        if !finite(query) || !vertices.into_iter().all(finite) {
            return Err(unresolved());
        }
        let mut search = Search {
            query,
            best: (f64::INFINITY, query),
            upper: f64::INFINITY,
            floor: f64::INFINITY,
            remaining: 65_536,
        };
        for vertex in vertices {
            let mut h = [ONE; 4];
            for i in 0..3 {
                h[i] = I::exact(vertex.0[i]) - I::exact(query.0[i]);
            }
            search.consider(h, Some(vertex))?;
        }
        match curve {
            EdgeCurve::NurbsCurve(c) => {
                for span in c.degree()..c.control_points().len() {
                    let a = lo.max(c.knots()[span]);
                    let b = hi.min(c.knots()[span + 1]);
                    if a < b {
                        search.span(extract(c, query, span, a, b))?;
                    }
                }
            }
            EdgeCurve::Ellipse(e) => {
                // strict_domain limits the total angle to one turn.
                let mut a = I::exact(lo);
                for i in 1..=4 {
                    let t = I::exact(f64::from(i) * 0.25);
                    let b = (ONE - t) * I::exact(lo) + t * I::exact(hi);
                    search.span(arc(e, query, a, b)?)?;
                    a = b;
                }
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Err(unresolved()),
        }
        // Every leaf and each sewn vertex contributed a lower bound. Check
        // the final witness against all of them, including earlier prunings.
        if search.upper.is_finite()
            && search.floor.is_finite()
            && (search.upper - search.floor.min(search.best.0)).next_up() <= Tolerance::new().linear
        {
            Ok(search.best)
        } else {
            Err(unresolved())
        }
    }

    /// Whether some point of the curve over `[lo, hi]` lies within `band`
    /// of `query`, settled by the same certified Bernstein nets as
    /// [`minimum`] but without locating the minimum: `Some(true)` from a
    /// piece's end (an attained point) whose certified distance is within
    /// `band`, `Some(false)` once every piece's certified lower bound
    /// clears it, and `None` when neither is settled within `budget` pieces,
    /// the carrier has no such net here, or no piece covers `[lo, hi]`
    /// (empty, or outside the knot domain).
    pub(super) fn within(
        curve: &EdgeCurve,
        query: Point3,
        lo: f64,
        hi: f64,
        band: f64,
        mut budget: usize,
    ) -> Result<Option<bool>, CheckError> {
        if !finite(query) || !band.is_finite() || band < 0.0 {
            return Err(unresolved());
        }
        // An empty interval holds no piece to read: nothing is settled.
        if lo.is_nan() || hi.is_nan() || lo >= hi {
            return Ok(None);
        }
        let mut stack: Vec<Vec<Control>> = Vec::new();
        match curve {
            EdgeCurve::NurbsCurve(c) => {
                for span in c.degree()..c.control_points().len() {
                    let a = lo.max(c.knots()[span]);
                    let b = hi.min(c.knots()[span + 1]);
                    if a < b {
                        stack.push(extract(c, query, span, a, b));
                    }
                }
            }
            EdgeCurve::Ellipse(e) => {
                let mut a = I::exact(lo);
                for i in 1..=4 {
                    let t = I::exact(f64::from(i) * 0.25);
                    let b = (ONE - t) * I::exact(lo) + t * I::exact(hi);
                    stack.push(arc(e, query, a, b)?);
                    a = b;
                }
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
        // A trim no knot span covers (outside the curve's domain) reads no
        // curve at all; "no piece near" would be no proof.
        if stack.is_empty() {
            return Ok(None);
        }
        // The certified upper distance of an attained point, a homogeneous
        // control at a piece's end.
        let reach = |h: Control| {
            let inv = h[3].reciprocal();
            let mut sq = I::exact(0.0);
            for x in &h[..3] {
                let offset = *x * inv;
                sq = sq + offset * offset;
            }
            if sq.valid() {
                sq.1.sqrt().next_up()
            } else {
                f64::INFINITY
            }
        };
        while let Some(mut left) = stack.pop() {
            let Some(rest) = budget.checked_sub(1) else {
                return Ok(None);
            };
            budget = rest;
            let p = left.len() - 1;
            if left.iter().any(|h| !h[3].valid() || h[3].0 <= 0.0) {
                return Err(unresolved());
            }
            if reach(left[0]) <= band || reach(left[p]) <= band {
                return Ok(Some(true));
            }
            if lower(&left)? > band {
                continue;
            }
            // de Casteljau subdivision covers both closed halves exactly.
            let mut right = vec![left[p]; p + 1];
            for r in 1..=p {
                for i in (r..=p).rev() {
                    left[i] = blend(left[i - 1], left[i], HALF, HALF);
                }
                right[p - r] = left[p];
            }
            stack.extend([right, left]);
        }
        Ok(Some(false))
    }
}

/// Whether `point` lies within `band` of an edge's curve over its
/// authoritative interval, decided without locating the nearest point:
/// `Some(true)` from a point of the curve certified within the band,
/// `Some(false)` once certified subdivision of the curve clears it, and
/// `None` when neither is settled within a fixed work limit, or the edge is
/// not a trimmed ellipse or a valid positive-weight NURBS curve (any carrier
/// in the browser kernel). The edge's vertices are not read.
///
/// # Errors
/// Returns an error for missing topology or a non-finite point or band.
pub fn point_within_edge(
    topo: &Topology,
    point: Point3,
    edge_id: remus_topology::edge::EdgeId,
    band: f64,
) -> Result<Option<bool>, crate::OperationsError> {
    if !point.0.iter().all(|x| x.is_finite()) || !band.is_finite() {
        return Err(
            remus_check::CheckError::DistanceFailed("nonfinite edge band query".into()).into(),
        );
    }
    let edge = topo.edge(edge_id)?;
    #[cfg(not(target_arch = "wasm32"))]
    {
        use remus_topology::edge::EdgeCurve;
        match edge.curve() {
            EdgeCurve::NurbsCurve(c) if edge_extrema::validate(c).is_err() => return Ok(None),
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Ellipse(_) => {}
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
        let Ok((a, b)) = crate::authoritative_edge_domain(edge, "edge band") else {
            return Ok(None);
        };
        Ok(
            edge_extrema::within(edge.curve(), point, a.min(b), a.max(b), band, 4096)
                .ok()
                .flatten(),
        )
    }
    #[cfg(target_arch = "wasm32")]
    {
        let _ = (edge, band);
        Ok(None)
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod edge_minimum {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::{Point3, Topology, Vec3};
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
    use remus_topology::vertex::Vertex;

    fn point_to_edge(
        topo: &Topology,
        p: Point3,
        id: EdgeId,
    ) -> Result<(f64, Point3), crate::OperationsError> {
        super::point_to_edge(topo, p, id).map(|r| (r.distance, r.point_b))
    }

    #[test]
    fn rounded_witness_is_not_a_clearance_certificate() {
        let x = 131_072.0_f64;
        let u = x.next_up() - x;
        let p = Point3::new(x - 1., 0., 0.);
        let c = NurbsCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![
                Point3::new(x + u, -1., 0.),
                Point3::new(x + u, 0., 0.),
                Point3::new(x, 1., 0.),
            ],
            vec![1.; 3],
        )
        .unwrap();
        let (t, id) = fixture(EdgeCurve::NurbsCurve(c), (0., 1.));
        let (d, _) = point_to_edge(&t, p, id).unwrap();
        let limit = 1. + 0.875 * u;
        assert!(1. + 0.75 * u < limit && d > limit);
        // Thread-mouth clearance uses the narrower query. A rounded witness
        // is not a certified lower bound for an exclusion test.
        assert!(matches!(
            remus_check::distance::point_to_edge(&t, p, id),
            Err(remus_check::CheckError::DistanceFailed(_))
        ));
    }
    use remus_math::curves::Ellipse3D;
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

    fn fixture(curve: EdgeCurve, trim: (f64, f64)) -> (Topology, EdgeId) {
        let mut topo = Topology::new();
        let endpoint = |t| match &curve {
            EdgeCurve::Ellipse(e) => e.evaluate(t),
            EdgeCurve::NurbsCurve(c) => c.evaluate(t),
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => unreachable!(),
        };
        let a = topo.add_vertex(Vertex::new(endpoint(trim.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(endpoint(trim.1), 1e-7));
        let mut edge = Edge::new(a, b, curve);
        edge.set_trim(Some(trim));
        let id = topo.add_edge(edge);
        (topo, id)
    }

    fn check(curve: EdgeCurve, trim: (f64, f64), query: Point3, expected: Point3) {
        for range in [trim, (trim.1, trim.0)] {
            let (topo, id) = fixture(curve.clone(), range);
            let (d, q) = point_to_edge(&topo, query, id).unwrap();
            assert!(
                (d - (query - expected).length()).abs() < 1e-10,
                "{range:?}: {d}, {q:?}"
            );
            assert!(
                (q - expected).length() < 1e-9,
                "{range:?}: {q:?} vs {expected:?}"
            );
            assert_eq!(d.to_bits(), (query - q).length().to_bits());
            let again = point_to_edge(&topo, query, id).unwrap();
            assert_eq!(d.to_bits(), again.0.to_bits());
            assert_eq!(q.0.map(f64::to_bits), again.1.0.map(f64::to_bits));
        }
    }

    #[test]
    fn ellipse_normals_seam_and_excluded_stationary_point() {
        let center = Point3::new(-3.0, 7.0, 2.0);
        let e = Ellipse3D::new_with_ref(
            center,
            Vec3::new(1.0, 0.0, 0.0),
            5.0,
            2.0,
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        // cos = 3/5, sin = 4/5. The outward gradient of y²/25 + z²/4
        // is parallel to (1.2, 4), different from the radial direction.
        let foot = center + Vec3::new(0.0, 3.0, 1.6);
        let query = foot + Vec3::new(3.0, 1.2, 4.0);
        let curve = EdgeCurve::Ellipse(e.clone());
        check(curve.clone(), (TAU - 0.1, TAU + 1.4), query, foot);
        check(curve.clone(), (0.0, 0.35), query, e.evaluate(0.35));
        // On the major axis the two unconstrained minima have
        // cos(t) = a*y/(a²-b²). Only the negative-sine one is in this trim.
        check(
            curve,
            (PI, TAU),
            center + Vec3::new(0.0, 2.52, 0.0),
            center + Vec3::new(0.0, 3.0, -1.6),
        );
    }

    #[test]
    fn rational_semicircle_narrow_span_repeated_knot_and_shortened_trim() {
        let p = |x, y| Point3::new(x, y, 0.0);
        // Each quarter has the exact circular control polygon. The second
        // quarter is narrower than any practical uniform projection grid.
        let join = 1.0 - 2.0_f64.powi(-40);
        for factor in [1e-310, 1e-230, 1.0, 1e230] {
            let c = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, join, join, 1.0, 1.0, 1.0],
                vec![
                    p(-1.0, 0.0),
                    p(-1.0, 1.0),
                    p(0.0, 1.0),
                    p(1.0, 1.0),
                    p(1.0, 0.0),
                ],
                vec![
                    factor,
                    factor * FRAC_1_SQRT_2,
                    factor,
                    factor * FRAC_1_SQRT_2,
                    factor,
                ],
            )
            .unwrap();
            let curve = EdgeCurve::NurbsCurve(c);
            check(curve.clone(), (0.0, 1.0), p(3.0, 4.0), p(0.6, 0.8));
            check(curve.clone(), (0.0, 1.0), p(0.0, 2.0), p(0.0, 1.0));
            check(curve.clone(), (0.0, join), p(3.0, 4.0), p(0.0, 1.0));
            check(
                curve,
                (join, join.midpoint(1.0)),
                p(2.0, 0.0),
                p(FRAC_1_SQRT_2, FRAC_1_SQRT_2),
            );
        }
    }

    #[test]
    fn simple_knots_and_competing_minima_of_a_parabola() {
        // Blossom ((u+v)/2, uv) represents (x, x²) on any knot vector.
        // Squared distance to (0,1.5) is (x²-1)²+1.25. A local search can
        // stop at the left trim, or at the stationary maximum at zero.
        let k = vec![-4.0, -3.0, -2.0, -0.4, 0.2, 1.7, 2.0, 3.0, 4.0];
        let points = k[1..k.len() - 1]
            .windows(2)
            .map(|w| Point3::new((w[0] + w[1]) * 0.5, w[0] * w[1], 0.0))
            .collect();
        let c = NurbsCurve::new(2, k, points, vec![1.0; 6]).unwrap();
        let query = Point3::new(0.0, 1.5, 0.0);
        check(
            EdgeCurve::NurbsCurve(c.clone()),
            (-0.9999, 1.8),
            query,
            Point3::new(1.0, 1.0, 0.0),
        );
        check(
            EdgeCurve::NurbsCurve(c),
            (-1.9, 0.9999),
            query,
            Point3::new(-1.0, 1.0, 0.0),
        );
    }

    #[test]
    fn rational_space_cubic_and_a_large_flat_distance_minimum() {
        // At t = 1/3 the homogeneous Bernstein weights are (8,24,18,4)/27.
        let cubic = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(-3.0, 0.0, 1.0),
                Point3::new(-1.0, -2.0, 2.0),
                Point3::new(1.0, 3.0, -2.0),
                Point3::new(4.0, 4.0, -1.0),
            ],
            vec![1.0, 2.0, 3.0, 4.0],
        )
        .unwrap();
        let on = Point3::new(-14.0 / 54.0, 22.0 / 54.0, 16.0 / 54.0);
        check(EdgeCurve::NurbsCurve(cubic), (0.12, 0.77), on, on);

        let center = Point3::new(1e6, 2e6, -3e6);
        let e = Ellipse3D::new(center, Vec3::new(0.0, 0.0, 1.0), 1e5, 1e5).unwrap();
        let (topo, id) = fixture(EdgeCurve::Ellipse(e), (-0.6, 3.1));
        let (d, q) = point_to_edge(&topo, center, id).unwrap();
        assert!((d - 1e5).abs() < 1e-8 && (q.z() - center.z()).abs() < 1e-10);
    }

    #[test]
    fn closed_conic_constant_distance_and_sewn_vertex() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let circle =
            remus_math::curves::Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let c = remus_geometry::convert::circle_to_nurbs(&circle, 0.0, TAU).unwrap();
        let (lo, hi) = c.domain();
        let on = c.evaluate(lo + 0.371 * (hi - lo));
        let mut topo = Topology::new();
        let sewn = c.evaluate(lo) + Vec3::new(0.0, 0.0, 1e-5);
        let v = topo.add_vertex(Vertex::new(sewn, 2e-5));
        let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(c));
        edge.set_trim(Some((hi, lo)));
        let id = topo.add_edge(edge);
        let (d, q) = point_to_edge(&topo, center, id).unwrap();
        assert!((d - 2.0).abs() < 1e-10 && q.z().abs() < 1e-12);
        for query in [on, sewn] {
            let (d, q) = point_to_edge(&topo, query, id).unwrap();
            assert!(d < 1e-10 && (q - query).length() < 1e-10);
        }
        for invalid in [None, Some((lo, hi.next_up())), Some((lo, lo))] {
            topo.edge_mut(id).unwrap().set_trim(invalid);
            assert!(point_to_edge(&topo, on, id).is_err());
        }
    }

    #[test]
    fn unresolved_geometry_and_invalid_authority_fail_closed() {
        let p = Point3::new(0.0, 0.0, 0.0);
        let e = Ellipse3D::new(p, Vec3::new(0.0, 0.0, 1.0), 3.0, 1.0).unwrap();
        let (mut topo, id) = fixture(EdgeCurve::Ellipse(e), (0.0, FRAC_PI_2));
        assert!(point_to_edge(&topo, Point3::new(f64::NAN, 0.0, 0.0), id).is_err());
        assert!(point_to_edge(&topo, Point3::new(1e200, 0.0, 0.0), id).is_err());
        for invalid in [None, Some((0.0, TAU.next_up()))] {
            topo.edge_mut(id).unwrap().set_trim(invalid);
            assert!(point_to_edge(&topo, p, id).is_err());
        }
        // A jump, with a non-attained left limit at the query.
        let c = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0],
            vec![
                Point3::new(-1.0, 0.0, 0.0),
                p,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0; 4],
        )
        .unwrap();
        let (topo, id) = fixture(EdgeCurve::NurbsCurve(c), (0.0, 1.0));
        assert!(point_to_edge(&topo, p, id).is_err());
    }

    #[test]
    fn edge_band_is_settled_without_the_nearest_point() {
        use super::point_within_edge;
        let band = 1e-7;
        let center = Point3::new(-3.0, 7.0, 2.0);
        // In the (y, z) plane: (5 cos t, 2 sin t) about the centre, whose
        // outward normal is along (2 cos t, 5 sin t).
        let e = Ellipse3D::new_with_ref(
            center,
            Vec3::new(1.0, 0.0, 0.0),
            5.0,
            2.0,
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        for trim in [(0.1, 2.9), (2.9, 0.1)] {
            let (topo, id) = fixture(EdgeCurve::Ellipse(e.clone()), trim);
            for t in [0.37_f64, 1.3, 2.6] {
                let n = Vec3::new(0.0, 2.0 * t.cos(), 5.0 * t.sin())
                    .normalize()
                    .unwrap();
                let on = e.evaluate(t);
                for (off, within) in [(0.0, true), (0.5, true), (-0.5, true), (2.0, false)] {
                    let got = point_within_edge(&topo, on + n * (off * band), id, band).unwrap();
                    assert_eq!(got, Some(within), "{trim:?} t {t} off {off}");
                }
            }
            // The centre and a point past the trim's end (on the carrier).
            for q in [center, e.evaluate(3.1)] {
                assert_eq!(point_within_edge(&topo, q, id, band).unwrap(), Some(false));
            }
            // Unsettled: a far point whose arithmetic overflows.
            let far = Point3::new(1e200, 0.0, 0.0);
            assert!(point_to_edge(&topo, far, id).is_err());
            assert_eq!(point_within_edge(&topo, far, id, band).unwrap(), None);
            assert!(point_within_edge(&topo, Point3::new(f64::NAN, 0.0, 0.0), id, band).is_err());
        }
        // A rational quarter circle as NURBS, radius 1 about the origin.
        let c = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            vec![1.0, FRAC_1_SQRT_2, 1.0],
        )
        .unwrap();
        let (topo, id) = fixture(EdgeCurve::NurbsCurve(c), (0.0, 1.0));
        let on = Point3::new(0.6, 0.8, 0.0);
        for (scale, within) in [(1.0 + 0.5 * band, true), (1.0 + 2.0 * band, false)] {
            let q = Point3::new(0.6 * scale, 0.8 * scale, 0.0);
            assert_eq!(point_within_edge(&topo, q, id, band).unwrap(), Some(within));
        }
        assert_eq!(point_within_edge(&topo, on, id, band).unwrap(), Some(true));
        // Equidistant from the whole arc, the nearest point is anywhere; the
        // band is still settled.
        let origin = Point3::new(0.0, 0.0, 0.0);
        assert_eq!(
            point_within_edge(&topo, origin, id, band).unwrap(),
            Some(false)
        );
        assert_eq!(
            point_within_edge(&topo, origin, id, 1.0 + 1e-9).unwrap(),
            Some(true)
        );
        // No piece covers an empty trim or one outside the knot domain, so
        // nothing is settled, even beside the carrier.
        let arc = topo.edge(id).unwrap().curve();
        for (lo, hi) in [(0.5, 0.5), (2.0, 3.0), (-3.0, -2.0), (0.7, 0.3)] {
            for q in [on, Point3::new(5.0, 5.0, 0.0)] {
                let read = super::edge_extrema::within(arc, q, lo, hi, band, 4096);
                assert_eq!(read.unwrap(), None, "[{lo}, {hi}] at {q:?}");
            }
        }
        let read =
            super::edge_extrema::within(&EdgeCurve::Ellipse(e), center, 1.0, 1.0, band, 4096);
        assert_eq!(read.unwrap(), None);
        // Lines and circles are not read here.
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(origin, 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let line = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        assert_eq!(point_within_edge(&topo, origin, line, band).unwrap(), None);
    }
}

/// Shared trim-aware narrow phase, on a face of `body` where one is named. NURBS
/// surfaces and trims retain the documented local numerical estimates; they do not
/// certify a solid-to-solid minimum.
pub fn point_to_face_distance(
    topo: &Topology,
    body: Option<&crate::tessellate::BodyShells>,
    point: Point3,
    face_id: FaceId,
    tol: Tolerance,
) -> Result<Option<(f64, Point3)>, crate::OperationsError> {
    use remus_check::distance::{DistanceOptions, point_to_face_of, point_to_face_with_options};
    let options = DistanceOptions {
        projection_tolerance: tol.linear,
    };
    Ok(match body {
        Some(body) => point_to_face_of(topo, body, point, face_id, options)?,
        None => point_to_face_with_options(topo, point, face_id, options)?,
    })
}

/// Point-in-polygon test for 3D (projecting to 2D).
pub fn point_in_polygon_3d(point: &Point3, polygon: &[Point3], normal: &Vec3) -> bool {
    use remus_math::predicates::point_in_polygon;
    use remus_math::vec::Point2;

    let ax = normal.x().abs();
    let ay = normal.y().abs();
    let az = normal.z().abs();

    let (proj_pt, proj_poly): (Point2, Vec<Point2>) = if az >= ax && az >= ay {
        (
            Point2::new(point.x(), point.y()),
            polygon.iter().map(|p| Point2::new(p.x(), p.y())).collect(),
        )
    } else if ay >= ax {
        (
            Point2::new(point.x(), point.z()),
            polygon.iter().map(|p| Point2::new(p.x(), p.z())).collect(),
        )
    } else {
        (
            Point2::new(point.y(), point.z()),
            polygon.iter().map(|p| Point2::new(p.y(), p.z())).collect(),
        )
    };

    point_in_polygon(proj_pt, &proj_poly)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::tolerance::Tolerance;
    use remus_math::vec::Point3;
    use remus_topology::Topology;
    use remus_topology::face::FaceSurface;
    use remus_topology::test_utils::make_unit_cube_manifold_at;

    use super::*;

    #[test]
    fn empty_operations_batch_checks_inner_references_after_unknown_outer_bound() {
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 1.0).unwrap();
        let face = remus_topology::explorer::solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let outer = topo.face(face).unwrap().outer_wire();
        let edge = topo.wire(outer).unwrap().edges()[0].edge();
        // This produces an early unknown bound before the missing inner wire.
        topo.edge_mut(edge)
            .unwrap()
            .set_trim(Some((0.0, std::f64::consts::TAU + 0.5)));
        let mut other = Topology::new();
        let missing = (0..100)
            .map(|_| other.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap()))
            .last()
            .unwrap();
        let surface = topo.face(face).unwrap().surface().clone();
        *topo.face_mut(face).unwrap() =
            remus_topology::face::Face::new(outer, vec![missing], surface);
        assert!(matches!(
            point_to_solid_batch(&topo, &[], solid),
            Err(crate::OperationsError::Check(
                remus_check::CheckError::Topology(_)
            ))
        ));
        assert!(matches!(
            point_to_solid_batch(&topo, &[Point3::new(0.0, 0.0, 3.0)], solid),
            Err(crate::OperationsError::Check(
                remus_check::CheckError::Topology(_)
            ))
        ));
    }

    #[test]
    #[allow(clippy::too_many_lines, clippy::float_cmp)] // Exact witness parity across public entrypoints.
    fn bounded_narrow_failure_needs_a_strict_final_witness_gap_in_every_path() {
        use remus_math::curves::Ellipse3D;
        use remus_topology::builder::{make_face_from_wire, make_polygon_wire};
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::shell::Shell;
        use remus_topology::solid::Solid;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};
        for far in [true, false] {
            for reverse in [false, true] {
                let mut topo = Topology::new();
                let near_wire = make_polygon_wire(
                    &mut topo,
                    &[
                        Point3::new(-1.0, -1.0, 0.0),
                        Point3::new(1.0, -1.0, 0.0),
                        Point3::new(1.0, 1.0, 0.0),
                        Point3::new(-1.0, 1.0, 0.0),
                    ],
                    1e-7,
                )
                .unwrap();
                let near = make_face_from_wire(&mut topo, near_wire).unwrap();
                let x = if far { 100.0 } else { 0.0 };
                let ellipse =
                    Ellipse3D::new(Point3::new(x, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0, 1.0)
                        .unwrap();
                let vertex = topo.add_vertex(Vertex::new(ellipse.evaluate(0.0), 1e-7));
                let mut edge = Edge::new(vertex, vertex, EdgeCurve::Ellipse(ellipse));
                edge.set_trim(Some((0.0, std::f64::consts::TAU)));
                let edge = topo.add_edge(edge);
                let wire =
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
                let unsupported = topo.add_face(Face::new(
                    wire,
                    vec![],
                    FaceSurface::Plane {
                        normal: Vec3::new(0.0, 0.0, 1.0),
                        d: 0.0,
                    },
                ));
                let faces = if reverse {
                    vec![unsupported, near]
                } else {
                    vec![near, unsupported]
                };
                let shell = topo.add_shell(Shell::new(faces).unwrap());
                let solid = topo.add_solid(Solid::new(shell, vec![]));
                let point = Point3::new(0.0, 0.0, 1.0);
                let prepared =
                    remus_check::distance::PreparedDistanceSolid::prepare(&topo, solid).unwrap();
                let mut scratch = remus_check::distance::DistanceScratch::new();
                let fast = remus_check::distance::point_to_solid_with_stats(&topo, point, solid);
                let slow = remus_check::distance::point_to_solid_exhaustive(&topo, point, solid);
                let cached = prepared.query_with_stats(point, &mut scratch);
                let cached_slow = prepared.query_exhaustive_with_stats(point, &mut scratch);
                let batch = prepared.batch(&[point], &mut scratch);
                let checked_batch =
                    remus_check::distance::point_to_solid_batch(&topo, &[point], solid);
                let operation = point_to_solid_distance(&topo, point, solid);
                let operation_batch = point_to_solid_batch(&topo, &[point], solid);
                if far {
                    let fast = fast.unwrap();
                    let slow = slow.unwrap();
                    assert_eq!(fast.0.distance, 1.0);
                    assert_eq!(fast.0.point_b, Point3::new(0.0, 0.0, 0.0));
                    assert_eq!(fast.1.faces_skipped_by_bound, 1);
                    assert_eq!(slow.1.faces_evaluated, 2);
                    assert_eq!(slow.1.narrow_phase_failures, 1);
                    assert_eq!(slow.0.distance, fast.0.distance);
                    assert_eq!(cached.unwrap().0.distance, 1.0);
                    assert_eq!(cached_slow.unwrap().0.distance, 1.0);
                    assert_eq!(batch.unwrap()[0].distance, 1.0);
                    assert_eq!(checked_batch.unwrap()[0].distance, 1.0);
                    assert_eq!(operation.unwrap().distance, 1.0);
                    assert_eq!(operation_batch.unwrap()[0].distance, 1.0);
                } else {
                    for error in [
                        fast.unwrap_err(),
                        slow.unwrap_err(),
                        cached.unwrap_err(),
                        cached_slow.unwrap_err(),
                        batch.unwrap_err(),
                        checked_batch.unwrap_err(),
                    ] {
                        assert!(matches!(error, remus_check::CheckError::DistanceFailed(_)));
                    }
                    assert!(matches!(
                        operation,
                        Err(crate::OperationsError::Check(
                            remus_check::CheckError::DistanceFailed(_)
                        ))
                    ));
                    assert!(matches!(
                        operation_batch,
                        Err(crate::OperationsError::Check(
                            remus_check::CheckError::DistanceFailed(_)
                        ))
                    ));
                }
            }
        }
    }

    #[test]
    fn far_unknown_carrier_failure_cannot_be_discharged() {
        use remus_math::curves::Ellipse3D;
        use remus_topology::builder::{make_face_from_wire, make_polygon_wire};
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::shell::Shell;
        use remus_topology::solid::Solid;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut topo = Topology::new();
        let near_wire = make_polygon_wire(
            &mut topo,
            &[
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(-1.0, 1.0, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let near = make_face_from_wire(&mut topo, near_wire).unwrap();
        // Exact tilted-plane intersections with the same radius-one cylinder.
        // Each ellipse has radial coordinates (-cos(t), -sin(t)), while its
        // height is center_z + sqrt(3)*cos(t).
        let normal = Vec3::new(3.0_f64.sqrt() * 0.5, 0.0, 0.5);
        let reference = Vec3::new(-0.5, 0.0, 3.0_f64.sqrt() * 0.5);
        let mut rims = Vec::new();
        let mut vertices = Vec::new();
        for height in [0.0, 4.0] {
            let ellipse = Ellipse3D::new_with_ref(
                Point3::new(100.0, 0.0, height),
                normal,
                2.0,
                1.0,
                reference,
            )
            .unwrap();
            let vertex = topo.add_vertex(Vertex::new(ellipse.evaluate(0.0), 1e-7));
            vertices.push(vertex);
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Ellipse(ellipse));
            edge.set_trim(Some((0.0, std::f64::consts::TAU)));
            rims.push(topo.add_edge(edge));
        }
        let seam = topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(rims[0], true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(rims[1], false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let carrier = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(100.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let far = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(carrier)));
        assert!(
            !remus_check::distance::face_bounds::face_bound(&topo, far)
                .unwrap()
                .prunable
        );
        let shell = topo.add_shell(Shell::new(vec![near, far]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        let point = Point3::new(0.0, 0.0, 1.0);
        let prepared = remus_check::distance::PreparedDistanceSolid::prepare(&topo, solid).unwrap();
        let mut scratch = remus_check::distance::DistanceScratch::new();
        for error in [
            remus_check::distance::point_to_solid(&topo, point, solid).unwrap_err(),
            remus_check::distance::point_to_solid_exhaustive(&topo, point, solid).unwrap_err(),
            prepared.query(point, &mut scratch).unwrap_err(),
            prepared
                .query_exhaustive_with_stats(point, &mut scratch)
                .unwrap_err(),
            prepared.batch(&[point], &mut scratch).unwrap_err(),
        ] {
            assert!(matches!(error, remus_check::CheckError::DistanceFailed(_)));
        }
        assert!(point_to_solid_distance(&topo, point, solid).is_err());
        assert!(point_to_solid_batch(&topo, &[point], solid).is_err());
    }

    #[test]
    fn complete_sphere_pairs_have_global_face_interior_extrema() {
        use remus_math::mat::Mat4;
        // Closed-form boundary gaps: separated, tangent, intersecting,
        // eccentric containment and concentric containment. The oblique
        // separation's minimizer is neither a primitive vertex nor an edge.
        for (ra, rb, delta, expected) in [
            (1.0, 1.0, Vec3::new(0.0, 0.0, 3.0), 1.0),
            (2.0, 3.0, Vec3::new(3.0, 4.0, 12.0), 8.0),
            (1.0, 1.0, Vec3::new(0.0, 0.0, 2.0), 0.0),
            (2.0, 1.0, Vec3::new(0.0, 0.0, 2.0), 0.0),
            (4.0, 1.0, Vec3::new(0.0, 0.0, 1.0), 2.0),
            (1.0, 4.0, Vec3::new(0.0, 0.0, 1.0), 2.0),
            (4.0, 1.0, Vec3::new(0.0, 0.0, 0.0), 3.0),
        ] {
            let mut topo = Topology::new();
            let a = crate::primitives::make_sphere(&mut topo, ra, 8).unwrap();
            let b = crate::primitives::make_sphere(&mut topo, rb, 12).unwrap();
            let center_a = Point3::new(2.0, -3.0, 5.0);
            let center_b = center_a + delta;
            crate::transform::transform_solid(&mut topo, a, &Mat4::translation(2.0, -3.0, 5.0))
                .unwrap();
            crate::transform::transform_solid(
                &mut topo,
                b,
                &Mat4::translation(center_b.x(), center_b.y(), center_b.z()),
            )
            .unwrap();
            let snapshot = format!("{topo:?}");
            let result = solid_to_solid_distance(&topo, a, b).unwrap();
            let checked = remus_check::distance::solid_to_solid(&topo, a, b).unwrap();
            let reverse = solid_to_solid_distance(&topo, b, a).unwrap();
            assert!((result.distance - expected).abs() < 1e-10, "{result:?}");
            assert!((reverse.distance - expected).abs() < 1e-10);
            assert!((checked.distance - expected).abs() < 1e-10);
            assert!(((result.point_a - center_a).length() - ra).abs() < 1e-10);
            assert!(((result.point_b - center_b).length() - rb).abs() < 1e-10);
            assert!(((result.point_a - result.point_b).length() - result.distance).abs() < 1e-10);
            assert_eq!(format!("{topo:?}"), snapshot);
        }
    }

    #[test]
    fn cropped_or_unsupported_curved_pairs_refuse_a_global_minimum() {
        let mut topo = Topology::new();
        let a = crate::primitives::make_sphere(&mut topo, 1.0, 8).unwrap();
        let b = crate::primitives::make_sphere(&mut topo, 1.0, 8).unwrap();
        let cylinder = crate::primitives::make_cylinder(&mut topo, 1.0, 1.0).unwrap();
        assert!(matches!(
            remus_check::distance::solid_to_solid(&topo, a, cylinder),
            Err(remus_check::CheckError::DistanceFailed(_))
        ));
        assert!(matches!(
            solid_to_solid_distance(&topo, a, cylinder),
            Err(crate::OperationsError::Check(
                remus_check::CheckError::DistanceFailed(_)
            ))
        ));
        let shell = topo.solid(b).unwrap().outer_shell();
        let face = topo.shell(shell).unwrap().faces()[0];
        *topo.shell_mut(shell).unwrap() = remus_topology::shell::Shell::new(vec![face]).unwrap();
        assert!(matches!(
            solid_to_solid_distance(&topo, a, b),
            Err(crate::OperationsError::Check(
                remus_check::CheckError::DistanceFailed(_)
            ))
        ));
    }

    #[test]
    fn overflowing_line_or_planar_distance_refuses_a_nonfinite_minimum() {
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::vertex::Vertex;
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(1e200, 0.0, 0.0), 1e-7));
        let line = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        assert!(matches!(
            point_to_edge(&topo, Point3::new(1.0, 1.0, 0.0), line),
            Err(crate::OperationsError::Check(
                remus_check::CheckError::DistanceFailed(_)
            ))
        ));
        let left = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let right = crate::primitives::make_box(&mut topo, 1e200, 1.0, 1.0).unwrap();
        assert!(matches!(
            solid_to_solid_distance(&topo, left, right),
            Err(crate::OperationsError::Check(
                remus_check::CheckError::DistanceFailed(_)
            ))
        ));
    }

    #[test]
    fn large_finite_sphere_gap_has_finite_carrier_witnesses() {
        let mut topo = Topology::new();
        let radius = 1e154;
        let a = crate::primitives::make_sphere(&mut topo, radius, 8).unwrap();
        let b = crate::primitives::make_sphere(&mut topo, radius, 8).unwrap();
        let offset = Vec3::new(0.0, 0.0, 3e154);
        for vertex in remus_topology::explorer::solid_vertices(&topo, b).unwrap() {
            let point = topo.vertex(vertex).unwrap().point();
            topo.vertex_mut(vertex).unwrap().set_point(point + offset);
        }
        // Circle carriers now carry the native equator geometry; move
        // them with their vertices and spherical faces at this large scale.
        for edge in remus_topology::explorer::solid_edges(&topo, b).unwrap() {
            let source = topo.edge(edge).unwrap();
            let remus_topology::edge::EdgeCurve::Circle(circle) = source.curve() else {
                unreachable!();
            };
            let moved = remus_math::curves::Circle3D::with_axes(
                circle.center() + offset,
                circle.normal(),
                circle.radius(),
                circle.u_axis(),
                circle.v_axis(),
            )
            .unwrap();
            let trim = source.trim();
            let target = topo.edge_mut(edge).unwrap();
            target.set_curve(remus_topology::edge::EdgeCurve::Circle(moved));
            target.set_trim(trim);
        }
        for face in remus_topology::explorer::solid_faces(&topo, b).unwrap() {
            topo.face_mut(face)
                .unwrap()
                .set_surface(FaceSurface::Sphere(
                    remus_math::surfaces::SphericalSurface::new(
                        Point3::new(0.0, 0.0, 3e154),
                        radius,
                    )
                    .unwrap(),
                ));
        }
        let result = solid_to_solid_distance(&topo, a, b).unwrap();
        assert!(result.distance.is_finite());
        assert!((result.distance / radius - 1.0).abs() < 1e-12, "{result:?}");
        let length = |point: Point3, center: Point3| {
            let offset = point - center;
            offset.x().hypot(offset.y()).hypot(offset.z())
        };
        assert!((length(result.point_a, Point3::new(0.0, 0.0, 0.0)) / radius - 1.0).abs() < 1e-12);
        assert!(
            (length(result.point_b, Point3::new(0.0, 0.0, 3e154)) / radius - 1.0).abs() < 1e-12
        );
    }

    #[test]
    fn native_sphere_point_witness_is_on_the_surface_not_an_equator_chord() {
        let mut topo = Topology::new();
        let sphere = crate::primitives::make_sphere(&mut topo, 1.0, 8).unwrap();
        for point in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.2, 0.2, 0.1),
            Point3::new(0.2, 0.2, -0.1),
        ] {
            let result = remus_check::distance::point_to_solid(&topo, point, sphere).unwrap();
            let operation = point_to_solid_distance(&topo, point, sphere).unwrap();
            assert!(
                (result.distance - (1.0 - (point - Point3::new(0.0, 0.0, 0.0)).length())).abs()
                    < 1e-10
            );
            assert!(((result.point_b - Point3::new(0.0, 0.0, 0.0)).length() - 1.0).abs() < 1e-10);
            assert!((operation.distance - result.distance).abs() < 1e-10);
        }
    }

    #[test]
    fn holed_plate_distance_witness_is_on_the_rim_in_all_paths() {
        use remus_math::mat::Mat4;
        let mut topo = Topology::new();
        let plate = crate::primitives::make_box(&mut topo, 10.0, 10.0, 2.0).unwrap();
        let tool = crate::primitives::make_box(&mut topo, 2.0, 2.0, 4.0).unwrap();
        crate::transform::transform_solid(&mut topo, tool, &Mat4::translation(4.0, 4.0, -1.0))
            .unwrap();
        let solid = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, plate, tool)
            .unwrap();
        let points = [
            Point3::new(5.0, 5.0, 3.0),
            Point3::new(5.0, 5.0, 1.0),
            Point3::new(2.0, 2.0, 3.0),
        ];
        let expected = [2.0_f64.sqrt(), 1.0, 1.0];
        let prepared = remus_check::distance::PreparedDistanceSolid::prepare(&topo, solid).unwrap();
        let mut scratch = remus_check::distance::DistanceScratch::new();
        let batch = remus_check::distance::point_to_solid_batch(&topo, &points, solid).unwrap();
        let operation_batch = point_to_solid_batch(&topo, &points, solid).unwrap();
        for (i, point) in points.into_iter().enumerate() {
            let checked = remus_check::distance::point_to_solid(&topo, point, solid).unwrap();
            let exhaustive = remus_check::distance::point_to_solid_exhaustive(&topo, point, solid)
                .unwrap()
                .0;
            let cached = prepared.query(point, &mut scratch).unwrap();
            let operation = point_to_solid_distance(&topo, point, solid).unwrap();
            for result in [&checked, &exhaustive, &cached, &batch[i]] {
                assert!((result.distance - expected[i]).abs() < 1e-10, "{result:?}");
                assert!(((point - result.point_b).length() - result.distance).abs() < 1e-10);
                // No witness may float in the centre of the through hole.
                assert!(
                    !(result.point_b.x() > 4.0
                        && result.point_b.x() < 6.0
                        && result.point_b.y() > 4.0
                        && result.point_b.y() < 6.0)
                );
            }
            assert!((operation.distance - expected[i]).abs() < 1e-10);
            assert!((operation_batch[i].distance - expected[i]).abs() < 1e-10);
        }
    }

    #[test]
    fn clockwise_circular_hole_distance_keeps_witnesses_on_the_annular_boundary() {
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut topo = Topology::new();
        let mut rim = |radius, normal_z| {
            let edge = remus_topology::builder::make_circle_edge_with_ref(
                &mut topo,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, normal_z),
                radius,
                Vec3::new(0.0, 1.0, 0.0),
                1e-7,
            )
            .unwrap();
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap())
        };
        let outer = rim(3.0, 1.0);
        let hole = rim(1.0, -1.0);
        let face = topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let solid =
            crate::extrude::extrude(&mut topo, face, Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );
        let snapshot = format!("{topo:?}");
        let queries = [
            (Point3::new(0.0, 0.0, -1.0), 2.0_f64.sqrt(), 1.0, 0.0),
            (Point3::new(0.0, 0.0, 3.0), 2.0_f64.sqrt(), 1.0, 2.0),
            (Point3::new(2.0, 0.0, -1.0), 1.0, 2.0, 0.0),
            (Point3::new(2.0, 0.0, 3.0), 1.0, 2.0, 2.0),
        ];
        let points: Vec<_> = queries.iter().map(|entry| entry.0).collect();
        let batch = point_to_solid_batch(&topo, &points, solid).unwrap();
        let prepared = remus_check::distance::PreparedDistanceSolid::prepare(&topo, solid).unwrap();
        let mut scratch = remus_check::distance::DistanceScratch::new();
        for (i, (point, expected, radius, z)) in queries.into_iter().enumerate() {
            let direct = point_to_solid_distance(&topo, point, solid).unwrap();
            let checked = remus_check::distance::point_to_solid(&topo, point, solid).unwrap();
            let exhaustive = remus_check::distance::point_to_solid_exhaustive(&topo, point, solid)
                .unwrap()
                .0;
            let cached = prepared.query(point, &mut scratch).unwrap();
            let cached_exhaustive = prepared
                .query_exhaustive_with_stats(point, &mut scratch)
                .unwrap()
                .0;
            for (distance, witness) in [
                (direct.distance, direct.point_b),
                (batch[i].distance, batch[i].point_b),
                (checked.distance, checked.point_b),
                (exhaustive.distance, exhaustive.point_b),
                (cached.distance, cached.point_b),
                (cached_exhaustive.distance, cached_exhaustive.point_b),
            ] {
                assert!(
                    (distance - expected).abs() < 1e-10,
                    "distance={distance}, witness={witness:?}"
                );
                assert!((witness.x().hypot(witness.y()) - radius).abs() < 1e-10);
                assert!((witness.z() - z).abs() < 1e-10);
                assert!(((point - witness).length() - distance).abs() < 1e-10);
            }
            if point.z() < 0.0 {
                let face_result = point_to_face(&topo, point, face).unwrap();
                assert!(
                    (face_result.distance - expected).abs() < 1e-10,
                    "{face_result:?}"
                );
                assert!(
                    (face_result.point_b.x().hypot(face_result.point_b.y()) - radius).abs() < 1e-10
                );
                assert!(face_result.point_b.z().abs() < 1e-10);
            }
        }
        assert_eq!(format!("{topo:?}"), snapshot);
    }

    #[test]
    fn cylinder_lateral_distance_uses_the_closed_curved_rim() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 1.0).unwrap();
        let face = remus_topology::explorer::solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let point = Point3::new(-2.0, 0.0, 2.0);
        let checked = remus_check::distance::point_to_face(&topo, point, face)
            .unwrap()
            .unwrap();
        let operation = point_to_face(&topo, point, face).unwrap();
        assert!((checked.0 - 2.0_f64.sqrt()).abs() < 1e-10);
        assert!((checked.1 - Point3::new(-1.0, 0.0, 1.0)).length() < 1e-10);
        assert!((operation.point_b - checked.1).length() < 1e-10);
        assert!((operation.distance - checked.0).abs() < 1e-10);
    }

    #[test]
    fn crossing_planar_faces_have_a_shared_boundary_witness() {
        use remus_math::mat::Mat4;
        let mut topo = Topology::new();
        let a = crate::primitives::make_box(&mut topo, 6.0, 1.0, 1.0).unwrap();
        let b = crate::primitives::make_box(&mut topo, 1.0, 6.0, 1.0).unwrap();
        crate::transform::transform_solid(&mut topo, a, &Mat4::translation(-3.0, -0.5, -0.5))
            .unwrap();
        crate::transform::transform_solid(&mut topo, b, &Mat4::translation(-0.5, -3.0, -0.1))
            .unwrap();
        // No vertex lies in the other body's boundary, and the crossing
        // horizontal edges have different heights. Edge-face interiors meet.
        let result = solid_to_solid_distance(&topo, a, b).unwrap();
        assert!(result.distance < 1e-10);
        for solid in [a, b] {
            let witness =
                remus_check::distance::point_to_solid(&topo, result.point_a, solid).unwrap();
            assert!(witness.distance < 1e-10, "{witness:?}");
        }
    }

    #[test]
    fn planar_solid_distance_includes_cavity_boundaries() {
        use remus_math::mat::Mat4;
        let mut topo = Topology::new();
        let outside = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let cavity = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
        crate::transform::transform_solid(&mut topo, cavity, &Mat4::translation(3.0, 3.0, 3.0))
            .unwrap();
        let hollow =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, outside, cavity)
                .unwrap();
        let inner = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        crate::transform::transform_solid(&mut topo, inner, &Mat4::translation(4.5, 4.5, 4.5))
            .unwrap();
        let result = solid_to_solid_distance(&topo, hollow, inner).unwrap();
        assert!((result.distance - 1.5).abs() < 1e-10, "{result:?}");
        assert!(
            remus_check::distance::point_to_solid(&topo, result.point_a, hollow)
                .unwrap()
                .distance
                < 1e-10
        );
        assert!(
            remus_check::distance::point_to_solid(&topo, result.point_b, inner)
                .unwrap()
                .distance
                < 1e-10
        );
    }

    #[test]
    fn circular_edge_distance_uses_trim_authority_and_both_endpoints() {
        use remus_math::curves::Circle3D;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::vertex::Vertex;
        let mut topo = Topology::new();
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (lo, hi) = (1.5 * std::f64::consts::PI, 2.5 * std::f64::consts::PI);
        let a = topo.add_vertex(Vertex::new(circle.evaluate(lo), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(hi), 1e-7));
        for (start, end, trim) in [(a, b, (lo, hi)), (b, a, (hi, lo))] {
            let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
            edge.set_trim(Some(trim));
            let edge = topo.add_edge(edge);
            let result = point_to_edge(&topo, Point3::new(-2.0, 0.0, 0.0), edge).unwrap();
            assert!(
                (result.distance - 5.0_f64.sqrt()).abs() < 1e-10,
                "{result:?}"
            );
            assert!(result.point_b.x().abs() < 1e-10);
            assert!((result.point_b.y().abs() - 1.0).abs() < 1e-10);
        }
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(1.2), 1e-7));
        let mut closed = Edge::new(seam, seam, EdgeCurve::Circle(circle.clone()));
        closed.set_trim(Some((1.2, 1.2 + std::f64::consts::TAU)));
        let closed = topo.add_edge(closed);
        let result = point_to_edge(&topo, Point3::new(-2.0, 0.0, 0.0), closed).unwrap();
        assert!((result.distance - 1.0).abs() < 1e-10);
        assert!((result.point_b - Point3::new(-1.0, 0.0, 0.0)).length() < 1e-10);
        let missing_trim = topo.add_edge(Edge::new(seam, seam, EdgeCurve::Circle(circle)));
        assert!(point_to_edge(&topo, Point3::new(-2.0, 0.0, 0.0), missing_trim).is_err());
    }

    #[test]
    #[allow(clippy::too_many_lines)]
    fn analytic_face_nurbs_trim_keeps_local_curve_and_sewn_vertex_witnesses() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::shell::Shell;
        use remus_topology::solid::Solid;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();
        let axis = Vec3::new(0.0, 0.0, 1.0);
        // The sewn trim is 2e-5 from its carrier, as in imported STEP blends.
        let bottom = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            axis,
            1.000_02,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let curve =
            remus_geometry::convert::circle_to_nurbs(&bottom, 0.0, std::f64::consts::TAU).unwrap();
        let trim = curve.domain();
        let on_curve = curve.evaluate(trim.0 + 0.371 * (trim.1 - trim.0));
        let sewn_vertex = curve.evaluate(trim.0) + axis * 1e-5;
        let low = topo.add_vertex(Vertex::new(sewn_vertex, 3e-5));
        let top = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 1.0),
            axis,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let high = topo.add_vertex(Vertex::new(top.evaluate(0.0), 3e-5));
        let mut lower = Edge::new(low, low, EdgeCurve::NurbsCurve(curve));
        lower.set_trim(Some(trim));
        let lower = topo.add_edge(lower);
        let mut upper = Edge::new(high, high, EdgeCurve::Circle(top));
        upper.set_trim(Some((0.0, std::f64::consts::TAU)));
        let upper = topo.add_edge(upper);
        let seam = topo.add_edge(Edge::new(low, high, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(lower, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(upper, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let carrier = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 1.0).unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(carrier)));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        let points = [on_curve, sewn_vertex];
        let prepared = remus_check::distance::PreparedDistanceSolid::prepare(&topo, solid).unwrap();
        let mut scratch = remus_check::distance::DistanceScratch::new();
        let batch = point_to_solid_batch(&topo, &points, solid).unwrap();
        for (i, point) in points.into_iter().enumerate() {
            let direct = point_to_solid_distance(&topo, point, solid).unwrap();
            let checked = remus_check::distance::point_to_solid(&topo, point, solid).unwrap();
            let exhaustive = remus_check::distance::point_to_solid_exhaustive(&topo, point, solid)
                .unwrap()
                .0;
            let cached = prepared.query(point, &mut scratch).unwrap();
            for result in [&checked, &exhaustive, &cached] {
                assert!(result.distance < 1e-10, "{result:?}");
                assert!((result.point_b - point).length() < 1e-10, "{result:?}");
            }
            for result in [
                &direct,
                &batch[i],
                &point_to_face(&topo, point, face).unwrap(),
            ] {
                assert!(result.distance < 1e-10, "{result:?}");
                assert!((result.point_b - point).length() < 1e-10, "{result:?}");
            }
        }
        // Local point estimates do not authorize an exact edge or solid-pair minimum.
        assert!(matches!(
            remus_check::distance::point_to_edge(&topo, on_curve, lower),
            Err(remus_check::CheckError::DistanceFailed(_))
        ));
        let other = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        assert!(matches!(
            solid_to_solid_distance(&topo, solid, other),
            Err(crate::OperationsError::Check(
                remus_check::CheckError::DistanceFailed(_)
            ))
        ));
    }

    /// A hollow solid's cavity wall is boundary. Walking only `outer_shell()`
    /// answers this with the distance to the OUTER wall, which is both wrong and
    /// larger — the failure mode CLAUDE.md's "Walking faces in a solid" warns
    /// about, and it was live here.
    #[test]
    fn distance_sees_the_cavity_wall_of_a_hollow_solid() {
        let mut topo = Topology::new();
        let block = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        // A fully-interior tool leaves a void: the result carries an inner shell
        // spanning 3.0 ..= 7.0 in every axis.
        let void = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
        crate::transform::transform_solid(
            &mut topo,
            void,
            &remus_math::mat::Mat4::translation(3.0, 3.0, 3.0),
        )
        .unwrap();
        let hollow =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, block, void)
                .unwrap();
        assert!(
            !topo.solid(hollow).unwrap().inner_shells().is_empty(),
            "test needs a solid that actually has a cavity shell"
        );

        // From the cavity centre the nearest boundary is the cavity wall at 2.0.
        // Outer-shell-only walking reports 5.0 (the outer wall).
        let result = point_to_solid_distance(&topo, Point3::new(5.0, 5.0, 5.0), hollow).unwrap();
        assert!(
            (result.distance - 2.0).abs() < 1e-6,
            "expected the cavity wall at 2.0, got {} (5.0 means only the outer shell was walked)",
            result.distance
        );
    }

    #[test]
    fn point_inside_cube_distance_is_half() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);

        // Point at center of cube — closest face is 0.5 away.
        let result = point_to_solid_distance(&topo, Point3::new(0.5, 0.5, 0.5), cube).unwrap();
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(result.distance, 0.5),
            "center-to-face distance should be ~0.5, got {}",
            result.distance
        );
    }

    #[test]
    fn point_outside_cube_distance() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);

        // Point above the cube.
        let result = point_to_solid_distance(&topo, Point3::new(0.5, 0.5, 3.0), cube).unwrap();
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(result.distance, 2.0),
            "point 2 above cube top should be distance ~2.0, got {}",
            result.distance
        );
    }

    #[test]
    fn disjoint_cubes_distance() {
        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 5.0, 0.0, 0.0);

        let result = solid_to_solid_distance(&topo, a, b).unwrap();
        let tol = Tolerance::loose();
        // Cubes are [0,1] and [5,6], gap is 4.0.
        assert!(
            tol.approx_eq(result.distance, 4.0),
            "disjoint cubes should be ~4.0 apart, got {}",
            result.distance
        );
    }

    #[test]
    fn adjacent_cubes_distance_is_zero() {
        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 1.0, 0.0, 0.0);

        let result = solid_to_solid_distance(&topo, a, b).unwrap();
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(result.distance, 0.0),
            "touching cubes should have distance ~0, got {}",
            result.distance
        );
    }

    #[test]
    fn same_solid_distance_is_zero() {
        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);

        let result = solid_to_solid_distance(&topo, a, a).unwrap();
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(result.distance, 0.0),
            "distance to self should be 0, got {}",
            result.distance
        );
    }

    #[test]
    fn point_to_sphere_distance() {
        let sphere =
            remus_math::surfaces::SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0).unwrap();
        let projection =
            remus_geometry::extrema::point_to_sphere(Point3::new(10.0, 0.0, 0.0), &sphere);
        let (dist, closest) = (projection.distance, projection.point);
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(dist, 5.0),
            "distance to sphere should be ~5.0, got {dist}"
        );
        assert!(
            tol.approx_eq(closest.x(), 5.0),
            "closest x should be ~5.0, got {}",
            closest.x()
        );
    }

    #[test]
    fn point_to_cylinder_distance() {
        let cyl = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
        )
        .unwrap();
        let dist =
            remus_geometry::extrema::point_to_cylinder(Point3::new(5.0, 0.0, 1.0), &cyl).distance;
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(dist, 2.0),
            "distance to cylinder should be ~2.0, got {dist}"
        );
    }

    #[test]
    fn segment_to_segment_parallel() {
        let (dist, _, _) = remus_geometry::extrema::segment_segment_distance(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 3.0, 0.0),
            Point3::new(1.0, 3.0, 0.0),
        );
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(dist, 3.0),
            "parallel segments 3 apart should have distance ~3.0, got {dist}"
        );
    }

    #[test]
    fn segment_to_segment_crossing() {
        let (dist, _, _) = remus_geometry::extrema::segment_segment_distance(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.5, 0.0, -1.0),
            Point3::new(0.5, 0.0, 1.0),
        );
        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(dist, 0.0),
            "crossing segments should have distance ~0, got {dist}"
        );
    }
}
