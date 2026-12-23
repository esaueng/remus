// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Builder utilities for edges and wires.
//!
//! Provides ergonomic functions for creating topology from geometry.

use std::f64::consts::PI;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::frame::Frame3;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};

use crate::Topology;
use crate::edge::{Edge, EdgeCurve, EdgeId, periodic_curve_domain_is_valid};
use crate::face::{Face, FaceId, FaceSurface};
use crate::vertex::Vertex;
use crate::wire::{OrientedEdge, Wire, WireId};

mod winding {
    //! Qualified winding of planar NURBS boundaries.
    //!
    //! A chord polygon is useful only when its signed area exceeds a bound on
    //! every skipped curve-versus-chord area. Positive rational Bézier weights
    //! bound that area through the Bernstein numerator of r × r′ / w². Knot
    //! spans are kept separately; refinement therefore cannot miss a small span.

    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::nurbs::knot_ops::curve_knot_insert;
    use remus_math::vec::{Point3, Vec3};

    use crate::TopologyError;

    pub(super) const MAX_PIECES: usize = 4096;
    const MAX_DEGREE: usize = 32;

    pub(super) fn refusal() -> TopologyError {
        TopologyError::NonManifold {
            reason: "planar NURBS boundary winding could not be qualified within its work budget"
                .into(),
        }
    }

    #[derive(Clone)]
    struct Piece {
        points: Vec<Point3>,
        weights: Vec<f64>,
    }

    impl Piece {
        fn area_error(&self, normal: Vec3) -> Result<f64, TopologyError> {
            let degree = self.points.len() - 1;
            if degree == 1 {
                // A positive-weight rational line traces exactly its chord.
                return Ok(0.0);
            }
            let anchor = self.points[0];
            let homogeneous: Vec<Vec3> = self
                .points
                .iter()
                .zip(&self.weights)
                .map(|(&point, &weight)| (point - anchor) * weight)
                .collect();
            let min_weight = self.weights.iter().copied().fold(f64::INFINITY, f64::min);
            let mut coefficients = vec![0.0; 2 * degree];
            let mut magnitude = 0.0;
            #[allow(clippy::cast_precision_loss)]
            for (i, &position) in homogeneous.iter().enumerate() {
                for j in 0..degree {
                    let derivative = (homogeneous[j + 1] - homogeneous[j]) * degree as f64;
                    let product = binomial(degree, i) * binomial(degree - 1, j)
                        / binomial(2 * degree - 1, i + j);
                    coefficients[i + j] += position.cross(derivative).dot(normal) * product;
                    magnitude += position.length() * derivative.length() * product;
                }
            }
            let numerator = coefficients
                .iter()
                .copied()
                .map(f64::abs)
                .fold(0.0, f64::max);
            // Arithmetic slack is included even when the mathematical numerator
            // cancels. The anchor removes translation from both the bound and its
            // roundoff scale. This bounds twice the signed curve/chord area.
            let bound = (numerator + magnitude * 128.0 * f64::EPSILON) / (min_weight * min_weight);
            if bound.is_finite() {
                Ok(bound)
            } else {
                Err(refusal())
            }
        }

        fn split(&self) -> Result<(Self, Self), TopologyError> {
            let anchor = self.points[0];
            let mut points: Vec<Vec3> = self
                .points
                .iter()
                .zip(&self.weights)
                .map(|(&point, &weight)| (point - anchor) * weight)
                .collect();
            let mut weights = self.weights.clone();
            let mut left_points = vec![self.points[0]];
            let mut left_weights = vec![weights[0]];
            let mut right_points = vec![self.points[self.points.len() - 1]];
            let mut right_weights = vec![weights[weights.len() - 1]];
            for remaining in (1..points.len()).rev() {
                for i in 0..remaining {
                    points[i] = points[i] * 0.5 + points[i + 1] * 0.5;
                    weights[i] = weights[i] * 0.5 + weights[i + 1] * 0.5;
                }
                if weights[0] <= 0.0 || weights[remaining - 1] <= 0.0 {
                    return Err(refusal());
                }
                left_points.push(anchor + points[0] * weights[0].recip());
                left_weights.push(weights[0]);
                right_points.push(anchor + points[remaining - 1] * weights[remaining - 1].recip());
                right_weights.push(weights[remaining - 1]);
            }
            right_points.reverse();
            right_weights.reverse();
            Ok((
                Self {
                    points: left_points,
                    weights: left_weights,
                },
                Self {
                    points: right_points,
                    weights: right_weights,
                },
            ))
        }
    }

    #[allow(clippy::cast_precision_loss)]
    fn binomial(n: usize, k: usize) -> f64 {
        (0..k.min(n - k)).fold(1.0, |value, i| value * (n - i) as f64 / (i + 1) as f64)
    }

    /// One NURBS edge's replacement range in the initially sampled polygon.
    #[derive(Clone)]
    pub(super) struct NurbsRun {
        start: usize,
        end: usize,
        forward: bool,
        pieces: Vec<Piece>,
    }

    impl NurbsRun {
        pub(super) fn new(
            curve: &NurbsCurve,
            range: (f64, f64),
            forward: bool,
            start: usize,
            remaining_pieces: &mut usize,
        ) -> Result<Self, TopologyError> {
            let degree = curve.degree();
            let lo = range.0.min(range.1);
            let hi = range.0.max(range.1);
            let (domain_lo, domain_hi) = curve.domain();
            if degree > MAX_DEGREE
                || curve.control_points().len() > MAX_PIECES
                || lo < domain_lo
                || hi > domain_hi
                || lo >= hi
            {
                return Err(refusal());
            }
            // Inserting the trim bounds and every knot to degree multiplicity
            // exposes each exact Bernstein span, including non-clamped domains.
            let mut bounds = vec![lo];
            for &knot in curve.knots() {
                if knot > lo && knot < hi && bounds.last() != Some(&knot) {
                    bounds.push(knot);
                }
            }
            bounds.push(hi);
            let parameter_slack = 64.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(1.0);
            if bounds
                .windows(2)
                .any(|span| span[1] - span[0] <= parameter_slack)
            {
                return Err(refusal());
            }
            if bounds.len() - 1 > *remaining_pieces {
                return Err(refusal());
            }
            let insertions: usize = bounds
                .iter()
                .map(|bound| {
                    let multiplicity = curve
                        .knots()
                        .iter()
                        .filter(|knot| {
                            (*knot).partial_cmp(bound) == Some(std::cmp::Ordering::Equal)
                        })
                        .count();
                    degree.saturating_sub(multiplicity)
                })
                .sum();
            if curve.control_points().len().saturating_add(insertions) > MAX_PIECES {
                return Err(refusal());
            }
            let mut refined = curve.clone();
            for &bound in &bounds {
                let multiplicity = refined
                    .knots()
                    .iter()
                    .filter(|&&knot| knot.partial_cmp(&bound) == Some(std::cmp::Ordering::Equal))
                    .count();
                if multiplicity > degree
                    && bound.partial_cmp(&domain_lo) != Some(std::cmp::Ordering::Equal)
                    && bound.partial_cmp(&domain_hi) != Some(std::cmp::Ordering::Equal)
                {
                    return Err(refusal());
                }
                refined = curve_knot_insert(&refined, bound, degree.saturating_sub(multiplicity))
                    .map_err(|_| refusal())?;
                // Knot insertion uses a fuzzy multiplicity adapter. A nearby
                // knot must not stand in for this exact Bernstein boundary.
                let exact = refined
                    .knots()
                    .iter()
                    .filter(|&&knot| knot.partial_cmp(&bound) == Some(std::cmp::Ordering::Equal))
                    .count();
                if exact < degree {
                    return Err(refusal());
                }
            }
            let mut pieces = Vec::new();
            for span in degree..refined.control_points().len() {
                let a = refined.knots()[span];
                let b = refined.knots()[span + 1];
                if a < lo || b > hi || a >= b {
                    continue;
                }
                let points = refined.control_points()[span - degree..=span].to_vec();
                let raw_weights = &refined.weights()[span - degree..=span];
                let maximum = raw_weights.iter().copied().fold(0.0, f64::max);
                let weights: Vec<f64> = raw_weights.iter().map(|weight| weight / maximum).collect();
                if weights
                    .iter()
                    .any(|weight| *weight <= 0.0 || !weight.is_finite())
                {
                    return Err(refusal());
                }
                pieces.push(Piece { points, weights });
            }
            if pieces.is_empty() || pieces.len() > MAX_PIECES {
                return Err(refusal());
            }
            // Verify the extraction at both ends; endpoint knots outside the
            // natural domain must never turn an unclamped curve into its poles.
            let first = pieces[0].points[0];
            let last_piece = &pieces[pieces.len() - 1];
            let last = last_piece.points[last_piece.points.len() - 1];
            let scale = (curve.evaluate(hi) - curve.evaluate(lo)).length().max(1.0);
            if (first - curve.evaluate(lo)).length() > scale * 1e-12
                || (last - curve.evaluate(hi)).length() > scale * 1e-12
            {
                return Err(refusal());
            }
            *remaining_pieces -= pieces.len();
            let end = start + pieces.len() + 1;
            Ok(Self {
                start,
                end,
                forward: forward == (range.0 < range.1),
                pieces,
            })
        }

        /// The poles of every span the edge traces, and of nothing beyond.
        pub(super) fn poles(&self) -> impl Iterator<Item = Point3> + '_ {
            self.pieces.iter().flat_map(|piece| &piece.points).copied()
        }

        pub(super) fn points(&self) -> Vec<Point3> {
            let mut points: Vec<Point3> = self.pieces.iter().map(|piece| piece.points[0]).collect();
            let last = &self.pieces[self.pieces.len() - 1];
            points.push(last.points[last.points.len() - 1]);
            if !self.forward {
                points.reverse();
            }
            points
        }
    }

    /// Exact conic curve-versus-sampled-polygon area correction. All vectors
    /// represent twice signed area; translation is removed before arithmetic.
    pub(super) fn analytic_correction(
        curve: &crate::edge::EdgeCurve,
        range: (f64, f64),
        forward: bool,
        samples: &[Point3],
    ) -> Result<(Vec3, f64), TopologyError> {
        use crate::edge::EdgeCurve;
        let (a, b) = if forward { range } else { (range.1, range.0) };
        let delta = b - a;
        let origin = Point3::new(0., 0., 0.);
        let start = curve.evaluate_with_endpoints(a, origin, origin);
        let end = curve.evaluate_with_endpoints(b, origin, origin);
        let (closed_area, scale) = match curve {
            EdgeCurve::Circle(c) => {
                let scale = c.radius() * c.radius();
                (
                    c.u_axis().cross(c.v_axis()) * (scale * (delta - delta.sin())),
                    scale * (delta.abs() + delta.sin().abs()),
                )
            }
            EdgeCurve::Ellipse(e) => {
                let scale = e.semi_major() * e.semi_minor();
                (
                    e.u_axis().cross(e.v_axis()) * (scale * (delta - delta.sin())),
                    scale * (delta.abs() + delta.sin().abs()),
                )
            }
            EdgeCurve::Hyperbola(h) => {
                let scale = h.semi_major() * h.semi_minor();
                (
                    h.u_axis().cross(h.v_axis()) * (scale * (delta - delta.sinh())),
                    scale * (delta.abs() + delta.sinh().abs()),
                )
            }
            EdgeCurve::Parabola(p) => {
                let mid = p.evaluate(f64::midpoint(a, b));
                let area = (mid - start).cross(end - start) * (4. / 3.);
                (
                    area,
                    (mid - start).length() * (end - start).length() * (4. / 3.),
                )
            }
            EdgeCurve::Line | EdgeCurve::NurbsCurve(_) => return Err(refusal()),
        };
        let mut polygon = Vec3::new(0., 0., 0.);
        let mut magnitude = scale;
        for (a, b) in samples
            .iter()
            .zip(samples.iter().skip(1).chain(std::iter::once(&end)))
        {
            let a = *a - start;
            let b = *b - start;
            polygon += a.cross(b);
            magnitude += a.length() * b.length();
        }
        let correction = closed_area - polygon;
        let error = magnitude * 128.0 * f64::EPSILON;
        if correction.0.iter().all(|value| value.is_finite()) && error.is_finite() {
            Ok((correction, error))
        } else {
            Err(refusal())
        }
    }

    pub(super) fn is_reversed(
        ordered: &[Point3],
        runs: &[NurbsRun],
        normal: Vec3,
        analytic_correction: Vec3,
        analytic_error: f64,
    ) -> Result<bool, TopologyError> {
        if runs.iter().map(|run| run.pieces.len()).sum::<usize>() > MAX_PIECES {
            return Err(refusal());
        }
        let mut runs = runs.to_vec();
        loop {
            let mut points = Vec::new();
            let mut cursor = 0;
            let mut error = analytic_error;
            for run in &runs {
                points.extend_from_slice(&ordered[cursor..run.start]);
                points.extend(run.points());
                cursor = run.end;
                for piece in &run.pieces {
                    error += piece.area_error(normal)?;
                }
            }
            points.extend_from_slice(&ordered[cursor..]);
            let anchor = points[0];
            let mut area = analytic_correction.dot(normal);
            let mut magnitude = 0.0;
            for (a, b) in points
                .iter()
                .zip(points.iter().cycle().skip(1))
                .take(points.len())
            {
                let a = *a - anchor;
                let b = *b - anchor;
                area += a.cross(b).dot(normal);
                magnitude += a.length() * b.length();
            }
            let slack = magnitude * 128.0 * f64::EPSILON;
            if area.is_finite() && error.is_finite() && area.abs() > error + slack {
                return Ok(area < 0.0);
            }
            let count: usize = runs.iter().map(|run| run.pieces.len()).sum();
            if count == 0 || count > MAX_PIECES / 2 {
                return Err(refusal());
            }
            for run in &mut runs {
                let mut refined = Vec::with_capacity(run.pieces.len() * 2);
                for piece in &run.pieces {
                    let (left, right) = piece.split()?;
                    refined.extend([left, right]);
                }
                run.pieces = refined;
            }
        }
    }
}

/// Create a straight-line edge between two points.
///
/// Allocates vertices with the given `tolerance` and the connecting edge.
///
/// # Errors
///
/// Returns an error if the points are coincident.
pub fn make_line_edge(
    topo: &mut Topology,
    start: Point3,
    end: Point3,
    tolerance: f64,
) -> Result<EdgeId, crate::TopologyError> {
    let tol = Tolerance::new();
    if (end - start).length_squared() < tol.linear * tol.linear {
        return Err(crate::TopologyError::NonManifold {
            reason: "degenerate edge: start and end points coincide".into(),
        });
    }

    let v0 = topo.add_vertex(Vertex::new(start, tolerance));
    let v1 = topo.add_vertex(Vertex::new(end, tolerance));
    Ok(topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line)))
}

/// Create a closed circular edge with a caller-supplied reference x-direction.
///
/// `ref_dir` is projected onto the plane perpendicular to `normal` to fix
/// the orientation of the circle's `u_axis` — and therefore the position
/// of the seam vertex at `circle.evaluate(0.0)`. The edge has parameter
/// domain `[0, 2π]`.
///
/// If `ref_dir` is zero or (nearly) parallel to `normal`, the underlying
/// [`Frame3::from_normal_and_ref`] falls back to an arbitrary perpendicular
/// axis — the seam orientation is *not* pinned in that case. The WASM
/// boundary rejects zero `ref_dir` outright; callers of the topology
/// layer should pass a non-zero, non-parallel direction to actually pin
/// the seam.
///
/// # Errors
///
/// Returns an error if `radius` is non-positive, `normal` is a zero vector,
/// `tolerance` is invalid, or the numeric full-turn range cannot be certified.
pub fn make_circle_edge_with_ref(
    topo: &mut Topology,
    center: Point3,
    normal: Vec3,
    radius: f64,
    ref_dir: Vec3,
    tolerance: f64,
) -> Result<EdgeId, crate::TopologyError> {
    if !tolerance.is_finite() || tolerance.is_sign_negative() {
        return Err(crate::TopologyError::NonManifold {
            reason: format!("circle tolerance must be finite and non-negative, got {tolerance}"),
        });
    }
    let circle = Circle3D::new_with_ref(center, normal, radius, ref_dir).map_err(|e| {
        crate::TopologyError::NonManifold {
            reason: format!("invalid circle: {e}"),
        }
    })?;
    let seam = circle.evaluate(0.0);
    let curve = EdgeCurve::Circle(circle);
    if !periodic_curve_domain_is_valid(&curve, 0.0, std::f64::consts::TAU, true, tolerance) {
        return Err(crate::TopologyError::NonManifold {
            reason: "circle full-turn parameter range cannot be certified".to_owned(),
        });
    }
    let v = topo.add_vertex(Vertex::new(seam, tolerance));
    let mut edge = Edge::with_tolerance(v, v, curve, Some(tolerance));
    edge.set_trim(Some((0.0, std::f64::consts::TAU)));
    Ok(topo.add_edge(edge))
}

/// Create a closed circular edge.
///
/// Constructs a [`Circle3D`] from `center`, `normal`, and `radius`, then
/// creates a single closed edge whose start and end share a seam vertex
/// at `circle.evaluate(0.0)`. The edge has parameter domain `[0, 2π]`.
///
/// Delegates to [`make_circle_edge_with_ref`] using the default frame's
/// x-axis ([`Frame3::from_normal`]) as the reference direction.
///
/// # Errors
///
/// Returns an error if `radius` is non-positive, `normal` is a zero vector,
/// `tolerance` is invalid, or the numeric full-turn range cannot be certified.
pub fn make_circle_edge(
    topo: &mut Topology,
    center: Point3,
    normal: Vec3,
    radius: f64,
    tolerance: f64,
) -> Result<EdgeId, crate::TopologyError> {
    let ref_dir = Frame3::from_normal(center, normal)
        .map_err(|e| crate::TopologyError::NonManifold {
            reason: format!("invalid circle frame: {e}"),
        })?
        .x;
    make_circle_edge_with_ref(topo, center, normal, radius, ref_dir, tolerance)
}

/// Create a closed elliptical edge with a caller-supplied reference major-axis.
///
/// `ref_dir` is projected onto the plane perpendicular to `normal` to fix
/// the orientation of the ellipse's major axis (`u_axis`, carrying the
/// `semi_major` extent). The edge has parameter domain `[0, 2π]`.
///
/// If `ref_dir` is zero or (nearly) parallel to `normal`, the underlying
/// [`Frame3::from_normal_and_ref`] falls back to an arbitrary perpendicular
/// axis — the major-axis orientation is *not* pinned in that case. The
/// WASM boundary rejects zero `ref_dir` outright; callers of the topology
/// layer should pass a non-zero, non-parallel direction to actually pin
/// the major axis.
///
/// # Errors
///
/// Returns an error if either semi-axis is non-positive, `semi_minor`
/// exceeds `semi_major`, `normal` is a zero vector, `tolerance` is invalid,
/// or the numeric full-turn range cannot be certified.
pub fn make_ellipse_edge_with_ref(
    topo: &mut Topology,
    center: Point3,
    normal: Vec3,
    semi_major: f64,
    semi_minor: f64,
    ref_dir: Vec3,
    tolerance: f64,
) -> Result<EdgeId, crate::TopologyError> {
    if !tolerance.is_finite() || tolerance.is_sign_negative() {
        return Err(crate::TopologyError::NonManifold {
            reason: format!("ellipse tolerance must be finite and non-negative, got {tolerance}"),
        });
    }
    let ellipse = Ellipse3D::new_with_ref(center, normal, semi_major, semi_minor, ref_dir)
        .map_err(|e| crate::TopologyError::NonManifold {
            reason: format!("invalid ellipse: {e}"),
        })?;
    let seam = ellipse.evaluate(0.0);
    let curve = EdgeCurve::Ellipse(ellipse);
    if !periodic_curve_domain_is_valid(&curve, 0.0, std::f64::consts::TAU, true, tolerance) {
        return Err(crate::TopologyError::NonManifold {
            reason: "ellipse full-turn parameter range cannot be certified".to_owned(),
        });
    }
    let v = topo.add_vertex(Vertex::new(seam, tolerance));
    let mut edge = Edge::with_tolerance(v, v, curve, Some(tolerance));
    edge.set_trim(Some((0.0, std::f64::consts::TAU)));
    Ok(topo.add_edge(edge))
}

/// Create a closed elliptical edge.
///
/// Constructs an [`Ellipse3D`] from `center`, `normal`, and the two
/// semi-axis lengths, then creates a single closed edge whose start and
/// end share a seam vertex at `ellipse.evaluate(0.0)`. The edge has
/// parameter domain `[0, 2π]`.
///
/// Delegates to [`make_ellipse_edge_with_ref`] using the default frame's
/// x-axis ([`Frame3::from_normal`]) as the reference direction.
///
/// # Errors
///
/// Returns an error if either semi-axis is non-positive, `semi_minor`
/// exceeds `semi_major`, `normal` is a zero vector, `tolerance` is invalid,
/// or the numeric full-turn range cannot be certified.
pub fn make_ellipse_edge(
    topo: &mut Topology,
    center: Point3,
    normal: Vec3,
    semi_major: f64,
    semi_minor: f64,
    tolerance: f64,
) -> Result<EdgeId, crate::TopologyError> {
    let ref_dir = Frame3::from_normal(center, normal)
        .map_err(|e| crate::TopologyError::NonManifold {
            reason: format!("invalid ellipse frame: {e}"),
        })?
        .x;
    make_ellipse_edge_with_ref(
        topo, center, normal, semi_major, semi_minor, ref_dir, tolerance,
    )
}

/// Create a trimmed elliptical arc edge between `start` and `end`.
///
/// Builds an [`Ellipse3D`] from `center`, `normal`, the semi-axes, and the
/// `ref_dir` major-axis direction, then an edge whose distinct start/end
/// vertices trim it. The builder projects those endpoints onto the ellipse
/// and stores the lifted CCW angular range, so the edge traces exactly the
/// arc. `start`/`end` must lie on the ellipse. When the endpoints coincide the
/// edge stores a full turn anchored at that seam.
///
/// # Errors
///
/// Returns an error if either semi-axis is non-positive, `semi_minor` exceeds
/// `semi_major`, `normal`/`ref_dir` is degenerate, or an endpoint does not lie
/// on the ellipse within tolerance, or if the numeric parameter range cannot
/// be certified.
#[allow(clippy::too_many_arguments)]
pub fn make_ellipse_arc(
    topo: &mut Topology,
    center: Point3,
    normal: Vec3,
    semi_major: f64,
    semi_minor: f64,
    ref_dir: Vec3,
    start: Point3,
    end: Point3,
    tolerance: f64,
) -> Result<EdgeId, crate::TopologyError> {
    if !tolerance.is_finite() || tolerance.is_sign_negative() {
        return Err(crate::TopologyError::NonManifold {
            reason: format!(
                "ellipse arc tolerance must be finite and non-negative, got {tolerance}"
            ),
        });
    }
    let ellipse = Ellipse3D::new_with_ref(center, normal, semi_major, semi_minor, ref_dir)
        .map_err(|e| crate::TopologyError::NonManifold {
            reason: format!("invalid ellipse: {e}"),
        })?;
    for (name, point) in [("start", start), ("end", end)] {
        let point_on_ellipse = ellipse.evaluate(ellipse.project(point));
        let residual = (point - point_on_ellipse).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(crate::TopologyError::NonManifold {
                reason: format!("ellipse arc {name} point does not lie on the ellipse"),
            });
        }
    }
    let same_point = start.x().to_bits() == end.x().to_bits()
        && start.y().to_bits() == end.y().to_bits()
        && start.z().to_bits() == end.z().to_bits();
    if !same_point && (start - end).length() <= tolerance {
        return Err(crate::TopologyError::NonManifold {
            reason: "ellipse arc has distinct endpoints inside the closure tolerance".to_owned(),
        });
    }
    let closed = same_point;
    let t_start = ellipse.project(start);
    let span = if closed {
        std::f64::consts::TAU
    } else {
        (ellipse.project(end) - t_start).rem_euclid(std::f64::consts::TAU)
    };
    if !t_start.is_finite()
        || !span.is_finite()
        || (!closed && span.partial_cmp(&0.0) == Some(std::cmp::Ordering::Equal))
    {
        return Err(crate::TopologyError::NonManifold {
            reason: "ellipse arc endpoints do not establish a non-zero angular span".to_owned(),
        });
    }
    let trim = (t_start, t_start + span);
    let curve = EdgeCurve::Ellipse(ellipse);
    if !periodic_curve_domain_is_valid(&curve, trim.0, trim.1, closed, tolerance) {
        return Err(crate::TopologyError::NonManifold {
            reason: "ellipse arc parameter range cannot be certified".to_owned(),
        });
    }
    let v_start = topo.add_vertex(Vertex::new(start, tolerance));
    let v_end = if closed {
        v_start
    } else {
        topo.add_vertex(Vertex::new(end, tolerance))
    };
    let mut edge = Edge::with_tolerance(v_start, v_end, curve, Some(tolerance));
    edge.set_trim(Some(trim));
    Ok(topo.add_edge(edge))
}

/// Create a closed wire from an ordered list of points.
///
/// Each consecutive pair of points becomes a line edge, and the last
/// point connects back to the first. Vertices are created with the
/// given `tolerance`.
///
/// # Errors
///
/// Returns an error if fewer than 3 points are provided.
pub fn make_polygon_wire(
    topo: &mut Topology,
    points: &[Point3],
    tolerance: f64,
) -> Result<WireId, crate::TopologyError> {
    let n = points.len();
    if n < 3 {
        return Err(crate::TopologyError::Empty {
            entity: "polygon (need at least 3 points)",
        });
    }

    let verts: Vec<_> = points
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, tolerance)))
        .collect();

    let edges: Vec<_> = (0..n)
        .map(|i| {
            let next = (i + 1) % n;
            topo.add_edge(Edge::new(verts[i], verts[next], EdgeCurve::Line))
        })
        .collect();

    let oriented: Vec<_> = edges
        .iter()
        .map(|&eid| OrientedEdge::new(eid, true))
        .collect();

    let wire = Wire::new(oriented, true)?;
    Ok(topo.add_wire(wire))
}

/// Create a regular polygon wire on the XY plane centered at the origin.
///
/// Returns the wire ID of a closed polygon with `n_sides` edges.
/// Vertices are created with the given `tolerance`.
///
/// # Errors
///
/// Returns an error if `n_sides < 3` or `radius` is non-positive.
pub fn make_regular_polygon_wire(
    topo: &mut Topology,
    radius: f64,
    n_sides: usize,
    tolerance: f64,
) -> Result<WireId, crate::TopologyError> {
    if n_sides < 3 {
        return Err(crate::TopologyError::Empty {
            entity: "polygon (need at least 3 sides)",
        });
    }
    if radius <= 0.0 {
        return Err(crate::TopologyError::NonManifold {
            reason: "polygon radius must be positive".into(),
        });
    }

    #[allow(clippy::cast_precision_loss)]
    let points: Vec<Point3> = (0..n_sides)
        .map(|i| {
            let angle = 2.0 * PI * (i as f64) / (n_sides as f64);
            Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0)
        })
        .collect();

    make_polygon_wire(topo, &points, tolerance)
}

/// Create a face from a closed wire (general construction mode).
///
/// Samples points along the wire's edges, fits a candidate plane, and
/// verifies that every sample lies within tolerance of it. If verification
/// succeeds the face carries a planar surface; otherwise a non-planar
/// (bilinear NURBS) surface is attached so that a surface-type query never
/// reports `plane` for a wire whose geometry is not coplanar.
///
/// # Errors
///
/// Returns an error if the wire has no edges or fewer than 3 usable sample
/// points (the wire is degenerate or collinear), or a planar curved
/// boundary's winding cannot be qualified within its bounded work budget.
pub fn make_face_from_wire(
    topo: &mut Topology,
    wire_id: WireId,
) -> Result<FaceId, crate::TopologyError> {
    let wire = topo.wire(wire_id)?;
    let edges = wire.edges();
    if edges.is_empty() {
        return Err(crate::TopologyError::Empty {
            entity: "wire (no edges)",
        });
    }

    let sampled = sample_wire_for_planarity(topo, edges)?;
    let surface = match verified_plane(&sampled)? {
        Some((normal, d)) => FaceSurface::Plane { normal, d },
        None => FaceSurface::Nurbs(bilinear_surface(&sampled.points, sampled.tol_sq)?),
    };

    Ok(topo.add_face(Face::new(wire_id, vec![], surface)))
}

/// Create a strictly planar face from a closed wire.
///
/// Like [`make_face_from_wire`] but in planar-only mode: if the wire's
/// geometry does not lie within tolerance of a single plane, construction
/// fails with [`crate::TopologyError::NotPlanar`] instead of falling back to
/// a non-planar surface.
///
/// # Errors
///
/// Returns an error if the wire has no edges, has fewer than 3 usable sample
/// points, its samples do not lie within tolerance of any single plane, or
/// its curved boundary's winding cannot be qualified within its work budget.
pub fn make_planar_face_from_wire(
    topo: &mut Topology,
    wire_id: WireId,
) -> Result<FaceId, crate::TopologyError> {
    let (normal, d) = wire_plane(topo, wire_id)?;
    Ok(topo.add_face(Face::new(wire_id, vec![], FaceSurface::Plane { normal, d })))
}

/// The plane `normal · x = d` a wire lies in, without creating a face.
///
/// This is the plane [`make_planar_face_from_wire`] would attach, exposed
/// separately so a caller assembling a face with inner wires can derive the
/// surface once and build a single face — rather than build a throwaway
/// face just to read its surface back.
///
/// # Errors
///
/// Returns an error if the wire has no edges, has fewer than 3 usable sample
/// points, its samples do not lie within tolerance of any single plane, or
/// its curved boundary's winding cannot be qualified. NURBS qualification
/// admits degree at most 32 and at most 4,096 Bézier pieces across the wire;
/// unresolved signed-area bounds refuse rather than choosing a normal.
pub fn wire_plane(topo: &Topology, wire_id: WireId) -> Result<(Vec3, f64), crate::TopologyError> {
    let wire = topo.wire(wire_id)?;
    let edges = wire.edges();
    if edges.is_empty() {
        return Err(crate::TopologyError::Empty {
            entity: "wire (no edges)",
        });
    }

    let sampled = sample_wire_for_planarity(topo, edges)?;
    verified_plane(&sampled)?.ok_or(crate::TopologyError::NotPlanar)
}

/// Whether a closed wire runs clockwise as seen against `axis`, that is,
/// whether the area it encloses is negative when projected along `axis`.
///
/// Every edge is read over the span it traces, never at samples or vertices
/// alone. Unlike for [`wire_plane`], the wire need not lie in a plane.
///
/// # Errors
///
/// Returns an error if the wire has no edges, if `axis` has no direction, or
/// if the sign of the projected area cannot be proven within the work budget
/// of [`wire_plane`], as for a loop that encloses no area seen that way.
pub fn wire_is_clockwise(
    topo: &Topology,
    wire_id: WireId,
    axis: Vec3,
) -> Result<bool, crate::TopologyError> {
    let edges = topo.wire(wire_id)?.edges();
    if edges.is_empty() {
        return Err(crate::TopologyError::Empty {
            entity: "wire (no edges)",
        });
    }
    let axis = axis.normalize().map_err(|_| winding::refusal())?;
    let samples = sample_wire_for_planarity(topo, edges)?;
    if samples.winding_failed {
        return Err(winding::refusal());
    }
    winding::is_reversed(
        &samples.ordered,
        &samples.nurbs_winding,
        axis,
        samples.analytic_area_correction,
        samples.analytic_area_error,
    )
}

/// Sample points and tolerance gathered from a wire for planarity testing.
struct WireSamples {
    points: Vec<Point3>,
    /// The same with the poles of the traced spans in place of all poles, when
    /// the wire traces only a part of some spline. Empty otherwise.
    traced: Vec<Point3>,
    /// Boundary points in wire-traversal order, used to orient the plane
    /// normal consistently with the wire winding (right-hand rule). Unlike
    /// `points`, these are strictly ordered along the loop so Newell's method
    /// yields the correct winding sign.
    ordered: Vec<Point3>,
    /// Rational Bézier spans whose chord-area errors must be bounded before
    /// the ordered polygon can decide the boundary's winding.
    nurbs_winding: Vec<winding::NurbsRun>,
    analytic_area_correction: Vec3,
    analytic_area_error: f64,
    winding_failed: bool,
    /// Squared effective tolerance: `max(base linear, max edge tolerance)²`.
    tol_sq: f64,
    /// Plane derived directly from the first conic edge, if any. A conic is
    /// intrinsically planar, so its own axis-system plane is exact and is
    /// preferred over a scatter fit.
    conic_plane: Option<(Vec3, f64)>,
}

/// A spline lies in a plane iff all its control points do, so the poles are
/// the exact planarity witnesses (those of its traced spans, where an edge
/// ends before its carrier does); a conic is intrinsically planar and four
/// well-spaced points pin its inclusion; a line needs only its endpoints.
fn sample_wire_for_planarity(
    topo: &Topology,
    edges: &[OrientedEdge],
) -> Result<WireSamples, crate::TopologyError> {
    let mut points = Vec::with_capacity(edges.len() * 4);
    let mut traced = Vec::new();
    let mut partial = false;
    let mut ordered = Vec::with_capacity(edges.len() * 4);
    let mut tol = Tolerance::new().linear;
    let mut conic_plane = None;
    let mut nurbs_winding = Vec::new();
    let mut analytic_area_correction = Vec3::new(0., 0., 0.);
    let mut analytic_area_error = 0.0;
    let mut remaining_winding_pieces = winding::MAX_PIECES;
    let mut winding_failed = false;

    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let edge_tol = edge.tolerance().unwrap_or_else(|| {
            let a = topo.vertex(edge.start()).map_or(0.0, Vertex::tolerance);
            let b = topo.vertex(edge.end()).map_or(0.0, Vertex::tolerance);
            a.max(b)
        });
        tol = tol.max(edge_tol);

        let start_pt = topo.vertex(oe.oriented_start(edge))?.point();
        let end_pt = topo.vertex(oe.oriented_end(edge))?.point();
        // The parameter span the edge actually traces, start vertex to end
        // vertex. Projecting the endpoints alone cannot tell an arc from its
        // complement. Raw construction input may not carry a trim yet; it is
        // read through the named reconstruction adapter, which follows the
        // convention every untrimmed conic edge does (counter-clockwise from
        // start to end).
        let traced_domain = || {
            if let Ok(domain) = edge.strict_domain() {
                return Ok(domain);
            }
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            Ok::<_, crate::TopologyError>(
                edge.curve().reconstruct_domain_from_endpoints(start, end),
            )
        };

        let ordered_before = ordered.len();
        let points_before = points.len();
        match edge.curve() {
            EdgeCurve::Line => {
                points.push(start_pt);
                points.push(end_pt);
                ordered.push(start_pt);
            }
            EdgeCurve::Circle(c) => {
                if conic_plane.is_none() {
                    conic_plane = Some(plane_from(c.center(), c.normal()));
                }
                let before = points.len();
                sample_traced_span(
                    traced_domain()?,
                    edge.is_closed(),
                    oe.is_forward(),
                    &mut points,
                    |t| c.evaluate(t),
                );
                ordered.extend_from_slice(&points[before..]);
            }
            EdgeCurve::Ellipse(e) => {
                if conic_plane.is_none() {
                    conic_plane = Some(plane_from(e.center(), e.normal()));
                }
                let before = points.len();
                sample_traced_span(
                    traced_domain()?,
                    edge.is_closed(),
                    oe.is_forward(),
                    &mut points,
                    |t| e.evaluate(t),
                );
                ordered.extend_from_slice(&points[before..]);
            }
            EdgeCurve::Hyperbola(h) => {
                if conic_plane.is_none() {
                    conic_plane = Some(plane_from(h.center(), h.normal()));
                }
                let before = points.len();
                sample_open_conic(
                    start_pt,
                    end_pt,
                    &mut points,
                    |t| h.evaluate(t),
                    |p| h.project(p),
                );
                ordered.extend_from_slice(&points[before..]);
            }
            EdgeCurve::Parabola(p) => {
                if conic_plane.is_none() {
                    conic_plane = Some(plane_from(p.vertex(), p.normal()));
                }
                let before = points.len();
                sample_open_conic(
                    start_pt,
                    end_pt,
                    &mut points,
                    |t| p.evaluate(t),
                    |q| p.project(q),
                );
                ordered.extend_from_slice(&points[before..]);
            }
            EdgeCurve::NurbsCurve(nc) => {
                // The poles witness planarity; the winding needs points on the
                // curve itself, since a chord cannot say which way it bulges.
                points.extend_from_slice(nc.control_points());
                let domain = traced_domain()?;
                let (lo, hi) = nc.domain();
                partial |= domain.0.min(domain.1) > lo || domain.0.max(domain.1) < hi;
                match winding::NurbsRun::new(
                    nc,
                    domain,
                    oe.is_forward(),
                    ordered.len(),
                    &mut remaining_winding_pieces,
                ) {
                    Ok(run) => {
                        ordered.extend(run.points());
                        traced.extend(run.poles());
                        nurbs_winding.push(run);
                    }
                    Err(_) => winding_failed = true,
                }
            }
        }
        if !matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
            traced.extend_from_slice(&points[points_before..]);
        }
        if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::NurbsCurve(_)) {
            match winding::analytic_correction(
                edge.curve(),
                traced_domain()?,
                oe.is_forward(),
                &ordered[ordered_before..],
            ) {
                Ok((correction, error)) => {
                    analytic_area_correction += correction;
                    analytic_area_error += error;
                }
                Err(_) => winding_failed = true,
            }
        }
    }

    if !partial || winding_failed {
        traced.clear();
    }
    Ok(WireSamples {
        points,
        traced,
        ordered,
        nurbs_winding,
        analytic_area_correction,
        analytic_area_error,
        winding_failed,
        tol_sq: tol * tol,
        conic_plane,
    })
}

/// Sample an *open* (unbounded, non-periodic) conic — hyperbola or
/// parabola — at four points between its endpoints.
///
/// Unlike a periodic conic there is no wrap-around to disambiguate: both
/// parameterizations are injective over ℝ, so the sub-arc is exactly the
/// straight parameter interval `[t_a, t_b]`.
fn sample_open_conic(
    start_pt: Point3,
    end_pt: Point3,
    out: &mut Vec<Point3>,
    evaluate: impl Fn(f64) -> Point3,
    project: impl Fn(Point3) -> f64,
) {
    let t_a = project(start_pt);
    let t_b = project(end_pt);
    for i in 0..=3 {
        out.push(evaluate(t_a + (t_b - t_a) * f64::from(i) / 3.0));
    }
}

/// Sample an edge's traced parameter span `(t0, t1)` at four points in wire
/// traversal order: start to end when the edge is used forward, end to start
/// when it is reversed.
///
/// The span decides which arc is meant: an open arc past π and its
/// complement share their endpoints, so a short-way walk between projected
/// endpoints traces the wrong one and winds the loop backwards. A closed edge
/// takes four distinct points around its whole span instead of repeating its
/// start.
fn sample_traced_span(
    (t0, t1): (f64, f64),
    closed: bool,
    forward: bool,
    out: &mut Vec<Point3>,
    evaluate: impl Fn(f64) -> Point3,
) {
    let steps = if closed { 4.0 } else { 3.0 };
    let before = out.len();
    for i in 0..4 {
        out.push(evaluate(t0 + (t1 - t0) * f64::from(i) / steps));
    }
    if !forward {
        out[before..].reverse();
    }
}

fn plane_from(point: Point3, normal: Vec3) -> (Vec3, f64) {
    let n = normal.normalize().unwrap_or(normal);
    (n, n.dot(point - Point3::new(0.0, 0.0, 0.0)))
}

/// Obtain a candidate plane (conic-derived or scatter-fit) and verify that
/// every sample lies within tolerance of it. Returns `None` when no plane
/// can be formed or verification fails.
///
/// A trimmed spline may leave the plane beyond its trim. Its traced spans are
/// asked only when the whole poles do not lie in one plane.
fn verified_plane(samples: &WireSamples) -> Result<Option<(Vec3, f64)>, crate::TopologyError> {
    if let Some(plane) = plane_through(samples, &samples.points) {
        return oriented_plane(samples, plane).map(Some);
    }
    Ok(plane_through(samples, &samples.traced)
        .and_then(|plane| oriented_plane(samples, plane).ok()))
}

/// The plane all `points` lie in within tolerance.
fn plane_through(samples: &WireSamples, points: &[Point3]) -> Option<(Vec3, f64)> {
    if points.is_empty() {
        return None;
    }
    let (normal, d) = samples
        .conic_plane
        .or_else(|| fit_plane(points, samples.tol_sq))?;
    let origin = Point3::new(0.0, 0.0, 0.0);
    for p in points {
        let dist = normal.dot(*p - origin) - d;
        if dist * dist > samples.tol_sq {
            return None;
        }
    }
    Some((normal, d))
}

fn oriented_plane(
    samples: &WireSamples,
    (mut normal, mut d): (Vec3, f64),
) -> Result<(Vec3, f64), crate::TopologyError> {
    // Orient the normal consistently with the wire winding (right-hand rule).
    // `fit_plane` and a conic's intrinsic plane both yield a normal whose sign
    // is independent of traversal order; downstream consumers (e.g. extrude)
    // require the normal to follow the boundary's CCW winding so cap and wall
    // orientations come out correct.
    if samples.winding_failed {
        return Err(winding::refusal());
    }
    let reverse = if samples.nurbs_winding.is_empty() && samples.analytic_area_error == 0.0 {
        newell_normal(&samples.ordered).is_some_and(|winding| normal.dot(winding) < 0.0)
    } else {
        winding::is_reversed(
            &samples.ordered,
            &samples.nurbs_winding,
            normal,
            samples.analytic_area_correction,
            samples.analytic_area_error,
        )?
    };
    if reverse {
        normal = -normal;
        d = -d;
    }
    Ok((normal, d))
}

/// Newell's-method normal for an ordered loop of boundary points. The result
/// follows the winding (CCW gives the right-hand-rule normal). Returns `None`
/// for fewer than 3 points or a degenerate (collinear) loop.
fn newell_normal(ordered: &[Point3]) -> Option<Vec3> {
    if ordered.len() < 3 {
        return None;
    }
    let mut nx = 0.0_f64;
    let mut ny = 0.0_f64;
    let mut nz = 0.0_f64;
    let n = ordered.len();
    for i in 0..n {
        let curr = ordered[i];
        let next = ordered[(i + 1) % n];
        nx += (curr.y() - next.y()) * (curr.z() + next.z());
        ny += (curr.z() - next.z()) * (curr.x() + next.x());
        nz += (curr.x() - next.x()) * (curr.y() + next.y());
    }
    Vec3::new(nx, ny, nz).normalize().ok()
}

fn noncollinear(a: Point3, b: Point3, c: Point3) -> bool {
    [(0, 1), (1, 2), (2, 0)].into_iter().any(|(u, v)| {
        let project = |point: Point3| Point2::new(point.0[u], point.0[v]);
        let det = remus_math::predicates::orient2d(project(a), project(b), project(c));
        det.is_finite() && det != 0.0
    })
}

/// Fit a candidate plane from scattered sample points using the most
/// extreme, least-collinear triple. Returns `None` for degenerate
/// (coincident) or collinear point sets.
fn fit_plane(points: &[Point3], tol_sq: f64) -> Option<(Vec3, f64)> {
    if points.len() < 3 {
        return None;
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    let p0 = points[0];

    let (p1, far_sq) = points
        .iter()
        .map(|&p| (p, (p - p0).length_squared()))
        .fold((p0, 0.0), |acc, c| if c.1 > acc.1 { c } else { acc });
    if far_sq <= tol_sq {
        return None;
    }
    let v1 = p1 - p0;

    let (p2, off_sq) = points
        .iter()
        .map(|&p| (p, v1.cross(p - p0).length_squared()))
        .fold((p0, 0.0), |acc, c| if c.1 > acc.1 { c } else { acc });
    if (p2 - p0).length_squared() <= tol_sq {
        return None;
    }

    let v2 = p2 - p0;
    let angular = Tolerance::new().angular;
    if off_sq <= v1.length_squared() * v2.length_squared() * angular * angular
        || !noncollinear(p0, p1, p2)
    {
        return None;
    }

    let normal = v1.cross(v2).normalize().ok()?;
    let d = normal.dot(p0 - origin);
    Some((normal, d))
}

/// Build a degree-1 bilinear NURBS patch spanning the extreme corners of the
/// sample set, used as a non-planar surface for wires that fail planarity
/// verification in general construction mode.
///
/// `tol_sq` is the wire's squared linear tolerance: samples that all lie
/// within it of one line span no surface, however their rounding falls.
fn bilinear_surface(points: &[Point3], tol_sq: f64) -> Result<NurbsSurface, crate::TopologyError> {
    if points.len() < 3 {
        return Err(crate::TopologyError::NonManifold {
            reason: "need at least 3 sample points for a non-planar face".into(),
        });
    }
    let p0 = points[0];
    let p1 = *points
        .iter()
        .max_by(|a, b| {
            (**a - p0)
                .length_squared()
                .total_cmp(&(**b - p0).length_squared())
        })
        .unwrap_or(&p0);
    let v1 = p1 - p0;
    let p2 = *points
        .iter()
        .max_by(|a, b| {
            v1.cross(**a - p0)
                .length_squared()
                .total_cmp(&v1.cross(**b - p0).length_squared())
        })
        .unwrap_or(&p0);

    let degenerate = || crate::TopologyError::NonManifold {
        reason: "need noncollinear sample points for a non-planar face".into(),
    };
    // A fused cross product can leave a rounding residual for exact
    // collinearity. Require a nonzero orientation in one coordinate plane,
    // and the farthest sample off the line through `p0` and `p1` farther
    // from it than the tolerance.
    let span_sq = v1.length_squared();
    if !noncollinear(p0, p1, p2)
        || span_sq <= tol_sq
        || v1.cross(p2 - p0).length_squared() <= tol_sq * span_sq
    {
        return Err(degenerate());
    }

    // Use the point farthest off the candidate plane so a twisted boundary
    // keeps a twisted patch.
    let plane_n = v1.cross(p2 - p0).normalize().map_err(|_| degenerate())?;
    let p3 = *points
        .iter()
        .max_by(|a, b| {
            plane_n
                .dot(**a - p0)
                .abs()
                .total_cmp(&plane_n.dot(**b - p0).abs())
        })
        .unwrap_or(&p2);

    let grid = vec![vec![p0, p2], vec![p1, p3]];
    let weights = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
    let knots = vec![0.0, 0.0, 1.0, 1.0];

    NurbsSurface::new(1, 1, knots.clone(), knots, grid, weights).map_err(|e| {
        crate::TopologyError::NonManifold {
            reason: format!("non-planar surface construction failed: {e}"),
        }
    })
}

/// Create a rectangular face on the XY plane centered at the origin.
///
/// Vertices are created with the given `tolerance`.
///
/// # Errors
///
/// Returns an error if `width` or `height` is non-positive.
pub fn make_rectangle_face(
    topo: &mut Topology,
    width: f64,
    height: f64,
    tolerance: f64,
) -> Result<FaceId, crate::TopologyError> {
    if width <= 0.0 || height <= 0.0 {
        return Err(crate::TopologyError::NonManifold {
            reason: "rectangle dimensions must be positive".into(),
        });
    }

    let hw = width / 2.0;
    let hh = height / 2.0;
    let points = [
        Point3::new(-hw, -hh, 0.0),
        Point3::new(hw, -hh, 0.0),
        Point3::new(hw, hh, 0.0),
        Point3::new(-hw, hh, 0.0),
    ];

    let wid = make_polygon_wire(topo, &points, tolerance)?;
    make_face_from_wire(topo, wid)
}

/// Create a circular polygon face on the XY plane centered at the origin.
///
/// The circle is approximated with `segments` straight edges. Vertices
/// are created with the given `tolerance`.
///
/// # Errors
///
/// Returns an error if `radius` is non-positive or `segments < 3`.
pub fn make_circle_face(
    topo: &mut Topology,
    radius: f64,
    segments: usize,
    tolerance: f64,
) -> Result<FaceId, crate::TopologyError> {
    let wid = make_regular_polygon_wire(topo, radius, segments, tolerance)?;
    make_face_from_wire(topo, wid)
}

/// Create a closed planar face from an ordered sequence of 3D points.
///
/// Each consecutive pair of points becomes a line edge, and the last point
/// connects back to the first. The face normal is computed via Newell's
/// method from the point polygon.
///
/// # Errors
///
/// Returns an error if fewer than 3 points are provided or the computed
/// normal is degenerate.
pub fn make_planar_face(
    topo: &mut Topology,
    points: &[Point3],
    tolerance: f64,
) -> Result<FaceId, crate::TopologyError> {
    let wid = make_polygon_wire(topo, points, tolerance)?;
    make_face_from_wire(topo, wid)
}

/// Create an edge from explicit start/end points and a NURBS curve.
///
/// Allocates vertices at `start` and `end` with the given `tolerance`,
/// then creates an edge with the provided `NurbsCurve` geometry.
pub fn make_nurbs_edge(
    topo: &mut Topology,
    start: Point3,
    end: Point3,
    curve: NurbsCurve,
    tolerance: f64,
) -> EdgeId {
    let (domain_start, domain_end) = remus_math::traits::ParametricCurve::domain(&curve);
    let natural_start = curve.evaluate(domain_start);
    let natural_end = curve.evaluate(domain_end);
    let forward_residual = (start - natural_start)
        .length()
        .max((end - natural_end).length());
    let reverse_residual = (start - natural_end)
        .length()
        .max((end - natural_start).length());
    let authority_band = if tolerance.is_finite() && !tolerance.is_sign_negative() {
        tolerance.min(Tolerance::new().linear)
    } else {
        -1.0
    };
    let forward_matches = forward_residual <= authority_band;
    let reverse_matches = reverse_residual <= authority_band;
    let mut trim = match (forward_matches, reverse_matches) {
        (true, false) => Some((domain_start, domain_end)),
        (false, true) => Some((domain_end, domain_start)),
        (true, true) if forward_residual < reverse_residual => Some((domain_start, domain_end)),
        (true, true) if reverse_residual < forward_residual => Some((domain_end, domain_start)),
        (true, true) if (natural_start - natural_end).length() <= authority_band => {
            Some((domain_start, domain_end))
        }
        _ => None,
    };
    // Preserve the infallible public builder contract while establishing
    // authority for uniquely parameterized interior spans on open curves.
    // Closed curves need an explicit branch witness beyond two endpoints, so
    // ambiguous interior spans deliberately remain trimless compatibility
    // topology and the strict STEP writer continues to refuse them.
    if trim.is_none() && (natural_start - natural_end).length() > authority_band {
        let candidate =
            EdgeCurve::NurbsCurve(curve.clone()).reconstruct_domain_from_endpoints(start, end);
        let midpoint = curve.evaluate(f64::midpoint(candidate.0, candidate.1));
        let candidate_is_proven = candidate.0.is_finite()
            && candidate.1.is_finite()
            && (candidate.1 - candidate.0).abs()
                > 1e-12 * (domain_end - domain_start).abs().max(1.0)
            && candidate.0 >= domain_start
            && candidate.0 <= domain_end
            && candidate.1 >= domain_start
            && candidate.1 <= domain_end
            && midpoint.0.iter().all(|value| value.is_finite())
            && (curve.evaluate(candidate.0) - start).length() <= authority_band
            && (curve.evaluate(candidate.1) - end).length() <= authority_band;
        if candidate_is_proven {
            trim = Some(candidate);
        }
    }
    let v_start = topo.add_vertex(Vertex::new(start, tolerance));
    let v_end = topo.add_vertex(Vertex::new(end, tolerance));
    let mut edge = Edge::new(v_start, v_end, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(trim);
    topo.add_edge(edge)
}

/// Create an edge from a NURBS curve, evaluating its endpoints.
///
/// The start and end points are obtained by evaluating the curve at the bounds
/// of its valid parameter domain. NURBS evaluation already clamps outer knots
/// to those bounds, so this preserves the legacy endpoint geometry while
/// recording the parameters that actually produced it.
pub fn make_nurbs_edge_from_curve(
    topo: &mut Topology,
    curve: &NurbsCurve,
    tolerance: f64,
) -> EdgeId {
    let (t_start, t_end) = remus_math::traits::ParametricCurve::domain(curve);
    let start = curve.evaluate(t_start);
    let end = curve.evaluate(t_end);
    let v_start = topo.add_vertex(Vertex::new(start, tolerance));
    let v_end = topo.add_vertex(Vertex::new(end, tolerance));
    let mut edge = Edge::new(v_start, v_end, EdgeCurve::NurbsCurve(curve.clone()));
    edge.set_trim(Some((t_start, t_end)));
    topo.add_edge(edge)
}

/// Create a face from a NURBS surface with a rectangular domain wire.
///
/// Evaluates the four corner points of the surface domain, creates line
/// edges between them forming a closed rectangular wire, and attaches
/// the `NurbsSurface` as the face geometry.
///
/// # Errors
///
/// Returns an error if the wire construction fails.
pub fn make_nurbs_face(
    topo: &mut Topology,
    surface: NurbsSurface,
    tolerance: f64,
) -> Result<FaceId, crate::TopologyError> {
    let (u_min, u_max) = surface.domain_u();
    let (v_min, v_max) = surface.domain_v();
    let corners = [
        surface.evaluate(u_min, v_min),
        surface.evaluate(u_max, v_min),
        surface.evaluate(u_max, v_max),
        surface.evaluate(u_min, v_max),
    ];
    let verts: Vec<_> = corners
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(*p, tolerance)))
        .collect();
    let n = verts.len();
    let edges: Vec<_> = (0..n)
        .map(|i| topo.add_edge(Edge::new(verts[i], verts[(i + 1) % n], EdgeCurve::Line)))
        .collect();
    let oriented: Vec<_> = edges
        .iter()
        .map(|&eid| OrientedEdge::new(eid, true))
        .collect();
    let wire = Wire::new(oriented, true)?;
    let wid = topo.add_wire(wire);
    let face_id = topo.add_face(Face::new(wid, vec![], FaceSurface::Nurbs(surface)));
    Ok(face_id)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use remus_math::tolerance::Tolerance;
    use remus_math::vec::Point3;

    use super::*;
    use crate::Topology;

    const TOL: f64 = 1e-7;

    #[test]
    fn make_line_edge_basic() {
        let mut topo = Topology::new();
        let eid = make_line_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            TOL,
        )
        .unwrap();

        let edge = topo.edge(eid).unwrap();
        assert_ne!(edge.start(), edge.end());
    }

    #[test]
    fn make_line_edge_coincident_error() {
        let mut topo = Topology::new();
        let p = Point3::new(1.0, 2.0, 3.0);
        assert!(make_line_edge(&mut topo, p, p, TOL).is_err());
    }

    #[test]
    fn make_circle_edge_is_closed_with_circle_curve() {
        let mut topo = Topology::new();
        let eid = make_circle_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.5,
            TOL,
        )
        .unwrap();

        let edge = topo.edge(eid).unwrap();
        assert!(edge.is_closed(), "circle edge must be closed");
        assert_eq!(edge.curve().type_tag(), "circle");

        let seam = topo.vertex(edge.start()).unwrap().point();
        assert_eq!(edge.trim(), Some((0.0, std::f64::consts::TAU)));
        assert_eq!(edge.strict_domain().unwrap(), (0.0, std::f64::consts::TAU));
        assert!((edge.curve().evaluate_with_endpoints(0.0, seam, seam) - seam).length() < 1e-12);
    }

    #[test]
    fn make_circle_edge_zero_radius_error() {
        let mut topo = Topology::new();
        assert!(
            make_circle_edge(
                &mut topo,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                0.0,
                TOL,
            )
            .is_err()
        );
    }

    #[test]
    fn make_circle_edge_zero_normal_error() {
        let mut topo = Topology::new();
        assert!(
            make_circle_edge(
                &mut topo,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 0.0),
                1.0,
                TOL,
            )
            .is_err()
        );
    }

    #[test]
    fn make_ellipse_edge_is_closed_with_ellipse_curve() {
        let mut topo = Topology::new();
        let eid = make_ellipse_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            2.0,
            TOL,
        )
        .unwrap();

        let edge = topo.edge(eid).unwrap();
        assert!(edge.is_closed(), "ellipse edge must be closed");
        assert_eq!(edge.curve().type_tag(), "ellipse");

        let seam = topo.vertex(edge.start()).unwrap().point();
        assert_eq!(edge.trim(), Some((0.0, std::f64::consts::TAU)));
        assert_eq!(edge.strict_domain().unwrap(), (0.0, std::f64::consts::TAU));
        assert!((edge.curve().evaluate_with_endpoints(0.0, seam, seam) - seam).length() < 1e-12);
    }

    #[test]
    fn make_ellipse_edge_minor_exceeds_major_error() {
        let mut topo = Topology::new();
        assert!(
            make_ellipse_edge(
                &mut topo,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                1.0,
                2.0,
                TOL,
            )
            .is_err()
        );
    }

    #[test]
    fn make_circle_edge_with_ref_seam_at_supplied_x() {
        // ref_dir=[1,0,0] with normal=[0,0,1]: u_axis should align with +x,
        // putting the seam vertex (circle.evaluate(0.0) = center + r·u_axis)
        // at (r, 0, 0). The default frame produces u_axis=[0,1,0] so the
        // seam lands at (0, r, 0) — verifies the ref_dir takes effect.
        let mut topo = Topology::new();
        let eid = make_circle_edge_with_ref(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            Vec3::new(1.0, 0.0, 0.0),
            TOL,
        )
        .unwrap();

        let edge = topo.edge(eid).unwrap();
        let seam = topo.vertex(edge.start()).unwrap().point();
        assert!(
            (seam.x() - 3.0).abs() < 1e-12,
            "seam.x should be 3.0, got {}",
            seam.x()
        );
        assert!(
            seam.y().abs() < 1e-12,
            "seam.y should be 0, got {}",
            seam.y()
        );
        assert!(
            seam.z().abs() < 1e-12,
            "seam.z should be 0, got {}",
            seam.z()
        );

        // Sanity: default-frame variant puts the seam at +y instead.
        let mut topo2 = Topology::new();
        let eid2 = make_circle_edge(
            &mut topo2,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            TOL,
        )
        .unwrap();
        let seam2 = topo2
            .vertex(topo2.edge(eid2).unwrap().start())
            .unwrap()
            .point();
        assert!(
            (seam2.y() - 3.0).abs() < 1e-12,
            "default-frame seam.y should be 3.0, got {}",
            seam2.y()
        );
    }

    #[test]
    fn make_ellipse_edge_with_ref_major_axis_along_supplied_dir() {
        // ref_dir=[1,0,0] with normal=[0,0,1]: u_axis aligns with +x, so
        // the seam vertex (ellipse.evaluate(0.0) = center + semi_major·u_axis)
        // lands at (semi_major, 0, 0). This is what brepjs's `sketchEllipse`
        // assumes; the default frame puts the major axis along +y, which
        // breaks the volume of `sketchEllipse(5,2).extrude(10)` because
        // the adapter falls back to a NURBS approximation.
        let mut topo = Topology::new();
        let eid = make_ellipse_edge_with_ref(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
            TOL,
        )
        .unwrap();

        let edge = topo.edge(eid).unwrap();
        let seam = topo.vertex(edge.start()).unwrap().point();
        assert!(
            (seam.x() - 5.0).abs() < 1e-12,
            "seam.x should be semi_major (5.0), got {}",
            seam.x()
        );
        assert!(
            seam.y().abs() < 1e-12,
            "seam.y should be 0, got {}",
            seam.y()
        );

        // Sanity: default-frame variant puts the major-axis seam along +y.
        let mut topo2 = Topology::new();
        let eid2 = make_ellipse_edge(
            &mut topo2,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            2.0,
            TOL,
        )
        .unwrap();
        let seam2 = topo2
            .vertex(topo2.edge(eid2).unwrap().start())
            .unwrap()
            .point();
        assert!(
            (seam2.y() - 5.0).abs() < 1e-12,
            "default-frame seam.y should be 5.0, got {}",
            seam2.y()
        );
    }

    #[test]
    fn make_ellipse_arc_traces_quarter_arc() {
        // Quarter arc of an ellipse (semi_major 5 along +x, semi_minor 2 along
        // +y, normal +z) from angle 0 to π/2: start (5,0,0), end (0,2,0).
        let mut topo = Topology::new();
        let start = Point3::new(5.0, 0.0, 0.0);
        let end = Point3::new(0.0, 2.0, 0.0);
        let eid = make_ellipse_arc(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
            start,
            end,
            TOL,
        )
        .unwrap();

        let edge = topo.edge(eid).unwrap();
        assert_eq!(edge.curve().type_tag(), "ellipse");
        // Distinct endpoints ⇒ trimmed (not closed).
        assert_ne!(edge.start(), edge.end());

        // The trimmed domain is the CCW angular range [0, π/2]; its midpoint
        // angle π/4 maps to (5·cos45, 2·sin45, 0) ≈ (3.5355, 1.4142, 0).
        let (a0, a1) = edge.strict_domain().unwrap();
        assert!(a0.abs() < 1e-9, "a0 {a0}");
        assert!((a1 - std::f64::consts::FRAC_PI_2).abs() < 1e-9, "a1 {a1}");
        let mid = edge
            .curve()
            .evaluate_with_endpoints(a0.midpoint(a1), start, end);
        let s = std::f64::consts::FRAC_1_SQRT_2;
        assert!((mid.x() - 5.0 * s).abs() < 1e-9, "mid.x {}", mid.x());
        assert!((mid.y() - 2.0 * s).abs() < 1e-9, "mid.y {}", mid.y());
        assert!(mid.z().abs() < 1e-9, "mid.z {}", mid.z());
    }

    #[test]
    fn make_ellipse_arc_stores_wrapped_and_closed_authority() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let ellipse = Ellipse3D::new_with_ref(center, normal, 5.0, 2.0, ref_dir).unwrap();

        let mut topo = Topology::new();
        let start_t = 2.8;
        let end_t = 0.2;
        let wrapped = make_ellipse_arc(
            &mut topo,
            center,
            normal,
            5.0,
            2.0,
            ref_dir,
            ellipse.evaluate(start_t),
            ellipse.evaluate(end_t),
            TOL,
        )
        .unwrap();
        let edge = topo.edge(wrapped).unwrap();
        let range = edge.strict_domain().unwrap();
        assert!((range.0 - start_t).abs() < 1e-12);
        assert!((range.1 - (end_t + std::f64::consts::TAU)).abs() < 1e-12);
        assert!(
            (ellipse.evaluate(range.0) - topo.vertex(edge.start()).unwrap().point()).length()
                < 1e-12
        );
        assert!(
            (ellipse.evaluate(range.1) - topo.vertex(edge.end()).unwrap().point()).length() < 1e-12
        );
        assert!(range.1 > std::f64::consts::TAU);
        let expected_mid = ellipse.evaluate(start_t.midpoint(end_t + std::f64::consts::TAU));
        assert!((ellipse.evaluate(range.0.midpoint(range.1)) - expected_mid).length() < 1e-12);

        let seam_t = 2.8;
        let seam = ellipse.evaluate(seam_t);
        let closed = make_ellipse_arc(
            &mut topo, center, normal, 5.0, 2.0, ref_dir, seam, seam, TOL,
        )
        .unwrap();
        let edge = topo.edge(closed).unwrap();
        let range = edge.strict_domain().unwrap();
        assert!((range.0 - seam_t).abs() < 1e-12);
        assert!((range.1 - (seam_t + std::f64::consts::TAU)).abs() < 1e-12);
        assert!((ellipse.evaluate(range.0) - seam).length() < 1e-12);
        assert!((ellipse.evaluate(range.1) - seam).length() < 1e-12);
        let expected_mid = ellipse.evaluate(seam_t + std::f64::consts::PI);
        assert!((ellipse.evaluate(range.0.midpoint(range.1)) - expected_mid).length() < 1e-12);
    }

    #[test]
    fn make_ellipse_arc_rejects_translated_off_curve_and_invalid_tolerance_atomically() {
        let center = Point3::new(1e15, 1e15, 1e15);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let ellipse = Ellipse3D::new_with_ref(center, normal, 5.0, 2.0, ref_dir).unwrap();
        let end = ellipse.evaluate(std::f64::consts::FRAC_PI_2);

        for (start, tolerance) in [
            (ellipse.evaluate(0.0) + normal, TOL),
            (ellipse.evaluate(0.0) + normal * 10_000.0, TOL),
            (ellipse.evaluate(0.0), f64::NAN),
            (ellipse.evaluate(0.0), f64::INFINITY),
            (ellipse.evaluate(0.0), -TOL),
        ] {
            let mut topo = Topology::new();
            let result = make_ellipse_arc(
                &mut topo, center, normal, 5.0, 2.0, ref_dir, start, end, tolerance,
            );
            assert!(result.is_err());
            assert_eq!(topo.vertices().len(), 0);
            assert_eq!(topo.edges().len(), 0);
        }
    }

    #[test]
    fn periodic_builders_refuse_uncertified_large_scale_authority_atomically() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);

        let mut circle_topo = Topology::new();
        let circle =
            make_circle_edge_with_ref(&mut circle_topo, center, normal, 1e15, ref_dir, TOL);
        assert!(circle.is_err());
        assert_eq!(circle_topo.vertices().len(), 0);
        assert_eq!(circle_topo.edges().len(), 0);

        let mut ellipse_topo = Topology::new();
        let ellipse =
            make_ellipse_edge_with_ref(&mut ellipse_topo, center, normal, 1e15, 5e14, ref_dir, TOL);
        assert!(ellipse.is_err());
        assert_eq!(ellipse_topo.vertices().len(), 0);
        assert_eq!(ellipse_topo.edges().len(), 0);

        let ellipse = Ellipse3D::new_with_ref(center, normal, 1e15, 5e14, ref_dir).unwrap();
        let seam = ellipse.evaluate(2.8);
        let mut arc_topo = Topology::new();
        let arc = make_ellipse_arc(
            &mut arc_topo,
            center,
            normal,
            1e15,
            5e14,
            ref_dir,
            seam,
            seam,
            TOL,
        );
        assert!(arc.is_err());
        assert_eq!(arc_topo.vertices().len(), 0);
        assert_eq!(arc_topo.edges().len(), 0);
    }

    #[test]
    fn periodic_builders_preserve_the_tolerance_that_certified_authority() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let tolerance = 1e-5;

        let mut topo = Topology::new();
        let circle =
            make_circle_edge_with_ref(&mut topo, center, normal, 1e10, ref_dir, tolerance).unwrap();
        let circle = topo.edge(circle).unwrap();
        assert_eq!(circle.tolerance(), Some(tolerance));
        assert_eq!(
            circle.strict_domain().unwrap(),
            (0.0, std::f64::consts::TAU)
        );

        let ellipse =
            make_ellipse_edge_with_ref(&mut topo, center, normal, 1e10, 5e9, ref_dir, tolerance)
                .unwrap();
        let ellipse = topo.edge(ellipse).unwrap();
        assert_eq!(ellipse.tolerance(), Some(tolerance));
        assert_eq!(
            ellipse.strict_domain().unwrap(),
            (0.0, std::f64::consts::TAU)
        );

        let geometry = Ellipse3D::new_with_ref(center, normal, 1e10, 5e9, ref_dir).unwrap();
        let seam = geometry.evaluate(2.8);
        let arc = make_ellipse_arc(
            &mut topo, center, normal, 1e10, 5e9, ref_dir, seam, seam, tolerance,
        )
        .unwrap();
        let arc = topo.edge(arc).unwrap();
        assert_eq!(arc.tolerance(), Some(tolerance));
        let range = arc.strict_domain().unwrap();
        assert_eq!(range, arc.trim().unwrap());
        assert!((range.0 - 2.8).abs() < 1e-12);
        assert!((range.1 - range.0 - std::f64::consts::TAU).abs() < 1e-12);
    }

    #[test]
    fn make_ellipse_arc_accepts_translated_endpoints_only_when_exactly_proven() {
        let center = Point3::new(1e15, -1e15, 1e15);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let ellipse = Ellipse3D::new_with_ref(center, normal, 5.0, 2.0, ref_dir).unwrap();
        let start = ellipse.evaluate(0.7);
        let end = ellipse.evaluate(1.2);
        let mut topo = Topology::new();
        let edge_id = make_ellipse_arc(
            &mut topo, center, normal, 5.0, 2.0, ref_dir, start, end, TOL,
        )
        .unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let (t0, t1) = edge.strict_domain().unwrap();
        assert!((edge.curve().evaluate_with_endpoints(t0, start, end) - start).length() <= TOL);
        assert!((edge.curve().evaluate_with_endpoints(t1, start, end) - end).length() <= TOL);
    }

    #[test]
    fn make_ellipse_arc_preserves_large_radius_tiny_angle() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let radius = 1e15;
        let ellipse = Ellipse3D::new_with_ref(center, normal, radius, radius, ref_dir).unwrap();
        let start_t = 0.0;
        let end_t = 1e-13;
        let start = ellipse.evaluate(start_t);
        let end = ellipse.evaluate(end_t);
        assert!((end - start).length() > 99.0);

        let mut topo = Topology::new();
        let edge_id = make_ellipse_arc(
            &mut topo, center, normal, radius, radius, ref_dir, start, end, TOL,
        )
        .unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let (t0, t1) = edge.strict_domain().unwrap();
        assert!(t1 > t0);
        assert!((t1 - t0 - end_t).abs() < 1e-15);
        let expected_mid = ellipse.evaluate(start_t.midpoint(end_t));
        let actual_mid = edge
            .curve()
            .evaluate_with_endpoints(t0.midpoint(t1), start, end);
        assert!((actual_mid - expected_mid).length() < 1.0);
    }

    #[test]
    fn make_ellipse_arc_refuses_distinct_endpoints_inside_closure_tolerance() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let ellipse = Ellipse3D::new_with_ref(center, normal, 1.0, 1.0, ref_dir).unwrap();
        let mut topo = Topology::new();
        let result = make_ellipse_arc(
            &mut topo,
            center,
            normal,
            1.0,
            1.0,
            ref_dir,
            ellipse.evaluate(0.0),
            ellipse.evaluate(5e-8),
            TOL,
        );
        assert!(result.is_err());
        assert_eq!(topo.vertices().len(), 0);
        assert_eq!(topo.edges().len(), 0);
    }

    #[test]
    fn make_ellipse_arc_zero_tolerance_closed_edge_is_anchored() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let ellipse = Ellipse3D::new_with_ref(center, normal, 5.0, 2.0, ref_dir).unwrap();
        let seam_t = 0.7;
        let seam = ellipse.evaluate(seam_t);
        let mut topo = Topology::new();
        let edge_id = make_ellipse_arc(
            &mut topo, center, normal, 5.0, 2.0, ref_dir, seam, seam, 0.0,
        )
        .unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let range = edge.strict_domain().unwrap();
        assert!((range.0 - seam_t).abs() < 1e-12);
        assert!((range.1 - (seam_t + std::f64::consts::TAU)).abs() < 1e-12);
        assert_eq!(edge.start(), edge.end());
    }

    #[test]
    fn nurbs_builders_store_only_proven_domains() {
        use remus_math::diagnostic::ToDiagnostic;
        use remus_math::traits::ParametricCurve;

        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, -0.5, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ];
        let curve = remus_math::nurbs::fitting::interpolate(&points, 3).unwrap();
        let (d0, d1) = ParametricCurve::domain(&curve);
        let p0 = curve.evaluate(d0);
        let p1 = curve.evaluate(d1);

        let mut topo = Topology::new();
        let natural = make_nurbs_edge(&mut topo, p0, p1, curve.clone(), TOL);
        assert_eq!(
            topo.edge(natural).unwrap().strict_domain().unwrap(),
            (d0, d1)
        );

        let reversed = make_nurbs_edge(&mut topo, p1, p0, curve.clone(), TOL);
        assert_eq!(
            topo.edge(reversed).unwrap().strict_domain().unwrap(),
            (d1, d0)
        );
        let reversed_large_tolerance = make_nurbs_edge(&mut topo, p1, p0, curve.clone(), 1e9);
        let edge = topo.edge(reversed_large_tolerance).unwrap();
        assert_eq!(edge.strict_domain().unwrap(), (d1, d0));
        assert!((curve.evaluate(d1) - topo.vertex(edge.start()).unwrap().point()).length() < 1e-12);
        assert!((curve.evaluate(d0) - topo.vertex(edge.end()).unwrap().point()).length() < 1e-12);

        let ta = d0 + 0.25 * (d1 - d0);
        let tb = d0 + 0.75 * (d1 - d0);
        let interior = make_nurbs_edge(
            &mut topo,
            curve.evaluate(ta),
            curve.evaluate(tb),
            curve.clone(),
            TOL,
        );
        let interior_range = topo.edge(interior).unwrap().strict_domain().unwrap();
        assert!((interior_range.0 - ta).abs() < 1e-8);
        assert!((interior_range.1 - tb).abs() < 1e-8);
        let reverse_interior = make_nurbs_edge(
            &mut topo,
            curve.evaluate(tb),
            curve.evaluate(ta),
            curve.clone(),
            TOL,
        );
        let reverse_range = topo
            .edge(reverse_interior)
            .unwrap()
            .strict_domain()
            .unwrap();
        assert!((reverse_range.0 - tb).abs() < 1e-8);
        assert!((reverse_range.1 - ta).abs() < 1e-8);

        let unproven = make_nurbs_edge(
            &mut topo,
            Point3::new(ta, 100.0, 0.0),
            Point3::new(tb, 100.0, 0.0),
            curve.clone(),
            TOL,
        );
        let error = topo.edge(unproven).unwrap().strict_domain().unwrap_err();
        assert_eq!(error.diagnostic().code(), "edge_domain_missing");

        let closed = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            ],
            vec![1.0; 4],
        )
        .unwrap();
        let ambiguous = make_nurbs_edge(
            &mut topo,
            closed.evaluate(0.5),
            closed.evaluate(2.5),
            closed,
            TOL,
        );
        assert_eq!(
            topo.edge(ambiguous)
                .unwrap()
                .strict_domain()
                .unwrap_err()
                .diagnostic()
                .code(),
            "edge_domain_missing"
        );

        let from_curve = make_nurbs_edge_from_curve(&mut topo, &curve, TOL);
        let expected = ParametricCurve::domain(&curve);
        let edge = topo.edge(from_curve).unwrap();
        assert_eq!(edge.strict_domain().unwrap(), expected);
        assert!(
            (curve.evaluate(expected.0) - topo.vertex(edge.start()).unwrap().point()).length()
                < 1e-12
        );
        assert!(
            (curve.evaluate(expected.1) - topo.vertex(edge.end()).unwrap().point()).length()
                < 1e-12
        );

        let non_clamped = NurbsCurve::new(
            1,
            vec![0.0, 1.0, 2.0, 3.0, 4.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let non_clamped_domain = ParametricCurve::domain(&non_clamped);
        let from_non_clamped = make_nurbs_edge_from_curve(&mut topo, &non_clamped, TOL);
        let edge = topo.edge(from_non_clamped).unwrap();
        assert_eq!(edge.strict_domain().unwrap(), non_clamped_domain);
        assert!(
            (non_clamped.evaluate(non_clamped_domain.0)
                - topo.vertex(edge.start()).unwrap().point())
            .length()
                < 1e-12
        );
        assert!(
            (non_clamped.evaluate(non_clamped_domain.1) - topo.vertex(edge.end()).unwrap().point())
                .length()
                < 1e-12
        );
    }

    #[test]
    fn make_ellipse_arc_rejects_off_ellipse_endpoint() {
        let mut topo = Topology::new();
        let result = make_ellipse_arc(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(0.0, 3.0, 0.0),
            TOL,
        );
        assert!(result.is_err());
        assert_eq!(topo.edges().len(), 0);
    }

    #[test]
    fn make_ellipse_arc_rejects_off_ellipse_endpoints() {
        for (start, end) in [
            (Point3::new(100.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)),
            (Point3::new(5.0, 0.0, 1.0), Point3::new(0.0, 2.0, 0.0)),
        ] {
            let mut topo = Topology::new();
            let result = make_ellipse_arc(
                &mut topo,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                5.0,
                2.0,
                Vec3::new(1.0, 0.0, 0.0),
                start,
                end,
                TOL,
            );

            assert!(result.is_err(), "off-ellipse endpoint must be rejected");
        }
    }

    #[test]
    fn make_polygon_wire_square() {
        let mut topo = Topology::new();
        let wid = make_polygon_wire(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            TOL,
        )
        .unwrap();

        let wire = topo.wire(wid).unwrap();
        assert_eq!(wire.edges().len(), 4);
    }

    #[test]
    fn make_polygon_wire_too_few_points() {
        let mut topo = Topology::new();
        assert!(
            make_polygon_wire(
                &mut topo,
                &[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                TOL,
            )
            .is_err()
        );
    }

    #[test]
    fn make_regular_polygon_wire_hexagon() {
        let mut topo = Topology::new();
        let wid = make_regular_polygon_wire(&mut topo, 1.0, 6, TOL).unwrap();
        let wire = topo.wire(wid).unwrap();
        assert_eq!(wire.edges().len(), 6);
    }

    #[test]
    fn make_face_from_wire_rejects_collinear_and_coincident_points() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        for direction in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(100_000_001.0, 100_000_003.0, 100_000_007.0),
        ] {
            let mut topo = Topology::new();
            let points = [origin, origin + direction, origin + direction * 2.0];
            let wire = make_polygon_wire(&mut topo, &points, TOL).unwrap();
            assert!(make_face_from_wire(&mut topo, wire).is_err(), "{points:?}");
            assert_eq!(topo.faces().iter().count(), 0);
        }
    }

    #[test]
    fn make_face_from_wire_rejects_points_collinear_within_tolerance() {
        for points in [
            // Collinear in decimal; 2.1 != 3 * 0.7 in binary.
            [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.1, 0.7, 0.0),
                Point3::new(0.3, 2.1, 0.0),
            ],
            // A triangle 1e-12 thick against a 1e-7 tolerance.
            [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1e-12, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
        ] {
            let mut topo = Topology::new();
            let wire = make_polygon_wire(&mut topo, &points, TOL).unwrap();
            assert!(make_face_from_wire(&mut topo, wire).is_err(), "{points:?}");
            assert_eq!(topo.faces().iter().count(), 0);
        }
        // Just past the tolerance it is a face again.
        let mut topo = Topology::new();
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0 * TOL, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];
        let wire = make_polygon_wire(&mut topo, &points, TOL).unwrap();
        assert!(make_face_from_wire(&mut topo, wire).is_ok());
    }

    #[test]
    fn make_face_from_wire_does_not_invent_a_plane_from_rounded_line_midpoints() {
        let mut topo = Topology::new();
        let x = 2_f64.powi(53);
        let points = [
            Point3::new(x, 0.0, 0.0),
            Point3::new(x + 2.0, 2.0, 0.0),
            Point3::new(x + 4.0, 4.0, 0.0),
        ];
        let wire = make_polygon_wire(&mut topo, &points, TOL).unwrap();
        assert!(make_face_from_wire(&mut topo, wire).is_err());
        assert_eq!(topo.faces().iter().count(), 0);
    }

    #[test]
    fn make_face_from_wire_square() {
        let mut topo = Topology::new();
        let wid = make_polygon_wire(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            TOL,
        )
        .unwrap();

        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        let face = topo.face(fid).unwrap();
        let FaceSurface::Plane { normal, .. } = face.surface() else {
            panic!("square wire must produce a planar face");
        };
        let tol = Tolerance::new();
        // CCW square in the XY plane: right-hand rule normal must point +Z.
        // A sign-agnostic plane fit would (incorrectly) allow -Z here, which
        // flips extruded caps and collapses solid volume.
        assert!(
            tol.approx_eq(normal.z(), 1.0),
            "CCW square normal must be +Z"
        );
    }

    #[test]
    fn make_face_from_wire_cw_square_normal_is_minus_z() {
        let mut topo = Topology::new();
        // CW winding (reverse of the CCW square): normal must point -Z.
        let wid = make_polygon_wire(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            TOL,
        )
        .unwrap();
        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        let FaceSurface::Plane { normal, .. } = topo.face(fid).unwrap().surface() else {
            panic!("square wire must produce a planar face");
        };
        let tol = Tolerance::new();
        assert!(
            tol.approx_eq(normal.z(), -1.0),
            "CW square normal must be -Z"
        );
    }

    #[test]
    fn make_rectangle_face_basic() {
        let mut topo = Topology::new();
        let fid = make_rectangle_face(&mut topo, 2.0, 3.0, TOL).unwrap();
        let face = topo.face(fid).unwrap();
        assert!(matches!(face.surface(), FaceSurface::Plane { .. }));
    }

    #[test]
    fn make_rectangle_face_zero_error() {
        let mut topo = Topology::new();
        assert!(make_rectangle_face(&mut topo, 0.0, 1.0, TOL).is_err());
    }

    #[test]
    fn make_circle_face_basic() {
        let mut topo = Topology::new();
        let fid = make_circle_face(&mut topo, 1.0, 16, TOL).unwrap();
        let face = topo.face(fid).unwrap();
        assert!(matches!(face.surface(), FaceSurface::Plane { .. }));
    }

    #[test]
    fn make_circle_face_zero_radius_error() {
        let mut topo = Topology::new();
        assert!(make_circle_face(&mut topo, 0.0, 16, TOL).is_err());
    }

    fn polygon_wire_3d(topo: &mut Topology, pts: &[Point3]) -> WireId {
        make_polygon_wire(topo, pts, TOL).unwrap()
    }

    #[test]
    fn make_planar_face_from_wire_rejects_noncoplanar_wire() {
        let mut topo = Topology::new();
        let wid = polygon_wire_3d(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(5.0, 5.0, 5.0),
            ],
        );

        let res = make_planar_face_from_wire(&mut topo, wid);
        assert!(matches!(res, Err(crate::TopologyError::NotPlanar)));
    }

    #[test]
    fn make_face_from_wire_noncoplanar_is_not_plane_surface() {
        let mut topo = Topology::new();
        let wid = polygon_wire_3d(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(5.0, 5.0, 5.0),
            ],
        );

        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        let face = topo.face(fid).unwrap();
        assert!(
            !matches!(face.surface(), FaceSurface::Plane { .. }),
            "non-coplanar wire must not produce a planar surface"
        );
    }

    #[test]
    fn make_planar_face_from_wire_accepts_square() {
        let mut topo = Topology::new();
        let wid = polygon_wire_3d(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(0.0, 10.0, 0.0),
            ],
        );

        let fid = make_planar_face_from_wire(&mut topo, wid).unwrap();
        let face = topo.face(fid).unwrap();
        assert!(
            matches!(face.surface(), FaceSurface::Plane { .. }),
            "square wire must classify as plane"
        );
        if let FaceSurface::Plane { normal, .. } = face.surface() {
            let tol = Tolerance::new();
            assert!(tol.approx_eq(normal.z().abs(), 1.0), "normal should be ±Z");
        }
    }

    #[test]
    fn make_planar_face_from_wire_accepts_single_circle() {
        let mut topo = Topology::new();
        let eid = make_circle_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            TOL,
        )
        .unwrap();
        let wire = Wire::new(vec![OrientedEdge::new(eid, true)], true).unwrap();
        let wid = topo.add_wire(wire);

        let fid = make_planar_face_from_wire(&mut topo, wid).unwrap();
        let face = topo.face(fid).unwrap();
        assert!(
            matches!(face.surface(), FaceSurface::Plane { .. }),
            "single circle loop must classify as plane"
        );
    }

    #[test]
    fn make_planar_face_from_wire_near_miss_boundary() {
        let eps = 1e-6;
        let within = eps * 0.4;
        let beyond = eps * 4.0;

        let build = |z: f64| {
            let mut topo = Topology::new();
            let wid = make_polygon_wire(
                &mut topo,
                &[
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(10.0, 0.0, 0.0),
                    Point3::new(10.0, 10.0, 0.0),
                    Point3::new(0.0, 10.0, z),
                ],
                eps,
            )
            .unwrap();
            make_planar_face_from_wire(&mut topo, wid)
        };

        assert!(
            build(within).is_ok(),
            "within-tolerance wire must be accepted"
        );
        assert!(
            matches!(build(beyond), Err(crate::TopologyError::NotPlanar)),
            "beyond-tolerance wire must be rejected"
        );
    }

    // ---------------------------------------------------------------
    // Structural builder contracts (mutation-coverage regression tests).
    // ---------------------------------------------------------------

    fn assert_point_eq(actual: Point3, expected: Point3, what: &str) {
        assert!(
            (actual - expected).length() < 1e-9,
            "{what}: expected {expected:?}, got {actual:?}"
        );
    }

    /// Start/end vertex positions of every oriented edge of a wire, in
    /// traversal order.
    fn wire_links(topo: &Topology, wid: WireId) -> Vec<(Point3, Point3)> {
        let wire = topo.wire(wid).unwrap();
        wire.edges()
            .iter()
            .map(|oe| {
                let edge = topo.edge(oe.edge()).unwrap();
                let start = topo.vertex(oe.oriented_start(edge)).unwrap().point();
                let end = topo.vertex(oe.oriented_end(edge)).unwrap().point();
                (start, end)
            })
            .collect()
    }

    /// The coincidence guard is exactly the squared base linear tolerance:
    /// a separation at the tolerance is a real edge, anything wider is never
    /// mistaken for a degenerate one.
    #[test]
    fn make_line_edge_guard_is_the_squared_linear_tolerance() {
        let linear = Tolerance::new().linear;
        let origin = Point3::new(0.0, 0.0, 0.0);
        let mut topo = Topology::new();

        assert!(
            make_line_edge(&mut topo, origin, Point3::new(linear, 0.0, 0.0), TOL).is_ok(),
            "a separation exactly at the linear tolerance is not coincident"
        );
        assert!(
            make_line_edge(&mut topo, origin, Point3::new(1e-4, 0.0, 0.0), TOL).is_ok(),
            "a 1e-4 separation is far above the coincidence guard"
        );
        assert!(
            make_line_edge(&mut topo, origin, Point3::new(1e-9, 0.0, 0.0), TOL).is_err(),
            "a 1e-9 separation is below the coincidence guard"
        );
    }

    /// Each polygon edge joins consecutive points and the last one closes
    /// back onto the first; three points are the documented minimum.
    #[test]
    fn make_polygon_wire_links_consecutive_points_and_closes_the_loop() {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 3.0, 0.0),
            Point3::new(-1.0, 3.0, 0.0),
        ];
        let mut topo = Topology::new();
        let wid = make_polygon_wire(&mut topo, &pts, TOL).unwrap();
        let links = wire_links(&topo, wid);
        assert_eq!(links.len(), pts.len());
        for (i, (start, end)) in links.iter().enumerate() {
            assert_point_eq(*start, pts[i], "polygon edge start");
            assert_point_eq(*end, pts[(i + 1) % pts.len()], "polygon edge end");
        }

        let mut topo = Topology::new();
        let triangle = make_polygon_wire(&mut topo, &pts[..3], TOL).unwrap();
        assert_eq!(
            topo.wire(triangle).unwrap().edges().len(),
            3,
            "three points are a legal polygon"
        );
    }

    /// A regular polygon's vertices sit on the circle of the requested
    /// radius at evenly spaced angles, starting on the +x axis.
    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn make_regular_polygon_wire_places_vertices_on_the_circle() {
        let radius = 2.0;
        for n in [3_usize, 5] {
            let mut topo = Topology::new();
            let wid = make_regular_polygon_wire(&mut topo, radius, n, TOL).unwrap();
            let links = wire_links(&topo, wid);
            assert_eq!(links.len(), n, "one edge per side");
            for (i, (start, _)) in links.iter().enumerate() {
                let angle = 2.0 * PI * (i as f64) / (n as f64);
                let expected = Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0);
                assert_point_eq(*start, expected, "regular polygon vertex");
            }
        }
    }

    /// The rectangle is centred on the origin with half-extents
    /// `width/2` and `height/2`, wound counter-clockwise.
    #[test]
    fn make_rectangle_face_corners_are_the_half_extents_in_ccw_order() {
        let mut topo = Topology::new();
        let fid = make_rectangle_face(&mut topo, 2.0, 6.0, TOL).unwrap();
        let wid = topo.face(fid).unwrap().outer_wire();
        let links = wire_links(&topo, wid);
        let expected = [
            Point3::new(-1.0, -3.0, 0.0),
            Point3::new(1.0, -3.0, 0.0),
            Point3::new(1.0, 3.0, 0.0),
            Point3::new(-1.0, 3.0, 0.0),
        ];
        assert_eq!(links.len(), 4);
        for (i, (start, end)) in links.iter().enumerate() {
            assert_point_eq(*start, expected[i], "rectangle corner");
            assert_point_eq(*end, expected[(i + 1) % 4], "rectangle corner");
        }
    }

    /// The domain wire of a NURBS face visits the four surface corners in
    /// order and closes the loop.
    #[test]
    fn make_nurbs_face_wire_visits_the_domain_corners_in_order() {
        let grid = vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 4.0, 1.0)],
            vec![Point3::new(3.0, 0.0, -1.0), Point3::new(3.0, 4.0, 0.0)],
        ];
        let weights = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let surface = NurbsSurface::new(1, 1, knots.clone(), knots, grid, weights).unwrap();
        let (u_min, u_max) = surface.domain_u();
        let (v_min, v_max) = surface.domain_v();
        let corners = [
            surface.evaluate(u_min, v_min),
            surface.evaluate(u_max, v_min),
            surface.evaluate(u_max, v_max),
            surface.evaluate(u_min, v_max),
        ];

        let mut topo = Topology::new();
        let fid = make_nurbs_face(&mut topo, surface, TOL).unwrap();
        let wid = topo.face(fid).unwrap().outer_wire();
        let links = wire_links(&topo, wid);
        assert_eq!(links.len(), 4);
        for (i, (start, end)) in links.iter().enumerate() {
            assert_point_eq(*start, corners[i], "nurbs face corner");
            assert_point_eq(*end, corners[(i + 1) % 4], "nurbs face corner");
        }
    }

    /// The fitted plane carries the wire's own signed offset: every sample
    /// satisfies `normal · p == d`, for both windings and away from the
    /// origin.
    #[test]
    fn plane_face_records_the_signed_offset_of_the_wire() {
        let z = 5.0;
        let ccw = [
            Point3::new(0.0, 0.0, z),
            Point3::new(4.0, 0.0, z),
            Point3::new(4.0, 4.0, z),
            Point3::new(0.0, 4.0, z),
        ];
        let origin = Point3::new(0.0, 0.0, 0.0);

        let mut topo = Topology::new();
        let wid = make_polygon_wire(&mut topo, &ccw, TOL).unwrap();
        let (normal, d) = wire_plane(&topo, wid).unwrap();
        assert!((normal.z() - 1.0).abs() < 1e-12, "CCW square normal is +Z");
        assert!((d - z).abs() < 1e-12, "plane offset is the wire's height");
        for p in ccw {
            assert!(
                (normal.dot(p - origin) - d).abs() < 1e-12,
                "wire point must satisfy normal . p == d"
            );
        }

        let cw: Vec<Point3> = ccw.iter().rev().copied().collect();
        let mut topo = Topology::new();
        let wid = make_polygon_wire(&mut topo, &cw, TOL).unwrap();
        let (normal, d) = wire_plane(&topo, wid).unwrap();
        assert!((normal.z() + 1.0).abs() < 1e-12, "CW square normal is -Z");
        assert!((d + z).abs() < 1e-12, "offset flips with the normal");
        for p in cw {
            assert!(
                (normal.dot(p - origin) - d).abs() < 1e-12,
                "wire point must satisfy normal . p == d"
            );
        }
    }

    /// A triangle's plane normal follows the right-hand rule of its own
    /// winding, in every coordinate plane and whichever way the raw scatter
    /// fit happened to point.
    #[test]
    fn triangle_plane_normal_follows_the_winding_in_every_axis_plane() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cases: [[Point3; 3]; 5] = [
            // z = 5: fit points +Z, winding is CW, so the result is -Z.
            [
                Point3::new(0.0, 0.0, 5.0),
                Point3::new(1.0, 1.0, 5.0),
                Point3::new(5.0, 0.0, 5.0),
            ],
            // x = 3, flip required.
            [
                Point3::new(3.0, 0.0, 0.0),
                Point3::new(3.0, 1.0, 1.0),
                Point3::new(3.0, 5.0, 0.0),
            ],
            // x = 3, no flip required.
            [
                Point3::new(3.0, 1.0, 1.0),
                Point3::new(3.0, 2.0, 1.0),
                Point3::new(3.0, 1.0, 2.0),
            ],
            // y = 3, flip required.
            [
                Point3::new(0.0, 3.0, 0.0),
                Point3::new(1.0, 3.0, 1.0),
                Point3::new(0.0, 3.0, 5.0),
            ],
            // y = 3, no flip required.
            [
                Point3::new(1.0, 3.0, 1.0),
                Point3::new(1.0, 3.0, 2.0),
                Point3::new(2.0, 3.0, 1.0),
            ],
        ];

        for tri in cases {
            let expected = (tri[1] - tri[0])
                .cross(tri[2] - tri[0])
                .normalize()
                .unwrap();
            let mut topo = Topology::new();
            let wid = make_polygon_wire(&mut topo, &tri, TOL).unwrap();
            let (normal, d) = wire_plane(&topo, wid).unwrap();
            assert!(
                (normal - expected).length() < 1e-9,
                "triangle {tri:?}: normal {normal:?} must match the winding normal {expected:?}"
            );
            for p in tri {
                assert!(
                    (normal.dot(p - origin) - d).abs() < 1e-9,
                    "triangle {tri:?}: vertex must lie on the reported plane"
                );
            }
        }
    }

    /// A sample sitting exactly at the effective tolerance is still on the
    /// plane: the planarity test rejects strictly beyond it.
    #[test]
    fn planarity_accepts_a_sample_exactly_at_the_effective_tolerance() {
        let eps = 1e-6;
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        let mut topo = Topology::new();
        let va = topo.add_vertex(Vertex::new(circle.evaluate(0.0), eps));
        let vb = topo.add_vertex(Vertex::new(circle.evaluate(1.0), eps));
        // Exactly `eps` off the circle's own plane.
        let vc = topo.add_vertex(Vertex::new(Point3::new(2.0, 2.0, eps), eps));
        let arc = topo.add_edge(Edge::new(va, vb, EdgeCurve::Circle(circle)));
        let to_c = topo.add_edge(Edge::new(vb, vc, EdgeCurve::Line));
        let back = topo.add_edge(Edge::new(vc, va, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(arc, true),
                OrientedEdge::new(to_c, true),
                OrientedEdge::new(back, true),
            ],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);

        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        assert!(
            matches!(topo.face(fid).unwrap().surface(), FaceSurface::Plane { .. }),
            "a sample exactly at the tolerance is still coplanar"
        );
    }

    /// A needle-thin loop is still planar: the collinearity rejection scales
    /// with both edge vectors of the fitted triple, not with one of them or
    /// with a widened angular tolerance.
    #[test]
    fn needle_thin_wire_still_fits_a_plane() {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 5e-11, 0.0),
            Point3::new(1e-4, 1e-10, 0.0),
        ];
        let mut topo = Topology::new();
        let wid = make_polygon_wire(&mut topo, &pts, TOL).unwrap();
        let (normal, d) = wire_plane(&topo, wid).unwrap();
        assert!(
            (normal.z().abs() - 1.0).abs() < 1e-9,
            "needle loop lies in the XY plane"
        );
        assert!(d.abs() < 1e-9);
    }

    /// Builds a one-edge closed wire carrying `curve`.
    fn closed_nurbs_edge_wire(topo: &mut Topology, curve: NurbsCurve) -> WireId {
        let v = topo.add_vertex(Vertex::new(curve.evaluate(0.0), TOL));
        let eid = topo.add_edge(Edge::new(v, v, EdgeCurve::NurbsCurve(curve)));
        let wire = Wire::new(vec![OrientedEdge::new(eid, true)], true).unwrap();
        topo.add_wire(wire)
    }

    /// Three noncollinear control points suffice to fit a plane.
    #[test]
    fn three_nurbs_control_points_need_a_nondegenerate_plane() {
        let planar = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let mut topo = Topology::new();
        let wid = closed_nurbs_edge_wire(&mut topo, planar);
        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        assert!(
            matches!(topo.face(fid).unwrap().surface(), FaceSurface::Plane { .. }),
            "three non-collinear control points fit a plane"
        );

        let collinear = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let mut topo = Topology::new();
        let wid = closed_nurbs_edge_wire(&mut topo, collinear);
        assert!(matches!(
            make_face_from_wire(&mut topo, wid),
            Err(crate::TopologyError::NonManifold { .. })
        ));
        assert_eq!(topo.faces().iter().count(), 0);
    }

    /// The non-planar fallback patch is spanned by points that actually lie
    /// on the wire — never by an extrapolation past an edge end.
    #[test]
    fn fallback_patch_corners_stay_inside_the_wire_bounds() {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(5.0, 5.0, 5.0),
        ];
        let mut topo = Topology::new();
        let wid = make_polygon_wire(&mut topo, &pts, TOL).unwrap();
        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        let FaceSurface::Nurbs(surface) = topo.face(fid).unwrap().surface() else {
            panic!("non-coplanar wire must fall back to a non-planar patch");
        };

        let lo = Point3::new(0.0, 0.0, 0.0);
        let hi = Point3::new(10.0, 10.0, 5.0);
        for row in surface.control_points() {
            for p in row {
                for axis in 0..3 {
                    assert!(
                        p.0[axis] >= lo.0[axis] - 1e-9 && p.0[axis] <= hi.0[axis] + 1e-9,
                        "patch corner {p:?} lies outside the wire's bounds"
                    );
                }
            }
        }
    }

    /// Distinct endpoints that project to the same ellipse parameter carry
    /// no angular span, and the builder refuses them rather than storing a
    /// zero-length range.
    #[test]
    fn make_ellipse_arc_refuses_endpoints_without_an_angular_span() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let ref_dir = Vec3::new(1.0, 0.0, 0.0);
        let offset = f64::from(2.0_f32).powi(-24);
        let mut topo = Topology::new();
        let result = make_ellipse_arc(
            &mut topo,
            center,
            normal,
            5.0,
            2.0,
            ref_dir,
            Point3::new(5.0, 0.0, offset),
            Point3::new(5.0, 0.0, -offset),
            1e-7,
        );
        assert!(result.is_err(), "a zero angular span is not an arc");
        assert_eq!(topo.vertices().len(), 0);
        assert_eq!(topo.edges().len(), 0);
    }

    /// Builds `arc` (a circular sub-arc from `a` to `b`, spanning `trim` when
    /// given) closed by its chord.
    fn arc_and_chord_wire(
        topo: &mut Topology,
        circle: &Circle3D,
        a: Point3,
        b: Point3,
        trim: Option<(f64, f64)>,
    ) -> WireId {
        let va = topo.add_vertex(Vertex::new(a, TOL));
        let vb = topo.add_vertex(Vertex::new(b, TOL));
        let mut arc = Edge::new(va, vb, EdgeCurve::Circle(circle.clone()));
        arc.set_trim(trim);
        let arc = topo.add_edge(arc);
        let chord = topo.add_edge(Edge::new(vb, va, EdgeCurve::Line));
        let wire = Wire::new(
            vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
            true,
        )
        .unwrap();
        topo.add_wire(wire)
    }

    /// A circular sub-arc is sampled along the parameter span it traces, in
    /// its own traversal direction, so the face normal follows the boundary's
    /// winding. A trimmed arc traces its trim, either way round; an untrimmed
    /// one traces the counter-clockwise span from start to end, as
    /// `EdgeCurve::reconstruct_domain_from_endpoints` (and so every other
    /// consumer of the edge) reads it.
    #[test]
    fn conic_sub_arc_is_sampled_along_the_traversed_arc() {
        type Case = (Point3, Point3, Option<(f64, f64)>, f64);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let pos = Point3::new(1.0, 0.0, 0.0);
        let neg = Point3::new(-1.0, 0.0, 0.0);

        let tau = std::f64::consts::TAU;
        let pi = std::f64::consts::PI;
        let cases: [Case; 7] = [
            // clockwise minor arc
            (
                circle.evaluate(1.0),
                circle.evaluate(0.0),
                Some((1.0, 0.0)),
                -1.0,
            ),
            // clockwise through the +/-pi seam
            (
                circle.evaluate(-2.0),
                circle.evaluate(2.0),
                Some((-2.0, 2.0 - tau)),
                -1.0,
            ),
            // counter-clockwise through the seam
            (
                circle.evaluate(2.0),
                circle.evaluate(-2.0),
                Some((2.0, tau - 2.0)),
                1.0,
            ),
            // exact half turns, both directions
            (pos, neg, Some((0.0, pi)), 1.0),
            (neg, pos, Some((pi, 0.0)), -1.0),
            // untrimmed: the counter-clockwise span, the major arc here
            (circle.evaluate(1.0), circle.evaluate(0.0), None, 1.0),
            (neg, pos, None, 1.0),
        ];

        for (a, b, trim, expected_z) in cases {
            let mut topo = Topology::new();
            let wid = arc_and_chord_wire(&mut topo, &circle, a, b, trim);
            let fid = make_face_from_wire(&mut topo, wid).unwrap();
            let FaceSurface::Plane { normal, .. } = topo.face(fid).unwrap().surface() else {
                panic!("an arc and its chord are coplanar");
            };
            assert!(
                (normal.z() - expected_z).abs() < 1e-9,
                "arc {a:?} -> {b:?} over {trim:?}: normal z {} must be {expected_z}",
                normal.z()
            );
        }
    }

    /// A degree-1 polyline NURBS through `points` over `[t0, t1]`.
    fn polyline_curve(points: &[Point3], t0: f64, t1: f64) -> NurbsCurve {
        let inner = points.len() - 2;
        let mut knots = vec![t0, t0];
        for i in 0..inner {
            #[allow(clippy::cast_precision_loss)]
            let frac = (i + 1) as f64 / (inner + 1) as f64;
            knots.push(t0 + (t1 - t0) * frac);
        }
        knots.push(t1);
        knots.push(t1);
        NurbsCurve::new(1, knots, points.to_vec(), vec![1.0; points.len()]).unwrap()
    }

    /// An unusable tolerance grants no authority at all: the edge keeps no
    /// parameter range even when its endpoints sit exactly on the curve.
    #[test]
    fn make_nurbs_edge_refuses_authority_for_an_unusable_tolerance() {
        let curve = polyline_curve(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            0.0,
            2.0,
        );
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(&curve);
        let start = curve.evaluate(d0);
        let end = curve.evaluate(d1);

        for tolerance in [f64::NAN, -1.0] {
            let mut topo = Topology::new();
            let eid = make_nurbs_edge(&mut topo, start, end, curve.clone(), tolerance);
            assert!(
                topo.edge(eid).unwrap().strict_domain().is_err(),
                "tolerance {tolerance} must not certify a parameter range"
            );
        }
    }

    /// On a curve whose ends are closer together than the authority band the
    /// endpoint match is the only evidence available, and each of its
    /// outcomes selects its own range: forward, reversed, or none at all.
    #[test]
    fn make_nurbs_edge_endpoint_match_selects_the_stored_range() {
        let gap = 9e-8;
        let curve = polyline_curve(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.5, 1.0, 0.0),
                Point3::new(gap, 0.0, 0.0),
            ],
            0.0,
            2.0,
        );
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(&curve);
        let natural_start = curve.evaluate(d0);
        let natural_end = curve.evaluate(d1);

        // Only the forward match is inside the band.
        let mut topo = Topology::new();
        let forward_only = make_nurbs_edge(
            &mut topo,
            Point3::new(-gap, 0.0, 0.0),
            natural_end,
            curve.clone(),
            TOL,
        );
        assert_eq!(
            topo.edge(forward_only).unwrap().strict_domain().unwrap(),
            (d0, d1),
            "a forward-only endpoint match stores the forward range"
        );

        // Both match, reverse is the closer one.
        let mut topo = Topology::new();
        let reversed = make_nurbs_edge(&mut topo, natural_end, natural_start, curve.clone(), TOL);
        assert_eq!(
            topo.edge(reversed).unwrap().strict_domain().unwrap(),
            (d1, d0),
            "the closer reverse match stores the reversed range"
        );

        // Both match and tie: the forward range is the documented winner.
        let mut topo = Topology::new();
        let tied = make_nurbs_edge(
            &mut topo,
            Point3::new(gap / 2.0, 0.0, 0.0),
            Point3::new(gap / 2.0, 0.0, 0.0),
            curve,
            TOL,
        );
        assert_eq!(
            topo.edge(tied).unwrap().strict_domain().unwrap(),
            (d0, d1),
            "a tie on a nearly closed curve stores the forward range"
        );
    }

    /// The interior-span recovery is reserved for curves whose ends are
    /// strictly further apart than the authority band: a gap exactly at the
    /// band is still treated as closed, and stays trimless.
    #[test]
    fn make_nurbs_edge_interior_recovery_needs_a_gap_beyond_the_band() {
        let gap = f64::from(2.0_f32).powi(-24);
        let curve = polyline_curve(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(gap, 0.0, 0.0),
            ],
            0.0,
            3.0,
        );
        let mut topo = Topology::new();
        let eid = make_nurbs_edge(
            &mut topo,
            curve.evaluate(0.5),
            curve.evaluate(1.5),
            curve,
            gap,
        );
        assert!(
            topo.edge(eid).unwrap().strict_domain().is_err(),
            "a gap exactly at the authority band is not an open curve"
        );
    }

    /// A recovered interior span is proven by its own width and by both
    /// endpoints landing back on the curve — never by one endpoint alone,
    /// and never by the sum or ratio of its bounds.
    #[test]
    fn make_nurbs_edge_interior_span_is_proven_at_both_ends() {
        let curve = polyline_curve(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            -1.0,
            1.0,
        );

        // Symmetric interior span: its bounds sum to zero but still span the
        // curve.
        let mut topo = Topology::new();
        let symmetric = make_nurbs_edge(
            &mut topo,
            curve.evaluate(-0.5),
            curve.evaluate(0.5),
            curve.clone(),
            TOL,
        );
        let range = topo.edge(symmetric).unwrap().strict_domain().unwrap();
        assert!((range.0 + 0.5).abs() < 1e-6 && (range.1 - 0.5).abs() < 1e-6);

        // Reversed span ending on the interior knot at t = 0.
        let mut topo = Topology::new();
        let to_zero = make_nurbs_edge(
            &mut topo,
            curve.evaluate(0.5),
            curve.evaluate(0.0),
            curve.clone(),
            TOL,
        );
        let range = topo.edge(to_zero).unwrap().strict_domain().unwrap();
        assert!((range.0 - 0.5).abs() < 1e-6 && range.1.abs() < 1e-6);

        // Start off the curve, end exactly on its natural end: one proven
        // endpoint is not enough.
        let mut topo = Topology::new();
        let half_proven = make_nurbs_edge(
            &mut topo,
            Point3::new(0.5, 0.5, 0.01),
            Point3::new(2.0, 0.0, 0.0),
            curve,
            TOL,
        );
        assert!(
            topo.edge(half_proven).unwrap().strict_domain().is_err(),
            "one matching endpoint cannot certify a range"
        );
    }

    /// The minimum recovered span scales with the domain's *width*, not with
    /// the magnitude of its bounds.
    #[test]
    fn make_nurbs_edge_span_floor_scales_with_the_domain_width() {
        let base = 1e6;
        let curve = polyline_curve(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.5, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            base,
            base + 1.0,
        );
        let t0 = base + 0.4;
        let mut topo = Topology::new();
        let eid = make_nurbs_edge(
            &mut topo,
            curve.evaluate(t0),
            curve.evaluate(t0 + 1.8e-6),
            curve,
            TOL,
        );
        let range = topo.edge(eid).unwrap().strict_domain().unwrap();
        assert!(
            (range.1 - range.0) > 1e-7,
            "a span far above the floor must be stored"
        );
    }

    /// Builds a closed wire from a circular arc in the z = 0 plane and a
    /// parabola that meets it at both ends.
    ///
    /// The parabola is tilted so that its out-of-plane deviation is
    /// `bulge * (t - r0) * (t - r1)`: zero at the two shared endpoints,
    /// small between them, and growing without bound outside. The arc is
    /// the first conic in the wire, so the z = 0 plane is the candidate
    /// plane every sample is verified against. The loop runs
    /// counter-clockwise while the arc's own normal points at -Z, so the
    /// winding correction has to fire.
    fn arc_and_parabola_wire(topo: &mut Topology, r0: f64, r1: f64, bulge: f64) -> WireId {
        let parabola = remus_math::curves::Parabola3D::with_axes(
            Point3::new(0.0, 0.0, bulge * r0 * r1),
            Vec3::new(0.0, 1.0, 4.0 * bulge),
            Vec3::new(1.0, 0.0, -bulge * (r0 + r1)),
            1.0,
        )
        .unwrap();
        let p0 = parabola.evaluate(r0);
        let p1 = parabola.evaluate(r1);

        let chord = p1 - p0;
        let length = chord.length();
        let dir = chord.normalize().unwrap();
        let perp = Vec3::new(-dir.y(), dir.x(), 0.0);
        let mid = Point3::new(
            f64::midpoint(p0.x(), p1.x()),
            f64::midpoint(p0.y(), p1.y()),
            0.0,
        );
        let center = mid + perp * (0.5 * length);
        let circle = Circle3D::new_with_ref(
            center,
            Vec3::new(0.0, 0.0, -1.0),
            (p0 - center).length(),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        // The arc is the quarter turn on the far side of the centre from the
        // parabola; its trim says so; untrimmed, it would read as the
        // counter-clockwise three-quarter turn about its -Z normal.
        let t0 = circle.project(p0);
        let quarter = (circle.project(p1) - t0 + std::f64::consts::PI)
            .rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI;
        let v0 = topo.add_vertex(Vertex::new(p0, TOL));
        let v1 = topo.add_vertex(Vertex::new(p1, TOL));
        let mut arc = Edge::new(v0, v1, EdgeCurve::Circle(circle));
        arc.set_trim(Some((t0, t0 + quarter)));
        let arc = topo.add_edge(arc);
        let par = topo.add_edge(Edge::new(v1, v0, EdgeCurve::Parabola(parabola)));
        let wire = Wire::new(
            vec![OrientedEdge::new(arc, true), OrientedEdge::new(par, true)],
            true,
        )
        .unwrap();
        topo.add_wire(wire)
    }

    /// An open conic is sampled strictly between its own endpoints: a
    /// parabola that stays within tolerance of the arc's plane over its
    /// trimmed span keeps the face planar, and the winding correction still
    /// sees every sample.
    #[test]
    fn open_conic_is_sampled_between_its_endpoints() {
        // Symmetric span, and a short asymmetric one.
        for (r0, r1, bulge) in [(-1.0, 1.0, 1.05e-7), (1.0, 1.3, 2e-6)] {
            let mut topo = Topology::new();
            let wid = arc_and_parabola_wire(&mut topo, r0, r1, bulge);
            let fid = make_face_from_wire(&mut topo, wid).unwrap();
            let FaceSurface::Plane { normal, .. } = topo.face(fid).unwrap().surface() else {
                panic!("span [{r0}, {r1}] stays inside the plane tolerance");
            };
            assert!(
                (normal.z() - 1.0).abs() < 1e-6,
                "span [{r0}, {r1}]: CCW loop normal must be +Z, got {normal:?}"
            );
        }
    }

    /// The same construction with a bulge beyond tolerance is genuinely
    /// non-planar — the open conic's samples are what prove it, so they
    /// cannot be skipped.
    #[test]
    fn open_conic_samples_carry_the_non_planarity() {
        let mut topo = Topology::new();
        let wid = arc_and_parabola_wire(&mut topo, -1.0, 1.0, 2e-7);
        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        assert!(
            !matches!(topo.face(fid).unwrap().surface(), FaceSurface::Plane { .. }),
            "a parabola bulging past tolerance is not coplanar with the arc"
        );
    }

    /// A closed conic is sampled at its four quadrant points, which is what
    /// keeps a gently tilted full circle inside the plane tolerance of a
    /// companion arc — and what lets the winding correction see it at all.
    #[test]
    fn closed_conic_is_sampled_at_its_quadrant_points() {
        // Deviation of the tilted circle from z = 0 is
        // `k * cos(theta - pi/4)`, so the quadrant samples all sit at
        // `k / sqrt(2)`; a sample nearer `pi/4` would break tolerance.
        let k = 1.176e-7;
        let root_half = 0.5_f64.sqrt();
        let normal = Vec3::new(-k * root_half, -k * root_half, 1.0);
        let tilted = Circle3D::new_with_ref(
            Point3::new(5.0, 0.0, 0.0),
            normal,
            1.0,
            Vec3::new(1.0, 0.0, k * root_half),
        )
        .unwrap();

        let flat = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        let mut topo = Topology::new();
        let va = topo.add_vertex(Vertex::new(flat.evaluate(0.3), TOL));
        let vb = topo.add_vertex(Vertex::new(flat.evaluate(1.0), TOL));
        let seam = topo.add_vertex(Vertex::new(tilted.evaluate(0.0), TOL));
        let arc = topo.add_edge(Edge::new(va, vb, EdgeCurve::Circle(flat)));
        let full = topo.add_edge(Edge::new(seam, seam, EdgeCurve::Circle(tilted)));
        let wire = Wire::new(
            vec![OrientedEdge::new(arc, true), OrientedEdge::new(full, true)],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);

        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        let FaceSurface::Plane { normal, .. } = topo.face(fid).unwrap().surface() else {
            panic!("quadrant samples of the tilted circle stay within tolerance");
        };
        assert!(
            (normal.z() + 1.0).abs() < 1e-6,
            "the sampled loop winds clockwise, so the normal is -Z, got {normal:?}"
        );
    }

    /// A circle tilted by `slope` about the x-axis, centred on the x-axis at
    /// z = 0: its point at parameter `theta` sits `slope * sin(theta)` off
    /// the z = 0 plane.
    fn tilted_circle(slope: f64) -> Circle3D {
        Circle3D::new_with_ref(
            Point3::new(5.0, 0.0, 0.0),
            Vec3::new(0.0, -slope, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// A flat unit circle in the z = 0 plane, used as the leading conic so
    /// that z = 0 is the candidate plane every later sample is judged
    /// against.
    fn flat_circle() -> Circle3D {
        Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// Wire of a flat arc followed by `second`, an edge on the tilted circle.
    fn seam_fixture_wire(topo: &mut Topology, second: Edge) -> WireId {
        let flat = flat_circle();
        let va = topo.add_vertex(Vertex::new(flat.evaluate(0.3), TOL));
        let vb = topo.add_vertex(Vertex::new(flat.evaluate(1.0), TOL));
        let arc = topo.add_edge(Edge::new(va, vb, EdgeCurve::Circle(flat)));
        let other = topo.add_edge(second);
        let wire = Wire::new(
            vec![OrientedEdge::new(arc, true), OrientedEdge::new(other, true)],
            true,
        )
        .unwrap();
        topo.add_wire(wire)
    }

    /// An arc whose span crosses the +/-pi seam is sampled across the seam,
    /// not the long way round the circle: only the short arc hugs the
    /// companion plane closely enough to stay planar. Untrimmed, the
    /// clockwise pair reads as the counter-clockwise long way, which leaves
    /// the plane.
    #[test]
    fn conic_sub_arc_across_the_seam_samples_the_short_way() {
        let slope = 1.4286e-7;
        for (span, trimmed, planar) in [
            (0.6, true, true),
            (-0.6, true, true),
            (0.6, false, true),
            (-0.6, false, false),
        ] {
            let tilted = tilted_circle(slope);
            let t_a = if span > 0.0 { 3.04 } else { -3.04 };
            let a = tilted.evaluate(t_a);
            let b = tilted.evaluate(t_a + span);

            let mut topo = Topology::new();
            let va = topo.add_vertex(Vertex::new(a, TOL));
            let vb = topo.add_vertex(Vertex::new(b, TOL));
            let mut edge = Edge::new(va, vb, EdgeCurve::Circle(tilted));
            if trimmed {
                edge.set_trim(Some((t_a, t_a + span)));
            }
            let wid = seam_fixture_wire(&mut topo, edge);

            let fid = make_face_from_wire(&mut topo, wid).unwrap();
            assert_eq!(
                matches!(topo.face(fid).unwrap().surface(), FaceSurface::Plane { .. }),
                planar,
                "span {span}, trimmed {trimmed}"
            );
        }
    }

    /// A closed conic is sampled around its whole turn, so a tilt that only
    /// shows up away from the seam still makes the wire non-planar.
    #[test]
    fn closed_conic_samples_span_the_whole_turn() {
        let tilted = tilted_circle(2e-7);
        let mut topo = Topology::new();
        let seam = topo.add_vertex(Vertex::new(tilted.evaluate(0.0), TOL));
        let edge = Edge::new(seam, seam, EdgeCurve::Circle(tilted));
        let wid = seam_fixture_wire(&mut topo, edge);

        let fid = make_face_from_wire(&mut topo, wid).unwrap();
        assert!(
            !matches!(topo.face(fid).unwrap().surface(), FaceSurface::Plane { .. }),
            "a full turn of the tilted circle leaves the companion plane"
        );
    }
}
