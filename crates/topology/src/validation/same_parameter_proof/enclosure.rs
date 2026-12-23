//! A whole-interval certificate for any curve and surface a use can pair.
//!
//! The residual between the lift of the pcurve and the edge, both at the
//! same fraction of the use, is expanded about the middle of a piece of the
//! use in outward-rounded arithmetic. The expansion's coefficients there and
//! an enclosure of its last derivative over the whole piece bound the
//! residual at every point of it. Pieces whose bound is not yet conclusive
//! are halved, so the work goes where the residual is close to the limit.

use remus_math::compact_sort::CompactSort;
use remus_math::curves2d::Curve2D;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};

use crate::edge::EdgeCurve;
use crate::face::FaceSurface;

use super::interval::{Interval, ORDER, Taylor};
use super::{CurveUse, ProofBound, ProofResult, STRICT_TOLERANCE, add_up, arithmetic_bound};

/// Pieces one use may be cut into before its proof is given up.
const MAX_PIECES: usize = 4096;
/// Beyond this degree a spline's expansion is not attempted.
const MAX_DEGREE: usize = 25;
/// Shares of a knot span this well known count as a point of it.
const NARROW: f64 = 1e-9;
/// Surface patches one piece may meet before it has to be halved.
const MAX_PATCHES: usize = 9;
/// How far past a spline's domain, by the domain's length, a trim may reach
/// and still be read as rounding.
const OVERSHOOT: f64 = 1e-9;

/// Weights are read as they stand, without rescaling, so extreme ones would
/// leave the range of the arithmetic.
const LEAST_WEIGHT: f64 = 1.0 / MOST_WEIGHT;
const MOST_WEIGHT: f64 = 1e30;

type Point = [Taylor; 3];

fn usable(weights: &[f64], least: f64) -> bool {
    weights
        .iter()
        .all(|weight| (least..=MOST_WEIGHT).contains(weight))
}

/// The certificate for `edge`, running between the vertices `ends`, against
/// `pcurve` on `surface`.
///
/// It bounds the residual by the strict tolerance, or by `requested` where
/// that is tighter. A residual provably above that limit is measured.
pub(in crate::validation) fn enclosed(
    surface: &FaceSurface,
    pcurve: &Curve2D,
    edge: &EdgeCurve,
    ends: (Point3, Point3),
    usage: CurveUse,
    requested: Option<f64>,
) -> ProofResult {
    let limit = requested.map_or(STRICT_TOLERANCE, |tolerance| {
        tolerance.min(STRICT_TOLERANCE)
    });
    let (e0, e1) = if usage.forward {
        usage.edge_domain
    } else {
        (usage.edge_domain.1, usage.edge_domain.0)
    };
    let residual = Residual {
        surface,
        pcurve,
        edge,
        ends,
        pcurve_range: (usage.p0, usage.p1),
        edge_range: (e0, e1),
    };
    #[allow(clippy::float_cmp)] // Only an exactly empty range has no fractions.
    if usage.p0 == usage.p1 || e0 == e1 {
        return ProofResult::Unavailable;
    }
    let Some(mut breaks) = residual.breaks() else {
        return ProofResult::Unavailable;
    };
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup();
    let mut pieces: Vec<(f64, f64)> = breaks.windows(2).map(|pair| (pair[0], pair[1])).collect();
    let mut tried = 0_usize;
    // The greatest residual met, and the greatest one possible.
    let (mut met, mut at_fraction, mut bound) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut roundoff = 0.0_f64;
    // One round after another over the whole use: a large residual is met
    // early, and settles the pieces with a smaller one.
    while !pieces.is_empty() {
        tried += pieces.len();
        if tried > MAX_PIECES {
            return ProofResult::Unavailable;
        }
        let mut open = Vec::new();
        for (a, b) in pieces {
            let Some(piece) = residual.over(a, b) else {
                return ProofResult::Unavailable;
            };
            if piece.least > met {
                (met, at_fraction) = (piece.least, piece.middle);
            }
            roundoff = roundoff.max(piece.roundoff);
            open.push((a, b, piece));
        }
        if roundoff >= limit {
            // Coordinates or parameters this coarse decide nothing.
            return ProofResult::Unavailable;
        }
        // Below the limit the use is certified. Above it only the size of
        // the misfit is in question, and that needs few digits.
        let enough = if met > limit {
            met.mul_add(1.01, limit)
        } else {
            limit
        };
        pieces = Vec::new();
        for (a, b, piece) in open {
            if add_up(piece.most, roundoff) <= enough {
                bound = bound.max(piece.most);
            } else if a < piece.middle && piece.middle < b {
                pieces.push((a, piece.middle));
                pieces.push((piece.middle, b));
            } else {
                return ProofResult::Unavailable;
            }
        }
    }
    let bound = add_up(bound, roundoff);
    if !bound.is_finite() || (bound > limit && met <= limit) {
        return ProofResult::Unavailable;
    }
    ProofResult::Certified(ProofBound {
        max_deviation: bound,
        at_parameter: (usage.p1 - usage.p0).mul_add(at_fraction, usage.p0),
        evaluations: tried,
    })
}

struct Residual<'a> {
    surface: &'a FaceSurface,
    pcurve: &'a Curve2D,
    edge: &'a EdgeCurve,
    ends: (Point3, Point3),
    pcurve_range: (f64, f64),
    edge_range: (f64, f64),
}

/// What an expansion says about a piece of the use.
struct Piece {
    middle: f64,
    /// The residual in the middle is at least this.
    least: f64,
    /// The residual is nowhere above this.
    most: f64,
    /// What evaluating the residual can add to it in rounding.
    roundoff: f64,
}

impl Residual<'_> {
    /// The fractions of the use at which a spline changes its polynomial, and
    /// its two ends; `None` for a curve no expansion is attempted for.
    fn breaks(&self) -> Option<Vec<f64>> {
        let mut breaks = vec![0.0, 1.0];
        let mut add = |knots: &[f64], degree: usize, (from, to): (f64, f64)| {
            let count = knots.len().checked_sub(degree + 1)?;
            let domain = (*knots.get(degree)?, *knots.get(count)?);
            let past = OVERSHOOT * (domain.1 - domain.0);
            let inside = |t: f64| domain.0 - past <= t && t <= domain.1 + past;
            if degree > MAX_DEGREE || !inside(from) || !inside(to) {
                return None;
            }
            breaks.extend(
                knots[degree..=count]
                    .iter()
                    .map(|knot| (knot - from) / (to - from))
                    .filter(|at| 0.0 < *at && *at < 1.0),
            );
            Some(())
        };
        match self.pcurve {
            Curve2D::Nurbs(spline) => {
                // Its evaluation takes the first pole for the point once the
                // weights add up to less than `EPSILON`.
                if !usable(spline.weights(), 2.0 * f64::EPSILON) {
                    return None;
                }
                add(spline.knots(), spline.degree(), self.pcurve_range)?;
            }
            Curve2D::Line(_) | Curve2D::Circle(_) | Curve2D::Ellipse(_) => {}
        }
        match self.edge {
            EdgeCurve::NurbsCurve(spline) => {
                if !usable(spline.weights(), LEAST_WEIGHT) {
                    return None;
                }
                add(spline.knots(), spline.degree(), self.edge_range)?;
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => {}
        }
        if let FaceSurface::Nurbs(surface) = self.surface
            && !(surface
                .weights()
                .iter()
                .all(|row| usable(row, LEAST_WEIGHT))
                && continuous(surface.knots_u(), surface.degree_u())
                && continuous(surface.knots_v(), surface.degree_v()))
        {
            return None;
        }
        Some(breaks)
    }

    fn over(&self, a: f64, b: f64) -> Option<Piece> {
        let middle = f64::midpoint(a, b);
        let center = self.sides(Interval::point(middle), middle)?;
        let whole = self.sides(Interval::between(a, b), middle)?;
        let patches = Patches::met(self.surface, &whole.uv)?;
        let reach = (b - middle).max(middle - a).next_up();
        let (mut least, mut most, mut width) = (f64::INFINITY, 0.0_f64, 0.0_f64);
        // At every fraction the surface is one of its patches, so the bound
        // that holds for all of them, each continued over the whole piece,
        // holds for the surface.
        for patch in patches.each() {
            let at_center = center.residual(self.surface, patch)?;
            let value = at_center.map(|axis| axis.0[0]);
            if !value.iter().all(|part| part.is_finite()) {
                return None;
            }
            least = least.min(norm_down(value.map(Interval::least)));
            width = width.max(norm_up(value.map(Interval::radius)));
            let over_piece = whole.residual(self.surface, patch)?;
            most = most.max(expansion_bound(&at_center, &over_piece, reach));
        }
        if patches.count() > MAX_PATCHES {
            (least, most) = (0.0, f64::INFINITY);
        }
        // The enclosure's own width is what rounding does to this formula at
        // its coordinates' and parameters' size.
        let roundoff = add_up(8.0 * width, arithmetic_bound(64.0, self.scale()));
        roundoff.is_finite().then_some(Piece {
            middle,
            least,
            most,
            roundoff,
        })
    }

    fn scale(&self) -> f64 {
        [self.ends.0, self.ends.1]
            .iter()
            .flat_map(|point| point.0)
            .fold(1.0, |scale, value| scale.max(value.abs()))
    }

    /// The two sides of the residual over the fractions `at` of the use, both
    /// on the polynomial pieces that hold `middle`.
    fn sides(&self, at: Interval, middle: f64) -> Option<Sides> {
        let run = |(from, to): (f64, f64)| {
            let span = Interval::point(to).minus(Interval::point(from));
            (
                Taylor::affine(at, span, from),
                (to - from).mul_add(middle, from),
            )
        };
        let (p, p_middle) = run(self.pcurve_range);
        let (e, e_middle) = run(self.edge_range);
        let uv = trace(self.pcurve, &p, p_middle)?;
        let edge = match self.edge {
            EdgeCurve::Line => {
                let along = Taylor::affine(at, Interval::point(1.0), 0.0);
                std::array::from_fn(|axis| {
                    let (from, to) = (self.ends.0.0[axis], self.ends.1.0[axis]);
                    along
                        .scaled(Interval::point(to).minus(Interval::point(from)))
                        .plus(Taylor::constant(Interval::point(from)))
                })
            }
            EdgeCurve::NurbsCurve(spline) => {
                let pole = |index: usize| {
                    let point = spline.control_points()[index];
                    (point.0, spline.weights()[index])
                };
                let e = clamped(spline.knots(), spline.degree(), e, e_middle)?;
                spline_at(spline.knots(), spline.degree(), &e, e_middle, pole)?
            }
            EdgeCurve::Circle(circle) => {
                let (sin, cos) = e.sin_cos();
                let radius = Interval::point(circle.radius());
                combined(
                    circle.center(),
                    &[
                        (circle.u_axis(), cos.scaled(radius)),
                        (circle.v_axis(), sin.scaled(radius)),
                    ],
                )
            }
            EdgeCurve::Ellipse(ellipse) => {
                let (sin, cos) = e.sin_cos();
                combined(
                    ellipse.center(),
                    &[
                        (
                            ellipse.u_axis(),
                            cos.scaled(Interval::point(ellipse.semi_major())),
                        ),
                        (
                            ellipse.v_axis(),
                            sin.scaled(Interval::point(ellipse.semi_minor())),
                        ),
                    ],
                )
            }
            EdgeCurve::Hyperbola(hyperbola) => {
                let (sinh, cosh) = e.sinh_cosh();
                combined(
                    hyperbola.center(),
                    &[
                        (
                            hyperbola.u_axis(),
                            cosh.scaled(Interval::point(hyperbola.semi_major())),
                        ),
                        (
                            hyperbola.v_axis(),
                            sinh.scaled(Interval::point(hyperbola.semi_minor())),
                        ),
                    ],
                )
            }
            EdgeCurve::Parabola(parabola) => {
                let four_focal =
                    Interval::point(4.0).times(Interval::point(parabola.focal_length()));
                combined(
                    parabola.vertex(),
                    &[
                        (
                            parabola.axis_dir(),
                            e.times(e).over(Taylor::constant(four_focal)),
                        ),
                        (parabola.u_axis(), e),
                    ],
                )
            }
        };
        Some(Sides { uv, edge })
    }
}

/// The pcurve and the edge over some fractions of the use.
struct Sides {
    uv: [Taylor; 2],
    edge: Point,
}

impl Sides {
    fn residual(&self, surface: &FaceSurface, patch: Patch) -> Option<Point> {
        let lift = lift(surface, &self.uv, patch)?;
        Some(std::array::from_fn(|axis| {
            lift[axis].minus(self.edge[axis])
        }))
    }
}

/// The bound on a function of the given expansions, about the middle and over
/// the piece, up to `reach` from the middle.
fn expansion_bound(center: &Point, whole: &Point, reach: f64) -> f64 {
    let reach = Interval::point(reach);
    let bound = norm_up(std::array::from_fn(|axis| {
        let (center, whole) = (&center[axis].0, &whole[axis].0);
        let mut power = Interval::point(1.0);
        let mut sum = 0.0;
        for k in 0..=ORDER {
            let term = if k < ORDER { center[k] } else { whole[k] };
            sum = add_up(sum, term.times(power).most());
            power = power.times(reach);
        }
        sum
    }));
    // No bound yet, as beside a pole of a rational spline, is a reason to
    // look closer, not a refusal.
    if bound.is_finite() {
        bound
    } else {
        f64::INFINITY
    }
}

/// A 3D spline's parameter as its own evaluation reads it: past the domain it
/// stands still. The domain's ends are breaks, so a piece is on one side.
fn clamped(knots: &[f64], degree: usize, t: Taylor, middle: f64) -> Option<Taylor> {
    let count = knots.len().checked_sub(degree + 1)?;
    let (low, high) = (*knots.get(degree)?, *knots.get(count)?);
    Some(if middle < low || middle > high {
        Taylor::constant(Interval::point(middle.clamp(low, high)))
    } else {
        t
    })
}

/// `origin` and the axes, each by its own factor.
fn combined(origin: Point3, axes: &[(Vec3, Taylor)]) -> Point {
    std::array::from_fn(|k| {
        axes.iter().fold(
            Taylor::constant(Interval::point(origin.0[k])),
            |sum, (axis, factor)| sum.plus(factor.scaled(Interval::point(axis.0[k]))),
        )
    })
}

/// The pcurve at the parameters `p`.
fn trace(curve: &Curve2D, p: &Taylor, middle: f64) -> Option<[Taylor; 2]> {
    let point = |value: f64| Taylor::constant(Interval::point(value));
    Some(match curve {
        Curve2D::Line(line) => std::array::from_fn(|k| {
            point(line.origin().0[k]).plus(p.scaled(Interval::point(line.direction().0[k])))
        }),
        Curve2D::Circle(circle) => {
            let (sin, cos) = p.sin_cos();
            let radius = Interval::point(circle.radius());
            [
                point(circle.center().x()).plus(cos.scaled(radius)),
                point(circle.center().y()).plus(sin.scaled(radius)),
            ]
        }
        Curve2D::Ellipse(ellipse) => {
            let (sin, cos) = p.sin_cos();
            let along = cos.scaled(Interval::point(ellipse.semi_major()));
            let across = sin.scaled(Interval::point(ellipse.semi_minor()));
            let turn = Taylor::constant(Interval::point(ellipse.rotation()));
            let (sin, cos) = turn.sin_cos();
            [
                point(ellipse.center().x())
                    .plus(along.times(cos))
                    .minus(across.times(sin)),
                point(ellipse.center().y())
                    .plus(along.times(sin))
                    .plus(across.times(cos)),
            ]
        }
        Curve2D::Nurbs(spline) => {
            let pole = |index: usize| (spline.control_points()[index].0, spline.weights()[index]);
            spline_at(spline.knots(), spline.degree(), p, middle, pole)?
        }
    })
}

/// The non-empty knot span of the domain that holds `at`.
fn span_of(knots: &[f64], degree: usize, at: f64) -> Option<usize> {
    let count = knots.len().checked_sub(degree + 1)?;
    (count > degree && degree <= MAX_DEGREE && knots[degree] < knots[count])
        .then(|| remus_math::nurbs::basis::find_span(count, degree, at, knots))
        .filter(|&span| knots[span] < knots[span + 1])
}

/// The polynomial of `span` at `t`, by de Boor's scheme.
fn blended<const D: usize>(
    knots: &[f64],
    degree: usize,
    span: usize,
    t: &Taylor,
    pole: impl Fn(usize) -> [Taylor; D],
) -> [Taylor; D] {
    let constant = |value: f64| Taylor::constant(Interval::point(value));
    let mut row: Vec<[Taylor; D]> = (0..=degree).map(|j| pole(span - degree + j)).collect();
    for level in 1..=degree {
        for j in (level..=degree).rev() {
            let low = knots[span - degree + j];
            let high = knots[span + 1 + j - level];
            let width = Taylor::constant(Interval::point(high).minus(Interval::point(low)));
            let past = t.minus(constant(low)).over(width);
            let (before, after) = (row[j - 1], row[j]);
            row[j] = if past.0[0].radius() < NARROW {
                // At a point rounding is what matters, and a mean of two
                // values is no coarser than they are.
                let left = constant(high).minus(*t).over(width);
                std::array::from_fn(|k| before[k].times(left).plus(after[k].times(past)))
            } else {
                // Over a stretch the poles' differences are, which keep
                // their distance from the origin out of the derivatives.
                std::array::from_fn(|k| before[k].plus(after[k].minus(before[k]).times(past)))
            };
        }
    }
    row[degree]
}

/// A rational spline at `t`, on the piece that holds `middle`.
fn spline_at<const D: usize>(
    knots: &[f64],
    degree: usize,
    t: &Taylor,
    middle: f64,
    pole: impl Fn(usize) -> ([f64; D], f64),
) -> Option<[Taylor; D]> {
    let span = span_of(knots, degree, middle)?;
    let first = pole(span).1;
    #[allow(clippy::float_cmp)] // One common weight cancels exactly.
    let plain = (span - degree..span).all(|index| pole(index).1 == first);
    if plain {
        return Some(blended(knots, degree, span, t, |index| {
            pole(index)
                .0
                .map(|value| Taylor::constant(Interval::point(value)))
        }));
    }
    let weight = blended(knots, degree, span, t, |index| {
        [Taylor::constant(Interval::point(pole(index).1))]
    });
    let weighted = blended(knots, degree, span, t, |index| {
        let (point, weight) = pole(index);
        point.map(|value| Taylor::constant(Interval::point(value).times(Interval::point(weight))))
    });
    Some(weighted.map(|value| value.over(weight[0])))
}

/// `patch` of the surface over the expansions of `u` and `v`.
fn lift(surface: &FaceSurface, &[u, v]: &[Taylor; 2], patch: Patch) -> Option<Point> {
    let by = |factor: Taylor, value: f64| factor.scaled(Interval::point(value));
    Some(match surface {
        FaceSurface::Plane { normal, d } => {
            let chart = super::PlaneChart::canonical(*normal, *d)?;
            combined(chart.origin, &[(chart.u_axis, u), (chart.v_axis, v)])
        }
        FaceSurface::Cylinder(cylinder) => {
            let (sin, cos) = u.sin_cos();
            combined(
                cylinder.origin(),
                &[
                    (cylinder.x_axis(), by(cos, cylinder.radius())),
                    (cylinder.y_axis(), by(sin, cylinder.radius())),
                    (cylinder.axis(), v),
                ],
            )
        }
        FaceSurface::Cone(cone) => {
            let (sin, cos) = u.sin_cos();
            let half_angle = Taylor::constant(Interval::point(cone.half_angle()));
            let (slope_sin, slope_cos) = half_angle.sin_cos();
            let outward = v.times(slope_cos);
            combined(
                cone.apex(),
                &[
                    (cone.x_axis(), outward.times(cos)),
                    (cone.y_axis(), outward.times(sin)),
                    (cone.axis(), v.times(slope_sin)),
                ],
            )
        }
        FaceSurface::Sphere(sphere) => {
            let ((sin_u, cos_u), (sin_v, cos_v)) = (u.sin_cos(), v.sin_cos());
            let ring = by(cos_v, sphere.radius());
            combined(
                sphere.center(),
                &[
                    (sphere.x_axis(), ring.times(cos_u)),
                    (sphere.y_axis(), ring.times(sin_u)),
                    (sphere.z_axis(), by(sin_v, sphere.radius())),
                ],
            )
        }
        FaceSurface::Torus(torus) => {
            let ((sin_u, cos_u), (sin_v, cos_v)) = (u.sin_cos(), v.sin_cos());
            let ring = by(cos_v, torus.minor_radius())
                .plus(Taylor::constant(Interval::point(torus.major_radius())));
            combined(
                torus.center(),
                &[
                    (torus.x_axis(), ring.times(cos_u)),
                    (torus.y_axis(), ring.times(sin_u)),
                    (torus.z_axis(), by(sin_v, torus.minor_radius())),
                ],
            )
        }
        FaceSurface::Nurbs(spline) => {
            let (Some(row), Some(column)) = patch else {
                return None;
            };
            patch_at(spline, (row.span, column.span), &row.of(u), &column.of(v))
        }
    })
}

/// One of the formulas a spline surface can follow in one parameter: the
/// polynomial of a knot span, with the parameter free or held at a limit of
/// the domain, as the surface's own evaluation holds it.
#[derive(Clone, Copy)]
struct Strip {
    span: usize,
    limit: Option<f64>,
}

impl Strip {
    fn of(self, parameter: Taylor) -> Taylor {
        self.limit
            .map_or(parameter, |limit| Taylor::constant(Interval::point(limit)))
    }

    /// Every formula in force somewhere on `at`.
    fn met(knots: &[f64], degree: usize, at: Interval) -> Option<Vec<Self>> {
        let count = knots.len().checked_sub(degree + 1)?;
        if !at.is_finite() || count <= degree {
            return None;
        }
        let (low, high) = (knots[degree], knots[count]);
        // Within rounding of a limit the parameter is as good as free: that
        // error is already in the width of the enclosure.
        let rounding = 8.0 * f64::EPSILON * low.abs().max(high.abs());
        let first = span_of(knots, degree, at.lo.clamp(low, high))?;
        let last = span_of(knots, degree, at.hi.clamp(low, high))?;
        let inside = low - rounding <= at.hi && at.lo <= high + rounding;
        let mut strips: Vec<Self> = (first..=last)
            .filter(|&span| inside && knots[span] < knots[span + 1])
            .map(|span| Self { span, limit: None })
            .collect();
        if at.lo < low - rounding {
            strips.push(Self {
                span: first,
                limit: Some(low),
            });
        }
        if at.hi > high + rounding {
            strips.push(Self {
                span: last,
                limit: Some(high),
            });
        }
        Some(strips)
    }
}

/// A strip in `u` and one in `v`; neither on a surface of one formula.
type Patch = (Option<Strip>, Option<Strip>);

/// Every patch a piece of the use meets.
struct Patches {
    rows: Vec<Option<Strip>>,
    columns: Vec<Option<Strip>>,
}

impl Patches {
    fn met(surface: &FaceSurface, [u, v]: &[Taylor; 2]) -> Option<Self> {
        let FaceSurface::Nurbs(spline) = surface else {
            return Some(Self {
                rows: vec![None],
                columns: vec![None],
            });
        };
        let strips = |knots: &[f64], degree: usize, at: &Taylor| {
            Strip::met(knots, degree, at.0[0])
                .map(|strips| strips.into_iter().map(Some).collect::<Vec<_>>())
        };
        Some(Self {
            rows: strips(spline.knots_u(), spline.degree_u(), u)?,
            columns: strips(spline.knots_v(), spline.degree_v(), v)?,
        })
    }

    fn count(&self) -> usize {
        self.rows.len() * self.columns.len()
    }

    /// The patches, or the first of them where there are too many to go
    /// through.
    fn each(&self) -> impl Iterator<Item = Patch> + '_ {
        let most = if self.count() > MAX_PATCHES {
            1
        } else {
            MAX_PATCHES
        };
        self.rows
            .iter()
            .flat_map(|&row| self.columns.iter().map(move |&column| (row, column)))
            .take(most)
    }
}

/// Whether no interior knot breaks the surface apart.
fn continuous(knots: &[f64], degree: usize) -> bool {
    let count = knots.len() - degree - 1;
    #[allow(clippy::float_cmp)] // A repeated knot is one stored value.
    (degree + 1..count).all(|index| knots[index] != knots[index + degree])
}

/// The polynomial patch over the knot spans `(row, column)`.
fn patch_at(
    surface: &NurbsSurface,
    (row, column): (usize, usize),
    u: &Taylor,
    v: &Taylor,
) -> Point {
    let (pu, pv) = (surface.degree_u(), surface.degree_v());
    let (points, weights) = (surface.control_points(), surface.weights());
    let constant = |value: Interval| Taylor::constant(value);
    let first = weights[row][column];
    #[allow(clippy::float_cmp)] // One common weight cancels exactly.
    let plain = weights[row - pu..=row]
        .iter()
        .all(|line| line[column - pv..=column].iter().all(|w| *w == first));
    let homogeneous = blended::<4>(surface.knots_u(), pu, row, u, |i| {
        blended::<4>(surface.knots_v(), pv, column, v, |j| {
            let point = points[i][j].0.map(Interval::point);
            if plain {
                [
                    constant(point[0]),
                    constant(point[1]),
                    constant(point[2]),
                    Taylor::ZERO,
                ]
            } else {
                let weight = Interval::point(weights[i][j]);
                [
                    constant(point[0].times(weight)),
                    constant(point[1].times(weight)),
                    constant(point[2].times(weight)),
                    constant(weight),
                ]
            }
        })
    });
    let [x, y, z, w] = homogeneous;
    if plain {
        [x, y, z]
    } else {
        [x.over(w), y.over(w), z.over(w)]
    }
}

fn norm_up(parts: [f64; 3]) -> f64 {
    super::outward(parts.iter().fold(0.0_f64, |sum, part| sum.hypot(*part)))
}

fn norm_down(parts: [f64; 3]) -> f64 {
    let norm = parts.iter().fold(0.0_f64, |sum, part| sum.hypot(*part));
    (norm * (1.0 - 8.0 * f64::EPSILON)).max(0.0)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
    use remus_math::curves2d::{Circle2D, Ellipse2D, Line2D, NurbsCurve2D};
    use remus_math::nurbs::NurbsCurve;
    use remus_math::surfaces::{
        ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface,
    };
    use remus_math::vec::{Point2, Vec2};

    use super::*;

    const ENDS: (Point3, Point3) = (Point3::new(1.0, -2.0, 3.0), Point3::new(4.0, 2.5, -1.0));

    fn surfaces() -> Vec<FaceSurface> {
        let origin = Point3::new(2.0, -1.0, 0.5);
        let (axis, x) = (Vec3::new(0.0, 0.6, 0.8), Vec3::new(1.0, 0.0, 0.0));
        // Five by four poles: two spans one way and one the other, the
        // rational one with a knot doubled.
        let net = |bend: f64| -> Vec<Vec<Point3>> {
            (0..5)
                .map(|i| {
                    (0..4)
                        .map(|j| {
                            let (u, v) = (f64::from(i), f64::from(j));
                            Point3::new(u, v, bend * (u * 1.3 + v * v * 0.4).sin())
                        })
                        .collect()
                })
                .collect()
        };
        let weights: Vec<Vec<f64>> = (0..5)
            .map(|i| (0..4).map(|j| 1.0 + 0.3 * f64::from((i * j) % 3)).collect())
            .collect();
        let smooth = NurbsSurface::new(
            3,
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            net(0.7),
            vec![vec![1.0; 4]; 5],
        );
        let rational = NurbsSurface::new(
            2,
            1,
            vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.3, 0.7, 1.0, 1.0],
            net(1.1),
            weights,
        );
        vec![
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.6, 0.8),
                d: 2.0,
            },
            FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(origin, axis, 3.0, x).unwrap()),
            FaceSurface::Cone(ConicalSurface::with_ref_dir(origin, axis, 0.7, x).unwrap()),
            FaceSurface::Sphere(SphericalSurface::with_axis(origin, 3.0, axis).unwrap()),
            // The second passes through its own axis.
            FaceSurface::Torus(
                ToroidalSurface::with_axis_and_ref_dir(origin, 5.0, 1.5, axis, x).unwrap(),
            ),
            FaceSurface::Torus(
                ToroidalSurface::with_axis_and_ref_dir(origin, 1.0, 1.5, axis, x).unwrap(),
            ),
            FaceSurface::Nurbs(smooth.unwrap()),
            FaceSurface::Nurbs(rational.unwrap()),
        ]
    }

    fn pcurves() -> Vec<(Curve2D, (f64, f64))> {
        let uv = Point2::new;
        // The first leaves the unit square, which is where the patches end.
        let line = Line2D::new(uv(-0.2, 0.1), Vec2::new(0.8, 0.5)).unwrap();
        let circle = Circle2D::new(uv(0.5, 0.5), 0.4).unwrap();
        let ellipse = Ellipse2D::new(uv(0.4, 0.5), 0.35, 0.1, 0.6).unwrap();
        let poles = vec![
            uv(0.1, 0.2),
            uv(0.3, 0.9),
            uv(0.5, 0.1),
            uv(0.7, 0.6),
            uv(0.9, 0.4),
            uv(0.8, 0.8),
        ];
        let knots = vec![2.0, 2.0, 2.0, 2.0, 2.5, 3.5, 4.0, 4.0, 4.0, 4.0];
        let cubic = NurbsCurve2D::new(3, knots, poles.clone(), vec![1.0; 6]).unwrap();
        let rational = NurbsCurve2D::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            poles[..5].to_vec(),
            vec![1.0, 0.6, 1.0, 1.7, 1.0],
        );
        vec![
            (Curve2D::Line(line), (0.0, 1.6)),
            (Curve2D::Circle(circle), (-0.5, 4.0)),
            (Curve2D::Ellipse(ellipse), (3.0, 1.0)),
            (Curve2D::Nurbs(cubic), (2.2, 3.9)),
            (Curve2D::Nurbs(rational.unwrap()), (2.0, 0.0)),
        ]
    }

    fn edges() -> Vec<(EdgeCurve, (f64, f64))> {
        let center = Point3::new(1.0, 2.0, -0.5);
        let (axis, x, y) = (
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        let poles: Vec<Point3> = (0..6)
            .map(|i| {
                let t = f64::from(i);
                Point3::new(t, (t * 1.1).cos(), 0.2 * t * t)
            })
            .collect();
        let cubic = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0],
            poles.clone(),
            vec![1.0; 6],
        );
        let rational = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            poles[..5].to_vec(),
            vec![1.0, 0.7, 1.0, 1.4, 1.0],
        );
        vec![
            (EdgeCurve::Line, (0.0, 1.0)),
            (
                EdgeCurve::Circle(Circle3D::new_with_ref(center, axis, 2.0, x).unwrap()),
                (-1.0, 3.0),
            ),
            (
                EdgeCurve::Ellipse(Ellipse3D::with_axes(center, axis, 3.0, 1.0, x, y).unwrap()),
                (0.5, 6.0),
            ),
            (
                EdgeCurve::Hyperbola(Hyperbola3D::with_axes(center, axis, x, 1.5, 0.8).unwrap()),
                (-1.2, 0.9),
            ),
            (
                EdgeCurve::Parabola(Parabola3D::with_axes(center, y, x, 0.7).unwrap()),
                (-2.0, 1.5),
            ),
            (EdgeCurve::NurbsCurve(cubic.unwrap()), (0.3, 2.8)),
            (EdgeCurve::NurbsCurve(rational.unwrap()), (0.0, 2.0)),
        ]
    }

    fn usage(range: (f64, f64), edge_domain: (f64, f64), forward: bool) -> CurveUse {
        CurveUse {
            p0: range.0,
            p1: range.1,
            edge_domain,
            forward,
        }
    }

    /// The residual at a fraction of the use, by the evaluators everything
    /// else reads the use with.
    fn residual_at(
        surface: &FaceSurface,
        pcurve: &Curve2D,
        edge: &EdgeCurve,
        usage: CurveUse,
        fraction: f64,
    ) -> f64 {
        let p = (usage.p1 - usage.p0).mul_add(fraction, usage.p0);
        let uv = pcurve.evaluate(p);
        let on_surface = if let FaceSurface::Plane { normal, d } = surface {
            super::super::PlaneChart::canonical(*normal, *d)
                .unwrap()
                .evaluate(uv.x(), uv.y())
        } else {
            surface.evaluate(uv.x(), uv.y()).unwrap()
        };
        let (from, to) = if usage.forward {
            usage.edge_domain
        } else {
            (usage.edge_domain.1, usage.edge_domain.0)
        };
        let t = (to - from).mul_add(fraction, from);
        let on_edge = match edge {
            EdgeCurve::Line => ENDS.0 + (ENDS.1 - ENDS.0) * fraction,
            EdgeCurve::Circle(circle) => circle.evaluate(t),
            EdgeCurve::Ellipse(ellipse) => ellipse.evaluate(t),
            EdgeCurve::Hyperbola(hyperbola) => hyperbola.evaluate(t),
            EdgeCurve::Parabola(parabola) => parabola.evaluate(t),
            EdgeCurve::NurbsCurve(spline) => spline.evaluate(t),
        };
        (on_surface - on_edge).length()
    }

    /// Whatever the pair, the bound covers the residual everywhere and stays
    /// close to its true maximum.
    #[test]
    fn every_pair_is_bounded_closely_over_the_whole_use() {
        const SAMPLES: u32 = 300;
        for surface in surfaces() {
            for (index, (pcurve, range)) in pcurves().into_iter().enumerate() {
                for (edge, domain) in edges() {
                    for forward in [true, false] {
                        let usage = usage(range, domain, forward);
                        let what = format!(
                            "pcurve {index} on {} against {}, forward {forward}",
                            surface.type_tag(),
                            edge.type_tag()
                        );
                        let ProofResult::Certified(proof) =
                            enclosed(&surface, &pcurve, &edge, ENDS, usage, None)
                        else {
                            unreachable!("{what} has no bound")
                        };
                        let sampled = (0..=SAMPLES)
                            .map(|k| {
                                let fraction = f64::from(k) / f64::from(SAMPLES);
                                residual_at(&surface, &pcurve, &edge, usage, fraction)
                            })
                            .fold(0.0, f64::max);
                        assert!(
                            proof.max_deviation >= sampled,
                            "{what}: {} below {sampled}",
                            proof.max_deviation
                        );
                        assert!(
                            proof.max_deviation <= sampled * 1.012 + 1e-6,
                            "{what}: {} far above {sampled}",
                            proof.max_deviation
                        );
                        assert!(proof.evaluations < 1000, "{what}: {}", proof.evaluations);
                    }
                }
            }
        }
    }

    fn residual<'a>(
        (surface, pcurve, edge): (&'a FaceSurface, &'a Curve2D, &'a EdgeCurve),
        usage: CurveUse,
    ) -> Residual<'a> {
        let (e0, e1) = usage.edge_domain;
        Residual {
            surface,
            pcurve,
            edge,
            ends: ENDS,
            pcurve_range: (usage.p0, usage.p1),
            edge_range: if usage.forward { (e0, e1) } else { (e1, e0) },
        }
    }

    /// The bound holds for one piece of any width, where the last derivative
    /// is most of it as well as where it is nothing.
    #[test]
    fn a_piece_of_any_width_is_bounded() {
        for surface in surfaces() {
            for (index, (pcurve, range)) in pcurves().into_iter().enumerate() {
                for (edge, domain) in edges() {
                    let usage = usage(range, domain, true);
                    let use_of = residual((&surface, &pcurve, &edge), usage);
                    let mut breaks = use_of.breaks().unwrap();
                    breaks.compact_sort_by(f64::total_cmp);
                    for ends in breaks.windows(2) {
                        for (from, to) in [(0.0, 1.0), (0.2, 0.7), (0.9, 0.93)] {
                            let at = |share: f64| (ends[1] - ends[0]).mul_add(share, ends[0]);
                            let (a, b) = (at(from), at(to));
                            let piece = use_of.over(a, b).unwrap();
                            for k in 0..=20 {
                                let fraction = (b - a).mul_add(f64::from(k) / 20.0, a);
                                let gap = residual_at(&surface, &pcurve, &edge, usage, fraction);
                                assert!(
                                    gap <= piece.most + piece.roundoff,
                                    "pcurve {index} on {} against {}: {gap} over {a}..{b} \
                                     above {}",
                                    surface.type_tag(),
                                    edge.type_tag(),
                                    piece.most
                                );
                            }
                            let gap = residual_at(&surface, &pcurve, &edge, usage, piece.middle);
                            assert!(piece.least <= gap + piece.roundoff);
                        }
                    }
                }
            }
        }
    }

    /// A unit cylinder's ring at height 2 from 0 to 2, and its pcurve as a
    /// cubic spline of 40 spans.
    fn ring(pole: impl Fn(usize, Point2) -> Point2) -> (FaceSurface, Curve2D, EdgeCurve) {
        let (axis, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cylinder = CylindricalSurface::with_ref_dir(origin, axis, 1.0, x).unwrap();
        let center = Point3::new(0.0, 0.0, 2.0);
        let circle = Circle3D::new_with_ref(center, axis, 1.0, x).unwrap();
        let spans = 40_u32;
        let mut knots = vec![0.0; 3];
        knots.extend((0..=spans).map(|k| f64::from(k) * 0.05));
        knots.extend([2.0; 3]);
        // The mean of its knots is a pole of the identity.
        let poles = (0..knots.len() - 4)
            .map(|k| {
                let u = (knots[k + 1] + knots[k + 2] + knots[k + 3]) / 3.0;
                pole(k, Point2::new(u, 2.0))
            })
            .collect::<Vec<_>>();
        let weights = vec![1.0; poles.len()];
        let spline = NurbsCurve2D::new(3, knots, poles, weights).unwrap();
        (
            FaceSurface::Cylinder(cylinder),
            Curve2D::Nurbs(spline),
            EdgeCurve::Circle(circle),
        )
    }

    fn deviation(
        (surface, pcurve, edge): &(FaceSurface, Curve2D, EdgeCurve),
        usage: CurveUse,
        requested: Option<f64>,
    ) -> Option<f64> {
        match enclosed(surface, pcurve, edge, ENDS, usage, requested) {
            ProofResult::Certified(proof) => Some(proof.max_deviation),
            ProofResult::NonFinite | ProofResult::Unavailable => None,
        }
    }

    /// One pole of forty moved by a hair, far from both ends.
    #[test]
    fn a_small_bump_between_the_ends_is_found() {
        let whole = usage((0.0, 2.0), (0.0, 2.0), true);
        let exact = ring(|_, pole| pole);
        assert!(deviation(&exact, whole, None).unwrap() <= 1e-7);
        // A tighter request is met, not answered with the usual limit.
        assert!(deviation(&exact, whole, Some(1e-10)).unwrap() <= 1e-10);
        for height in [3e-7, 1e-5, 0.3] {
            let bumped = ring(|k, pole| {
                if k == 17 {
                    Point2::new(pole.x(), pole.y() + height)
                } else {
                    pole
                }
            });
            // A uniform cubic basis function reaches two thirds.
            let peak = height * 2.0 / 3.0;
            let found = deviation(&bumped, whole, None).unwrap();
            assert!(
                (peak * 0.999..peak * 1.012 + 1e-7).contains(&found),
                "{height}: {found} for {peak}"
            );
        }
        // Within the limit it is certified, under a tighter one measured.
        let slight =
            ring(|k, pole| Point2::new(pole.x(), pole.y() + if k == 17 { 6e-8 } else { 0.0 }));
        assert!(deviation(&slight, whole, None).unwrap() <= 1e-7);
        assert!(deviation(&slight, whole, Some(1e-9)).unwrap() > 3.9e-8);
    }

    /// Far out the coordinates themselves are coarse, and a bound says so.
    #[test]
    fn a_bound_allows_for_the_rounding_at_its_coordinates() {
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let chart = super::super::PlaneChart::canonical(normal, 0.0).unwrap();
        let line = Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        for far in [1.0, 1e3, 1e6] {
            let ends = (chart.evaluate(far, 0.0), chart.evaluate(far + 1.0, 0.0));
            let found = enclosed(
                &FaceSurface::Plane { normal, d: 0.0 },
                &Curve2D::Line(line.clone()),
                &EdgeCurve::Line,
                ends,
                usage((far, far + 1.0), (0.0, 1.0), true),
                None,
            );
            let ProofResult::Certified(proof) = found else {
                unreachable!("no proof at {far}");
            };
            let least = 64.0 * f64::EPSILON * far;
            assert!((least..=1e-7).contains(&proof.max_deviation), "{far}");
        }
    }

    /// Rounding may push a trim past its knots; a real step past them is no
    /// use of the spline. A 3D spline stands still out there.
    #[test]
    fn a_trim_past_the_knots_is_read_only_as_rounding() {
        let exact = ring(|_, pole| pole);
        for (past, proved) in [(1e-16_f64, true), (1e-12, true), (1e-6, false)] {
            for range in [(-past, 2.0), (0.0, 2.0 + past), (2.0 + past, 0.0)] {
                let domain = (range.0.min(range.1), range.0.max(range.1));
                let forward = range.0 < range.1;
                let found = deviation(&exact, usage(range, domain, forward), None);
                assert_eq!(found.is_some_and(|gap| gap <= 1e-7), proved, "{range:?}");
            }
        }

        let line = Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let chart = super::super::PlaneChart::canonical(Vec3::new(0.0, 0.0, 1.0), 0.0).unwrap();
        let edge = |length: f64| {
            let poles = vec![chart.evaluate(0.0, 0.0), chart.evaluate(length, 0.0)];
            spline_edge(vec![0.0, 0.0, 1.0, 1.0], poles, vec![1.0; 2])
        };
        // The spline stops at its last knot, the line runs on.
        let long = (plane.clone(), Curve2D::Line(line.clone()), edge(1000.0));
        let end = 1.0 + 5e-10;
        let gap = deviation(&long, usage((0.0, 1000.0 * end), (0.0, end), true), None);
        assert!((4.9e-7..5.2e-7).contains(&gap.unwrap()), "{gap:?}");

        let on_knots = (plane, Curve2D::Line(line), edge(1.0));
        for (past, proved) in [(5e-10, true), (1e-6, false)] {
            let trim = usage((0.0, 1.0), (0.0, 1.0 + past), true);
            let found = deviation(&on_knots, trim, None);
            assert_eq!(found.is_some(), proved, "{past}");
        }
    }

    /// Two flat strips that meet along `u = 0.5`, or miss each other there.
    fn folded(torn: bool) -> FaceSurface {
        FaceSurface::Nurbs(strips(torn, false, 1.0))
    }

    /// The same strips, with their fold along `v = 0.5` when `turned`, and
    /// one weight for every pole.
    fn strips(torn: bool, turned: bool, weight: f64) -> NurbsSurface {
        let row = |x: f64, z: f64| vec![Point3::new(x, 0.0, z), Point3::new(x, 1.0, z)];
        let (knots, mut rows) = if torn {
            (
                vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0],
                vec![row(0.0, 0.0), row(1.0, 0.0), row(1.0, 0.1), row(2.0, 1.0)],
            )
        } else {
            (
                vec![0.0, 0.0, 0.5, 1.0, 1.0],
                vec![row(0.0, 0.0), row(1.0, 0.0), row(2.0, 1.0)],
            )
        };
        let (mut knots_u, mut knots_v) = (knots, vec![0.0, 0.0, 1.0, 1.0]);
        if turned {
            std::mem::swap(&mut knots_u, &mut knots_v);
            rows = (0..2)
                .map(|across| rows.iter().map(|row| row[across]).collect())
                .collect();
        }
        let weights = vec![vec![weight; rows[0].len()]; rows.len()];
        NurbsSurface::new(1, 1, knots_u, knots_v, rows, weights).unwrap()
    }

    fn spline_edge(knots: Vec<f64>, poles: Vec<Point3>, weights: Vec<f64>) -> EdgeCurve {
        EdgeCurve::NurbsCurve(NurbsCurve::new(1, knots, poles, weights).unwrap())
    }

    #[test]
    fn a_use_across_or_along_a_fold_is_proved_without_cutting_it_to_pieces() {
        let surface = folded(false);
        let line = |from: Point2, to: Point2| Curve2D::Line(Line2D::new(from, to - from).unwrap());
        // Across, at a third of the use, where the edge has its corner too.
        let (from, to) = (Point2::new(0.4, 0.1), Point2::new(0.7, 0.7));
        let corner = 1.0 / 3.0;
        let at = |u: f64, v: f64| surface.evaluate(u, v).unwrap();
        let across = spline_edge(
            vec![0.0, 0.0, corner, 1.0, 1.0],
            vec![at(0.4, 0.1), at(0.5, 0.3), at(0.7, 0.7)],
            vec![1.0; 3],
        );
        // Along, within rounding of the fold on either side.
        let along = spline_edge(
            vec![0.0, 0.0, 1.0, 1.0],
            vec![at(0.5, 0.0), at(0.5, 1.0)],
            vec![1.0; 2],
        );
        let beside = 0.5_f64.next_down();
        let cases = [
            ("across", line(from, to), &across, (to - from).length()),
            (
                "along",
                line(Point2::new(0.5, 0.0), Point2::new(0.5, 1.0)),
                &along,
                1.0,
            ),
            (
                "beside",
                line(
                    Point2::new(beside, 0.0),
                    Point2::new(0.5_f64.next_up(), 1.0),
                ),
                &along,
                1.0,
            ),
        ];
        for (what, pcurve, edge, length) in cases {
            let trim = usage((0.0, length), (0.0, 1.0), true);
            let ProofResult::Certified(proof) = enclosed(&surface, &pcurve, edge, ENDS, trim, None)
            else {
                unreachable!("{what} has no bound")
            };
            assert!(proof.max_deviation <= 1e-7, "{what}");
            assert!(proof.evaluations < 128, "{what}: {}", proof.evaluations);
        }
        // Cut straight across the fold, the corner is missed by a quarter of
        // a unit or so.
        let straight = spline_edge(
            vec![0.0, 0.0, 1.0, 1.0],
            vec![at(0.4, 0.1), at(0.7, 0.7)],
            vec![1.0; 2],
        );
        let trim = usage((0.0, (to - from).length()), (0.0, 1.0), true);
        let missed = deviation(&(surface.clone(), line(from, to), straight), trim, None);
        let gap = (at(0.5, 0.3) - (at(0.4, 0.1) + (at(0.7, 0.7) - at(0.4, 0.1)) * corner)).length();
        assert!((gap..gap * 1.012 + 1e-7).contains(&missed.unwrap()));
    }

    #[test]
    fn what_the_evaluators_do_not_read_as_written_is_refused() {
        let line =
            || Curve2D::Line(Line2D::new(Point2::new(0.2, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        let trim = usage((0.0, 1.0), (0.0, 1.0), true);
        let edge = |weight: f64| {
            spline_edge(
                vec![0.0, 0.0, 1.0, 1.0],
                vec![Point3::new(0.4, 0.0, 0.0), Point3::new(0.4, 1.0, 0.0)],
                vec![weight; 2],
            )
        };
        assert!(deviation(&(folded(false), line(), edge(1.0)), trim, None).unwrap() <= 1e-7);
        // A surface with a gap in it has no value at the break.
        assert!(deviation(&(folded(true), line(), edge(1.0)), trim, None).is_none());
        let turned = || Line2D::new(Point2::new(0.0, 0.2), Vec2::new(1.0, 0.0)).unwrap();
        for (torn, read) in [(false, true), (true, false)] {
            let surface = FaceSurface::Nurbs(strips(torn, true, 1.0));
            let pair = (surface, Curve2D::Line(turned()), edge(1.0));
            assert_eq!(deviation(&pair, trim, None).is_some(), read, "{torn}");
        }
        for weight in [1e-40, 1e40] {
            let surface = FaceSurface::Nurbs(strips(false, false, weight));
            let extreme = (surface, line(), edge(1.0));
            assert!(deviation(&extreme, trim, None).is_none(), "{weight}");
        }
        for weight in [1e-40, 1e40] {
            let extreme = (folded(false), line(), edge(weight));
            assert!(deviation(&extreme, trim, None).is_none(), "{weight}");
        }
        // The 2D evaluation returns its first pole for weights this small.
        for (weight, read) in [(1.0, true), (1e-17, false), (1e40, false)] {
            let spline = NurbsCurve2D::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![Point2::new(0.2, 0.0), Point2::new(0.2, 1.0)],
                vec![weight; 2],
            );
            let pair = (folded(false), Curve2D::Nurbs(spline.unwrap()), edge(1.0));
            assert_eq!(deviation(&pair, trim, None).is_some(), read, "{weight}");
        }
        // Nothing to compare in an empty use.
        let empty = usage((0.5, 0.5), (0.0, 1.0), true);
        assert!(deviation(&(folded(false), line(), edge(1.0)), empty, None).is_none());
    }
}
