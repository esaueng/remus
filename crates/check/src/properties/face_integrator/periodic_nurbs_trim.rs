//! Integration on the native knot spans of a NURBS face that meets its
//! carrier's own seam.
//!
//! A carrier closed in `u` or `v` has two images of every point of its seam,
//! and the projection of a boundary sample there returns either. Read as it
//! comes, a boundary that crosses the seam, or runs along it once each way,
//! collapses or folds. Each sample is lifted here by whole periods beside the
//! one before it, each hole then beside the outer wire, and the region so
//! drawn is integrated window by window on the carrier's own knots.

use super::{
    CheckError, DEGENERATE_UV_AREA, Face, FaceContribution, FaceId, ISO_EDGE_PARAMETER_TOLERANCE,
    IntegrationRule, NurbsSurface, Outline, PatchScale, Point2, Point3, TRIM_SAMPLES, Topology,
    UvBounds, UvLoop, UvTrim, add_contribution, integrate_parametric, natural_rectangle::clamped,
};
use remus_math::tolerance::Tolerance;
use remus_topology::edge::EdgeCurve;

/// The carrier's period along each parameter it is closed in, and the largest
/// tolerance the face's boundary states.
#[derive(Clone, Copy)]
pub(super) struct ClosedCarrier {
    period: [Option<f64>; 2],
    pub(super) stated: f64,
}

/// Whether a face can be read across its carrier's seam: a clamped carrier
/// closed in at least one parameter, whose two images of the seam have the
/// same parameters along it, and every edge with its own span. The existing
/// trim budget bounds projection work before this is called.
pub(super) fn closed_carrier(
    topo: &Topology,
    face: &Face,
    surface: &NurbsSurface,
) -> Result<Option<ClosedCarrier>, CheckError> {
    let weights = surface.weights();
    // Matching poles alone do not give the same parameter at both images:
    // different end weights can reparameterize the seam.
    let axes = [
        (
            surface.is_periodic_u(),
            clamped(surface.knots_u(), surface.degree_u(), surface.domain_u())
                && weights.first() == weights.last(),
            surface.domain_u(),
        ),
        (
            surface.is_periodic_v(),
            clamped(surface.knots_v(), surface.degree_v(), surface.domain_v())
                && weights.iter().all(|row| row.first() == row.last()),
            surface.domain_v(),
        ),
    ];
    if !(axes[0].0 || axes[1].0) || axes.iter().any(|&(closed, same, _)| closed && !same) {
        return Ok(None);
    }
    let period = axes.map(|(closed, _, (a, b))| closed.then_some(b - a));
    if period
        .iter()
        .flatten()
        .any(|p| !(p.is_finite() && *p > 0.0))
    {
        return Ok(None);
    }
    let mut stated = Tolerance::new().linear;
    for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let Ok((a, b)) = edge.strict_domain() else {
                return Ok(None);
            };
            // The closed-NURBS sampler traces the full curve. Its samples
            // only represent the edge if the authoritative trim covers that
            // domain.
            if let EdgeCurve::NurbsCurve(curve) = edge.curve()
                && edge.start() == edge.end()
                && (a, b) != curve.domain()
            {
                return Ok(None);
            }
            stated = stated
                .max(edge.tolerance().unwrap_or(0.0))
                .max(topo.vertex(edge.start())?.tolerance())
                .max(topo.vertex(edge.end())?.tolerance());
        }
    }
    Ok(stated
        .is_finite()
        .then_some(ClosedCarrier { period, stated }))
}

/// A closed boundary with each sample lifted beside the one before it.
struct LiftedLoop {
    points: Vec<Point2>,
    bounds: UvBounds,
    /// Whether any sample was moved off the parameters it was projected to.
    moved: bool,
}

/// Chart parameters of the point halfway along the chord between two boundary
/// samples, given by theirs.
type Between<'a> = &'a dyn Fn((f64, f64), (f64, f64)) -> (f64, f64);

/// How far the boundary runs along one parameter between neighbouring
/// samples, in periods: the seam is met on the way, or the longer way round
/// is the true one, where the samples between say so. A straight edge has
/// none of its own, and may span most of a period. `spent` counts the points
/// read.
struct Way<'a> {
    axis: usize,
    period: f64,
    between: Between<'a>,
    spent: &'a std::cell::Cell<usize>,
}

/// The most points read between the samples of one face.
const MOST_BETWEEN: usize = 8192;

impl Way<'_> {
    fn along(&self, from: (f64, f64), to: (f64, f64)) -> f64 {
        let read = |p: (f64, f64)| if self.axis == 0 { p.0 } else { p.1 };
        let step = (read(to) - read(from)) / self.period;
        step - step.round()
    }

    /// The way from `from` to `to`, halved until no part spans more than an
    /// eighth of the period, and at least `levels` times.
    fn traced(&self, from: (f64, f64), to: (f64, f64), levels: u32, depth: u32) -> Option<f64> {
        if depth == 0 || self.spent.get() >= MOST_BETWEEN {
            return None;
        }
        self.spent.set(self.spent.get() + 1);
        let middle = (self.between)(from, to);
        let halves = [self.along(from, middle), self.along(middle, to)];
        if halves.iter().any(|half| !half.is_finite()) {
            return None;
        }
        if levels <= 1 && halves.iter().all(|half| half.abs() <= 0.125) {
            return Some(halves[0] + halves[1]);
        }
        let first = self.traced(from, middle, levels.saturating_sub(1), depth - 1)?;
        let second = self.traced(middle, to, levels.saturating_sub(1), depth - 1)?;
        Some(first + second)
    }

    /// The whole periods to take off the plain difference of two samples. An
    /// edge with no sample between its ends is read at three points at least.
    fn turns(&self, from: (f64, f64), to: (f64, f64), whole_edge: bool) -> Option<f64> {
        let read = |p: (f64, f64)| if self.axis == 0 { p.0 } else { p.1 };
        let plain = (read(to) - read(from)) / self.period;
        if !whole_edge && plain.abs() <= 0.125 {
            return Some(0.0);
        }
        let traced = self.traced(from, to, if whole_edge { 2 } else { 1 }, 12)?;
        Some((plain - traced).round())
    }
}

/// Lift neighbouring samples by the carrier's periods. `None` unless the way
/// between each two is told, and the loop closes on its first sample without
/// going round the carrier and spans at most one turn, so each slice
/// represents the face once. `junctions` are the samples edges start at.
fn lift(
    samples: &[(f64, f64)],
    junctions: &[usize],
    period: [Option<f64>; 2],
    domain: UvBounds,
    between: Between<'_>,
) -> Option<LiftedLoop> {
    let count = samples.len();
    if count < 3 {
        return None;
    }
    let mut starts = vec![false; count];
    for &at in junctions {
        *starts.get_mut(at)? = true;
    }
    let spent = std::cell::Cell::new(0);
    let mut points: Vec<[f64; 2]> = samples.iter().map(|&(u, v)| [u, v]).collect();
    let mut moved = false;
    let mut bounds = [(0.0, 0.0); 2];
    for (axis, range) in [domain.0, domain.1].into_iter().enumerate() {
        let first = points[0][axis];
        if !points.iter().all(|point| point[axis].is_finite()) {
            return None;
        }
        let mut extent = (first, first);
        if let Some(period) = period[axis] {
            if !points
                .iter()
                .all(|point| (range.0..=range.1).contains(&point[axis]))
            {
                return None;
            }
            let way = Way {
                axis,
                period,
                between,
                spent: &spent,
            };
            let step = |i: usize| {
                let next = (i + 1) % count;
                way.turns(samples[i], samples[next], starts[i] && starts[next])
            };
            let mut turns = 0.0;
            for i in 1..count {
                turns -= step(i - 1)?;
                moved |= turns != 0.0;
                points[i][axis] = f64::mul_add(turns, period, points[i][axis]);
            }
            if turns - step(count - 1)? != 0.0 {
                return None;
            }
        }
        for point in &points {
            extent = (extent.0.min(point[axis]), extent.1.max(point[axis]));
        }
        if let Some(period) = period[axis]
            && extent.1 - extent.0 > period * (1.0 + ISO_EDGE_PARAMETER_TOLERANCE)
        {
            return None;
        }
        bounds[axis] = extent;
    }
    Some(LiftedLoop {
        points: points.into_iter().map(|[u, v]| Point2::new(u, v)).collect(),
        bounds: (bounds[0], bounds[1]),
        moved,
    })
}

/// The area a lifted loop encloses, read about its first point: products of
/// parameters 2^25 from zero round a small loop away.
fn area(points: &[Point2]) -> f64 {
    let Some(&first) = points.first() else {
        return 0.0;
    };
    let twice: f64 = points
        .windows(2)
        .map(|pair| {
            let (a, b) = (pair[0] - first, pair[1] - first);
            a.x() * b.y() - b.x() * a.y()
        })
        .sum();
    0.5 * twice.abs()
}

pub(super) struct LiftedNurbsTrim {
    boundary: UvLoop,
    pockets: Vec<UvLoop>,
    bounds: UvBounds,
    period: [Option<f64>; 2],
}

impl LiftedNurbsTrim {
    /// The face's region with every wire lifted, or `None` when the outer
    /// wire meets no seam (its samples are then their own images), when it or
    /// a hole cannot be lifted, or when a hole lies in no one image of the
    /// region.
    ///
    /// A seam-aligned ruling can move from one end of the native window to
    /// the other without widening the bounds. Use the sample's turn to
    /// decide whether the outline needed lifting.
    pub(super) fn new(
        topo: &Topology,
        face: FaceId,
        outline: &Outline,
        project: &dyn Fn(Point3) -> (f64, f64),
        between: Between<'_>,
        carrier: ClosedCarrier,
        domain: UvBounds,
    ) -> Result<Option<Self>, CheckError> {
        let period = carrier.period;
        let outer = lift(&outline.points, &outline.junctions, period, domain, between);
        let Some(outer) = outer.filter(|outer| outer.moved) else {
            return Ok(None);
        };
        if area(&outer.points) <= DEGENERATE_UV_AREA {
            return Ok(None);
        }
        let mut bounds = outer.bounds;
        let mut boundary = UvLoop::new(outer.points, false, false);
        boundary.mark_junctions(&outline.junctions);
        let mut pockets = Vec::new();
        for (_, (hole, junctions)) in crate::util::face_hole_polygons_curve_sampled_with_junctions(
            topo,
            face,
            &|_| TRIM_SAMPLES,
            TRIM_SAMPLES,
        )? {
            let samples: Vec<_> = hole.into_iter().map(project).collect();
            let Some(hole) = lift(&samples, &junctions, period, domain, between) else {
                return Ok(None);
            };
            // The one image of the hole that lies in the region's window.
            let beside = |axis: usize, (lo, hi): (f64, f64), (from, to): (f64, f64)| {
                let Some(period) = period[axis] else {
                    return Some(0.0);
                };
                let turns = ((f64::midpoint(from, to) - f64::midpoint(lo, hi)) / period).round();
                let slack = period * ISO_EDGE_PARAMETER_TOLERANCE;
                let shift = turns * period;
                (from - slack <= lo + shift && hi + shift <= to + slack).then_some(shift)
            };
            let (Some(du), Some(dv)) = (
                beside(0, hole.bounds.0, bounds.0),
                beside(1, hole.bounds.1, bounds.1),
            ) else {
                return Ok(None);
            };
            let moved = hole.points.iter();
            let moved = moved.map(|p| Point2::new(p.x() + du, p.y() + dv));
            let mut pocket = UvLoop::new(moved.collect(), false, false);
            pocket.mark_junctions(&junctions);
            pockets.push(pocket);
        }
        // Allow seam endpoints projected on slightly different parameters to
        // close the loop, but integrate at most one copy of each.
        if let Some(period) = period[0] {
            bounds.0.1 = bounds.0.1.min(bounds.0.0 + period);
        }
        if let Some(period) = period[1] {
            bounds.1.1 = bounds.1.1.min(bounds.1.0 + period);
        }
        Ok(Some(Self {
            boundary,
            pockets,
            bounds,
            period,
        }))
    }

    pub(super) fn integrate<const AREA_ONLY: bool>(
        self,
        surface: &NurbsSurface,
        rule: IntegrationRule<'_>,
        sign: f64,
        scale: PatchScale,
    ) -> Result<FaceContribution, CheckError> {
        // Each window is back in the knot domain. Quadrature must see the
        // actual knot spans on either side of the seam, since a NURBS
        // evaluator clamps an out-of-domain parameter.
        let windows = |axis: usize, (lo, hi): (f64, f64), (from, to): (f64, f64)| {
            let Some(period) = self.period[axis] else {
                return [Some((lo, hi, 0.0)), None];
            };
            let shift = ((lo - from) / period).floor() * period;
            let seam = to + shift;
            let first = (
                (lo - shift).max(from),
                (hi.min(seam) - shift).min(to),
                shift,
            );
            let second = (from, (from + (hi - seam)).min(to), shift + period);
            [Some(first), (hi > seam).then_some(second)]
        };
        let across = windows(1, self.bounds.1, surface.domain_v());
        let mut sum: Option<FaceContribution> = None;
        let mut total_flux = None;
        for (u0, u1, du) in windows(0, self.bounds.0, surface.domain_u())
            .into_iter()
            .flatten()
        {
            for (v0, v1, dv) in across.into_iter().flatten() {
                let moved = |loop_: &UvLoop| {
                    let mut loop_ = loop_.clone();
                    for p in &mut loop_.points {
                        *p = Point2::new(p.x() - du, p.y() - dv);
                    }
                    loop_
                };
                let boundary = moved(&self.boundary);
                let pockets: Vec<_> = self.pockets.iter().map(moved).collect();
                let flux = std::cell::Cell::new(None);
                let part = integrate_parametric::<_, AREA_ONLY>(
                    surface,
                    (u0, u1),
                    (v0, v1),
                    IntegrationRule {
                        flux: rule.flux.map(|_| &flux),
                        ..rule
                    },
                    sign,
                    &UvTrim::new(Some(&boundary), &pockets, &[], false),
                    scale,
                )?;
                if let Some(sum) = &mut sum {
                    add_contribution(sum, &part);
                    total_flux = total_flux.zip(flux.get()).map(|(a, b)| a + b);
                } else {
                    sum = Some(part);
                    total_flux = flux.get();
                }
            }
        }
        if let Some(flux) = total_flux {
            rule.record_flux(flux);
        }
        sum.ok_or_else(|| CheckError::IntegrationFailed("a face with no window".into()))
    }
}
