//! A torus band's rims read on their own edge curves.
//!
//! [`integrate_torus_tube_band`](super::integrate_torus_tube_band) sweeps,
//! at every abscissa of the angle its rims wrap, between the two rims' other
//! angles. Read off the sampled outline, those limits are chords in the
//! `(u, v)` chart: a fitted section rim (a plane cutting the tube) bows
//! between its samples, so the band's vector area misses the planar face it
//! closes against by the chords' sagittas, and every measure of the solid
//! then depends on the point it is taken about.
//!
//! Here each rim is read where it lies: the edge parameter at which the rim
//! reaches the abscissa's wrapped angle is bracketed between two of the
//! edge's own samples and solved for, and the other angle read at that point.
//! The band then ends on the same curves its neighbours are bounded by.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::ToroidalSurface;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::wire::WireId;

use crate::CheckError;

/// The samples each edge of a rim is cut into before bracketing, besides the
/// knot spans a NURBS edge is cut along.
const EDGE_SAMPLES: usize = 128;

/// A solve that fails to converge leaves the sampled limits in force.
const MAX_ITERATIONS: usize = 64;
const ANGLE_ERROR: f64 = 64.0 * f64::EPSILON;

/// Bound the allocation before adding the eight probes per knot span.
const MAX_KNOTS: usize = 2048;

/// A stretch of one rim edge between two consecutive samples.
struct Segment {
    edge: usize,
    /// Edge parameters at the stretch's ends.
    t: (f64, f64),
    /// `(wrapped, other)` angles at those ends, as sampled.
    ends: ((f64, f64), (f64, f64)),
    /// Start of the wrapped-angle interval the stretch covers, in `[0, 2π)`.
    lo: f64,
    /// Its length; the stretch covers `[lo, lo + len]` modulo `2π`.
    len: f64,
}

/// The two rims of a torus band, read on their edge curves.
pub(super) struct ExactRims<'a> {
    torus: &'a ToroidalSurface,
    wraps_tube: bool,
    resolution: f64,
    edges: Vec<&'a NurbsCurve>,
    /// Per rim, its stretches sorted on `lo`.
    rims: Vec<Vec<Segment>>,
}

/// `angle` brought into `(-π, π]`.
fn wrap_pi(angle: f64) -> f64 {
    use std::f64::consts::{PI, TAU};
    let wrapped = (angle + PI).rem_euclid(TAU) - PI;
    if wrapped <= -PI {
        wrapped + TAU
    } else {
        wrapped
    }
}

impl<'a> ExactRims<'a> {
    /// The rims `wires` of a band on `torus` whose rims wrap the tube angle
    /// (`wraps_tube`) or the major angle. `None` when an edge's parameter
    /// range or a sample cannot be read, or the rims need more than
    /// [`MAX_KNOTS`] knots per rim, which leaves the band on its sampled outline.
    ///
    /// # Errors
    ///
    /// Missing topology.
    pub(super) fn new(
        topo: &'a Topology,
        torus: &'a ToroidalSurface,
        wires: [WireId; 2],
        wraps_tube: bool,
    ) -> Result<Option<Self>, CheckError> {
        // At adjacent representable parameters the residual includes
        // world-coordinate rounding divided by the local angular radius.
        // Keep the normal stop tight and use this bound only at exhaustion.
        let center = torus
            .center()
            .0
            .into_iter()
            .map(f64::abs)
            .fold(0.0, f64::max);
        let radius = if wraps_tube {
            torus.minor_radius()
        } else {
            torus.major_radius() - torus.minor_radius()
        };
        let resolution = ANGLE_ERROR * (1.0 + (center + torus.major_radius()) / radius);
        if !resolution.is_finite() || resolution < ANGLE_ERROR {
            return Ok(None);
        }
        let mut rims = Self {
            torus,
            wraps_tube,
            resolution: resolution.min(1e-8),
            edges: Vec::new(),
            rims: Vec::with_capacity(2),
        };
        // Only a pair of closed, whole spline sections. In particular,
        // analytic circles and split rims keep their original quadrature.
        for wire in wires {
            let [oriented] = topo.wire(wire)?.edges() else {
                return Ok(None);
            };
            let edge = topo.edge(oriented.edge())?;
            let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
                return Ok(None);
            };
            let (lo, hi) = curve.domain();
            if edge.start() != edge.end()
                || edge
                    .trim()
                    .is_some_and(|trim| trim != (lo, hi) && trim != (hi, lo))
                || curve.knots().len() > MAX_KNOTS
                || !(lo.is_finite() && hi.is_finite() && hi > lo)
            {
                return Ok(None);
            }
            rims.edges.push(curve);
        }
        for (index, curve) in rims.edges.iter().enumerate() {
            let (lo, hi) = curve.domain();
            let params = crate::util::nurbs_span_parameters(curve, lo, hi, EDGE_SAMPLES);
            let mut segments = Vec::with_capacity(params.len());
            let mut previous: Option<(f64, (f64, f64))> = None;
            let mut winding = 0.0_f64;
            for t in params {
                let Some(angles) = rims.angles(index, t) else {
                    return Ok(None);
                };
                if let Some((t0, first)) = previous {
                    let delta = wrap_pi(angles.0 - first.0);
                    if delta * winding < 0.0 || delta.abs() >= std::f64::consts::FRAC_PI_2 {
                        return Ok(None);
                    }
                    if delta == 0.0 {
                        if wrap_pi(angles.1 - first.1).abs() > ANGLE_ERROR {
                            return Ok(None);
                        }
                    } else {
                        winding += delta;
                        let lo = if delta > 0.0 { first.0 } else { angles.0 };
                        segments.push(Segment {
                            edge: index,
                            t: (t0, t),
                            ends: (first, angles),
                            lo: lo.rem_euclid(std::f64::consts::TAU),
                            len: delta.abs(),
                        });
                    }
                }
                previous = Some((t, angles));
            }
            if (winding.abs() - std::f64::consts::TAU).abs() > 1e-6 {
                return Ok(None);
            }
            segments.compact_sort_by(|a, b| a.lo.total_cmp(&b.lo));
            rims.rims.push(segments);
        }
        Ok(Some(rims))
    }

    /// `(wrapped, other)` angles of edge `edge` at parameter `t`.
    fn angles(&self, edge: usize, t: f64) -> Option<(f64, f64)> {
        let point = self.edges[edge].evaluate(t);
        let (u, v) = self.torus.project_point(point);
        let (wrapped, other) = if self.wraps_tube { (v, u) } else { (u, v) };
        (wrapped.is_finite() && other.is_finite()).then_some((wrapped, other))
    }

    /// The other angle of rim `rim` where it reaches wrapped angle `key`, in
    /// the turn nearest `near`. `None` when no stretch of the rim brackets
    /// `key` or the rim cannot be evaluated there; the caller keeps its
    /// sampled reading.
    pub(super) fn other_at(&self, rim: usize, key: f64, near: f64) -> Option<f64> {
        use std::f64::consts::TAU;
        let segments = &self.rims[rim];
        let query = key.rem_euclid(TAU);
        let covers = |segment: &Segment| (query - segment.lo).rem_euclid(TAU) <= segment.len;
        let index = segments.partition_point(|segment| segment.lo <= query);
        let candidate = if index == 0 {
            segments.len() - 1
        } else {
            index - 1
        };
        let segment = &segments[candidate];
        if !covers(segment) {
            return None;
        }
        let other = self.solve(segment, key)?;
        Some(other + TAU * ((near - other) / TAU).round())
    }

    /// The other angle at the point of `segment` whose wrapped angle is
    /// `key`, by a bracketed Illinois solve on the edge parameter.
    fn solve(&self, segment: &Segment, key: f64) -> Option<f64> {
        let residual = |t: f64| {
            self.angles(segment.edge, t)
                .map(|(wrapped, other)| (wrap_pi(wrapped - key), other))
        };
        let (mut a, mut b) = segment.t;
        let ((key_a, other_a), (key_b, other_b)) = segment.ends;
        let (mut fa, mut fb) = (wrap_pi(key_a - key), wrap_pi(key_b - key));
        if fa == 0.0 {
            return Some(other_a);
        }
        if fb == 0.0 {
            return Some(other_b);
        }
        if fa.signum() == fb.signum() {
            return None;
        }
        if fa.abs() <= ANGLE_ERROR {
            return Some(other_a);
        }
        if fb.abs() <= ANGLE_ERROR {
            return Some(other_b);
        }
        let mut best = if fa.abs() < fb.abs() {
            (fa.abs(), other_a)
        } else {
            (fb.abs(), other_b)
        };
        for _ in 0..MAX_ITERATIONS {
            // Illinois: the secant within the bracket, the retained end's
            // residual halved whenever the same end is kept twice, so the
            // bracket closes from both sides.
            let secant = b - fb * (b - a) / (fb - fa);
            let c = if secant.is_finite() && secant > a.min(b) && secant < a.max(b) {
                secant
            } else {
                f64::midpoint(a, b)
            };
            // The bracket is down to adjacent floats.
            if c <= a.min(b) || c >= a.max(b) {
                return (best.0 <= self.resolution).then_some(best.1);
            }
            let (fc, other_c) = residual(c)?;
            if fc.abs() < best.0 {
                best = (fc.abs(), other_c);
            }
            // An angle resolves no finer than a few roundings of `π`; past
            // that a limit moves the band by less than its own rounding.
            if fc.abs() <= ANGLE_ERROR {
                return Some(other_c);
            }
            if fc.signum() == fb.signum() {
                fa *= 0.5;
            } else {
                a = b;
                fa = fb;
            }
            b = c;
            fb = fc;
        }
        None
    }
}

/// Apply the two displacements to the original signed span without
/// reducing the result modulo a turn. At a branch disagreement either
/// the sampled or the fitted boundary could be inverted.
pub(super) fn corrected(sampled: (f64, f64), (a, b): (f64, f64)) -> Option<(f64, f64)> {
    let span = sampled.1 + (b - a);
    (span * sampled.1 > 0.0 && span.abs() < std::f64::consts::TAU).then_some((sampled.0 + a, span))
}

/// On each interval between successive rim knots the two sampled
/// angles vary linearly. Lift their increments onto the same turn. If
/// their difference crosses a multiple of a turn the chord outline
/// cannot safely be used, even if a solve elsewhere misses its bracket.
pub(super) fn chords_clear(first: (f64, f64), last: (f64, f64)) -> bool {
    let start = (first.1 - first.0).rem_euclid(std::f64::consts::TAU);
    let end = start + (wrap_pi(last.1 - first.1) - wrap_pi(last.0 - first.0));
    start > 0.0 && end > 0.0 && end < std::f64::consts::TAU
}

#[cfg(test)]
mod tests {
    use super::{chords_clear, corrected};
    use std::f64::consts::TAU;

    #[test]
    fn crossed_chords_never_supply_the_fallback() {
        for d in [-1e-6, 1e-6] {
            assert!(!chords_clear((0., d), (0., -d)));
            assert!(!chords_clear((0., d), (0., 0.)));
            assert!(chords_clear((TAU - 0.01, TAU - 0.01 + d), (0.01, 0.01 + d)));
        }
    }

    #[test]
    fn paired_corrections_preserve_the_turn() {
        for sign in [-1.0, 1.0] {
            let thin = (1.0, sign * 1e-6);
            let wide = (1.0, sign * (TAU - 1e-6));
            assert_eq!(corrected(thin, (sign * 2e-6, 0.0)), None);
            assert_eq!(corrected(wide, (0.0, sign * 2e-6)), None);
            assert_eq!(
                corrected(thin, (0.0, sign * 1e-6)),
                Some((1.0, sign * 2e-6))
            );
        }
    }
}
