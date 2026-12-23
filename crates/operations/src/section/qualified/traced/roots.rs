//! Where an edge crosses the cutting plane. Every crossing is isolated in
//! its own bracket, or the edge is refused: lines and conics in closed form,
//! rational splines by the sign variations of their Bernstein coefficients.

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;

use super::super::{Result, TAU, unsupported};

/// Subdivision depth below one Bézier span. A pair of roots still together
/// there is within rounding of a tangency.
const MAX_DEPTH: u8 = 40;
/// Bernstein subdivisions on one edge.
const MAX_SPLITS: usize = 4096;

/// One crossing: the curve parameter, and whether the height rises there as
/// the parameter runs from the edge's start to its end.
#[derive(Clone, Copy, Debug)]
pub(super) struct Root {
    pub t: f64,
    pub rises: bool,
}

/// What an edge's crossings are decided against: the side of the plane each
/// end vertex is on (`true` above), and whether that end lies on the plane
/// within `band`, where the side is the caller's limit and not measured.
#[derive(Clone, Copy)]
pub(super) struct Ends {
    pub above: [bool; 2],
    pub on: [bool; 2],
    pub band: f64,
}

/// Every crossing of an edge, by whether it stands at an end on the plane.
#[derive(Default)]
pub(super) struct Crossings {
    pub interior: Vec<Root>,
    /// Crossings at the start and at the end, by whether the height rises.
    pub ends: [Option<bool>; 2],
}

impl Crossings {
    /// Close the count: `inner` holds the sides the curve leaves its ends on.
    fn finish(mut self, ends: Ends, inner: [bool; 2]) -> Result<Self> {
        let mut above = ends.above[0];
        if inner[0] != above {
            self.ends[0] = Some(inner[0]);
            above = inner[0];
        }
        for root in &self.interior {
            if root.rises == above {
                return Err(unsupported("unresolved section edge crossing"));
            }
            above = root.rises;
        }
        if above != inner[1] {
            return Err(unsupported("unresolved section edge crossing"));
        }
        if ends.above[1] != above {
            self.ends[1] = Some(ends.above[1]);
        }
        Ok(self)
    }
}

/// Crossings of a straight edge with end heights `heights`.
pub(super) fn line(heights: [f64; 2], ends: Ends) -> Result<Crossings> {
    let inner = match ends.on {
        [true, true] if ends.above[0] == ends.above[1] => return Ok(Crossings::default()),
        [true, true] => return Err(unsupported("unresolved in-plane section edge")),
        [true, false] => [ends.above[1]; 2],
        [false, true] => [ends.above[0]; 2],
        [false, false] => ends.above,
    };
    let mut found = Crossings::default();
    if inner[0] != inner[1] {
        found.interior.push(Root {
            t: heights[0] / (heights[0] - heights[1]),
            rises: inner[1],
        });
    }
    found.finish(ends, inner)
}

/// Crossings of a conic arc whose height is `mean + x cos t + y sin t` over
/// the parameters `from` to `to`, in the order the edge runs.
pub(super) fn conic(
    mean: f64,
    x: f64,
    y: f64,
    (from, to): (f64, f64),
    ends: Ends,
) -> Result<Crossings> {
    let amplitude = x.hypot(y);
    let band = ends.band;
    if !(mean.is_finite() && amplitude.is_finite()) {
        return Err(unsupported("nonfinite section edge"));
    }
    if (to - from).abs() > TAU * (1. + 1e-9) {
        return Err(unsupported("section edge overlaps itself"));
    }
    if mean.abs() + amplitude <= 4. * band {
        return Err(unsupported("curved section edge in the cutting plane"));
    }
    let direction = (to - from).signum();
    let (low, high) = (from.min(to), from.max(to));
    let phase = y.atan2(x);
    let slope = |t: f64| (y * t.cos() - x * t.sin()) * direction;
    // The side just inside an end on the plane is the side its slope leads
    // to, once the slope outweighs the curvature over the unresolved height.
    let mut inner = ends.above;
    let mut margin = [0.; 2];
    for i in 0..2 {
        if ends.on[i] {
            let d = slope([from, to][i]);
            if d.is_nan() || d * d < 64. * band * amplitude {
                return Err(unsupported("section edge touches the plane at its end"));
            }
            inner[i] = (d > 0.) == (i == 0);
            margin[i] = 4. * band / d.abs();
        }
    }
    let mut found = Crossings::default();
    let gap = amplitude - mean.abs();
    if gap.abs() <= 2. * band {
        // The one near-contact is where the height comes nearest to zero.
        let at = if mean > 0. {
            phase + std::f64::consts::PI
        } else {
            phase
        };
        let reach = 4. * (band / amplitude).sqrt();
        let lifted = at + ((low - reach - at) / TAU).ceil() * TAU;
        if lifted <= high + reach {
            return Err(unsupported("cutting plane touches a section edge"));
        }
    } else if gap > 0. {
        let half = (-mean / amplitude).acos();
        let (cut_low, cut_high) = if direction > 0. {
            (low + margin[0], high - margin[1])
        } else {
            (low + margin[1], high - margin[0])
        };
        for root in [phase - half, phase + half] {
            // An arc spans one turn at most, so a root is lifted into it once.
            let t = root + ((cut_low - root) / TAU).ceil() * TAU;
            if t < cut_high {
                found.interior.push(Root {
                    t,
                    rises: slope(t) > 0.,
                });
            }
        }
        if found.interior.len() == 2
            && (found.interior[0].t > found.interior[1].t) == (direction > 0.)
        {
            found.interior.swap(0, 1);
        }
    }
    found.finish(ends, inner)
}

fn split(b: &[f64], at: f64) -> (Vec<f64>, Vec<f64>) {
    let mut row = b.to_vec();
    let (mut left, mut right) = (Vec::with_capacity(b.len()), Vec::with_capacity(b.len()));
    while let (Some(&first), Some(&last)) = (row.first(), row.last()) {
        left.push(first);
        right.push(last);
        row = row.windows(2).map(|w| w[0] + (w[1] - w[0]) * at).collect();
    }
    right.reverse();
    (left, right)
}

fn value(b: &[f64], at: f64) -> f64 {
    let mut row = b.to_vec();
    while row.len() > 1 {
        for i in 1..row.len() {
            row[i - 1] += (row[i] - row[i - 1]) * at;
        }
        row.pop();
    }
    row.first().copied().unwrap_or(f64::NAN)
}

/// Sign changes among the coefficients outside the band.
fn variations(b: &[f64], band: f64) -> usize {
    let mut last = 0.;
    let mut count = 0;
    for &c in b.iter().filter(|c| c.abs() > band) {
        if last * c < 0. {
            count += 1;
        }
        last = c;
    }
    count
}

struct Isolator<'a> {
    band: f64,
    splits: usize,
    roots: &'a mut Vec<Root>,
}

impl Isolator<'_> {
    /// Isolate the roots of `b` on `[lo, hi]`, whose end coefficients are
    /// both outside the band.
    fn run(&mut self, b: &[f64], lo: f64, hi: f64, depth: u8) -> Result<()> {
        let unresolved = || unsupported("cutting plane touches a section edge");
        let (Some(&first), Some(&last)) = (b.first(), b.last()) else {
            return Err(unresolved());
        };
        let clear = b.iter().all(|c| c.abs() > self.band);
        match variations(b, self.band) {
            0 if clear => return Ok(()),
            1 if clear || first * last < 0. && one_sided(b, self.band) => {
                self.roots.push(Root {
                    t: refine(b, lo, hi),
                    rises: last > 0.,
                });
                return Ok(());
            }
            _ => {}
        }
        self.splits += 1;
        if depth >= MAX_DEPTH || self.splits > MAX_SPLITS {
            return Err(unresolved());
        }
        for at in [0.5, 0.4375, 0.578_125, 0.390_625] {
            let (left, right) = split(b, at);
            if left.last().is_some_and(|c| c.abs() > self.band) {
                let mid = lo + (hi - lo) * at;
                self.run(&left, lo, mid, depth + 1)?;
                return self.run(&right, mid, hi, depth + 1);
            }
        }
        Err(unresolved())
    }
}

/// With one change among the clear coefficients, whether every coefficient
/// in the band stands beside the change: any sign there keeps one variation.
fn one_sided(b: &[f64], band: f64) -> bool {
    let clear: Vec<usize> = (0..b.len()).filter(|&i| b[i].abs() > band).collect();
    clear
        .windows(2)
        .all(|w| w[1] == w[0] + 1 || b[w[0]] * b[w[1]] < 0. && w[1] == w[0] + 2)
}

/// The one root of `b` in the bracket, by regula falsi kept inside it.
fn refine(b: &[f64], lo: f64, hi: f64) -> f64 {
    let (mut a, mut c) = (0., 1.);
    let (mut fa, mut fc) = (b[0], b[b.len() - 1]);
    for i in 0..200 {
        if c - a <= 2. * f64::EPSILON {
            break;
        }
        let secant = a + (c - a) * (fa / (fa - fc));
        // Every third step halves, so the bracket always closes.
        let at = if i % 3 == 2 || !(secant > a && secant < c) {
            a + (c - a) * 0.5
        } else {
            secant
        };
        let f = value(b, at);
        if f == 0. {
            return lo + (hi - lo) * at;
        }
        if f * fa > 0. {
            (a, fa) = (at, f);
        } else {
            (c, fc) = (at, f);
        }
    }
    let at = if fa.abs() < fc.abs() { a } else { c };
    lo + (hi - lo) * at
}

/// Crossings of a positively weighted rational spline over the parameters
/// `from` to `to`. `height` measures its control points.
pub(super) fn spline(
    curve: &NurbsCurve,
    (from, to): (f64, f64),
    ends: Ends,
    height: impl Fn(remus_math::vec::Point3) -> f64,
) -> Result<Crossings> {
    let forward = from < to;
    let (low, high) = (from.min(to), from.max(to));
    let weights = curve.weights();
    let heaviest = weights.iter().copied().fold(0., f64::max);
    if !weights
        .iter()
        .all(|w| w.is_finite() && *w > heaviest * 1e-6)
    {
        return Err(unsupported("unqualified section edge weights"));
    }
    // The numerator w(t) h(t), over the trimmed part of each knot span.
    let mut spans: Vec<(Vec<f64>, f64, f64)> = Vec::new();
    for segment in curve_to_bezier_segments(curve)? {
        let (a, b) = segment.domain();
        if b <= low || a >= high || b <= a {
            continue;
        }
        let mut row: Vec<f64> = segment
            .control_points()
            .iter()
            .zip(segment.weights())
            .map(|(p, w)| height(*p) * (w / heaviest))
            .collect();
        if !row.iter().all(|c| c.is_finite()) {
            return Err(unsupported("nonfinite section edge"));
        }
        let (mut lo, mut hi) = (a, b);
        if hi > high {
            row = split(&row, (high - lo) / (hi - lo)).0;
            hi = high;
        }
        if lo < low {
            row = split(&row, (low - lo) / (hi - lo)).1;
            lo = low;
        }
        spans.push((row, lo, hi));
    }
    if spans.is_empty() {
        return Err(unsupported("empty section edge"));
    }
    let band = ends.band;
    if spans
        .iter()
        .flat_map(|s| &s.0)
        .all(|c| c.abs() <= 4. * band)
    {
        return Err(unsupported("curved section edge in the cutting plane"));
    }
    // A span end in the band is a crossing at that knot, or the edge's own
    // end on the plane. Its height is then `t` or `1 - t` times the spline
    // of the other coefficients, which must leave the plane there at once.
    let touching = || unsupported("cutting plane touches a section edge");
    let last = spans.len() - 1;
    let (mut roots, mut sides) = (Vec::new(), Vec::with_capacity(2 * spans.len()));
    let mut isolator_splits = 0;
    let mut pieces = Vec::with_capacity(spans.len());
    for (row, lo, hi) in &spans {
        let n = row.len() - 1;
        let head = row[0].abs() <= band;
        let tail = row[n].abs() <= band;
        let mut b = row.clone();
        if head {
            b = (1..b.len())
                .map(|i| b[i] * (b.len() - 1) as f64 / i as f64)
                .collect();
        }
        if tail {
            let m = b.len() - 1;
            b = (0..m).map(|i| b[i] * m as f64 / (m - i) as f64).collect();
        }
        let (Some(&first), Some(&end)) = (b.first(), b.last()) else {
            return Err(touching());
        };
        if first.abs() <= 8. * band || end.abs() <= 8. * band {
            return Err(touching());
        }
        sides.push((first > 0., head));
        sides.push((end > 0., tail));
        pieces.push((b, *lo, *hi));
    }
    for (i, (b, lo, hi)) in pieces.iter().enumerate() {
        if i > 0 {
            let ((before, tail), (after, head)) = (sides[2 * i - 1], sides[2 * i]);
            if tail != head {
                return Err(touching());
            }
            if before != after {
                if !tail {
                    return Err(touching());
                }
                roots.push(Root {
                    t: *lo,
                    rises: after,
                });
            } else if tail {
                return Err(touching());
            }
        }
        let mut isolator = Isolator {
            band,
            splits: isolator_splits,
            roots: &mut roots,
        };
        isolator.run(b, *lo, *hi, 0)?;
        isolator_splits = isolator.splits;
    }
    let mut inner = [sides[0].0, sides[2 * last + 1].0];
    let mut on = [sides[0].1, sides[2 * last + 1].1];
    if !forward {
        inner.swap(0, 1);
        on.swap(0, 1);
        roots.reverse();
        for root in &mut roots {
            root.rises = !root.rises;
        }
    }
    for i in 0..2 {
        // A vertex off the plane with its curve's end in the band is a gap
        // the two readings disagree about.
        if !ends.on[i] && (on[i] || inner[i] != ends.above[i]) {
            return Err(touching());
        }
    }
    Crossings {
        interior: roots,
        ends: [None, None],
    }
    .finish(ends, inner)
}
