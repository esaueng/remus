//! Certified crossings of a line with an analytic carrier.
//!
//! On the line a plane, a quadric or a torus is a polynomial of degree one,
//! two or four in the arc length. Its Bernstein form on the stretch near the
//! face is halved until every part is proven to hold no root or exactly one
//! simple root, each reading charged with the rounding of its coefficients.
//! What cannot be told apart from a tangency is left as a window.

use super::shape::{Frame, Surface};
use remus_math::vec::Vec3;

/// A meeting of the line with a carrier: one proven simple crossing within
/// `lo..hi`, or with no sense a window that may hold any number of them.
#[derive(Clone, Copy, Debug)]
pub(super) struct Root {
    pub(super) lo: f64,
    pub(super) hi: f64,
    /// Whether the line runs along the carrier's own normal.
    pub(super) along: Option<bool>,
}

/// Coefficients in powers of `x` over `-1..=1`, lowest first.
type Powers = [f64; 5];

/// Highest degree of a carrier on a line.
const MOST: usize = 4;

/// Parts of one stretch that may be read.
const PARTS: usize = 4096;

fn square(a: [f64; 2]) -> [f64; 3] {
    [a[0] * a[0], 2.0 * a[0] * a[1], a[1] * a[1]]
}

/// The carrier's polynomial on `m + h x`, its degree and a bound of its
/// error. `size` bounds every number behind the line's own points.
#[allow(clippy::many_single_char_names)]
fn powers(surface: &Surface, from: Vec3, along: Vec3, size: f64) -> Option<(Powers, usize, f64)> {
    let local = |frame: &Frame| {
        let w = from - frame.o;
        [frame.x, frame.y, frame.z].map(|e| [w.dot(e), along.dot(e)])
    };
    let mut out = [0.0; MOST + 1];
    let reach = |frame: &Frame| (from - frame.o).length() + along.length();
    Some(match surface {
        Surface::Plane { o, n, .. } => {
            out[0] = (from - *o).dot(*n);
            out[1] = along.dot(*n);
            (out, 1, 16.0 * f64::EPSILON * size)
        }
        Surface::Cylinder { frame, r } | Surface::Sphere { frame, r } => {
            let axes = local(frame);
            let count = if matches!(surface, Surface::Sphere { .. }) {
                3
            } else {
                2
            };
            for axis in &axes[..count] {
                for (slot, x) in out.iter_mut().zip(square(*axis)) {
                    *slot += x;
                }
            }
            out[0] -= r * r;
            let far = reach(frame) + r;
            (out, 2, 64.0 * f64::EPSILON * far * (size + far))
        }
        Surface::Cone { frame, sin, cos } => {
            let [x, y, z] = local(frame).map(square);
            for k in 0..3 {
                out[k] = (x[k] + y[k]) * sin * sin - z[k] * cos * cos;
            }
            let far = reach(frame);
            (out, 2, 64.0 * f64::EPSILON * far * (size + far))
        }
        Surface::Torus { frame, big, small } => {
            let [x, y, z] = local(frame).map(square);
            let mut q = [0.0; 3];
            for k in 0..3 {
                q[k] = x[k] + y[k] + z[k];
            }
            q[0] += (big - small) * (big + small);
            for i in 0..3 {
                for j in 0..3 {
                    out[i + j] += q[i] * q[j];
                }
                out[i] -= 4.0 * big * big * (x[i] + y[i]);
            }
            let far = reach(frame) + big + small;
            (
                out,
                4,
                1024.0 * f64::EPSILON * far * far * far * (size + far),
            )
        }
        Surface::Nurbs(_) => return None,
    })
}

/// Bernstein coefficients over `0..=1` of a polynomial in powers over
/// `-1..=1`.
fn bernstein(p: &Powers, degree: usize) -> [f64; MOST + 1] {
    const CHOOSE: [[f64; 5]; 5] = [
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0, 0.0, 0.0],
        [1.0, 2.0, 1.0, 0.0, 0.0],
        [1.0, 3.0, 3.0, 1.0, 0.0],
        [1.0, 4.0, 6.0, 4.0, 1.0],
    ];
    // Powers of `s` with `x = 2 s − 1`.
    let mut shifted = [0.0; MOST + 1];
    for k in 0..=degree {
        let mut scale = p[k];
        for _ in 0..k {
            scale *= 2.0;
        }
        for (j, slot) in shifted.iter_mut().enumerate().take(k + 1) {
            let mut term = scale * CHOOSE[k][j];
            for _ in 0..k - j {
                term *= -0.5;
            }
            *slot += term;
        }
    }
    let mut out = [0.0; MOST + 1];
    for i in 0..=degree {
        for k in 0..=i {
            out[i] += CHOOSE[i][k] / CHOOSE[degree][k] * shifted[k];
        }
    }
    out
}

/// Both parts of a Bernstein form cut at `f`.
fn cut(c: &[f64; MOST + 1], degree: usize, f: f64) -> [[f64; MOST + 1]; 2] {
    let (mut low, mut high, mut line) = ([0.0; MOST + 1], [0.0; MOST + 1], *c);
    for k in 0..=degree {
        low[k] = line[0];
        high[degree - k] = line[degree - k];
        for i in 0..degree - k {
            line[i] += (line[i + 1] - line[i]) * f;
        }
    }
    [low, high]
}

/// The signed distance of a point to a carrier; to the outer sheet of a
/// spindle torus.
fn signed(surface: &Surface, p: Vec3) -> f64 {
    let split = |frame: &Frame| {
        let w = p - frame.o;
        (w.dot(frame.x).hypot(w.dot(frame.y)), w.dot(frame.z))
    };
    match surface {
        Surface::Plane { o, n, .. } => (p - *o).dot(*n),
        Surface::Cylinder { frame, r } => split(frame).0 - r,
        Surface::Sphere { frame, r } => (p - frame.o).length() - r,
        Surface::Cone { frame, sin, cos } => {
            let (rho, z) = split(frame);
            rho * sin - z * cos
        }
        Surface::Torus { frame, big, small } => {
            let (rho, z) = split(frame);
            (rho - big).hypot(z) - small
        }
        Surface::Nurbs(_) => f64::NAN,
    }
}

/// Close in on the one crossing within `off` of `t` by the carrier's own
/// distance, whose rounding does not grow with the carrier's degree. A
/// change of its sign proves the narrower place.
fn polish(
    surface: &Surface,
    from: Vec3,
    unit: Vec3,
    (t, off): (f64, f64),
    rising: bool,
    size: f64,
) -> (f64, f64) {
    let value = |t: f64| {
        let d = signed(surface, from + unit * t);
        if rising { d } else { -d }
    };
    let error = 32.0 * f64::EPSILON * size;
    let mut at = t;
    let step = (1e-3 * off).max(1e-6 * size.min(1.0)).min(off);
    for _ in 0..4 {
        let slope = (value(at + step) - value(at - step)) / (2.0 * step);
        let next = at - value(at) / slope;
        if !next.is_finite() || (next - t).abs() > off {
            break;
        }
        at = next;
    }
    for near in std::iter::successors(Some(4.0 * error), |near| Some(near * 4.0)) {
        if near >= off {
            break;
        }
        let (low, high) = (at - near, at + near);
        if low >= t - off && high <= t + off && value(low) < -error && value(high) > error {
            return (at, near);
        }
    }
    (t, off)
}

/// The Bernstein form over `from..=to` of one over `0..=1`.
fn within(c: &[f64; MOST + 1], degree: usize, from: f64, to: f64) -> [f64; MOST + 1] {
    let tail = cut(c, degree, from)[1];
    let f = if from < 1.0 {
        (to - from) / (1.0 - from)
    } else {
        1.0
    };
    cut(&tail, degree, f)[0]
}

/// Every meeting of `from + t·unit`, `lo <= t <= hi`, with the carrier. The
/// ends must be clear of it. `None` when the budget runs out.
#[allow(clippy::many_single_char_names)]
pub(super) fn meetings(
    surface: &Surface,
    from: Vec3,
    unit: Vec3,
    (lo, hi): (f64, f64),
    size: f64,
) -> Option<Vec<Root>> {
    let (m, h) = (lo.midpoint(hi), 0.5 * (hi - lo));
    let (powers, degree, error) = powers(surface, from + unit * m, unit * h, size)?;
    let whole = bernstein(&powers, degree);
    let grain = 8.0 * f64::EPSILON * (size + lo.abs() + hi.abs());
    let at = |s: f64| lo + (hi - lo) * s;
    let mut found: Vec<Root> = Vec::new();
    let mut stack = vec![(whole, 0.0_f64, 1.0_f64)];
    let mut parts = 0;
    while let Some((c, a, b)) = stack.pop() {
        parts += 1;
        if parts > PARTS {
            return None;
        }
        let c_ = &c[..=degree];
        if c_.iter().all(|&x| x > error) || c_.iter().all(|&x| x < -error) {
            continue;
        }
        let steps = |k: usize| c[k + 1] - c[k];
        let rising = (0..degree).all(|k| steps(k) > 2.0 * error);
        let falling = (0..degree).all(|k| steps(k) < -2.0 * error);
        if rising || falling {
            let (first, last) = (c[0], c[degree]);
            if first.abs() > error && last.abs() > error {
                if (first > 0.0) == (last > 0.0) {
                    continue;
                }
                let s = bisect(&c, degree);
                // The slope beside the root, not the least over the part.
                let (mut low, mut high) = (0.0_f64, 1.0_f64);
                let mut spread = 1.0_f64;
                for _ in 0..6 {
                    let near = within(&c, degree, low, high);
                    let least = (0..degree)
                        .map(|k| (near[k + 1] - near[k]).abs())
                        .fold(f64::INFINITY, f64::min);
                    #[allow(clippy::cast_precision_loss)]
                    let slope = (least - 2.0 * error) * degree as f64 / (high - low);
                    if slope <= 0.0 {
                        break;
                    }
                    let next = 2.0 * error / slope + 8.0 * f64::EPSILON;
                    if next >= spread {
                        break;
                    }
                    let settled = next > 0.5 * spread;
                    spread = next;
                    // A stretch too short measures only rounding.
                    let half = (4.0 * spread).max(1e-6);
                    (low, high) = ((s - half).max(0.0), (s + half).min(1.0));
                    if settled {
                        break;
                    }
                }
                let t = at(a + (b - a) * s);
                let off = spread * (b - a) * (hi - lo) + grain;
                let (t, off) = polish(surface, from, unit, (t, off), rising, size);
                found.push(Root {
                    lo: t - off,
                    hi: t + off,
                    along: Some(rising),
                });
                continue;
            }
        }
        let window = Root {
            lo: at(a) - grain,
            hi: at(b) + grain,
            along: None,
        };
        if c_.iter().all(|x| x.abs() <= 8.0 * error) || (b - a) * (hi - lo) <= 1e-11_f64.max(grain)
        {
            found.push(window);
            continue;
        }
        // Cut where the carrier is clear of the line, so that a root is
        // never on the border of two parts.
        let chosen = [0.5, 0.4375, 0.5625, 0.375, 0.625, 0.25, 0.75]
            .into_iter()
            .map(|f| (f, cut(&c, degree, f)))
            .max_by(|(_, p), (_, q)| {
                let clear = |x: f64| if x.abs() > 4.0 * error { 1.0 } else { x.abs() };
                // The first of equals, not the last.
                clear(p[1][0])
                    .total_cmp(&clear(q[1][0]))
                    .then(std::cmp::Ordering::Greater)
            });
        let Some((f, [low, high])) = chosen else {
            found.push(window);
            continue;
        };
        let mid = a + (b - a) * f;
        stack.push((high, mid, b));
        stack.push((low, a, mid));
    }
    // Parts come in order; windows that touch are one.
    let mut out: Vec<Root> = Vec::with_capacity(found.len());
    for root in found {
        if let Some(last) = out.last_mut()
            && (last.along.is_none() || root.along.is_none())
            && root.lo <= last.hi + 4.0 * grain
        {
            last.hi = last.hi.max(root.hi);
            last.lo = last.lo.min(root.lo);
            last.along = None;
            continue;
        }
        out.push(root);
    }
    Some(out)
}

/// The root of a monotone form with a change of sign.
fn bisect(c: &[f64; MOST + 1], degree: usize) -> f64 {
    let value = |s: f64| cut(c, degree, s)[1][0];
    let up = c[degree] > 0.0;
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    // The chord's root first, then halves: monotone forms close in fast.
    for step in 0..80 {
        let (a, b) = (value(lo), value(hi));
        let mut s = lo.midpoint(hi);
        if step % 3 != 2 && (b - a).abs() > 0.0 {
            let chord = lo - a * (hi - lo) / (b - a);
            if chord > lo && chord < hi {
                s = chord;
            }
        }
        if s <= lo || s >= hi {
            break;
        }
        if (value(s) > 0.0) == up {
            hi = s;
        } else {
            lo = s;
        }
        if hi - lo <= 2.0 * f64::EPSILON {
            break;
        }
    }
    let (a, b) = (value(lo).abs(), value(hi).abs());
    if a < b { lo } else { hi }
}

/// The crossings within a window by the carrier's own distance, its slope
/// and the most it bends: every part is clear of the carrier, or meets it
/// once at a slope that keeps its sign. `None` when a part is neither.
pub(super) fn resolve(
    surface: &Surface,
    from: Vec3,
    unit: Vec3,
    window: (f64, f64),
    size: f64,
) -> Option<Vec<Root>> {
    let error = 64.0 * f64::EPSILON * size;
    let value = |t: f64| signed(surface, from + unit * t);
    let mut found = Vec::new();
    let mut stack = vec![window];
    let mut work = 0;
    while let Some((lo, hi)) = stack.pop() {
        work += 1;
        let (t, h) = (lo.midpoint(hi), 0.5 * (hi - lo));
        let (slope, bend) = slope(surface, from + unit * t, unit)?;
        if !(slope.is_finite() && bend.is_finite()) || work > 512 || h <= 1e-12 {
            return None;
        }
        // Over a part short beside the radii the bound at most doubles.
        if h * bend <= 0.1 {
            if value(t).abs() - error > slope.abs() * h + bend * h * h {
                continue;
            }
            if slope.abs() > 2.0 * bend * h + 1e-12 {
                let (first, last) = (value(lo), value(hi));
                if first.abs() <= error || last.abs() <= error {
                    return None;
                }
                if (first > 0.0) != (last > 0.0) {
                    let rising = last > 0.0;
                    let (t, off) = polish(surface, from, unit, (t, h), rising, size);
                    found.push(Root {
                        lo: t - off,
                        hi: t + off,
                        along: Some(rising),
                    });
                }
                continue;
            }
        }
        // Part it where it is clear of the carrier.
        let cut = [0.5, 0.4375, 0.5625, 0.375, 0.625]
            .into_iter()
            .map(|f| lo + (hi - lo) * f)
            .find(|&t| value(t).abs() > 2.0 * error)?;
        stack.push((cut, hi));
        stack.push((lo, cut));
    }
    Some(found)
}

/// The slope of [`signed`] along the line, and a bound of its second
/// derivative there.
fn slope(surface: &Surface, p: Vec3, unit: Vec3) -> Option<(f64, f64)> {
    let radial = |frame: &Frame| {
        let w = p - frame.o;
        let (x, y) = (w.dot(frame.x), w.dot(frame.y));
        let rho = x.hypot(y);
        let turn = (x * unit.dot(frame.x) + y * unit.dot(frame.y)) / rho;
        (rho, turn, w.dot(frame.z), unit.dot(frame.z))
    };
    Some(match surface {
        Surface::Cylinder { frame, .. } => {
            let (rho, turn, _, _) = radial(frame);
            (turn, 1.0 / rho)
        }
        Surface::Sphere { frame, .. } => {
            let w = p - frame.o;
            (w.dot(unit) / w.length(), 1.0 / w.length())
        }
        Surface::Cone { frame, sin, cos } => {
            let (rho, turn, _, rise) = radial(frame);
            (turn * sin - rise * cos, 1.0 / rho)
        }
        Surface::Torus { frame, big, .. } => {
            let (rho, turn, z, rise) = radial(frame);
            let out = rho - big;
            let s = out.hypot(z);
            ((out * turn + z * rise) / s, 1.0 / s + 1.0 / rho)
        }
        Surface::Plane { .. } | Surface::Nurbs(_) => return None,
    })
}
