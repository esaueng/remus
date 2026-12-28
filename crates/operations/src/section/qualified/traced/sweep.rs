//! A spline wall: a profile swept straight along one vector.
//!
//! Seen along the sweep the wall is its profile, a plane curve. A plane
//! across the sweep cuts the wall in that same curve, every point moved along
//! the sweep until it is on the plane: an affine image, so its control points
//! are the profile's, moved the same way. Nothing is fitted.

use std::cmp::Ordering;
use std::rc::Rc;

use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};

use super::super::{Point3, Result, Vec3, unsupported};
use super::Plane;
use super::piece::{Control, Seg, split};

/// Samples of one Bézier span the nearest point is first looked for among,
/// for each degree.
const STEPS: u16 = 6;

/// A point of the plane square to the sweep.
type Flat = [f64; 2];

fn minus(a: Flat, b: Flat) -> Flat {
    [a[0] - b[0], a[1] - b[1]]
}

fn size_of(a: Flat) -> f64 {
    a[0].hypot(a[1])
}

fn dot(a: Flat, b: Flat) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// A parameter, its point, and how far along the profile it lies.
#[derive(Clone, Copy)]
struct Sample {
    t: f64,
    at: Flat,
    run: f64,
}

/// One Bézier span of the profile, its weights scaled to a largest of one.
struct Span {
    lo: f64,
    hi: f64,
    net: Vec<(Flat, f64)>,
    samples: Vec<Sample>,
}

/// A place on the profile: the parameter, the point, and its derivatives.
#[derive(Clone, Copy)]
struct Place {
    t: f64,
    at: Flat,
    d1: Flat,
    d2: Flat,
}

impl Span {
    /// The point and two derivatives at the parameter `t` of the profile.
    fn place(&self, t: f64) -> Place {
        let width = self.hi - self.lo;
        let s = ((t - self.lo) / width).clamp(0., 1.);
        let mut row: Vec<[f64; 3]> = self
            .net
            .iter()
            .map(|&(p, w)| [p[0] * w, p[1] * w, w])
            .collect();
        let n = row.len() - 1;
        #[allow(clippy::cast_precision_loss)]
        let degree = n as f64;
        let mut second = [0.; 3];
        let mut first = [0.; 3];
        for k in (1..=n).rev() {
            if k == 2 {
                second = std::array::from_fn(|i| {
                    degree * (degree - 1.) * (row[2][i] - 2. * row[1][i] + row[0][i])
                        / (width * width)
                });
            }
            if k == 1 {
                first = std::array::from_fn(|i| degree * (row[1][i] - row[0][i]) / width);
            }
            for j in 0..k {
                row[j] = std::array::from_fn(|i| row[j][i] + (row[j + 1][i] - row[j][i]) * s);
            }
        }
        let [x, y, w] = row[0];
        let at = [x / w, y / w];
        let d1 = [0, 1].map(|i| (first[i] - at[i] * first[2]) / w);
        let d2 = [0, 1].map(|i| (second[i] - 2. * d1[i] * first[2] - at[i] * second[2]) / w);
        Place { t, at, d1, d2 }
    }

    /// The nearest place to `p` between two parameters around a sample.
    fn refine(&self, p: Flat, mut low: f64, mut high: f64, start: f64) -> Place {
        let mut here = self.place(start);
        for _ in 0..60 {
            let gap = minus(here.at, p);
            let slope = dot(gap, here.d1);
            if slope > 0. {
                high = here.t;
            } else {
                low = here.t;
            }
            let curve = dot(here.d1, here.d1) + dot(gap, here.d2);
            let newton = here.t - slope / curve;
            let next = if curve > 0. && newton > low && newton < high {
                newton
            } else {
                low.midpoint(high)
            };
            if (next - here.t).abs() <= 4. * f64::EPSILON * (self.lo.abs().max(self.hi.abs())) {
                break;
            }
            here = self.place(next);
        }
        here
    }
}

/// The wall's profile and its sweep.
pub(super) struct Sweep {
    /// A point of the wall, the origin of the profile's plane.
    origin: Point3,
    axes: [Vec3; 2],
    along: Vec3,
    spans: Vec<Span>,
    /// Whether the carrier's normal is the sweep crossed with the profile's
    /// direction, rather than the other way round.
    turns: bool,
    /// Whether the profile closes on itself.
    closed: bool,
    /// The profile's length, along its samples.
    length: f64,
    /// How far the net is from a straight sweep, and what the profile rounds
    /// by.
    skew: f64,
}

impl Sweep {
    /// Read a surface of degree one in one direction whose two rows are one
    /// row moved, `None` for any other.
    pub fn read(s: &NurbsSurface) -> Option<Self> {
        if s.degree_u() == 1 && s.control_points().len() == 2 {
            let rows = [0, 1].map(|i| (s.control_points()[i].clone(), s.weights()[i].clone()));
            return Self::rows(rows, s.degree_v(), s.knots_v(), s.knots_u(), true);
        }
        if s.degree_v() == 1 && s.control_points().first()?.len() == 2 {
            let rows = [0, 1].map(|j| {
                (
                    s.control_points().iter().map(|row| row[j]).collect(),
                    s.weights().iter().map(|row| row[j]).collect(),
                )
            });
            return Self::rows(rows, s.degree_u(), s.knots_u(), s.knots_v(), false);
        }
        None
    }

    fn rows(
        [(low, weights), (high, others)]: [(Vec<Point3>, Vec<f64>); 2],
        degree: usize,
        knots: &[f64],
        across: &[f64],
        turns: bool,
    ) -> Option<Self> {
        let [a, b, c, d] = across else { return None };
        let same = |a: f64, b: f64| a.to_bits() == b.to_bits();
        let heaviest = weights.iter().copied().fold(0., f64::max);
        let straight = same(*a, *b)
            && same(*c, *d)
            && b < c
            && heaviest > 0.
            && heaviest.is_finite()
            && weights.iter().zip(&others).all(|(v, w)| same(*v, *w));
        if !straight {
            return None;
        }
        let origin = *low.first()?;
        let sweep = *high.first()? - origin;
        let size = low
            .iter()
            .chain(&high)
            .flat_map(|p| p.0)
            .map(f64::abs)
            .fold(0., f64::max);
        let skew = low
            .iter()
            .zip(&high)
            .map(|(p, q)| (*q - *p - sweep).length())
            .fold(0., f64::max);
        let parallel = sweep.length() > 1e6 * skew && skew <= 64. * f64::EPSILON * size;
        if !parallel {
            return None;
        }
        let along = sweep.normalize().ok()?;
        let frame = remus_math::frame::Frame3::from_normal(origin, along).ok()?;
        let axes = [frame.x, frame.y];
        let scaled = weights.iter().map(|w| w / heaviest).collect();
        let profile = NurbsCurve::new(degree, knots.to_vec(), low, scaled).ok()?;
        let (mut spans, mut run, mut last) = (Vec::new(), 0., [0.; 2]);
        for piece in curve_to_bezier_segments(&profile).ok()? {
            let (lo, hi) = piece.domain();
            let top = piece.weights().iter().copied().fold(0., f64::max);
            let net: Vec<(Flat, f64)> = piece
                .control_points()
                .iter()
                .zip(piece.weights())
                .map(|(p, w)| (axes.map(|x| (*p - origin).dot(x)), w / top))
                .collect();
            let sound = lo < hi
                && net
                    .iter()
                    .all(|(p, w)| *w > 1e-12 && p[0].is_finite() && p[1].is_finite());
            if !sound {
                return None;
            }
            let mut span = Span {
                lo,
                hi,
                net,
                samples: Vec::new(),
            };
            let steps = STEPS * u16::try_from(degree).ok()?;
            span.samples = (0..=steps)
                .map(|i| {
                    let t = lo + (hi - lo) * f64::from(i) / f64::from(steps);
                    let at = span.place(t).at;
                    run += size_of(minus(at, last));
                    last = at;
                    Sample { t, at, run }
                })
                .collect();
            spans.push(span);
        }
        let ends = [spans.first()?.net.first()?.0, spans.last()?.net.last()?.0];
        let gap = minus(ends[0], ends[1]);
        let closed = size_of(gap) <= 64. * f64::EPSILON * size;
        let extent = spans
            .iter()
            .flat_map(|span| &span.net)
            .map(|c| size_of(c.0))
            .fold(0., f64::max);
        let skew = skew + 8. * f64::EPSILON * extent;
        let resolved = run > 1e6 * skew;
        if !resolved {
            return None;
        }
        Some(Self {
            length: run,
            origin,
            axes,
            along,
            spans,
            turns,
            closed,
            skew,
        })
    }

    fn flat(&self, p: Point3) -> Flat {
        self.axes.map(|x| (p - self.origin).dot(x))
    }

    /// The places of the profile no neighbour is nearer from, seen along the
    /// sweep, whose distance could be the least or within `reach` of it.
    fn nearby(&self, p: Flat, reach: f64) -> Vec<(f64, Place)> {
        let far = |q: Flat| size_of(minus(p, q));
        let mut found = Vec::new();
        let mut best = f64::INFINITY;
        for span in &self.spans {
            let samples = &span.samples;
            let distances: Vec<f64> = samples.iter().map(|q| far(q.at)).collect();
            for (i, &d) in distances.iter().enumerate() {
                let (low, high) = (i.saturating_sub(1), (i + 1).min(samples.len() - 1));
                if distances[low] < d || distances[high] < d {
                    continue;
                }
                // The curve strays from this sample by about the way to its
                // neighbours, so a sample much farther than the best is out.
                let step = samples[high].run - samples[low].run;
                if d - 2. * step > best + reach {
                    continue;
                }
                let place = span.refine(p, samples[low].t, samples[high].t, samples[i].t);
                let d = far(place.at);
                best = best.min(d);
                found.push((d, place));
            }
        }
        found.retain(|(d, _)| *d <= best + reach);
        found
    }

    /// The nearest place of the profile, seen along the sweep.
    fn nearest(&self, p: Flat) -> Option<Place> {
        let mut best: Option<(f64, Place)> = None;
        for (d, place) in self.nearby(p, 0.) {
            if best.is_none_or(|(least, _)| d < least) {
                best = Some((d, place));
            }
        }
        best.map(|(_, place)| place)
    }

    fn span(&self, t: f64) -> &Span {
        let i = self.spans.partition_point(|span| span.hi < t);
        &self.spans[i.min(self.spans.len() - 1)]
    }

    /// How far along the profile a place lies.
    fn run(&self, place: &Place) -> f64 {
        let samples = &self.span(place.t).samples;
        let i = samples.partition_point(|s| s.t <= place.t).max(1) - 1;
        samples[i].run + size_of(minus(place.at, samples[i].at))
    }

    fn range(&self) -> (f64, f64) {
        (self.spans[0].lo, self.spans[self.spans.len() - 1].hi)
    }

    /// Whether only one place of the profile is at `p`: it meets itself, or
    /// runs too close by itself, where there are more.
    fn alone(&self, p: Flat) -> bool {
        let reach = 1e-6 * self.length;
        let places = self.nearby(p, reach);
        let Some((first, rest)) = places.split_first() else {
            return false;
        };
        let least = places.iter().map(|(d, _)| *d).fold(f64::INFINITY, f64::min);
        rest.iter().all(|(_, place)| {
            let apart = (self.run(place) - self.run(&first.1)).abs();
            let apart = if self.closed {
                apart.min((self.length - apart).abs())
            } else {
                apart
            };
            apart <= 10. * reach + 8. * least
        })
    }

    /// Whether the wall runs from `p` to `q`, both on it, without leaving the
    /// ball about `p` that reaches `q`.
    pub fn joins(&self, p: Point3, q: Point3) -> bool {
        let reach = (q - p).length() * (1. + 1e-6) + 1e-9 * self.length;
        let (p, q) = (self.flat(p), self.flat(q));
        let (Some(a), Some(b)) = (self.nearest(p), self.nearest(q)) else {
            return false;
        };
        let (from, to) = (a.t.min(b.t), a.t.max(b.t));
        let held = |low: f64, high: f64| {
            self.spans
                .iter()
                .flat_map(|span| &span.samples)
                .filter(|s| s.t >= low && s.t <= high)
                .all(|s| size_of(minus(s.at, p)) <= reach)
        };
        let (lo, hi) = self.range();
        held(from, to) || (self.closed && held(lo, from) && held(to, hi))
    }

    /// The signed distance of `p` from the wall, run on straight a hair past
    /// the ends of its profile, and the carrier's normal there.
    pub fn distance_and_normal(&self, p: Point3) -> Option<(f64, Vec3)> {
        let q = self.flat(p);
        let place = self.nearest(q)?;
        let lift = |v: Flat| self.axes[0] * v[0] + self.axes[1] * v[1];
        let along = lift(place.d1);
        let normal = if self.turns {
            self.along.cross(along)
        } else {
            along.cross(self.along)
        };
        let normal = normal.normalize().ok()?;
        let gap = lift(minus(q, place.at));
        let (lo, hi) = self.range();
        let past = place.t <= lo || place.t >= hi;
        let across = gap.dot(normal);
        let d = if past && gap.dot(along).abs() <= 1e-5 * self.length * along.length() {
            across
        } else {
            gap.length() * across.signum()
        };
        d.is_finite().then_some((d, normal))
    }

    /// The profile's radius of curvature near `p`.
    pub fn bend(&self, p: Point3) -> f64 {
        self.nearest(self.flat(p))
            .map_or(0., |Place { d1, d2, .. }| {
                size_of(d1).powi(3) / (d1[0] * d2[1] - d1[1] * d2[0]).abs()
            })
    }
}

/// The curve a plane cuts from a sweep, by the profile's parameter.
pub(super) struct Rail {
    sweep: Rc<Sweep>,
    /// The plane's height at the wall's origin, and its slopes along the
    /// profile's axes, over its slope along the sweep.
    lift: [f64; 3],
}

impl Rail {
    /// `None` where the plane runs along the sweep.
    pub fn new(cut: &Plane, sweep: &Rc<Sweep>) -> Option<Self> {
        let rise = cut.normal.dot(sweep.along);
        (rise.abs() > 1e-6).then(|| Self {
            sweep: Rc::clone(sweep),
            lift: [
                cut.height(sweep.origin) / rise,
                cut.normal.dot(sweep.axes[0]) / rise,
                cut.normal.dot(sweep.axes[1]) / rise,
            ],
        })
    }

    /// How far rounding and the net's skew move the wall against the plane.
    pub fn blur(&self, cut: &Plane) -> f64 {
        cut.blur_at(self.sweep.origin) + self.sweep.skew
    }

    fn raise(&self, [x, y]: Flat) -> Point3 {
        let [h, a, b] = self.lift;
        let Sweep {
            origin,
            axes,
            along,
            ..
        } = &*self.sweep;
        *origin + axes[0] * x + axes[1] * y - *along * (h + a * x + b * y)
    }

    fn velocity(&self, [x, y]: Flat) -> Vec3 {
        let [_, a, b] = self.lift;
        let Sweep { axes, along, .. } = &*self.sweep;
        axes[0] * x + axes[1] * y - *along * (a * x + b * y)
    }

    pub fn period(&self) -> Option<f64> {
        let (lo, hi) = self.sweep.range();
        self.sweep.closed.then_some(hi - lo)
    }

    fn nearest(&self, p: Point3) -> Option<Place> {
        self.sweep.nearest(self.sweep.flat(p))
    }

    pub fn key(&self, p: Point3) -> f64 {
        self.nearest(p).map_or(f64::NAN, |place| place.t)
    }

    /// Whether the curve passes the point beside `p` once, and runs on.
    pub fn resolves(&self, p: Point3) -> bool {
        let (lo, hi) = self.sweep.range();
        self.nearest(p)
            .is_some_and(|place| size_of(place.d1) * (hi - lo) > 1e-6 * self.sweep.length)
            && self.sweep.alone(self.sweep.flat(p))
    }

    pub fn direction(&self, p: Point3) -> Vec3 {
        self.nearest(p)
            .map_or(Vec3::new(0., 0., 0.), |place| self.velocity(place.d1))
    }

    /// The point a share of the way through the parameter's range.
    pub fn along(&self, share: f64) -> Point3 {
        let (lo, hi) = self.sweep.range();
        let t = lo + (hi - lo) * share;
        self.raise(self.sweep.span(t).place(t).at)
    }

    /// Where the wall leans most against the plane `n`: its profile runs
    /// across the plane's slope there.
    pub fn flats(&self, n: Vec3) -> Vec<Point3> {
        let slope = self.sweep.axes.map(|x| n.dot(x));
        let mut found = Vec::new();
        for span in &self.sweep.spans {
            let rises = |t: f64| dot(span.place(t).d1, slope) > 0.;
            for pair in span.samples.windows(2) {
                let (mut low, mut high) = (pair[0].t, pair[1].t);
                let end = rises(high);
                if rises(low) == end {
                    continue;
                }
                for _ in 0..40 {
                    let mid = low.midpoint(high);
                    if rises(mid) == end {
                        high = mid;
                    } else {
                        low = mid;
                    }
                }
                found.push(self.raise(span.place(low.midpoint(high)).at));
            }
        }
        found
    }

    /// The arcs between two parameters.
    fn stretch(&self, from: f64, to: f64, arcs: &mut Vec<Vec<Control>>) {
        for span in &self.sweep.spans {
            let (lo, hi) = (span.lo.max(from), span.hi.min(to));
            if lo >= hi {
                continue;
            }
            let mut net: Vec<Control> = span.net.iter().map(|&(p, w)| (self.raise(p), w)).collect();
            if hi < span.hi {
                net = split(&net, (hi - span.lo) / (span.hi - span.lo)).0;
            }
            if lo > span.lo {
                net = split(&net, (lo - span.lo) / (hi - span.lo)).1;
            }
            arcs.push(net);
        }
    }

    /// The whole of a closed curve.
    pub fn whole(&self) -> Result<Vec<Seg<'static>>> {
        let (lo, hi) = self.sweep.range();
        let mut arcs = Vec::new();
        self.stretch(lo, hi, &mut arcs);
        let start = self.along(0.);
        if self.sweep.closed {
            Ok(chain(arcs, start, start))
        } else {
            Err(unsupported("unbounded section curve"))
        }
    }

    /// The stretch from `a` to `b` with the parameter increasing.
    pub fn between(&self, a: Point3, b: Point3) -> Result<Vec<Seg<'static>>> {
        let (from, to) = (self.key(a), self.key(b));
        let mut arcs = Vec::new();
        match from.partial_cmp(&to) {
            Some(Ordering::Less) => self.stretch(from, to, &mut arcs),
            Some(Ordering::Greater) if self.sweep.closed => {
                let (lo, hi) = self.sweep.range();
                self.stretch(from, hi, &mut arcs);
                self.stretch(lo, to, &mut arcs);
            }
            _ => return Err(unsupported("unresolved section crossings")),
        }
        if arcs.is_empty() {
            return Err(unsupported("unresolved section crossings"));
        }
        Ok(chain(arcs, a, b))
    }
}

/// Arcs from `a` to `b`, each starting where the last one ends.
fn chain(mut arcs: Vec<Vec<Control>>, a: Point3, b: Point3) -> Vec<Seg<'static>> {
    let mut last = a;
    let count = arcs.len();
    for (i, net) in arcs.iter_mut().enumerate() {
        let end = net.len() - 1;
        net[0].0 = last;
        if i + 1 == count {
            net[end].0 = b;
        }
        last = net[end].0;
    }
    arcs.into_iter().map(Seg::Spline).collect()
}
