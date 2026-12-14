//! Exact search along the intersection curves the cavity check has no closed
//! form for (#2284): a plane oblique to a band's axis (an ellipse), two
//! bands on skew axes (a quartic space curve), and a sphere face against a
//! plane, a band or another sphere face (a circle, or a quartic).
//!
//! Both curves are traced by the angle `θ` of one band: the plane's ellipse
//! meets the band's ruling at `θ` once, at a height linear in `cos θ` and
//! `sin θ`; the first band's ruling at `θ` meets the second cylinder where a
//! quadratic in the height vanishes, in two branches that join where its
//! discriminant does.
//!
//! A point of the curve proves a crossing (see [`super::proven`]) when it
//! lies inside both faces farther than `need = 2 m / s` from every boundary,
//! `s` the sine of the angle the two carriers meet at there. The search cuts
//! the angle range wherever any one of those clearances can change sign and
//! tests one point of each piece, so no piece is skipped. Because `need`
//! varies along the curve, it runs in levels: at level `s_l` every clearance
//! is compared with the fixed reach `R = 2 m / s_l`, and the range is also cut
//! where `s` passes `s_l`. On a piece where every clearance exceeds `R` and
//! `s ≥ s_l`, every point is a proven crossing, so its middle is one. The
//! levels halve `s_l` from 1 down to the steepest meeting a proof allows, so
//! any point clear by twice its own `need` lies on such a piece of some level
//! and is found; a point clear by less than that may or may not be.
//!
//! Each cut is a root of a function of `θ` built from `cos θ` and `sin θ` by
//! sums and products: an offset line or circle of a planar face's boundary
//! met by the ellipse, a band's rim height or side line, the second band's
//! rims and side lines, the sine level, or a branch point. Roots are isolated
//! by bisection with a second-order bound: an interval is dropped only when
//! the function's value at its middle exceeds what its derivative there, a
//! bound on its second derivative over every angle, and the value's own
//! rounding allow, so an interval holding a root is never dropped. Intervals
//! narrower than [`RESOLUTION`] that may hold a root are kept whole as cuts
//! on both sides. Extra cuts only add pieces; a missed root is what could
//! hide a crossing, and the bound rules that out.
//!
//! A condition that cannot vary (its bound has no derivative: a constant
//! sine along a circle) has no root to cut at and is skipped. A circle of
//! constant angle needs no levels: it is searched once at the exact reach
//! its carriers need ([`Circle::walk`]). Bands are first re-parameterised
//! near the other carrier ([`rebased`]). The work is bounded ([`BUDGET`]
//! evaluations per pair, [`SHARE`] per condition and level). A condition
//! that runs out of its share leaves the pieces the others cut to be
//! tested (so a narrow trim is still found where the sine condition hugs
//! zero), and a pair that passes after that is undecided, and a pair the search passes may still hold a point clear by
//! between one and two times its need, so both are also visited at evenly
//! spread witnesses: the old sampler for an oblique or skew pair, and
//! [`WITNESSES`] angles of its own curve for a sphere pair. Only a proven
//! crossing is ever refused.

use std::f64::consts::TAU;
use std::ops::{Add, Mul, Sub};

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};

use super::{
    Band, Cap, Edge2, ORIGIN, P2, Planar, Verdict, WITNESSES, min_sine, proven, unit_normal,
};

/// Angle intervals narrower than this that may hold a root are not split.
const RESOLUTION: f64 = 1e-10;

/// Function evaluations one pair may spend isolating roots.
const BUDGET: usize = 600_000;

/// Function evaluations one condition may spend at one level: a condition
/// that hugs zero (a nearly constant sine on a level) runs out of its own
/// share and leaves the rest to the others.
const SHARE: usize = 100_000;

/// Arithmetic over which the curve's functions are written once and
/// evaluated twice: at a point with derivatives ([`Jet`]), and as a bound
/// over every angle ([`Bound`]).
trait Num: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> {
    fn k(x: f64) -> Self;
}

/// A value at one angle with its first and second derivatives in `θ` and a
/// bound `e` on the value's accumulated rounding.
#[derive(Clone, Copy, Debug)]
struct Jet {
    v: f64,
    d: f64,
    dd: f64,
    ddd: f64,
    e: f64,
}

impl Jet {
    fn trig(theta: f64) -> (Self, Self) {
        let (s, c) = theta.sin_cos();
        let e = 2.0 * f64::EPSILON;
        (
            Self {
                v: c,
                d: -s,
                dd: -c,
                ddd: s,
                e,
            },
            Self {
                v: s,
                d: c,
                dd: -s,
                ddd: -c,
                e,
            },
        )
    }
}

impl Num for Jet {
    fn k(x: f64) -> Self {
        Self {
            v: x,
            d: 0.0,
            dd: 0.0,
            ddd: 0.0,
            e: 0.0,
        }
    }
}

impl Add for Jet {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let v = self.v + o.v;
        Self {
            v,
            d: self.d + o.d,
            dd: self.dd + o.dd,
            ddd: self.ddd + o.ddd,
            e: self.e + o.e + f64::EPSILON * v.abs(),
        }
    }
}

impl Sub for Jet {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        let v = self.v - o.v;
        Self {
            v,
            d: self.d - o.d,
            dd: self.dd - o.dd,
            ddd: self.ddd - o.ddd,
            e: self.e + o.e + f64::EPSILON * v.abs(),
        }
    }
}

impl Mul for Jet {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let v = self.v * o.v;
        Self {
            v,
            d: self.d * o.v + self.v * o.d,
            dd: self.dd * o.v + 2.0 * self.d * o.d + self.v * o.dd,
            ddd: self.ddd * o.v + 3.0 * (self.dd * o.d + self.d * o.dd) + self.v * o.ddd,
            e: self.v.abs() * o.e + o.v.abs() * self.e + self.e * o.e + f64::EPSILON * v.abs(),
        }
    }
}

/// Bounds on the absolute value of a function and of its first three
/// derivatives over every angle.
#[derive(Clone, Copy, Debug)]
struct Bound {
    v: f64,
    d: f64,
    dd: f64,
    ddd: f64,
}

impl Bound {
    /// `cos θ` and `sin θ`, each bounded by one with every derivative.
    const TRIG: Self = Self {
        v: 1.0,
        d: 1.0,
        dd: 1.0,
        ddd: 1.0,
    };
}

impl Num for Bound {
    fn k(x: f64) -> Self {
        Self {
            v: x.abs(),
            d: 0.0,
            dd: 0.0,
            ddd: 0.0,
        }
    }
}

impl Add for Bound {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            v: self.v + o.v,
            d: self.d + o.d,
            dd: self.dd + o.dd,
            ddd: self.ddd + o.ddd,
        }
    }
}

// A difference is bounded by the sum of its terms' majorants.
#[allow(clippy::suspicious_arithmetic_impl)]
impl Sub for Bound {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + o
    }
}

impl Mul for Bound {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self {
            v: self.v * o.v,
            d: self.d * o.v + self.v * o.d,
            dd: self.dd * o.v + 2.0 * self.d * o.d + self.v * o.dd,
            ddd: self.ddd * o.v + 3.0 * (self.dd * o.d + self.d * o.dd) + self.v * o.ddd,
        }
    }
}

type V<T> = [T; 3];

fn lift<T: Num>(v: Vec3) -> V<T> {
    [T::k(v.x()), T::k(v.y()), T::k(v.z())]
}

fn vadd<T: Num>(a: V<T>, b: V<T>) -> V<T> {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn vmul<T: Num>(a: V<T>, k: T) -> V<T> {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn vdot<T: Num>(a: V<T>, b: V<T>) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn vcross<T: Num>(a: V<T>, b: V<T>) -> V<T> {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `c + u cos θ + w sin θ`.
fn trig_vec<T: Num>(c: Vec3, u: Vec3, w: Vec3, cos: T, sin: T) -> V<T> {
    vadd(lift(c), vadd(vmul(lift(u), cos), vmul(lift(w), sin)))
}

/// A family of functions of the curve's angle, one per condition.
trait Family {
    type Cond;
    fn eval<T: Num>(&self, cond: &Self::Cond, cos: T, sin: T) -> T;
}

/// Push a cut at every root of `cond` in `[lo, hi]` (an interval at most
/// [`RESOLUTION`] wide around it); `false` when the budget runs out.
fn isolate<F: Family>(
    family: &F,
    cond: &F::Cond,
    lo: f64,
    hi: f64,
    out: &mut Vec<f64>,
    budget: &mut usize,
) -> bool {
    let bound = family.eval(cond, Bound::TRIG, Bound::TRIG);
    if !(bound.v.is_finite() && bound.ddd.is_finite()) {
        return false;
    }
    if bound.d == 0.0 && bound.dd == 0.0 && bound.ddd == 0.0 {
        // Constant: its sign never changes, even where it is zero.
        return true;
    }
    let mut stack = vec![(lo, hi)];
    while let Some((a, b)) = stack.pop() {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
        let (cos, sin) = Jet::trig(c);
        let f = family.eval(cond, cos, sin);
        if !f.v.is_finite() {
            return false;
        }
        // f(c + δ) = f(c) + f'(c) δ + f''(ξ) δ² / 2 for |δ| ≤ h, where
        // the second derivative at ξ is within h times the third's bound
        // of its value at c.
        let bend = (f.dd.abs() * (1.0 + 1e-9) + bound.ddd * h).min(bound.dd);
        let reach = f.d.abs() * (1.0 + 1e-9) * h + 0.5 * bend * h * h + 4.0 * f.e;
        if f.v.abs() > reach {
            continue;
        }
        if h <= RESOLUTION {
            out.extend([a, b]);
            continue;
        }
        stack.push((a, c));
        stack.push((c, b));
    }
    true
}

/// The sine levels: halved from `top` while above `floor`, then `floor`.
fn levels(top: f64, floor: f64) -> Vec<f64> {
    let mut out = Vec::new();
    let mut s = top;
    loop {
        s *= 0.5;
        if s <= floor {
            out.push(floor);
            return out;
        }
        out.push(s);
    }
}

/// The angle by which a point of a cylinder of radius `r` must turn from a
/// side line to stand `reach` (a chord) from it.
fn side_turn(reach: f64, r: f64) -> f64 {
    2.0 * (0.5 * reach / r).min(1.0).asin()
}

/// Sort the cuts and return the middles of the pieces of `[lo, hi]`.
fn middles(mut cuts: Vec<f64>, lo: f64, hi: f64) -> Vec<f64> {
    cuts.retain(|t| *t > lo && *t < hi);
    cuts.extend([lo, hi]);
    cuts.as_mut_slice().compact_sort_by(f64::total_cmp);
    cuts.windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| 0.5 * (w[0] + w[1]))
        .collect()
}

/// A rim of a band or a cap as the plane `n · x = k` it lies in, `n`
/// pointing into the face: the face lies where `n · x - k > 0`, and that
/// value bounds a point's distance from the rim from below.
type Rim = (Vec3, f64);

/// A band's two rims, as planes across its axis.
fn band_rims(c: &Band) -> [Rim; 2] {
    let at = c.axis.dot(c.origin - ORIGIN);
    [(c.axis, at + c.v0), (-c.axis, -(at + c.v1))]
}

/// A curve `x0 + xc cos φ + xs sin φ` (an ellipse or a circle) along which
/// two faces' carriers meet, the sine of their meeting angle being the
/// length of `s0 + sc cos φ + ss sin φ`.
struct Conic<'a> {
    x0: Vec3,
    xc: Vec3,
    xs: Vec3,
    s0: Vec3,
    sc: Vec3,
    ss: Vec3,
    /// The planar face it lies in, if any, and the curve in that face's
    /// frame: `p0 + pc cos φ + ps sin φ`.
    plane: Option<(&'a Planar, P2, P2, P2)>,
    /// The band whose angle `φ` is, if any.
    band: Option<&'a Band>,
    /// The caps it lies on.
    caps: Vec<&'a Cap>,
    /// The smallest radius of the curved carriers, for [`proven`].
    radius: f64,
    /// For a circle of constant meeting angle, the carriers it joins, from
    /// which the exact reach a proof needs follows (see [`Circle::walk`]).
    circle: Option<Circle>,
    /// How far the carriers searched may stand from the faces' own (a
    /// sphere snapped onto a band's axis): added to every clearance, and
    /// twice to the margin.
    slack: f64,
}

/// A circle along which a sphere meets another carrier at a constant
/// angle, by that carrier, as needed for the exact reach of a proof there.
#[derive(Clone, Copy)]
enum Circle {
    /// A plane `a` from a sphere's centre, cutting it in a circle of radius
    /// `rho`.
    Plane { a: f64, r: f64, rho: f64 },
    /// Two spheres with centres `d` apart.
    Sphere { ra: f64, rb: f64, d: f64 },
    /// A cylinder of radius `r` and a sphere of radius `big` centred on its
    /// axis, the circle `dv` along the axis from the centre.
    Band { r: f64, big: f64, dv: f64 },
}

impl Circle {
    /// The reach, around a point of the circle, within which each face
    /// passes more than `m` beyond the other's carrier on both sides of
    /// it, walking square across the circle (a straight line on a plane
    /// and on a ruling, a great circle on a sphere, none longer than the
    /// reach): `None` where some side is never `m` deep (a dip, or a bulge,
    /// no deeper than `m`), so no point of the circle proves a crossing.
    /// Exact, with no linearisation, however shallow the meeting.
    fn walk(self, m: f64) -> Option<f64> {
        let acos = |c: f64| (c <= 1.0).then(|| c.max(-1.0).acos());
        let asin = |c: f64| (c <= 1.0).then(|| c.max(-1.0).asin());
        let root = |x: f64| (x > 0.0).then(|| x.sqrt());
        let walks = match self {
            Self::Plane { a, r, rho } => {
                // On the sphere, at angle b from its pole beyond the plane,
                // r cos b - a beyond it; on the plane, at distance t from
                // the centre's foot, r - √(a² + t²) inside the sphere.
                let bx = (a / r).min(1.0).acos();
                [
                    r * (bx - acos((a + m) / r)?),
                    r * (acos((a - m) / r)? - bx),
                    rho - root((r - m).powi(2) - a * a)?,
                    root((r + m).powi(2) - a * a)? - rho,
                ]
            }
            Self::Sphere { ra, rb, d } => {
                // On sphere A, at angle g from the direction of B's centre,
                // |y - c_B|² = ra² + d² - 2 ra d cos g; likewise on B.
                let side = |ra: f64, rb: f64| -> Option<[f64; 2]> {
                    let cos = |rho: f64| (ra * ra + d * d - rho * rho) / (2.0 * ra * d);
                    let gx = cos(rb).clamp(-1.0, 1.0).acos();
                    // Nearer B's centre, then farther from it, by `m`.
                    let (near, far) = (cos(rb - m), cos(rb + m));
                    if near > 1.0 || far < -1.0 {
                        return None;
                    }
                    Some([
                        ra * (gx - near.max(-1.0).acos()),
                        ra * (far.min(1.0).acos() - gx),
                    ])
                };
                let [p, q] = side(ra, rb)?;
                let [u, w] = side(rb, ra)?;
                [p, q, u, w]
            }
            Self::Band { r, big, dv } => {
                // Along the ruling, √(r² + h²) from the centre at height h;
                // on the sphere, at angle f from its pole, R sin f from the
                // axis.
                let fx = asin(r / big)?;
                [
                    dv - root((big - m).powi(2) - r * r)?,
                    root((big + m).powi(2) - r * r)? - dv,
                    big * (fx - asin((r - m) / big)?),
                    big * (asin((r + m) / big)? - fx),
                ]
            }
        };
        walks
            .iter()
            .all(|w| w.is_finite())
            .then(|| walks.iter().fold(0.0_f64, |a, &w| a.max(w)))
    }
}

enum ConicCond {
    /// The squared sine of the meeting angle at this value.
    Sine2(f64),
    /// The curve on the plane `n · x = k`.
    Rim { n: Vec3, k: f64 },
    /// `nn · (p - a) = k` in the planar face's frame.
    Line { nn: P2, a: P2, k: f64 },
    /// `|p - c| = rho` in the planar face's frame.
    Circle { c: P2, rho: f64 },
}

impl Family for Conic<'_> {
    type Cond = ConicCond;
    fn eval<T: Num>(&self, cond: &ConicCond, cos: T, sin: T) -> T {
        let flat = |o: P2, axis: usize| match self.plane {
            Some((_, p0, pc, ps)) => {
                T::k(p0[axis] - o[axis]) + T::k(pc[axis]) * cos + T::k(ps[axis]) * sin
            }
            None => T::k(1.0),
        };
        match *cond {
            ConicCond::Sine2(s2) => {
                let s = trig_vec(self.s0, self.sc, self.ss, cos, sin);
                vdot(s, s) - T::k(s2)
            }
            ConicCond::Rim { n, k } => {
                vdot(lift(n), trig_vec(self.x0, self.xc, self.xs, cos, sin)) - T::k(k)
            }
            ConicCond::Line { nn, a, k } => {
                T::k(nn[0]) * flat(a, 0) + T::k(nn[1]) * flat(a, 1) - T::k(k)
            }
            ConicCond::Circle { c, rho } => {
                let (x, y) = (flat(c, 0), flat(c, 1));
                x * x + y * y - T::k(rho * rho)
            }
        }
    }
}

impl<'a> Conic<'a> {
    fn on_plane(mut self, p: &'a Planar) -> Self {
        let flat = |w: Vec3| [w.dot(p.e1), w.dot(p.e2)];
        let p0 = p.to2(ORIGIN + self.x0);
        self.plane = Some((p, p0, flat(self.xc), flat(self.xs)));
        self
    }

    /// The ellipse where a plane meets a band obliquely (or a circle,
    /// square to its axis), traced by the band's angle.
    fn plane_band(p: &'a Planar, c: &'a Band) -> Self {
        let along = p.n.dot(c.axis);
        let base = (p.d - p.n.dot(c.origin - ORIGIN)) / along;
        let (kx, ky) = (c.r * p.n.dot(c.x) / along, c.r * p.n.dot(c.y) / along);
        Self {
            x0: (c.origin - ORIGIN) + c.axis * base,
            xc: c.x * c.r - c.axis * kx,
            xs: c.y * c.r - c.axis * ky,
            s0: Vec3::new(0.0, 0.0, 0.0),
            sc: p.n.cross(c.x),
            ss: p.n.cross(c.y),
            plane: None,
            band: Some(c),
            caps: Vec::new(),
            radius: c.r,
            circle: None,
            slack: 0.0,
        }
        .on_plane(p)
    }

    /// The circle where a plane cuts a sphere, `None` if it does not.
    fn plane_cap(p: &'a Planar, cap: &'a Cap) -> Option<Self> {
        let h = p.n.dot(cap.c - ORIGIN) - p.d;
        let rho = (cap.r * cap.r - h * h).sqrt();
        (rho > 0.0).then(|| {
            Self {
                x0: (cap.c - ORIGIN) - p.n * h,
                xc: p.e1 * rho,
                xs: p.e2 * rho,
                // Constant along the circle: ρ / r.
                s0: p.e1 * (rho / cap.r),
                sc: Vec3::new(0.0, 0.0, 0.0),
                ss: Vec3::new(0.0, 0.0, 0.0),
                plane: None,
                band: None,
                caps: vec![cap],
                radius: cap.r,
                circle: Some(Circle::Plane {
                    a: h.abs(),
                    r: cap.r,
                    rho,
                }),
                slack: 0.0,
            }
            .on_plane(p)
        })
    }

    /// The circle where two spheres meet, `None` if they do not.
    fn cap_cap(a: &'a Cap, b: &'a Cap) -> Option<Self> {
        let w = b.c - a.c;
        let d = w.length();
        if d >= a.r + b.r || d <= (a.r - b.r).abs() {
            return None;
        }
        let e = w * (1.0 / d);
        let along = (d * d + a.r * a.r - b.r * b.r) / (2.0 * d);
        let rho = (a.r * a.r - along * along).max(0.0).sqrt();
        let (u, v) = super::super::plane_basis(e);
        Some(Self {
            x0: (a.c - ORIGIN) + e * along,
            xc: u * rho,
            xs: v * rho,
            // |n_a × n_b| = ρ d / (r_a r_b), constant along the circle.
            s0: u * (rho * d / (a.r * b.r)),
            sc: Vec3::new(0.0, 0.0, 0.0),
            ss: Vec3::new(0.0, 0.0, 0.0),
            plane: None,
            band: None,
            caps: vec![a, b],
            radius: a.r.min(b.r),
            circle: Some(Circle::Sphere {
                ra: a.r,
                rb: b.r,
                d,
            }),
            slack: 0.0,
        })
    }

    /// The point at `phi` and the sine of the meeting angle there.
    fn at(&self, phi: f64) -> (Point3, f64) {
        let (sin, cos) = phi.sin_cos();
        let x = ORIGIN + self.x0 + self.xc * cos + self.xs * sin;
        (x, (self.s0 + self.sc * cos + self.ss * sin).length())
    }

    /// Whether `x`, at `phi`, lies inside every face farther than `reach`
    /// from its boundary.
    fn clear(&self, phi: f64, x: Point3, reach: f64) -> bool {
        let reach = reach + self.slack;
        self.plane
            .is_none_or(|(p, ..)| p.clear_inside(p.to2(x), reach))
            && self
                .band
                .is_none_or(|c| c.clear_at(phi, c.axis.dot(x - c.origin), reach))
            && self.caps.iter().all(|cap| cap.clear(x, reach))
    }

    /// The range of `phi`: the band's angles, or a whole turn.
    fn span(&self) -> (f64, f64) {
        self.band
            .map_or((0.0, TAU), |c| (c.theta0, c.theta0 + c.span))
    }

    /// The conditions that cut the range at sine level `s` and reach
    /// `reach`, and the fixed angles that do (a band's side lines).
    fn conds(&self, s: f64, reach: f64) -> (Vec<ConicCond>, Vec<f64>) {
        let mut conds = Vec::new();
        let rims = self
            .band
            .map(band_rims)
            .into_iter()
            .flatten()
            .chain(self.caps.iter().flat_map(|cap| cap.rims.iter().copied()));
        conds.extend(rims.map(|(n, k)| ConicCond::Rim { n, k: k + reach }));
        if let Some((p, ..)) = self.plane {
            for e in &p.edges {
                match *e {
                    Edge2::Seg { a, b } => {
                        if let Some(nn) = unit_normal(a, b) {
                            conds.push(ConicCond::Line { nn, a, k: reach });
                            conds.push(ConicCond::Line { nn, a, k: -reach });
                        }
                        conds.push(ConicCond::Circle { c: a, rho: reach });
                        conds.push(ConicCond::Circle { c: b, rho: reach });
                    }
                    Edge2::Arc { c: o, r, a, b, .. } => {
                        conds.push(ConicCond::Circle {
                            c: o,
                            rho: r + reach,
                        });
                        if r > reach {
                            conds.push(ConicCond::Circle {
                                c: o,
                                rho: r - reach,
                            });
                        }
                        conds.push(ConicCond::Circle { c: a, rho: reach });
                        conds.push(ConicCond::Circle { c: b, rho: reach });
                    }
                }
            }
        }
        let fixed = match self.band {
            Some(c) if !c.whole() => {
                let turn = side_turn(reach, c.r);
                vec![c.theta0 + turn, c.theta0 + c.span - turn]
            }
            _ => Vec::new(),
        };
        // Last: the one condition that may hug zero all along.
        conds.push(ConicCond::Sine2(s * s));
        (conds, fixed)
    }

    /// Search the curve; `floor` is the lowest sine level worth a proof.
    fn decide(&self, m: f64, floor: f64) -> Option<Verdict> {
        let floor = floor.max(min_sine(m, self.radius));
        search(self, &[self.span()], floor, m, |s, reach| {
            self.conds(s, reach)
        })
    }

    /// The search's crossing, or else the witnesses' along the curve. A
    /// circle of constant meeting angle is searched once, at the exact reach
    /// its carriers need ([`Circle::walk`]), with no levels.
    fn settle(&self, m: f64) -> Verdict {
        let found = match self.circle {
            Some(circle) => match circle.walk(m + 2.0 * self.slack) {
                // Never `m` deep on some side: no point proves anything.
                None => return Verdict::Apart,
                Some(reach) => {
                    let (conds, fixed) = self.conds(1.0, reach + self.slack);
                    fixed_search(self, &[self.span()], &conds, &fixed, m)
                }
            },
            None => self.decide(m, 0.0),
        };
        match found {
            Some(found @ Verdict::Cross(_)) => found,
            Some(Verdict::Apart) | None => witnesses(self, &[self.span()], m),
        }
    }

    /// The circles where a sphere centred on a band's axis, or within a
    /// quarter of the margin `m` of it, meets the band, traced by the band's
    /// angle; `None` if the centre is farther off (the general trace,
    /// [`Ruled`], applies). A centre off the axis is snapped onto it, and
    /// its offset kept as the circles' slack: within the ball the slackened
    /// reach clears, the faces' own sphere passes `m` beyond the band, and
    /// the band beyond it, wherever the snapped one passes `m` plus twice
    /// the offset. The offset is measured square to the axis from the
    /// band's origin moved to the centre's height ([`rebased`]), so it does
    /// not depend on where along its axis the band is parameterised.
    fn coaxial(c: &'a Band, cap: &'a Cap, m: f64) -> Option<Vec<Self>> {
        let w = cap.c - c.origin;
        let vc = w.dot(c.axis);
        let off = w.cross(c.axis).length();
        if off.is_nan() || off > 0.25 * m {
            return None;
        }
        let gap = cap.r * cap.r - c.r * c.r;
        if gap <= 0.0 {
            // Inside the cylinder, or tangent to it all round: no crossing.
            return Some(Vec::new());
        }
        let dv = gap.sqrt();
        Some(
            [-dv, dv]
                .into_iter()
                .map(|h| Self {
                    x0: (c.origin - ORIGIN) + c.axis * (vc + h),
                    xc: c.x * c.r,
                    xs: c.y * c.r,
                    // The radial normal against the sphere's: |h| / R.
                    s0: c.x * (dv / cap.r),
                    sc: Vec3::new(0.0, 0.0, 0.0),
                    ss: Vec3::new(0.0, 0.0, 0.0),
                    plane: None,
                    band: Some(c),
                    caps: vec![cap],
                    radius: c.r.min(cap.r),
                    circle: Some(Circle::Band {
                        r: c.r,
                        big: cap.r,
                        dv,
                    }),
                    slack: off,
                })
                .collect(),
        )
    }
}

impl Trace for Conic<'_> {
    fn proof(&self, phi: f64, m: f64) -> Option<Point3> {
        let (x, sine) = self.at(phi);
        let need = match self.circle {
            Some(circle) => circle.walk(m + 2.0 * self.slack)?,
            None => proven(sine, m, self.radius)?,
        };
        self.clear(phi, x, need).then_some(x)
    }

    fn steeper(&self, phi: f64, level: f64, reach: f64) -> bool {
        let (x, sine) = self.at(phi);
        sine < level && self.clear(phi, x, reach)
    }
}

/// Decide a plane oblique to a band exactly (up to the factor-two window of
/// the levels); `None` when the budget runs out.
pub(super) fn plane_band(p: &Planar, c: &Band, m: f64) -> Option<Verdict> {
    let c = rebased(c, p.origin);
    // The meeting angle's sine is |n × radial|, at least |n · axis|.
    Conic::plane_band(p, &c).decide(m, p.n.dot(c.axis).abs())
}

/// Decide a plane against a cap along their circle.
pub(super) fn plane_cap(p: &Planar, cap: &Cap, m: f64) -> Verdict {
    Conic::plane_cap(p, cap).map_or(Verdict::Apart, |c| c.settle(m))
}

/// Decide two caps along their circle.
pub(super) fn cap_cap(a: &Cap, b: &Cap, m: f64) -> Verdict {
    Conic::cap_cap(a, b).map_or(Verdict::Apart, |c| c.settle(m))
}

/// The first of [`WITNESSES`] points evenly spread over each of `spans`
/// that proves a crossing.
fn witnesses<F: Trace>(curve: &F, spans: &[(f64, f64)], m: f64) -> Verdict {
    for &(lo, hi) in spans {
        for k in 0..WITNESSES {
            #[allow(clippy::cast_precision_loss)] // k < WITNESSES
            let theta = lo + (hi - lo) * (k as f64 + 0.5) / WITNESSES as f64;
            if let Some(x) = curve.proof(theta, m) {
                return Verdict::Cross(x);
            }
        }
    }
    Verdict::Apart
}

/// A curve traced by an angle, as the search sees it.
trait Trace: Family {
    /// A proven crossing at angle `theta`, if one is (as the witnesses check
    /// it).
    fn proof(&self, theta: f64, m: f64) -> Option<Point3>;
    /// Whether a point at angle `theta` meets at a sine below `level` while
    /// clear of both faces' boundaries by `reach`: only a lower level could
    /// prove a crossing there.
    fn steeper(&self, theta: f64, level: f64, reach: f64) -> bool;
}

/// Cut each of `spans` at the roots of every condition in `list` and at
/// `fixed`, adding to its `cuts`, each condition with its own [`SHARE`] of
/// `budget`; `false` if some condition ran out (its cuts so far are kept:
/// extra cuts only add pieces).
fn cut<F: Family>(
    curve: &F,
    spans: &[(f64, f64)],
    cuts: &mut [Vec<f64>],
    list: &[F::Cond],
    fixed: &[f64],
    budget: &mut usize,
) -> bool {
    let mut complete = true;
    for (&(lo, hi), cuts) in spans.iter().zip(cuts.iter_mut()) {
        for cond in list {
            let mut share = SHARE.min(*budget);
            complete &= isolate(curve, cond, lo, hi, cuts, &mut share);
            *budget -= SHARE.min(*budget) - share;
        }
        cuts.extend(fixed.iter().copied());
    }
    complete
}

/// Search `curve` over the angle intervals `spans`, level by level from a
/// sine of one half down to `floor`. `conds(s, reach)` gives the conditions
/// whose roots cut the range at a level, and fixed angles that cut it too.
///
/// At each level every piece is tested: a proof refuses at once, and when no
/// piece has a point that meets more steeply than the level while clear by
/// its reach, no lower level can prove anything the levels above did not,
/// and the pair passes. A condition that runs out of its share does not
/// stop the search: the pieces the others cut are still tested (a narrow
/// trim is its own conditions' to cut), but a pass is then `None`,
/// undecided.
fn search<F: Trace>(
    curve: &F,
    spans: &[(f64, f64)],
    floor: f64,
    m: f64,
    conds: impl Fn(f64, f64) -> (Vec<F::Cond>, Vec<f64>),
) -> Option<Verdict> {
    if floor >= 1.0 {
        return Some(Verdict::Apart);
    }
    let mut budget = BUDGET;
    let mut complete = true;
    let mut cuts: Vec<Vec<f64>> = vec![Vec::new(); spans.len()];
    for s in levels(1.0, floor) {
        let reach = 2.0 * m / s;
        let (list, fixed) = conds(s, reach);
        complete &= cut(curve, spans, &mut cuts, &list, &fixed, &mut budget);
        let mut steeper = false;
        for (&(lo, hi), cuts) in spans.iter().zip(&cuts) {
            for theta in middles(cuts.clone(), lo, hi) {
                if let Some(x) = curve.proof(theta, m) {
                    return Some(Verdict::Cross(x));
                }
                steeper = steeper || curve.steeper(theta, s, reach);
            }
        }
        if !steeper {
            break;
        }
    }
    complete.then_some(Verdict::Apart)
}

/// Search `curve` once at a fixed reach: cut at the roots of `list` and at
/// `fixed`, and test the middle of every piece. `None` when a pass is
/// undecided (some condition ran out of its share).
fn fixed_search<F: Trace>(
    curve: &F,
    spans: &[(f64, f64)],
    list: &[F::Cond],
    fixed: &[f64],
    m: f64,
) -> Option<Verdict> {
    let mut budget = BUDGET;
    let mut cuts: Vec<Vec<f64>> = vec![Vec::new(); spans.len()];
    let complete = cut(curve, spans, &mut cuts, list, fixed, &mut budget);
    for (&(lo, hi), cuts) in spans.iter().zip(cuts) {
        for theta in middles(cuts, lo, hi) {
            if let Some(x) = curve.proof(theta, m) {
                return Some(Verdict::Cross(x));
            }
        }
    }
    complete.then_some(Verdict::Apart)
}

/// The band `c` with its origin moved along its axis to the height of
/// `near`, its rims' heights moved with it: the same face, parameterised
/// so that the search's coordinates stay the size of the geometry around
/// `near`, wherever along the axis `c` was parameterised.
fn rebased(c: &Band, near: Point3) -> Band {
    let shift = c.axis.dot(near - c.origin);
    let mut out = c.clone();
    out.origin = c.origin + c.axis * shift;
    out.v0 = c.v0 - shift;
    out.v1 = c.v1 - shift;
    out
}

/// The second face of a ruled trace: a band or a cap.
#[derive(Clone, Copy)]
enum Second<'a> {
    Band(&'a Band),
    Cap(&'a Cap),
}

/// A band's rulings met by a second cylinder (on a skew axis) or a sphere,
/// traced by the band's angle.
struct Ruled<'a> {
    a: &'a Band,
    other: Second<'a>,
    /// The second carrier: a point of its axis (or its centre), its axis
    /// (`None` for a sphere) and its radius.
    o2: Point3,
    axis2: Option<Vec3>,
    r2: f64,
    /// The part of the ruling at `θ` off the second axis (all of it for a
    /// sphere), `w0 + w1 v`, with `w0 = w0c + w0x cos θ + w0y sin θ`.
    w0c: Vec3,
    w0x: Vec3,
    w0y: Vec3,
    w1: Vec3,
}

enum RuledCond {
    /// Where the ruling is tangent to the second carrier.
    Branch,
    /// The curve on the plane `n · x = k`.
    Rim { n: Vec3, k: f64 },
    /// The curve on the plane through the second band's axis with this
    /// normal, offset by `k` along it.
    Side { perp: Vec3, k: f64 },
    /// The squared sine of the meeting angle at this value.
    Sine2(f64),
}

impl Ruled<'_> {
    fn w0<T: Num>(&self, cos: T, sin: T) -> V<T> {
        trig_vec(self.w0c, self.w0x, self.w0y, cos, sin)
    }

    /// `(qa, qb, qc)`: the ruling meets the second carrier where
    /// `qa v² + qb v + qc = 0`.
    fn quadratic<T: Num>(&self, cos: T, sin: T) -> (T, T, T) {
        let w0 = self.w0(cos, sin);
        let w1 = lift(self.w1);
        (
            vdot(w1, w1),
            T::k(2.0) * vdot(w0, w1),
            vdot(w0, w0) - T::k(self.r2 * self.r2),
        )
    }
}

impl Family for Ruled<'_> {
    type Cond = RuledCond;
    fn eval<T: Num>(&self, cond: &RuledCond, cos: T, sin: T) -> T {
        let (qa, qb, qc) = self.quadratic(cos, sin);
        // The resultant with the quadratic of `h1 v + h0`: zero exactly
        // where the condition holds at a point of the curve.
        let linear = |h1: T, h0: T| qa * h0 * h0 - qb * h0 * h1 + qc * h1 * h1;
        let a = self.a;
        match *cond {
            RuledCond::Branch => qb * qb - T::k(4.0) * qa * qc,
            RuledCond::Rim { n, k } => {
                let q = trig_vec(a.origin - ORIGIN, a.x * a.r, a.y * a.r, cos, sin);
                linear(T::k(n.dot(a.axis)), vdot(q, lift(n)) - T::k(k))
            }
            RuledCond::Side { perp, k } => {
                let w0 = self.w0(cos, sin);
                linear(T::k(self.w1.dot(perp)), vdot(w0, lift(perp)) - T::k(k))
            }
            RuledCond::Sine2(s2) => {
                let na = trig_vec(Vec3::new(0.0, 0.0, 0.0), a.x, a.y, cos, sin);
                let c0 = vcross(na, self.w0(cos, sin));
                let c1 = vcross(na, lift(self.w1));
                let h2 = vdot(c1, c1);
                let h1 = T::k(2.0) * vdot(c0, c1);
                let h0 = vdot(c0, c0) - T::k(s2 * self.r2 * self.r2);
                let x = qa * h0 - qc * h2;
                x * x - (qa * h1 - qb * h2) * (qb * h0 - qc * h1)
            }
        }
    }
}

impl<'a> Ruled<'a> {
    fn new(a: &'a Band, other: Second<'a>) -> Self {
        let (o2, axis2, r2) = match other {
            Second::Band(b) => (b.origin, Some(b.axis), b.r),
            Second::Cap(c) => (c.c, None, c.r),
        };
        let flat = |w: Vec3| axis2.map_or(w, |ax| w - ax * w.dot(ax));
        Self {
            a,
            other,
            o2,
            axis2,
            r2,
            w0c: flat(a.origin - o2),
            w0x: flat(a.x * a.r),
            w0y: flat(a.y * a.r),
            w1: flat(a.axis),
        }
    }

    /// The curve's points at angle `theta`, on both branches: the height on
    /// the band, the point, and the sine of the meeting angle there.
    fn points(&self, theta: f64) -> Vec<(f64, Point3, f64)> {
        let a = self.a;
        let (cos, sin) = Jet::trig(theta);
        let (qa, qb, qc) = self.quadratic(cos, sin);
        let (qa, qb, qc) = (qa.v, qb.v, qc.v);
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < 0.0 || qa <= 0.0 {
            return Vec::new();
        }
        let radial = a.x * cos.v + a.y * sin.v;
        let foot = a.origin + radial * a.r;
        [-1.0, 1.0]
            .into_iter()
            .map(|sign| {
                let v = (-qb + sign * disc.sqrt()) / (2.0 * qa);
                let x = foot + a.axis * v;
                let w = x - self.o2;
                let nb = self.axis2.map_or(w, |ax| w - ax * w.dot(ax)) * (1.0 / self.r2);
                (v, x, radial.cross(nb).length())
            })
            .collect()
    }

    /// Whether the point `x`, at height `v` on the band, lies inside both
    /// faces farther than `reach` from their boundaries.
    fn clear(&self, theta: f64, v: f64, x: Point3, reach: f64) -> bool {
        self.a.clear_at(theta, v, reach)
            && match self.other {
                Second::Band(b) => b.clear_at(b.theta(x), (x - b.origin).dot(b.axis), reach),
                Second::Cap(c) => c.clear(x, reach),
            }
    }

    /// The discriminant of the ruling's quadratic at angle `theta`.
    fn disc(&self, theta: f64) -> f64 {
        let (cos, sin) = Jet::trig(theta);
        let (qa, qb, qc) = self.quadratic(cos, sin);
        qb.v * qb.v - 4.0 * qa.v * qc.v
    }

    /// Search the curve where it exists: cut the band's angles at the
    /// branch points and keep the arcs where the discriminant is not
    /// negative (and any undecided sliver).
    fn decide(&self, m: f64) -> Option<Verdict> {
        let a = self.a;
        if self.w1.dot(self.w1) <= 0.0 {
            return Some(Verdict::Apart);
        }
        let (lo, hi) = (a.theta0, a.theta0 + a.span);
        let mut share = SHARE;
        let mut branch = Vec::new();
        if !isolate(self, &RuledCond::Branch, lo, hi, &mut branch, &mut share) {
            // The branch points are not all known: search the whole range
            // (the curve's points are found where it exists), undecided.
            let found = self.search_spans(&[(lo, hi)], m);
            return found.filter(|v| matches!(v, Verdict::Cross(_)));
        }
        branch.retain(|t| *t > lo && *t < hi);
        branch.extend([lo, hi]);
        branch.as_mut_slice().compact_sort_by(f64::total_cmp);
        let mut spans: Vec<(f64, f64)> = Vec::new();
        // Whether the last window of positive width was kept, so this one
        // extends it (a repeated root's empty window breaks nothing).
        let mut joined = false;
        for w in branch.windows(2) {
            let (t0, t1) = (w[0], w[1]);
            if t1 <= t0 {
                continue;
            }
            if t1 - t0 > 4.0 * RESOLUTION && self.disc(0.5 * (t0 + t1)) < 0.0 {
                joined = false;
                continue;
            }
            match spans.last_mut() {
                Some(last) if joined => last.1 = t1,
                _ => spans.push((t0, t1)),
            }
            joined = true;
        }
        self.search_spans(&spans, m)
    }

    /// Search the curve over the band angles `spans`.
    fn search_spans(&self, spans: &[(f64, f64)], m: f64) -> Option<Verdict> {
        let (a, other) = (self.a, self.other);
        let (lo, hi) = (a.theta0, a.theta0 + a.span);
        let mut rims: Vec<Rim> = band_rims(a).to_vec();
        // The second band's side lines, as planes through its axis.
        let mut sides: Vec<Vec3> = Vec::new();
        match other {
            Second::Band(b) => {
                rims.extend(band_rims(b));
                if !b.whole() {
                    sides.extend(
                        [b.theta0, b.theta0 + b.span]
                            .into_iter()
                            .map(|t| b.axis.cross(b.x * t.cos() + b.y * t.sin())),
                    );
                }
            }
            Second::Cap(c) => rims.extend(c.rims.iter().copied()),
        }
        search(self, spans, min_sine(m, a.r.min(self.r2)), m, |s, reach| {
            let mut conds = Vec::new();
            conds.extend(
                rims.iter()
                    .map(|&(n, k)| RuledCond::Rim { n, k: k + reach }),
            );
            let k = self.r2 * side_turn(reach, self.r2).sin();
            for &perp in &sides {
                conds.push(RuledCond::Side { perp, k });
                conds.push(RuledCond::Side { perp, k: -k });
            }
            // Last: the one condition that may hug zero all along.
            conds.push(RuledCond::Sine2(s * s));
            let fixed = if a.whole() {
                Vec::new()
            } else {
                let turn = side_turn(reach, a.r);
                vec![lo + turn, hi - turn]
            };
            (conds, fixed)
        })
    }
}

impl Trace for Ruled<'_> {
    fn proof(&self, theta: f64, m: f64) -> Option<Point3> {
        let r = self.a.r.min(self.r2);
        self.points(theta).into_iter().find_map(|(v, x, sine)| {
            let need = proven(sine, m, r)?;
            self.clear(theta, v, x, need).then_some(x)
        })
    }

    fn steeper(&self, theta: f64, level: f64, reach: f64) -> bool {
        self.points(theta)
            .into_iter()
            .any(|(v, x, sine)| sine < level && self.clear(theta, v, x, reach))
    }
}

/// Decide two bands on skew axes exactly (up to the factor-two window of the
/// levels); `None` when the budget runs out.
pub(super) fn band_band(a: &Band, b: &Band, m: f64) -> Option<Verdict> {
    // Each origin near the other's axis: a few alternations bring both to
    // the size of the axes' closest approach.
    let (mut a, mut b) = (a.clone(), b.clone());
    for _ in 0..3 {
        a = rebased(&a, b.origin);
        b = rebased(&b, a.origin);
    }
    Ruled::new(&a, Second::Band(&b)).decide(m)
}

/// Decide a band against a cap along the curve the band's rulings trace on
/// the sphere: two circles of constant sine when the sphere is centred on
/// the band's axis, otherwise a quartic. Witnesses along the curve back the
/// search up.
pub(super) fn band_cap(a: &Band, cap: &Cap, m: f64) -> Verdict {
    let a = &rebased(a, cap.c);
    if let Some(circles) = Conic::coaxial(a, cap, m) {
        return circles
            .iter()
            .map(|c| c.settle(m))
            .find(|v| matches!(v, Verdict::Cross(_)))
            .unwrap_or(Verdict::Apart);
    }
    let curve = Ruled::new(a, Second::Cap(cap));
    match curve.decide(m) {
        Some(found @ Verdict::Cross(_)) => found,
        Some(Verdict::Apart) | None => witnesses(&curve, &[(a.theta0, a.theta0 + a.span)], m),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used, clippy::unwrap_used)]

    use super::super::{
        Band, Cap, Edge2, ORIGIN, Planar, Verdict, band_band_skew, plane_band_oblique,
    };
    use super::{Conic, Ruled, Second, Trace, band_band, band_cap, cap_cap, plane_band, plane_cap};
    use remus_math::vec::{Point3, Vec3};
    use std::f64::consts::{FRAC_PI_2, TAU};

    const M: f64 = 1e-7;

    fn square(n: Vec3, d: f64, half: f64) -> Planar {
        let n = n.normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
        let (e1, e2) = super::super::super::plane_basis(n);
        let corners = [[-half, -half], [half, -half], [half, half], [-half, half]];
        Planar {
            n,
            d,
            origin: ORIGIN + n * d,
            e1,
            e2,
            edges: (0..4)
                .map(|k| Edge2::Seg {
                    a: corners[k],
                    b: corners[(k + 1) % 4],
                })
                .collect(),
            err: 0.0,
        }
    }

    fn band(origin: Point3, axis: Vec3, r: f64, v0: f64, v1: f64) -> Band {
        let axis = axis.normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
        let (x, y) = super::super::super::plane_basis(axis);
        Band {
            origin,
            axis,
            x,
            y,
            r,
            v0,
            v1,
            theta0: 0.0,
            span: TAU,
            err: 0.0,
        }
    }

    fn crosses(v: Option<Verdict>) -> bool {
        matches!(v.expect("decided within budget"), Verdict::Cross(_))
    }

    fn witnessed(v: Verdict) -> bool {
        matches!(v, Verdict::Cross(_))
    }

    /// The upright pipe of radius 1 from z = -3 to z = 3, its frame turned
    /// so that the witness angles straddle `at` (the deepest point of the
    /// crossings below) at their widest.
    fn pipe(at: f64) -> Band {
        let mut c = band(
            Point3::new(0.0, 0.0, -3.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            0.0,
            6.0,
        );
        // Witnesses sit at (k + 1/2) spacings from theta0; put `at` on one
        // of the grid's whole steps, half a spacing from both neighbours.
        let spacing = TAU / 256.0;
        c.theta0 = c
            .theta(Point3::new(at.cos(), at.sin(), 0.0))
            .rem_euclid(spacing);
        c
    }

    /// A plane leaning over the pipe's top rim, dipping `depth` below it
    /// only around the angle 0: the crossing is narrower than the gap
    /// between two witnesses, so the witnesses miss it and the exact search
    /// finds it.
    #[test]
    fn an_oblique_crossing_between_two_witnesses_is_found() {
        let c = pipe(0.0);
        let n = Vec3::new(1.0, 0.0, 1.0);
        let lean = |depth: f64| square(n, (4.0 - depth) / 2f64.sqrt(), 5.0);
        for depth in [2e-6, 1e-5, 5e-5] {
            let p = lean(depth);
            assert!(!witnessed(plane_band_oblique(&p, &c, M)), "{depth}");
            assert!(crosses(plane_band(&p, &c, M)), "{depth}");
        }
        // Clear of the rim, at the rim, and within the margin: no crossing.
        for depth in [-1e-3, 0.0, 1e-7] {
            assert!(!crosses(plane_band(&lean(depth), &c, M)), "{depth}");
        }
    }

    /// Two bands on skew axes whose walls overlap by `2e-5` around one
    /// point: the loop they cut is narrower than the gap between two
    /// witnesses.
    #[test]
    fn a_skew_crossing_between_two_witnesses_is_found() {
        let a = pipe(FRAC_PI_2);
        let skew = |gap: f64| {
            band(
                Point3::new(-4.0, 2.0 + gap, -1.2),
                Vec3::new(1.0, 0.0, 0.3),
                1.0,
                0.0,
                8.4,
            )
        };
        for overlap in [2e-5, 5e-5] {
            let b = skew(-overlap);
            assert!(!witnessed(band_band_skew(&a, &b, M)), "{overlap}");
            assert!(crosses(band_band(&a, &b, M)), "{overlap}");
            assert!(crosses(band_band(&b, &a, M)), "{overlap}");
        }
        for gap in [1e-3, 0.0] {
            let b = skew(gap);
            assert!(!crosses(band_band(&a, &b, M)), "{gap}");
            assert!(!crosses(band_band(&b, &a, M)), "{gap}");
        }
    }

    /// A deterministic stream of numbers in [0, 1).
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_precision_loss)]
            let x = (self.0 >> 11) as f64 / (1u64 << 53) as f64;
            x
        }
        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.next()
        }
    }

    const DENSE: usize = 50_000;

    /// Against a dense scan of the curve: every point the scan proves clear
    /// by twice its reach lies on a crossing the search reports, and every
    /// crossing the search reports is a proven point.
    #[test]
    fn the_search_finds_whatever_a_dense_scan_proves() {
        let mut rng = Lcg(2284);
        let (mut found, mut agreed) = (0, 0);
        for _ in 0..60 {
            let c = band(
                Point3::new(rng.range(-0.5, 0.5), rng.range(-0.5, 0.5), -2.0),
                Vec3::new(rng.range(-0.3, 0.3), rng.range(-0.3, 0.3), 1.0),
                rng.range(0.5, 1.5),
                0.0,
                rng.range(1.0, 4.0),
            );
            let n = Vec3::new(
                rng.range(-1.0, 1.0),
                rng.range(-1.0, 1.0),
                rng.range(0.2, 1.0),
            );
            let p = square(n, rng.range(-1.0, 1.0), rng.range(0.3, 3.0));
            let curve = Conic::plane_band(&p, &c);
            let scan = (0..DENSE).any(|k| {
                #[allow(clippy::cast_precision_loss)]
                let theta = c.theta0 + c.span * (k as f64 + 0.5) / DENSE as f64;
                curve.proof(theta, 2.0 * M).is_some()
            });
            let exact = plane_band(&p, &c, M).expect("within budget");
            if let Verdict::Cross(x) = exact {
                found += 1;
                assert!((p.n.dot(x - ORIGIN) - p.d).abs() < 1e-9);
            }
            if scan {
                agreed += 1;
                assert!(matches!(exact, Verdict::Cross(_)), "{n:?}");
            }
        }
        for _ in 0..60 {
            let a = band(
                Point3::new(0.0, 0.0, -2.0),
                Vec3::new(0.0, 0.0, 1.0),
                rng.range(0.5, 1.5),
                0.0,
                rng.range(1.0, 4.0),
            );
            let b = band(
                Point3::new(-3.0, rng.range(-2.0, 2.0), rng.range(-2.0, 0.0)),
                Vec3::new(1.0, rng.range(-0.5, 0.5), rng.range(-0.5, 0.5)),
                rng.range(0.5, 1.5),
                rng.range(0.0, 2.0),
                rng.range(3.0, 6.0),
            );
            let curve = Ruled::new(&a, Second::Band(&b));
            let scan = (0..DENSE).any(|k| {
                #[allow(clippy::cast_precision_loss)]
                let theta = a.theta0 + a.span * (k as f64 + 0.5) / DENSE as f64;
                curve.proof(theta, 2.0 * M).is_some()
            });
            let exact = band_band(&a, &b, M).expect("within budget");
            if matches!(exact, Verdict::Cross(_)) {
                found += 1;
            }
            if scan {
                agreed += 1;
                assert!(matches!(exact, Verdict::Cross(_)), "{:?}", b.axis);
            }
        }
        assert!(agreed >= 10, "{agreed} of {found}");
    }

    /// The lower half of the sphere of radius `r` about `c`: below the
    /// plane through its centre square to z.
    fn lower_cap(c: Point3, r: f64) -> Cap {
        Cap {
            c,
            r,
            rims: vec![(Vec3::new(0.0, 0.0, -1.0), -c.z())],
            err: 0.0,
        }
    }

    /// A plane cutting a sphere in a circle whose constant meeting sine is
    /// the first level, one half, or within rounding of it: the sine
    /// condition is zero everywhere, which used to exhaust the root
    /// isolation and pass a crossing 0.27 deep.
    #[test]
    fn a_constant_sine_on_a_level_is_searched() {
        let cap = lower_cap(ORIGIN, 2.0);
        for nudge in [0.0, 1e-11, -1e-11] {
            let p = square(Vec3::new(0.0, 0.0, 1.0), -(3f64.sqrt()) + nudge, 5.0);
            let curve = Conic::plane_cap(&p, &cap).unwrap();
            assert!(
                matches!(curve.decide(M, 0.0), Some(Verdict::Cross(_))),
                "plane {nudge}"
            );
            assert!(
                matches!(plane_cap(&p, &cap, M), Verdict::Cross(_)),
                "plane {nudge}"
            );
        }
        // A sphere centred on a band's axis meets it in circles of constant
        // sine, here one half; off the axis by more than rounding the
        // general trace takes it.
        let r = 2.0 / 3f64.sqrt();
        for off in [0.0, 1e-9, 1e-4] {
            let c = band(
                Point3::new(off, 0.0, -3.0),
                Vec3::new(0.0, 0.0, 1.0),
                1.0,
                0.0,
                6.0,
            );
            let cap = lower_cap(ORIGIN, r);
            assert!(
                matches!(band_cap(&c, &cap, M), Verdict::Cross(_)),
                "band {off}"
            );
            // The sphere inside the cylinder, and tangent to it all round.
            for inner in [0.9, 1.0] {
                let cap = lower_cap(Point3::new(0.0, 0.0, 0.0), inner);
                let c = band(
                    Point3::new(0.0, 0.0, -3.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    0.0,
                    6.0,
                );
                assert!(matches!(band_cap(&c, &cap, M), Verdict::Apart), "{inner}");
            }
        }
    }

    /// A sphere that dips through a plane by less than the margin meets it
    /// at a shallow angle all round a small circle; the reach that angle
    /// needs is clear of both faces' boundaries, but the sphere turns back
    /// before it is the margin deep. Not a crossing; a few margins deep it
    /// is.
    #[test]
    fn a_dip_shallower_than_the_margin_is_not_a_crossing() {
        let cap = lower_cap(Point3::new(0.0, 0.0, 4.0), 1.75);
        let bottom = 4.0 - 1.75;
        for dip in [2e-9, 5e-8, 1e-7] {
            let p = square(Vec3::new(0.0, 0.0, 1.0), bottom + dip, 3.0);
            assert!(matches!(plane_cap(&p, &cap, M), Verdict::Apart), "{dip}");
        }
        for dip in [5e-7, 1e-5, 0.1] {
            let p = square(Vec3::new(0.0, 0.0, 1.0), bottom + dip, 3.0);
            assert!(matches!(plane_cap(&p, &cap, M), Verdict::Cross(_)), "{dip}");
        }
        // A sphere dipping through a pipe's wall from outside, and two
        // spheres overlapping, by the same depths.
        let c = pipe(0.0);
        let below = |c: Point3, r: f64| Cap {
            c,
            r,
            rims: vec![(Vec3::new(0.0, 0.0, -1.0), -(c.z() + 0.5 * r))],
            err: 0.0,
        };
        let one = below(ORIGIN, 1.0);
        for (dip, crossed) in [(2e-9, false), (5e-8, false), (1e-5, true), (0.1, true)] {
            let ball = below(Point3::new(1.5 - dip, 0.0, 0.0), 0.5);
            let v = band_cap(&c, &ball, M);
            assert_eq!(matches!(v, Verdict::Cross(_)), crossed, "band {dip}");
            let ball = below(Point3::new(1.5 - dip, 0.0, 0.0), 0.5);
            let v = cap_cap(&one, &ball, M);
            assert_eq!(matches!(v, Verdict::Cross(_)), crossed, "caps {dip}");
        }
    }

    /// A crossing clear of both boundaries by its need but by less than the
    /// search's reach at its level (the factor-two window): the witnesses
    /// prove it, and the pair is refused as it was before the search.
    #[test]
    fn a_crossing_the_witnesses_prove_is_kept() {
        let c = band(
            Point3::new(0.0, 0.0, -3.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            0.0,
            3.0 + 2.1e-7,
        );
        let mut c = c;
        // The first witness at the crossing's angle.
        c.theta0 = c.theta(Point3::new(0.0, 1.0, 0.0)) - 0.5 * TAU / 256.0;
        let n = Vec3::new(0.8, 0.0, 0.6);
        let u =
            Vec3::new(-0.6, 0.0, 0.8) * 0.12 + Vec3::new(0.0, 1.0, 0.0) * (1.0 - 0.0144f64).sqrt();
        let at = Point3::new(0.0, 1.0, 0.0);
        let (lo, hi, half) = (-2.1e-7, 5.0, 0.05);
        let corners = [[lo, -half], [hi, -half], [hi, half], [lo, half]];
        let p = Planar {
            n,
            d: n.dot(at - ORIGIN),
            origin: at,
            e1: u,
            e2: n.cross(u),
            edges: (0..4)
                .map(|k| Edge2::Seg {
                    a: corners[k],
                    b: corners[(k + 1) % 4],
                })
                .collect(),
            err: 0.0,
        };
        assert!(witnessed(plane_band_oblique(&p, &c, M)));
        assert!(matches!(
            super::super::plane_band(&p, &c, M, 10.0),
            Verdict::Cross(_)
        ));
        // Two bands on perpendicular axes meeting square at one point, each
        // clear of its rim there by just over the need.
        let mut a = band(
            Point3::new(0.0, 0.0, -3.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            0.0,
            4.0 + 2.1e-7,
        );
        a.theta0 = -0.5 * TAU / 256.0;
        let b = band(ORIGIN + a.x * (1.0 - 2.1e-7), a.x, 1.0, 0.0, 5.0);
        assert!(witnessed(band_band_skew(&a, &b, M)));
        assert!(matches!(
            super::super::band_band(&a, &b, M, 10.0),
            Verdict::Cross(_)
        ));
        assert!(matches!(
            super::super::band_band(&b, &a, M, 10.0),
            Verdict::Cross(_)
        ));
    }

    /// The depth sweep about the margin for every circle of constant angle:
    /// a plane, a coaxial band and a sphere against a sphere, each dipping
    /// or bulging by just under and just over `M`. Exact walks, not the
    /// linearised reach, decide them: a dip of 1.2 M refuses, 0.9 M passes.
    #[test]
    fn circles_refuse_exactly_from_the_margin() {
        let cap = lower_cap(Point3::new(0.0, 0.0, 4.0), 1.75);
        let bottom = 4.0 - 1.75;
        let pipe = band(
            Point3::new(0.0, 0.0, -3.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            0.0,
            6.0,
        );
        let below = |c: Point3, r: f64| Cap {
            c,
            r,
            rims: vec![(Vec3::new(0.0, 0.0, -1.0), -(c.z() + 0.5 * r))],
            err: 0.0,
        };
        let one = below(ORIGIN, 1.0);
        for (depth, crossed) in [
            (2e-9, false),
            (5e-8, false),
            (0.9 * M, false),
            (1.2 * M, true),
            (2.0 * M, true),
            (4.0 * M, true),
        ] {
            let p = square(Vec3::new(0.0, 0.0, 1.0), bottom + depth, 3.0);
            let v = plane_cap(&p, &cap, M);
            assert_eq!(matches!(v, Verdict::Cross(_)), crossed, "plane {depth}");
            // A sphere about the pipe's axis bulging `depth` past its wall.
            let ball = lower_cap(ORIGIN, 1.0 + depth);
            let v = band_cap(&pipe, &ball, M);
            assert_eq!(matches!(v, Verdict::Cross(_)), crossed, "coaxial {depth}");
            let ball = below(Point3::new(1.5 - depth, 0.0, 0.0), 0.5);
            let v = cap_cap(&one, &ball, M);
            assert_eq!(matches!(v, Verdict::Cross(_)), crossed, "caps {depth}");
        }
    }

    /// A band set with its origin far along its axis is the same face: a
    /// sphere just off its axis, whose cap stays inside the cylinder, passes
    /// whether the band is parameterised from z = -3 or from 1e11 away (the
    /// coaxial test used to scale with that distance and snap the sphere
    /// onto the axis), and the same sphere centred on the axis, bulging
    /// through the wall, refuses either way, at any angular origin.
    #[test]
    fn a_band_is_decided_the_same_however_parameterised() {
        let trimmed = |c: Point3| Cap {
            c,
            r: 1.0001,
            rims: vec![(Vec3::new(-1.0, 0.0, 0.0), 0.9998)],
            err: 0.0,
        };
        for from in [3.0, 1e6, 1e11] {
            for turn in [0.0, 1.3, -2.9] {
                let mut c = band(
                    Point3::new(0.0, 0.0, -from),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    from - 3.0,
                    from + 3.0,
                );
                c.theta0 = turn;
                let off = trimmed(Point3::new(0.0002, 0.0, 0.0));
                let v = band_cap(&c, &off, M);
                assert!(
                    matches!(v, Verdict::Apart),
                    "off axis from {from} turn {turn}"
                );
                let on = trimmed(ORIGIN);
                let v = band_cap(&c, &on, M);
                assert!(
                    matches!(v, Verdict::Cross(_)),
                    "on axis from {from} turn {turn}"
                );
            }
        }
    }

    /// A sphere nearly centred on a band's axis meets it at a nearly
    /// constant sine of one half, the first level, and its cap is trimmed
    /// to a sliver 3e-3 wide in angle: snapped onto the axis (1e-9 off) or
    /// traced in general (1e-6 and 1e-4 off), where the sine condition runs
    /// out of its share, the sliver's own trim conditions still cut it out
    /// and its middle proves the crossing, whatever the band's angular
    /// origin. Evenly spread witnesses alone miss it.
    #[test]
    fn a_narrow_trim_on_a_near_constant_sine_is_found() {
        let r = 2.0 / 3f64.sqrt();
        for off in [0.0, 1e-9, 1e-6, 1e-4] {
            for turn in [0.0, 0.7, -2.0, std::f64::consts::PI] {
                let mut c = band(
                    Point3::new(0.0, 0.0, -3.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    0.0,
                    6.0,
                );
                (c.x, c.y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
                c.theta0 = turn;
                let cap = Cap {
                    c: Point3::new(off, 0.0, 0.0),
                    r,
                    rims: vec![(Vec3::new(1.0, 0.0, 0.0), 0.999_995)],
                    err: 0.0,
                };
                let v = band_cap(&c, &cap, M);
                assert!(matches!(v, Verdict::Cross(_)), "off {off} turn {turn}");
            }
        }
    }
}
