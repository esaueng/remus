//! Exact moments of a sphere face on its own boundary, by Green's theorem.
//!
//! The sampled path outlines every edge with 128 chords and refuses a face
//! past its point budget: about 32 arcs, which a ball cut by a few boxes
//! passes. Here the face is read on the edges themselves, however many.
//!
//! On the unit sphere, with `n` the point and `w = n × dn` the conormal
//! pointing into the face (the material lies on the left of every loop about
//! the surface's own normal, whichever way the face is oriented), every
//! moment is a boundary integral of a polynomial in `n` and `w`, plus the
//! solid angle `Ω` (see `sphere_circular_band::boundary_moments`). No chart
//! is involved, so no pole or seam is special.
//!
//! `Ω` itself needs one point `q` off the boundary: the 1-form
//! `−q·(n × dn) / (1 − q·n)` has curvature one everywhere but at `q`, so a
//! loop's integral is the solid angle on its left, less `4π` when `q` lies
//! there. An arc of a circle has a closed form. Its sign therefore says on
//! which side of the loop `q` lies, exactly and without samples. That
//! decides everything the area leaves open:
//!
//! - Two or more disjoint loops bound one common region only: each loop's
//!   side that holds the others. A loop stored the other way round (a
//!   boolean can leave a hole so) is read reversed.
//! - Every loop must then lie on the left of every other one, or the face is
//!   declined. With `q` outside the outer loop the solid angles add up.
//! - One loop alone bounds two regions, told apart by its direction only.
//!   The sampled path trusts it where the loop winds its polar axis, and
//!   otherwise reads the side without the poles. A loop is read here only
//!   where its direction says the same: one of those poles lies on its right.
//!
//! Circles on the sphere to rounding are read in closed form. Any other
//! conic, and a fitted (NURBS) edge, is read at its projection onto the
//! sphere, span by span and with every span halved; it is kept only where
//! the two agree, with the certificate of `cylinder_green::FittedEdges`.
//! A straight, parabolic or hyperbolic edge leaves the face to the sampled
//! path.
//!
//! The crossing of two loops, or of a loop with itself, shows in none of
//! this. The sampled trimmed quadrature stays the guard for it, on an outline
//! refined only as far as its comparison needs (see [`Boundary::guarded`]).

use std::f64::consts::{PI, TAU};

use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{Face, FaceId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::cylinder_green::{
    EDGE_ORDER, EDGE_PIECES, EdgeMeasure, FittedEdges, GreenReading, NURBS_ON_SURFACE, knot_pieces,
    pieces, velocity,
};
use super::sphere_circular_band::{
    Arc, boundary_moments, conormal_sums, patch_terms, placement_roundoff,
};
use super::sphere_latitude::PartitionSamples;
use super::{Accumulator, IntegrationRule, MAX_TRIM_POINTS, MomentRequest};

#[cfg(test)]
mod tests;

/// Solid angle of the whole sphere.
const SPHERE: f64 = 2.0 * TAU;

/// Largest gap between consecutive edges closed with a great-circle arc, in
/// units of the radius, as `boundary_area` closes one with its chord.
const MAX_GAP: f64 = 1e-4;

/// Largest error of the solid angle, relative to it, its own arithmetic and
/// the halved spans may show. The sampled outline is off by more.
const MAX_ERROR: f64 = 1e-7;

/// Largest error of a fitted edge's boundary sums on the unit sphere.
const FITTED_AGREEMENT: f64 = 1e-9;

/// The guard's allowed area error, relative to the face, from the finest
/// outline to the coarsest one tried to stay within the point budget.
const GUARD_LEVELS: [f64; 3] = [1e-3, 8e-3, 6e-2];

/// A boundary point and its conormal times the arc length it stands for.
type Sample = (Vec3, Vec3);

fn unit_accumulator(vol: f64) -> Accumulator {
    Accumulator {
        vol,
        ..Accumulator::default()
    }
}

/// A loop's integral of the 1-form singular at a point `q`.
#[derive(Clone, Copy)]
struct Turn {
    /// The solid angle left of the loop, less the sphere's when it holds `q`.
    value: f64,
    /// What rounding and unresolved spans can move `value` by.
    error: f64,
    /// The least `1 − q·n` on the loop.
    clearance: f64,
}

impl Turn {
    /// The solid angle on the loop's left, whichever side `q` is on.
    fn left(self) -> f64 {
        if self.value > 0.0 {
            self.value
        } else {
            self.value + SPHERE
        }
    }

    /// Whether `q` lies left of a loop whose left has solid angle `left`.
    fn holds(self, left: f64) -> Option<bool> {
        [(false, left), (true, left - SPHERE)]
            .into_iter()
            .find(|(_, expected)| (self.value - expected).abs() < 1.0)
            .map(|(holds, _)| holds)
    }
}

/// `arc`'s integral. With `p = −q`, `1 + p·n` is a sinusoid `a + b cos ψ`
/// of the angle and the integrand `−h + (p·k + h) / (a + b cos ψ)`, whose
/// primitive is an arctangent of `tan(ψ/2)`, taken here as one angle between
/// two vectors so that it never leaves its branch.
fn arc_turn(arc: &Arc, q: Vec3) -> Turn {
    let axial = -q.dot(arc.axis);
    let lift = axial + arc.height;
    let across = arc.axis.cross(q);
    let a = axial.mul_add(arc.height, 1.0);
    let b = arc.radial * across.length();
    let from = (-across.dot(arc.start)).atan2(-q.dot(arc.start));
    let to = from + arc.sweep;
    let ((s0, c0), (s1, c1)) = ((0.5 * from).sin_cos(), (0.5 * to).sin_cos());
    let reach = a + b;
    let angle = (reach * lift.abs() * (0.5 * arc.sweep).sin().max(0.0))
        .atan2(reach * reach * c0 * c1 + lift * lift * s0 * s1);
    let value = (2.0 * angle).mul_add(lift.signum(), -arc.height * arc.sweep);
    let nearest = if (from < PI && to >= PI) || to >= 3.0 * PI {
        lift * lift / reach
    } else {
        b.mul_add(from.cos().min(to.cos()), a)
    };
    Turn {
        value,
        error: 16.0 * f64::EPSILON * 2.0f64.mul_add(angle, arc.sweep) / nearest.min(1.0).sqrt(),
        clearance: nearest,
    }
}

/// [`Arc::samples`] with each conormal exact relative to the circle's
/// radius, however small the circle.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn arc_samples(arc: &Arc) -> impl Iterator<Item = Sample> + '_ {
    let count = (arc.sweep / (0.5 * PI)).ceil() as usize;
    pieces(0.0, arc.sweep, count).flat_map(move |(from, to)| {
        let half = 0.5 * (to - from);
        let across = arc.axis.cross(arc.start);
        gauss_legendre_points(12).iter().map(move |g| {
            let (s, c) = half.mul_add(g.x, from + half).sin_cos();
            let out = arc.start * c + across * s;
            let n = arc.axis * arc.height + out * arc.radial;
            let inward = arc.axis * arc.radial - out * arc.height;
            (n, inward * (arc.radial * g.w * half))
        })
    })
}

/// The great-circle arc between two nearby points, `None` where they
/// coincide.
fn bridge(from: Vec3, to: Vec3) -> Option<Arc> {
    let across = from.cross(to);
    Some(Arc {
        axis: across.normalize().ok()?,
        height: 0.0,
        radial: 1.0,
        start: from,
        sweep: across.length().atan2(from.dot(to)),
    })
}

/// An edge read at its projection onto the sphere, in the loop's direction.
struct Fitted {
    coarse: Vec<Sample>,
    fine: Vec<Sample>,
    ends: [Vec3; 2],
    measures: [EdgeMeasure; 2],
    /// Distances of the stored end points from the integration reference.
    reach: [f64; 2],
}

impl Fitted {
    fn read(
        curve: &EdgeCurve,
        ends: [Point3; 2],
        (a, b): (f64, f64),
        sphere: &SphericalSurface,
        reference: Point3,
    ) -> Option<Self> {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        // A circle's own coordinates keep no trace of a far placement.
        let local = |t: f64| {
            if let EdgeCurve::Circle(c) = curve {
                let (s, cos) = t.sin_cos();
                (c.center() - sphere.center()) + (c.u_axis() * cos + c.v_axis() * s) * c.radius()
            } else {
                curve.evaluate_with_endpoints(t, ends[0], ends[1]) - sphere.center()
            }
        };
        let level = |k: usize| {
            let mut spans: Vec<_> = if let EdgeCurve::NurbsCurve(c) = curve {
                knot_pieces(c.knots(), lo, hi, k)
            } else {
                pieces(lo, hi, k * EDGE_PIECES).collect()
            };
            if a > b {
                spans.reverse();
                for span in &mut spans {
                    *span = (span.1, span.0);
                }
            }
            let mut measure = EdgeMeasure::default();
            let mut samples = Vec::with_capacity(spans.len() * EDGE_ORDER);
            for (from, to) in spans {
                let half = 0.5 * (to - from);
                for g in gauss_legendre_points(EDGE_ORDER) {
                    let t = half.mul_add(g.x, from + half);
                    let rate = velocity(curve, t, ends[0], ends[1])?;
                    let d = local(t);
                    let r = d.length();
                    let offset = (r - sphere.radius()).abs();
                    if !(r > 0.0 && offset <= NURBS_ON_SURFACE * sphere.radius()) {
                        return None;
                    }
                    let turn = d.cross(rate) * (r * r).recip();
                    measure.add(
                        g.w * half.abs(),
                        offset,
                        rate.length(),
                        turn.length() * sphere.radius(),
                    );
                    samples.push((d * r.recip(), turn * (g.w * half)));
                }
            }
            Some((samples, measure))
        };
        let offset = sphere.center() - reference;
        let ((coarse, rough), (fine, smooth)) = (level(1)?, level(2)?);
        let unit = |t| local(t).normalize().ok();
        Some(Self {
            coarse,
            fine,
            ends: [unit(a)?, unit(b)?],
            measures: [rough, smooth],
            reach: [a, b].map(|t| (local(t) + offset).length()),
        })
    }

    fn turn(&self, q: Vec3) -> Turn {
        let sum = |samples: &[Sample]| {
            samples
                .iter()
                .fold((0.0, f64::INFINITY), |(sum, least), (n, w)| {
                    let gap = 1.0 - q.dot(*n);
                    (sum - q.dot(*w) / gap, gap.min(least))
                })
        };
        let ((rough, _), (value, clearance)) = (sum(&self.coarse), sum(&self.fine));
        Turn {
            value,
            error: (value - rough).abs() + 16.0 * f64::EPSILON,
            clearance,
        }
    }

    /// Whether the two readings agree in every boundary sum to `within`.
    fn converged(&self, within: f64) -> bool {
        let [rough, smooth] = [&self.coarse, &self.fine].map(|s| conormal_sums(s.iter().copied()));
        rough
            .iter()
            .flatten()
            .zip(smooth.iter().flatten())
            .all(|(a, b)| (*a - *b).length() <= within)
    }
}

/// One edge of a loop, or the bridge over a gap between two.
enum Run {
    Exact(Arc),
    Fitted(Fitted),
}

impl Run {
    fn turn(&self, q: Vec3) -> Turn {
        match self {
            Self::Exact(arc) => arc_turn(arc, q),
            Self::Fitted(edge) => edge.turn(q),
        }
    }

    /// The point a fraction `t` along the run.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn at(&self, t: f64) -> Vec3 {
        match self {
            Self::Exact(arc) => arc.point(arc.sweep * t),
            Self::Fitted(edge) if t <= 0.0 => edge.ends[0],
            Self::Fitted(edge) if t >= 1.0 => edge.ends[1],
            Self::Fitted(edge) => edge.fine[((edge.fine.len() - 1) as f64 * t) as usize].0,
        }
    }

    fn length(&self, radius: f64) -> f64 {
        match self {
            Self::Exact(arc) => arc.radial * arc.sweep,
            Self::Fitted(edge) => edge.measures[1].projected_length / radius,
        }
    }

    /// A point halfway along and the direction into the face there.
    #[allow(clippy::integer_division)]
    fn middle(&self) -> Sample {
        match self {
            Self::Exact(arc) => {
                let n = arc.point(0.5 * arc.sweep);
                (n, arc.axis - n * arc.height)
            }
            Self::Fitted(edge) => edge.fine[edge.fine.len() / 2],
        }
    }

    fn samples(&self) -> Box<dyn Iterator<Item = Sample> + '_> {
        match self {
            Self::Exact(arc) => Box::new(arc_samples(arc)),
            Self::Fitted(edge) => Box::new(edge.fine.iter().copied()),
        }
    }

    /// The run's stretch `t` split until its chords in `chart` stay within
    /// `sag` of it, each piece's first point pushed to `out`.
    fn outline(
        &self,
        chart: &SphericalSurface,
        t: (f64, f64),
        depth: usize,
        sag: f64,
        out: &mut Vec<Vec3>,
    ) {
        if out.len() > MAX_TRIM_POINTS {
            return;
        }
        let middle = 0.5 * (t.0 + t.1);
        let [from, mid, to] = [t.0, middle, t.1].map(|t| self.at(t));
        let centre = chart.center();
        let [(u0, v0), (u1, v1)] = [from, to].map(|n| chart.project_point(centre + n));
        let turn = (u1 - u0 + PI).rem_euclid(TAU) - PI;
        let chord = chart.normal(0.5f64.mul_add(turn, u0), 0.5 * (v0 + v1));
        if depth < 2 || (depth < 26 && (chord - mid).length() > sag) {
            self.outline(chart, (t.0, middle), depth + 1, sag, out);
            self.outline(chart, (middle, t.1), depth + 1, sag, out);
        } else {
            out.push(from);
        }
    }
}

/// Read one use of an edge, run the way the wire takes it.
fn read_run(
    topo: &Topology,
    oriented: &OrientedEdge,
    sphere: &SphericalSurface,
    reference: Point3,
) -> Option<Run> {
    let edge = topo.edge(oriented.edge()).ok()?;
    if matches!(
        edge.curve(),
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)
    ) {
        return None;
    }
    let ends = [
        topo.vertex(edge.start()).ok()?.point(),
        topo.vertex(edge.end()).ok()?.point(),
    ];
    let (mut a, mut b) = edge.strict_domain().ok()?;
    if edge.start() != edge.end() {
        // A marched conic can run against its own vertices.
        let miss = |a: f64, b: f64| {
            let at = |t| edge.curve().evaluate_with_endpoints(t, ends[0], ends[1]);
            (at(a) - ends[0]).length().max((at(b) - ends[1]).length())
        };
        if miss(b, a) < miss(a, b) {
            (a, b) = (b, a);
        }
        if miss(a, b) > MAX_GAP * sphere.radius() {
            return None;
        }
    }
    if !oriented.is_forward() {
        (a, b) = (b, a);
    }
    if !matches!(edge.curve(), EdgeCurve::NurbsCurve(_))
        && (b - a).abs() > TAU * 128.0f64.mul_add(f64::EPSILON, 1.0)
    {
        return None;
    }
    if let EdgeCurve::Circle(c) = edge.curve()
        && let Some(arc) = Arc::read(c, (a, b), sphere, placement_roundoff(sphere))
    {
        return Some(Run::Exact(arc));
    }
    Fitted::read(edge.curve(), ends, (a, b), sphere, reference).map(Run::Fitted)
}

/// Whether an edge of `face` can only be read at its projection, so that a
/// reading here carries a certificate.
pub(super) fn has_fitted_trim(topo: &Topology, face: &Face, sphere: &SphericalSurface) -> bool {
    std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .filter_map(|wire| topo.wire(wire).ok())
        .flat_map(Wire::edges)
        .filter_map(|oriented| topo.edge(oriented.edge()).ok())
        .any(|edge| match edge.curve() {
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Ellipse(_) => true,
            EdgeCurve::Circle(c) => {
                Arc::read(c, (0.0, PI), sphere, placement_roundoff(sphere)).is_none()
            }
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
        })
}

/// A wire's runs, its gaps bridged.
fn read_loop(
    topo: &Topology,
    wire: WireId,
    sphere: &SphericalSurface,
    reference: Point3,
) -> Option<Vec<Run>> {
    let mut runs: Vec<Run> = Vec::new();
    let close = |runs: &mut Vec<Run>, from: Vec3, to: Vec3| {
        let gap = (to - from).length();
        if gap > 4.0 * f64::EPSILON
            && let Some(arc) = bridge(from, to)
        {
            runs.push(Run::Exact(arc));
        }
        (gap <= MAX_GAP).then_some(())
    };
    for oriented in topo.wire(wire).ok()?.edges() {
        let run = read_run(topo, oriented, sphere, reference)?;
        if let Some(last) = runs.last() {
            let (from, to) = (last.at(1.0), run.at(0.0));
            close(&mut runs, from, to)?;
        }
        runs.push(run);
    }
    let (from, to) = (runs.last()?.at(1.0), runs[0].at(0.0));
    close(&mut runs, from, to)?;
    Some(runs)
}

/// A closed wire, run with the face on its left.
struct Loop {
    runs: Vec<Run>,
    /// `-1` for a wire stored the other way round.
    sense: f64,
}

impl Loop {
    fn turn(&self, q: Vec3) -> Turn {
        let zero = Turn {
            value: 0.0,
            error: 0.0,
            clearance: f64::INFINITY,
        };
        self.runs.iter().fold(zero, |sum, run| {
            let turn = run.turn(q);
            Turn {
                value: self.sense.mul_add(turn.value, sum.value),
                error: sum.error + turn.error,
                // A NaN must not pass for clear.
                clearance: if turn.clearance > sum.clearance {
                    sum.clearance
                } else {
                    turn.clearance
                },
            }
        })
    }

    /// This loop's integral at a point of `other`, the clearest one tried.
    /// One point decides on which side all of `other` lies, as long as the
    /// two do not cross.
    fn turn_at(&self, other: &Self) -> Option<Turn> {
        let mut best: Option<Turn> = None;
        for run in &other.runs {
            let turn = self.turn(run.middle().0);
            if turn.clearance > best.map_or(1e-12, |best| best.clearance) {
                best = Some(turn);
            }
            if turn.clearance > 1e-6 {
                break;
            }
        }
        best
    }

    fn samples(&self) -> impl Iterator<Item = Sample> {
        self.runs
            .iter()
            .flat_map(Run::samples)
            .map(|(n, w)| (n, w * self.sense))
    }
}

/// The clearest point outside the outer loop, among the poles of `frame`,
/// and for a holed face also other directions, some just beside the loop.
fn outside(loops: &[Loop], frame: &SphericalSurface) -> Option<Vec3> {
    let z = frame.z_axis();
    let mut candidates = vec![z, -z];
    if loops.len() > 1 {
        let (x, y) = (frame.x_axis(), frame.y_axis());
        candidates.extend([x, -x, y, -y]);
        let outer = &loops[0];
        let step = outer.runs.len().div_ceil(8);
        let middles = || outer.runs.iter().step_by(step).map(Run::middle);
        let mean = middles().fold(Vec3::new(0.0, 0.0, 0.0), |sum, (n, _)| sum + n);
        candidates.extend([mean, -mean]);
        for (n, inward) in middles() {
            let Ok(inward) = (inward * outer.sense).normalize() else {
                continue;
            };
            candidates.extend([1.0, 0.1, 0.01, 0.001].map(|step| n - inward * step));
        }
    }
    let mut best: Option<(f64, Vec3)> = None;
    for q in candidates.into_iter().filter_map(|q| q.normalize().ok()) {
        let outer = loops[0].turn(q);
        if !(outer.value > outer.error && outer.value < SPHERE - outer.error) {
            continue;
        }
        let clearance = loops[1..].iter().fold(outer.clearance, |least, hole| {
            least.min(hole.turn(q).clearance)
        });
        if clearance > best.map_or(1e-12, |(best, _)| best) {
            best = Some((clearance, q));
        }
    }
    best.map(|(_, q)| q)
}

/// Whether every loop lies left of every other.
fn mutually_left(loops: &[Loop], left: &[f64]) -> bool {
    loops.iter().enumerate().all(|(j, other)| {
        loops
            .iter()
            .zip(left)
            .enumerate()
            .all(|(i, (this, &left))| {
                i == j || this.turn_at(other).and_then(|turn| turn.holds(left)) == Some(true)
            })
    })
}

/// A face's loops, with the region they bound settled.
struct Boundary {
    loops: Vec<Loop>,
    /// The point outside the outer loop the solid angle is read about.
    q: Vec3,
    /// The face's solid angle.
    omega: f64,
}

impl Boundary {
    fn read(
        topo: &Topology,
        face: &Face,
        sphere: &SphericalSurface,
        frame: &SphericalSurface,
        reference: Point3,
    ) -> Option<Self> {
        let mut loops = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .map(|wire| {
                let runs = read_loop(topo, wire, sphere, reference)?;
                Some(Loop { runs, sense: 1.0 })
            })
            .collect::<Option<Vec<_>>>()?;
        for i in 0..loops.len() {
            if loops.len() > 1 && loops[i].turn_at(&loops[usize::from(i == 0)])?.value > 0.0 {
                loops[i].sense = -1.0;
            }
        }
        let q = outside(&loops, frame)?;
        let turns: Vec<Turn> = loops.iter().map(|this| this.turn(q)).collect();
        let (omega, error) = turns.iter().fold((0.0, 0.0), |(sum, error), turn| {
            (sum + turn.value, error + turn.error)
        });
        if !(omega > 0.0 && error <= MAX_ERROR * omega)
            || turns[1..].iter().any(|turn| turn.value >= -turn.error)
        {
            return None;
        }
        let left: Vec<f64> = turns.into_iter().map(Turn::left).collect();
        if !mutually_left(&loops, &left) {
            return None;
        }
        let within = FITTED_AGREEMENT.min(MAX_ERROR * omega);
        let this = Self { loops, q, omega };
        if !this.fitted().all(|edge| edge.converged(within)) {
            return None;
        }
        let omega = this.compact().unwrap_or(omega);
        Some(Self { omega, ..this })
    }

    /// The solid angle of a face a small part of the sphere, read about the
    /// point opposite its middle. The closed form takes it from whole turns
    /// and so loses it to their rounding; here every term is as small as the
    /// face.
    fn compact(&self) -> Option<f64> {
        let samples = || self.loops.iter().flat_map(Loop::samples);
        let middle = samples()
            .fold(Vec3::new(0.0, 0.0, 0.0), |sum, (_, w)| sum + w)
            .normalize()
            .ok()?;
        let omega = samples().try_fold(0.0, |sum, (n, w)| {
            let near = middle.dot(n);
            (near > 0.98).then(|| sum + middle.dot(w) / (1.0 + near))
        })?;
        ((omega - self.omega).abs() <= MAX_ERROR * self.omega).then_some(omega)
    }

    /// Whether every edge is a latitude of `frame`, which the sampled path
    /// reads exactly, as a rectangle.
    fn latitudes(&self, frame: &SphericalSurface) -> bool {
        self.runs().all(|run| {
            matches!(run, Run::Exact(arc)
                if arc.axis.cross(frame.z_axis()).length() <= 64.0 * f64::EPSILON)
        })
    }

    fn runs(&self) -> impl Iterator<Item = &Run> {
        self.loops.iter().flat_map(|this| &this.runs)
    }

    fn fitted(&self) -> impl Iterator<Item = &Fitted> {
        self.runs().filter_map(|run| match run {
            Run::Fitted(edge) => Some(edge),
            Run::Exact(_) => None,
        })
    }

    /// Whether the sampled trimmed quadrature reads the same region.
    ///
    /// It reads one loop in `frame`, and a holed face about the point outside
    /// its outer loop, where that path's polar reading holds whatever poles
    /// the face has. Each run is split until its chords keep a sagitta that
    /// allows the whole outline an area error well inside the comparison's
    /// tolerance, coarser only where the point budget asks for it. The
    /// comparison is about the sphere's centre, where the volume repeats the
    /// area, so neither the caller's reference nor its order or request
    /// decides which path measures the face.
    fn guarded(
        &self,
        topo: &Topology,
        face_id: FaceId,
        sphere: &SphericalSurface,
        frame: &SphericalSurface,
        flux: Vec3,
    ) -> bool {
        let axis = if self.loops.len() > 1 {
            self.q
        } else {
            frame.z_axis()
        };
        let origin = Point3::new(0.0, 0.0, 0.0);
        let Ok(chart) = SphericalSurface::with_axis(origin, 1.0, axis) else {
            return false;
        };
        let length: f64 = self.runs().map(|run| run.length(sphere.radius())).sum();
        for level in GUARD_LEVELS {
            let sag = 0.5 * level * self.omega / length;
            let mut total = 0;
            let mut outlines = self.loops.iter().map(|this| {
                let (mut points, mut junctions) = (Vec::new(), Vec::with_capacity(this.runs.len()));
                for run in &this.runs {
                    junctions.push(points.len());
                    run.outline(&chart, (0.0, 1.0), 0, sag, &mut points);
                }
                if this.sense < 0.0 {
                    // Keep the first point first, a junction as before.
                    points[1..].reverse();
                    let count = points.len();
                    junctions[1..].reverse();
                    for junction in &mut junctions[1..] {
                        *junction = count - *junction;
                    }
                }
                total += points.len();
                let points: Vec<_> = points.into_iter().map(|n| origin + n).collect();
                (points, junctions)
            });
            let Some((outer, outer_junctions)) = outlines.next() else {
                return false;
            };
            let samples = PartitionSamples {
                outer,
                outer_junctions,
                holes: outlines.collect(),
            };
            if total > MAX_TRIM_POINTS {
                continue;
            }
            let vector = std::cell::Cell::new(None);
            let rule = IntegrationRule {
                order: 5,
                adaptive: None,
                knots: None,
                reference: chart.center(),
                moments: MomentRequest::VolumeAreaAndFlux,
                ruled_guard: false,
                flux: Some(&vector),
                cone_apex: None,
                boundary: None,
            };
            let Ok(sampled) = super::integrate_sphere_trim(
                false,
                topo,
                face_id,
                &chart,
                rule,
                1.0,
                Some(&samples),
            ) else {
                return false;
            };
            let allowed = level * self.omega;
            return (sampled.area - self.omega).abs() <= allowed
                && vector
                    .get()
                    .is_some_and(|sampled| (sampled - flux).length() <= allowed);
        }
        false
    }
}

/// The face read on its boundary, `None` where that is not certain.
///
/// `frame` is the sphere in the polar frame the sampled path would use, and
/// `sampled` whether that path has the budget to read the face.
pub(super) fn integrate(
    topo: &Topology,
    face_id: FaceId,
    sphere: &SphericalSurface,
    frame: &SphericalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
    sampled: bool,
) -> Option<GreenReading> {
    let face = topo.face(face_id).ok()?;
    let boundary = Boundary::read(topo, face, sphere, frame, rule.reference)?;
    if sampled && boundary.latitudes(frame) {
        return None;
    }
    let radius = sphere.radius();
    let moments = boundary_moments(
        boundary.loops.iter().flat_map(Loop::samples),
        boundary.omega,
    );
    if !boundary.guarded(topo, face_id, sphere, frame, moments[0][0]) {
        return None;
    }
    let offset = sphere.center() - rule.reference;
    let mut fitted = FittedEdges::default();
    for edge in boundary.fitted() {
        let terms = [(&edge.coarse, 0), (&edge.fine, 1)].map(|(samples, level)| {
            let (turn, flux) =
                samples
                    .iter()
                    .fold((0.0, Vec3::new(0.0, 0.0, 0.0)), |(turn, flux), (n, w)| {
                        let q = boundary.q;
                        (turn - q.dot(*w) / (1.0 - q.dot(*n)), flux + *w)
                    });
            let vol = radius.mul_add(turn, 0.5 * offset.dot(flux)) * radius * radius / 3.0;
            (unit_accumulator(vol), edge.measures[level])
        });
        let [(coarse, rough), (fine, smooth)] = &terms;
        fitted.add((coarse, *rough), (fine, *smooth), edge.reach);
    }
    let certificate = fitted.summary();
    if certificate.is_none() && boundary.fitted().next().is_some() {
        return None;
    }
    let flux = moments[0][0] * (radius * radius);
    let terms = patch_terms(sphere, rule, boundary.omega, flux, &moments);
    Some(GreenReading {
        contribution: terms.finish(sign),
        flux: flux * sign,
        fitted: certificate,
    })
}
