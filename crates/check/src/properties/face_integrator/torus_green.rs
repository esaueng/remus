//! Moments of a trimmed ring-torus face on its own boundary, by Green's
//! theorem.
//!
//! The sampled path chords every edge in the `(u, v)` chart. Where a fitted
//! section bows between its samples the face then misses the planar or
//! cylindrical face it closes against, and each measure of the solid depends
//! on the point it is taken about. Here the edges themselves are read, each
//! point at its foot on the torus.
//!
//! **Columns.** For a density `f` with its Jacobian,
//! `∬ f du dv = -∮ (∫_{b(u)}^{v} f(u, s) ds) du`, or with columns along the
//! ring `+∮ (∫_{b}^{u} f(s, v) ds) dv`. The boundary keeps the material on its
//! left about the surface's own normal, whichever way the face is oriented;
//! the face's own sense applies only at the end. At a fixed angle every
//! density is a trigonometric polynomial of degree at most five in the other
//! one, which a few Gauss points sum to rounding.
//!
//! **Loops.** An edge the boundary runs both ways (a seam) adds nothing and
//! is left out; what remains falls into simple loops ([`chart`]), each lifted
//! continuously to the plane of the two angles with a certificate for every
//! step. A loop that closes there may take either columns, about the middle
//! of its own range. Loops that wind must all wind one way round or its
//! reverse, once along the ring (their columns then start on the line
//! `v = b + m u` with `m` the turns they make round the tube) or round the
//! tube alone.
//!
//! **Region.** The loops' signed sum `S` leaves a whole number of complete
//! rings open. With `W` the ring's own values the face is `S + kW` for the
//! one `k` that puts its area in `(0, W]`. The rule holds for loops that do
//! not cross and whose material sides agree, which [`crossing`] and
//! [`Boundary::is_one_layer`] check. Loops stored the wrong way round bound
//! what the face leaves of the ring instead; a patch and the rest of the ring
//! can share their area and their volume about the centre, so the sampled
//! reading picks between the two by every sum it has ([`Boundary::reading`]).
//!
//! **Convergence.** Each stretch is read whole and halved, and halved further
//! where the two differ. Both that check and the region check read about the
//! torus's centre, so the caller's reference never changes the path.

use std::f64::consts::{PI, TAU};

use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;

use super::cylinder_green::{EdgeMeasure, FittedEdges, GreenReading, finish};
use super::{Accumulator, FaceContribution, reads_sampled_region};
use crate::CheckError;

mod chart;
mod crossing;
#[cfg(test)]
mod tests;

use chart::{Bridge, Foot, Loop, Panel, Run};

/// How far a boundary point may stand off the torus, relative to the tube's
/// radius: the neighbouring surfaces' own bound (`NURBS_ON_SURFACE`).
const ON_SURFACE: f64 = 1e-3;

/// Largest rounding of a boundary point across the axis, relative to its
/// distance from the axis: nearer to it the point no longer has a ring angle.
/// The radii decide nothing, and what a loop encloses may come nearer, as the
/// densities are smooth in both angles there.
const ANGLE_GRAIN: f64 = 1e-3;

/// Largest misfit of a reading with the sampled one of the same region: the
/// sampled rule's own error.
const SAMPLED: f64 = 1e-3;

/// How many times farther than the region taken the other one must be from the
/// sampled reading.
const CLEARLY: f64 = 4.0;

/// Gauss points along a stretch of the boundary.
const ALONG: usize = 8;

/// Difference between a stretch read whole and halved, relative to the face's
/// area, below which it is not halved again.
const SETTLED: f64 = 1e-13;

/// The same difference summed over the face, above which it is not read here.
const CONVERGED: f64 = 1e-9;

/// Rounding of the sums, relative to the areas added up.
const ROUNDING: f64 = 1e-14;

/// Roundings of a coordinate a boundary point's foot may be off by.
const GRAIN: f64 = 8.0 * f64::EPSILON;

/// Halvings of one stretch, and rules evaluated for one face besides three
/// for each of its panels.
const MAX_HALVINGS: u32 = 12;
const MAX_RULES: usize = 1 << 13;

/// Whether a face has a trim this path is for: a fitted (NURBS) edge, or a
/// conic that is neither a parallel nor a meridian of the torus. Faces bounded
/// by parallels and meridians alone keep the sampled reading, exact on them.
/// Unreadable wires and edges answer `false`; the integrator reports them.
pub(super) fn has_curved_trim(topo: &Topology, face: &Face, torus: &ToroidalSurface) -> bool {
    is_ring(torus)
        && std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .any(|wire| {
                topo.wire(wire).is_ok_and(|wire| {
                    wire.edges().iter().any(|oriented| {
                        topo.edge(oriented.edge())
                            .is_ok_and(|edge| !is_iso(torus, edge.curve()))
                    })
                })
            })
}

fn is_ring(torus: &ToroidalSurface) -> bool {
    torus.major_radius() > torus.minor_radius()
}

/// Whether a curve runs along a parallel or a meridian of the torus, or is
/// none this path reads.
fn is_iso(torus: &ToroidalSurface, curve: &EdgeCurve) -> bool {
    const ALIGNED: f64 = 1e-9;
    let (center, normal, major, minor) = match curve {
        EdgeCurve::Circle(c) => (c.center(), c.normal(), c.radius(), c.radius()),
        EdgeCurve::Ellipse(e) => (e.center(), e.normal(), e.semi_major(), e.semi_minor()),
        EdgeCurve::NurbsCurve(_) => return false,
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return true,
    };
    let near = ALIGNED * torus.major_radius();
    let axis = torus.z_axis();
    let offset = center - torus.center();
    let height = offset.dot(axis);
    let radial = offset - axis * height;
    let parallel = normal.cross(axis).length() <= ALIGNED && radial.length() <= near;
    let meridian = normal.dot(axis).abs() <= ALIGNED
        && height.abs() <= near
        && (radial.length() - torus.major_radius()).abs() <= near
        && radial.dot(normal).abs() <= near;
    major - minor <= near && (parallel || meridian)
}

/// One reading summed about two points.
#[derive(Clone, Default)]
struct Sums {
    /// About the caller's reference.
    about: Accumulator,
    /// About the torus's centre.
    central: Accumulator,
}

impl Sums {
    fn absorb(&mut self, other: &Self) {
        self.about.absorb(&other.about);
        self.central.absorb(&other.central);
    }

    fn scaled(&self, factor: f64) -> Self {
        Self {
            about: scaled(&self.about, factor),
            central: scaled(&self.central, factor),
        }
    }
}

fn scaled(acc: &Accumulator, factor: f64) -> Accumulator {
    let mut out = Accumulator::default();
    for (to, from) in terms_mut(&mut out).into_iter().zip(terms(acc)) {
        *to = from.0 * factor;
    }
    out
}

/// Every sum an [`Accumulator`] holds, with its power of length.
fn terms(acc: &Accumulator) -> [(f64, i32); 17] {
    [
        (acc.area, 2),
        (acc.nx, 2),
        (acc.ny, 2),
        (acc.nz, 2),
        (acc.vol, 3),
        (acc.cx, 3),
        (acc.cy, 3),
        (acc.cz, 3),
        (acc.mx, 4),
        (acc.my, 4),
        (acc.mz, 4),
        (acc.qxx, 5),
        (acc.qyy, 5),
        (acc.qzz, 5),
        (acc.qxy, 5),
        (acc.qxz, 5),
        (acc.qyz, 5),
    ]
}

fn terms_mut(acc: &mut Accumulator) -> [&mut f64; 17] {
    [
        &mut acc.area,
        &mut acc.nx,
        &mut acc.ny,
        &mut acc.nz,
        &mut acc.vol,
        &mut acc.cx,
        &mut acc.cy,
        &mut acc.cz,
        &mut acc.mx,
        &mut acc.my,
        &mut acc.mz,
        &mut acc.qxx,
        &mut acc.qyy,
        &mut acc.qzz,
        &mut acc.qxy,
        &mut acc.qxz,
        &mut acc.qyz,
    ]
}

/// Each coordinate of `place` times how far its direction leans off the unit
/// `axis`: a coordinate rounds along its own direction, and along the axis that
/// turns nothing about it.
fn across(place: Vec3, axis: Vec3) -> Vec3 {
    let (x, y, z) = (axis.x(), axis.y(), axis.z());
    Vec3::new(
        place.x() * y.hypot(z),
        place.y() * z.hypot(x),
        place.z() * x.hypot(y),
    )
}

/// The largest difference between two readings, every term an area once
/// divided by its remaining powers of `length`.
fn difference(a: &Accumulator, b: &Accumulator, length: f64) -> f64 {
    terms(a)
        .into_iter()
        .zip(terms(b))
        .map(|((x, power), (y, _))| (x - y).abs() / length.powi(power - 2))
        .fold(0.0, |most, d| if d > most || d.is_nan() { d } else { most })
}

/// The way a loop's columns run, and where they start.
#[derive(Clone, Copy)]
enum Columns {
    /// Round the tube at a fixed ring angle `u`, from `base + shear * u`.
    Tube { base: f64, shear: f64 },
    /// Along the ring at a fixed tube angle, from `base`.
    Ring { base: f64 },
}

/// A point of the chart with its rates.
#[derive(Clone, Copy)]
struct Step {
    u: f64,
    v: f64,
    du: f64,
    dv: f64,
}

struct Surface<'a> {
    torus: &'a ToroidalSurface,
    /// The caller's reference, from the torus's centre.
    reference: Point3,
    /// Rounding of a boundary point's coordinates.
    grain: f64,
    /// The part of it that moves the point across the axis.
    across: f64,
}

impl Surface<'_> {
    fn radial(&self, u: f64) -> Vec3 {
        let (s, c) = u.sin_cos();
        self.torus.x_axis() * c + self.torus.y_axis() * s
    }

    /// Add one node, in coordinates from the torus's centre so a face far
    /// from the origin keeps its digits.
    fn sample(&self, sums: &mut Sums, radial: Vec3, (s, c): (f64, f64), weight: f64) {
        let t = self.torus;
        let rho = t.minor_radius().mul_add(c, t.major_radius());
        let normal = radial * c + t.z_axis() * s;
        let p = radial * rho + t.z_axis() * (t.minor_radius() * s);
        let p = Point3::new(p.x(), p.y(), p.z());
        let jacobian = t.minor_radius() * rho;
        for (acc, reference) in [
            (&mut sums.about, self.reference),
            (&mut sums.central, Point3::new(0.0, 0.0, 0.0)),
        ] {
            acc.add_normal_sample::<false>(p, normal * jacobian, jacobian, weight, reference);
        }
    }

    /// Each term is trigonometric of degree at most five in either
    /// angle. Eight equally spaced nodes sum every nonconstant mode to zero.
    fn complete(&self) -> Sums {
        let mut sums = Sums::default();
        let step = TAU / 8.0;
        for i in 0..8 {
            let radial = self.radial(f64::from(i) * step);
            for j in 0..8 {
                let sin_cos = (f64::from(j) * step).sin_cos();
                self.sample(&mut sums, radial, sin_cos, step * step);
            }
        }
        sums
    }

    /// The longest column a loop has.
    fn width(&self, this: &Loop<'_>, columns: Columns) -> f64 {
        let (base, (low, high), radius) = match columns {
            Columns::Tube { base, shear } => {
                (base, this.extent(shear).1, self.torus.minor_radius())
            }
            Columns::Ring { base } => (
                base,
                this.extent(0.0).0,
                self.torus.major_radius() + self.torus.minor_radius(),
            ),
        };
        (high - base).abs().max((base - low).abs()) * radius
    }

    /// Add `weight` times the boundary integrand at `at`.
    fn column(&self, sums: &mut Sums, columns: Columns, at: Step, weight: f64) {
        let (from, to, rate) = match columns {
            Columns::Tube { base, shear } => (shear.mul_add(at.u, base), at.v, -at.du),
            Columns::Ring { base } => (base, at.u, at.dv),
        };
        let span = to - from;
        // Gauss points that sum a degree-five trigonometric polynomial to
        // rounding over a piece of this length.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = (span.abs() / PI).ceil().max(1.0) as usize;
        let half = 0.5 * span / count as f64;
        let nodes = gauss_legendre_points(match half.abs() {
            h if h <= 0.3 => 8,
            h if h <= 0.25 * PI => 12,
            _ => 16,
        });
        let line = weight * rate * half;
        let radial = self.radial(at.u);
        let around = at.v.sin_cos();
        for piece in 0..count {
            let middle = (2 * piece + 1) as f64 * half + from;
            for node in nodes {
                let s = half.mul_add(node.x, middle);
                match columns {
                    Columns::Tube { .. } => {
                        self.sample(sums, radial, s.sin_cos(), line * node.w);
                    }
                    Columns::Ring { .. } => {
                        self.sample(sums, self.radial(s), around, line * node.w);
                    }
                }
            }
        }
    }

    /// One Gauss rule along `lo..hi` of a panel, run its loop's way. `None`
    /// where a point stands off the torus or beside its axis.
    fn rule(
        &self,
        run: &Run<'_>,
        panel: &Panel,
        columns: Columns,
        (lo, hi): (f64, f64),
    ) -> Option<(Sums, EdgeMeasure)> {
        let mut sums = Sums::default();
        let mut measure = EdgeMeasure::default();
        let small = self.torus.minor_radius();
        let half = 0.5 * (hi - lo);
        for node in gauss_legendre_points(ALONG) {
            let (p, dp) = panel.at(half.mul_add(node.x, lo + half))?;
            let foot = Foot::of(self.torus, p);
            let offset = (foot.tube - small).abs();
            if offset.is_nan()
                || offset > ON_SURFACE * small
                || self.across > ANGLE_GRAIN * foot.rho
            {
                return None;
            }
            let axis = self.torus.z_axis();
            let radial = self.radial(foot.u);
            let du = dp.dot(axis.cross(radial)) / foot.rho;
            let dv =
                (foot.out * dp.dot(axis) - foot.height * dp.dot(radial)) / (foot.tube * foot.tube);
            let rho = self.torus.major_radius() + small * foot.out / foot.tube;
            let weight = node.w * half;
            measure.add(weight, offset, dp.length(), (rho * du).hypot(small * dv));
            let (u, v) = panel.lift(foot.u, foot.v);
            self.column(
                &mut sums,
                columns,
                Step { u, v, du, dv },
                weight * run.sense,
            );
        }
        Some((sums, measure))
    }

    /// The straight step in the chart that closes the gap two edges leave at
    /// their vertex.
    fn bridge(&self, bridge: &Bridge, columns: Columns) -> Sums {
        let mut sums = Sums::default();
        let ((u, v), (to_u, to_v)) = (bridge.from, bridge.to);
        let (du, dv) = (to_u - u, to_v - v);
        for node in gauss_legendre_points(3) {
            let t = 0.5 * (node.x + 1.0);
            let at = Step {
                u: t.mul_add(du, u),
                v: t.mul_add(dv, v),
                du,
                dv,
            };
            self.column(&mut sums, columns, at, 0.5 * node.w);
        }
        sums
    }
}

/// A stretch of a panel read by one rule.
struct Stretch {
    panel: usize,
    range: (f64, f64),
    sums: Sums,
    measure: EdgeMeasure,
}

/// A loop's sum, with what its reading left open.
struct LoopSum {
    sums: Sums,
    outer: bool,
    winds: bool,
}

/// A torus face read on its loops, before it is settled which of the regions
/// they bound it is.
pub(super) struct Boundary<'a> {
    torus: &'a ToroidalSurface,
    loops: Vec<Loop<'a>>,
    columns: Vec<Columns>,
    sums: Vec<LoopSum>,
    ring: Sums,
    fitted: FittedEdges,
    /// Largest error an area read here may have.
    error: f64,
    /// Largest distance of a boundary point off the torus.
    offset: f64,
}

/// A boundary reading about the caller's reference, with the same reading
/// about the torus's centre for the checks that accept it.
struct Reading {
    reading: GreenReading,
    central: CentralReading,
}

/// A face's sums about the torus's centre, its vector area with them.
pub(super) struct CentralReading {
    pub(super) contribution: FaceContribution,
    pub(super) flux: Vec3,
}

impl CentralReading {
    /// Every sum with its power of length.
    fn terms(&self) -> [(f64, i32); 17] {
        let c = &self.contribution;
        [
            (c.area, 2),
            (self.flux.x(), 2),
            (self.flux.y(), 2),
            (self.flux.z(), 2),
            (c.volume, 3),
            (c.centroid_x, 3),
            (c.centroid_y, 3),
            (c.centroid_z, 3),
            (c.volume_moment_x, 4),
            (c.volume_moment_y, 4),
            (c.volume_moment_z, 4),
            (c.volume_second_x, 5),
            (c.volume_second_y, 5),
            (c.volume_second_z, 5),
            (c.volume_product_xy, 5),
            (c.volume_product_xz, 5),
            (c.volume_product_yz, 5),
        ]
    }

    /// The largest difference from a `sampled` reading in any sum, each
    /// against the sampled area times its remaining powers of `length`.
    fn misfit(&self, sampled: &Self, length: f64) -> f64 {
        let area = sampled.contribution.area.max(f64::MIN_POSITIVE);
        self.terms()
            .into_iter()
            .zip(sampled.terms())
            .map(|((x, power), (y, _))| (x - y).abs() / (area * length.powi(power - 2)))
            .fold(0.0, |most, d| if d > most || d.is_nan() { d } else { most })
    }
}

impl<'a> Boundary<'a> {
    /// `None` where the face has no trim this path is for, a loop has no
    /// certified lift, the loops wind in more than one way, a point stands
    /// off the torus or beside its axis, or the sums do not converge.
    pub(super) fn read(
        topo: &'a Topology,
        face: &Face,
        torus: &'a ToroidalSurface,
        reference: Point3,
    ) -> Result<Option<Self>, CheckError> {
        if !has_curved_trim(topo, face, torus) {
            return Ok(None);
        }
        let Some(mut loops) = chart::loops(topo, face, torus)? else {
            return Ok(None);
        };
        let Some(columns) = choose_columns(&mut loops) else {
            return Ok(None);
        };
        let from_center = reference - torus.center();
        let origin = torus.center() - Point3::new(0.0, 0.0, 0.0);
        let length = torus.major_radius() + torus.minor_radius();
        let surface = Surface {
            torus,
            grain: GRAIN * (origin.length() + length),
            across: GRAIN * (across(origin, torus.z_axis()).length() + length),
            reference: Point3::new(from_center.x(), from_center.y(), from_center.z()),
        };
        Ok(Self::integrate(&surface, loops, columns, reference))
    }

    fn integrate(
        surface: &Surface<'a>,
        loops: Vec<Loop<'a>>,
        columns: Vec<Columns>,
        reference: Point3,
    ) -> Option<Self> {
        let torus = surface.torus;
        let length = torus.major_radius() + torus.minor_radius();
        let ring = surface.complete();
        // Every panel once, for the size the differences are held to.
        let mut rules = 0_usize;
        let mut whole = Vec::with_capacity(loops.len());
        let mut rough = Accumulator::default();
        let mut gross = 0.0;
        for (this, &columns) in loops.iter().zip(&columns) {
            let mut stretches = Vec::with_capacity(this.panels.len());
            for (index, panel) in this.panels.iter().enumerate() {
                let range = (0.0, 1.0);
                let (sums, measure) = surface.rule(&this.runs[panel.run], panel, columns, range)?;
                rough.absorb(&sums.central);
                gross += sums.central.area.abs();
                stretches.push(Stretch {
                    panel: index,
                    range,
                    sums,
                    measure,
                });
            }
            rules += stretches.len();
            whole.push(stretches);
        }
        let limit = 3 * rules + MAX_RULES;
        // Coordinates far from the origin round. That moves a stretch over its
        // length, and turns it over its columns: a spline's tangent is a
        // difference of its control points.
        let grain = surface.grain;
        let around = ring.central.area;
        let winds = loops.iter().any(Loop::winds);
        let area = into_ring(rough.area, around).0.min(if winds {
            f64::INFINITY
        } else {
            rough.area.abs()
        });
        let settled = SETTLED * area + 0.1 * ROUNDING * gross;

        let mut fitted = FittedEdges::default();
        let (mut open, mut blur) = (0.0_f64, 0.0_f64);
        let (mut offset, mut reach) = (0.0_f64, 0.0_f64);
        let mut sums = Vec::with_capacity(loops.len());
        for ((this, &columns), stretches) in loops.iter().zip(&columns).zip(whole) {
            let width = surface.width(this, columns);
            let mut total = Sums::default();
            for bridge in &this.bridges {
                total.absorb(&surface.bridge(bridge, columns));
            }
            let mut edges: Vec<_> = this
                .runs
                .iter()
                .map(|_| [(); 2].map(|()| (Sums::default(), EdgeMeasure::default())))
                .collect();
            let mut stack: Vec<_> = stretches
                .into_iter()
                .map(|stretch| (stretch, 0_u32, f64::INFINITY))
                .collect();
            while let Some((stretch, halved, before)) = stack.pop() {
                let panel = &this.panels[stretch.panel];
                let (lo, hi) = stretch.range;
                let middle = f64::midpoint(lo, hi);
                let read = |range| {
                    surface
                        .rule(&this.runs[panel.run], panel, columns, range)
                        .map(|(sums, measure)| Stretch {
                            panel: stretch.panel,
                            range,
                            sums,
                            measure,
                        })
                };
                let halves = [read((lo, middle))?, read((middle, hi))?];
                rules += 2;
                let mut fine = halves[0].sums.clone();
                fine.absorb(&halves[1].sums);
                let left = difference(&stretch.sums.central, &fine.central, length);
                if left.is_nan() {
                    return None;
                }
                // Halving takes a smooth stretch's difference down by orders;
                // one that stays is rounding.
                let blurred = grain * (stretch.measure.length + width);
                let resolved = settled + blurred;
                if left > resolved && left < 0.25 * before && halved < MAX_HALVINGS && rules < limit
                {
                    stack.extend(halves.map(|half| (half, halved + 1, left)));
                    continue;
                }
                open += left;
                blur += blurred;
                let [coarse_edge, fine_edge] = &mut edges[panel.run];
                coarse_edge.0.absorb(&stretch.sums);
                merge(&mut coarse_edge.1, stretch.measure);
                fine_edge.0.absorb(&fine);
                for half in &halves {
                    merge(&mut fine_edge.1, half.measure);
                }
            }
            for (run, [coarse, fine]) in this.runs.iter().zip(&edges) {
                fitted.add(
                    (&coarse.0.about, coarse.1),
                    (&fine.0.about, fine.1),
                    run.span.end_reach(run.trim.0, run.trim.1, reference),
                );
                offset = offset.max(coarse.1.offset).max(fine.1.offset);
                reach += fine.1.length;
                total.absorb(&fine.0);
            }
            sums.push(LoopSum {
                sums: total,
                outer: this.outer,
                winds: this.winds(),
            });
        }
        let rounding = ROUNDING.mul_add(gross, blur);
        (open <= CONVERGED.mul_add(area, rounding)).then_some(Self {
            torus,
            loops,
            columns,
            sums,
            ring,
            fitted,
            error: open + rounding + offset * reach,
            offset,
        })
    }

    /// The region left of every loop.
    fn region(&self, turned: &[bool], sign: f64) -> Option<(Reading, i32)> {
        let mut total = Sums::default();
        for (this, &turned) in self.sums.iter().zip(turned) {
            if turned {
                total.absorb(&this.sums.scaled(-1.0));
            } else {
                total.absorb(&this.sums);
            }
        }
        let (area, rings) = into_ring(total.central.area, self.ring.central.area);
        // Near nothing or near the whole ring the error decides which it is.
        let clear = area.min(self.ring.central.area - area);
        if clear.is_nan() || clear <= 4.0 * self.error {
            return None;
        }
        total.absorb(&self.ring.scaled(f64::from(rings)));
        let central = CentralReading {
            flux: total.central.flux(sign),
            contribution: total.central.finish(sign),
        };
        let reading = finish(total.about, sign, &self.fitted)?;
        Some((Reading { reading, central }, rings))
    }

    /// Which loops run against the convention the sampled path reads by, a
    /// closed outer loop round its inside and every hole the other way.
    /// `None` where it has none.
    fn against_convention(&self) -> Option<Vec<bool>> {
        let outer = self.sums.iter().filter(|this| this.outer).count();
        (outer <= 1 && self.sums.iter().all(|this| !this.winds)).then(|| {
            self.sums
                .iter()
                .map(|this| (this.sums.central.area > 0.0) != this.outer)
                .collect()
        })
    }

    /// The face's reading that measures the region `sampled` does, or where
    /// that is `None` (the sampled path refuses the face) the one its loops
    /// alone settle.
    ///
    /// Loops stored the wrong way round bound another region than the one the
    /// face is taken for, and only the sampled path can say which it is. Both
    /// regions are compared with it in every sum: one must fit it to its own
    /// error and the other clearly not.
    pub(super) fn reading(
        &self,
        sign: f64,
        sampled: Option<&CentralReading>,
    ) -> Option<GreenReading> {
        let mut candidates = vec![vec![false; self.loops.len()]];
        if let Some(turned) = self.against_convention()
            && turned.contains(&true)
        {
            sampled?;
            candidates.push(turned);
        }
        let length = self.torus.major_radius() + self.torus.minor_radius();
        let mut best: Option<(f64, Vec<bool>, Reading, i32)> = None;
        let mut next = f64::INFINITY;
        for turned in candidates {
            let Some((read, rings)) = self.region(&turned, sign) else {
                continue;
            };
            let misfit = sampled.map_or(0.0, |sampled| read.central.misfit(sampled, length));
            if misfit.is_nan() {
                return None;
            }
            match &best {
                Some((least, ..)) if *least <= misfit => next = next.min(misfit),
                _ => {
                    next = best.map_or(next, |(least, ..)| least);
                    best = Some((misfit, turned, read, rings));
                }
            }
        }
        let (misfit, turned, read, rings) = best?;
        let fits = sampled.is_none_or(|sampled| {
            misfit <= SAMPLED
                && next > SAMPLED.max(CLEARLY * misfit)
                && reads_sampled_region(&read.central.contribution, &sampled.contribution)
        });
        (fits
            && self.is_one_layer(&turned, rings)
            && !crossing::any(self.torus, &self.loops, self.offset))
        .then_some(read.reading)
    }

    /// Whether the material lies one layer deep left of every loop and not at
    /// all on its right.
    ///
    /// The region rule adds up areas, which two loops one inside the other
    /// or a hole outside its outline still have. The layers at a point are
    /// counted as the areas are, by the loops its column crosses on the way
    /// from the base, on chords of the loops. A chord whose column comes near
    /// another one is passed over for the next.
    fn is_one_layer(&self, turned: &[bool], rings: i32) -> bool {
        const TRIED: usize = 8;
        let across = self
            .columns
            .iter()
            .zip(&self.loops)
            .any(|(columns, this)| this.winds() && matches!(columns, Columns::Ring { .. }));
        let outlines: Vec<_> = self
            .loops
            .iter()
            .zip(&self.columns)
            .zip(turned)
            .map(|((this, &columns), &turned)| Outline::new(this, columns, across, turned))
            .collect();
        outlines.iter().enumerate().all(|(own, outline)| {
            outline
                .straightest(TRIED)
                .into_iter()
                .find_map(|index| layers_beside(&outlines, own, index, rings))
                .unwrap_or(false)
        })
    }
}

fn merge(into: &mut EdgeMeasure, other: EdgeMeasure) {
    into.offset = into.offset.max(other.offset);
    into.length += other.length;
    into.projected_length += other.projected_length;
}

/// `area` moved by whole rings into `(0, around]`, and by how many.
fn into_ring(area: f64, around: f64) -> (f64, i32) {
    #[allow(clippy::cast_possible_truncation)]
    let rings = 1 - (area / around).ceil() as i32;
    (f64::from(rings).mul_add(around, area), rings)
}

/// The columns of every loop. Loops that wind are moved by whole turns to
/// start beside the first of them, so that a thin band is a difference of
/// short columns. `None` when no one kind of columns reads them all.
fn choose_columns(loops: &mut [Loop<'_>]) -> Option<Vec<Columns>> {
    let mut shared: Option<((i32, i32), Columns)> = None;
    let mut turns = (0, 0);
    let mut chosen = Vec::with_capacity(loops.len());
    for this in loops {
        let ((u0, u1), (v0, v1)) = this.extent(0.0);
        if !this.winds() {
            chosen.push(if v1 - v0 <= u1 - u0 {
                Columns::Tube {
                    base: f64::midpoint(v0, v1),
                    shear: 0.0,
                }
            } else {
                Columns::Ring {
                    base: f64::midpoint(u0, u1),
                }
            });
            continue;
        }
        let (along, round) = this.winding;
        turns = (turns.0 + along, turns.1 + round);
        let middle = |this: &Loop<'_>| {
            if along == 0 {
                return f64::midpoint(u0, u1);
            }
            let (_, (low, high)) = this.extent(f64::from(round * along));
            f64::midpoint(low, high)
        };
        let first = match (along, round) {
            (1 | -1, _) => Columns::Tube {
                base: middle(this),
                shear: f64::from(round * along),
            },
            (0, 1 | -1) => Columns::Ring { base: middle(this) },
            _ => return None,
        };
        let (winding, columns) = *shared.get_or_insert((this.winding, first));
        if winding != this.winding && winding != (-along, -round) {
            return None;
        }
        let (Columns::Tube { base, .. } | Columns::Ring { base }) = columns;
        let turn = TAU * ((base - middle(this)) / TAU).round();
        if along == 0 {
            this.shift(turn, 0.0);
        } else {
            this.shift(0.0, turn);
        }
        chosen.push(columns);
    }
    (turns == (0, 0)).then_some(chosen)
}

/// One chord of a loop's outline: `(abscissa, ordinate)` at both ends, the
/// abscissa being the angle its columns stand at.
struct Chord {
    from: (f64, f64),
    to: (f64, f64),
    /// How far the loop bows away from it.
    bow: f64,
}

/// A loop as chords, for counting layers.
struct Outline {
    chords: Vec<Chord>,
    base: (f64, f64),
    /// The layers a chord that runs up the abscissa closes between its base and
    /// itself: `-1` for columns round the tube, `1` for columns along the ring.
    sense: f64,
}

impl Outline {
    /// `across` stands the columns along the ring instead of round the tube.
    fn new(this: &Loop<'_>, columns: Columns, across: bool, turned: bool) -> Self {
        let place = |(u, v): (f64, f64)| if across { (v, u) } else { (u, v) };
        let chords: Vec<_> = this
            .outline()
            .iter()
            .map(|&(from, to, bow)| Chord {
                from: place(from),
                to: place(to),
                bow,
            })
            .collect();
        let base = match columns {
            // Where a loop that closes starts its columns changes no layer.
            _ if !this.winds() => (0.0, 0.0),
            Columns::Tube { base, shear } => (base, shear),
            Columns::Ring { base } => (base, 0.0),
        };
        Self {
            chords,
            base,
            sense: if across == turned { -1.0 } else { 1.0 },
        }
    }

    /// The straightest chords of those that run well along the abscissa.
    fn straightest(&self, count: usize) -> Vec<usize> {
        use remus_math::compact_sort::CompactSort;
        let run = |chord: &Chord| (chord.to.0 - chord.from.0).abs();
        let longest = self.chords.iter().map(run).fold(0.0, f64::max);
        let mut order: Vec<_> = (0..self.chords.len())
            .filter(|&index| run(&self.chords[index]) > 0.25 * longest)
            .collect();
        order.compact_sort_by(|&a, &b| self.chords[a].bow.total_cmp(&self.chords[b].bow));
        order.truncate(count);
        order
    }
}

/// Whether one layer lies left of the chord `index` of the outline `own` and
/// none on its right. `None` where another chord comes too near to tell.
fn layers_beside(outlines: &[Outline], own: usize, index: usize, rings: i32) -> Option<bool> {
    let chord = &outlines[own].chords[index];
    let abscissa = f64::midpoint(chord.from.0, chord.to.0);
    let ordinate = f64::midpoint(chord.from.1, chord.to.1);
    let mut above = f64::from(rings);
    let mut jump = 0.0;
    for (which, outline) in outlines.iter().enumerate() {
        for (at, other) in outline.chords.iter().enumerate() {
            let (a, b) = (other.from.0, other.to.0);
            let (low, high) = (a.min(b), a.max(b));
            // The images of the column this chord crosses.
            let first = TAU.mul_add(((low - abscissa) / TAU).ceil(), abscissa);
            let images = std::iter::successors(Some(first), |image| Some(image + TAU));
            for image in images.take_while(|&image| image < high) {
                let t = (image - a) / (b - a);
                let height = t.mul_add(other.to.1 - other.from.1, other.from.1);
                let sense = if b > a { outline.sense } else { -outline.sense };
                let base = outline.base.1.mul_add(image, outline.base.0);
                let own_chord = which == own && at == index;
                let beside = if own_chord {
                    jump = -sense;
                    // Just above it: not under this chord.
                    ((height - ordinate) / TAU).round() - 1.0
                } else {
                    let turns = (height - ordinate) / TAU;
                    let near = (turns - turns.round()).abs() * TAU;
                    if near <= 4.0 * (other.bow + chord.bow) + 1e-9 {
                        return None;
                    }
                    turns.floor()
                };
                let below = ((base - ordinate) / TAU).floor();
                above += sense * (beside - below);
            }
        }
    }
    let (upper, lower) = (above, above - jump);
    let (left, right) = if jump > 0.0 {
        (upper, lower)
    } else {
        (lower, upper)
    };
    Some((left - 1.0).abs() < 0.5 && right.abs() < 0.5)
}
