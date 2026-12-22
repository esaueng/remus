//! Which side of a trimmed cone face's boundary a point of its carrier lies on.
//!
//! Three readers ask. The ray-cast classifier needs the crossings of a ray
//! with a cone face that has holes, or whose outline is not a rectangle in
//! the cone's chart ([`ConeOutlines`]).
//!
//! Phase EF finds an edge's crossings on a face's infinite carrier. Two
//! labels wrapped onto one cone have caps on the same carrier, side by side:
//! every rim edge of one lies on the carrier of the other's cap, within the
//! fit of its curve, and is read as crossing it dozens of times, nowhere
//! near the cap. [`ConeTrim::excludes`] lets the phase drop such a crossing,
//! and only a crossing it proves off the face: a face, a wire or a point it
//! cannot decide keeps every crossing it had.
//!
//! The face splitter drops a section that runs inside a hole. It reads a
//! hole as a polygon of chart points each projected alone, and those of a
//! hole across the chart's seam lie on two turns of the axis: the polygon
//! then covers the rest of the turn as well. [`ConeTrim::includes`] keeps a
//! section with a point proved on the face.
//!
//! # Certificate
//!
//! A point is read at its foot on one nappe: with `h` its height over the
//! apex along the axis and `r` its distance from the axis, the foot of the
//! perpendicular to the generator lies `v = r cos a + h sin a` along it, and
//! the point stands `|h cos a - r sin a|` off it. The foot moves no farther
//! than the point does, however flat the cone, and so does its angle `u`: an
//! error `d` in the point turns it by `d / r`, an arc of `d`. (The carrier's
//! own projection takes `v = h / sin a`, which multiplies any error in the
//! height by `1 / sin a`.) So the rounding of a foot is one of model space,
//! and is charged as one.
//!
//! A wire is read as a polyline of samples whose feet are lifted continuously
//! into the `(u, v)` chart ([`ChartLoop`]). Write `L` for the model-space
//! polyline, `s` for its certified deviation from the wire, `o` for the
//! farthest a sample stands off its foot, rounding included, and `X` for the
//! curve on the cone whose chart image is the polygon of the lifted feet. On
//! one chord the cone's parametrization `apex + v g(u)`, with `|g'|` and
//! `|g''|` at most 1, gives `|X''| <= 2 |du dv| + |v| du^2`, so `X` stays
//! within `e = max (2 |du dv| + |v| du^2) / 8` of the chord between its ends'
//! feet, and within `e + o` of `L`. The straight homotopy from the wire to
//! `X` therefore stays within `max (s, e + o)` of `L` and within `s + e + o`
//! of the cone, and its feet within `2 (s + e + o)` of `L`. While that reach
//! is well under the wire's distance from the cone's axis, the foot is unique
//! and continuous. A point whose own foot is farther than the reach from `L`
//! is then on the same side of the wire as of the polygon. The foot is as far
//! from `L` as the point is, less at most how far the point stands off.
//!
//! None of this assumes that a wire lies on the cone, or a point on it: both
//! distances are measured. A point near both nappes, or near neither, is not
//! decided.

use std::cell::OnceCell;
use std::f64::consts::TAU;

use remus_math::surfaces::ConicalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::wire::WireId;

use crate::chart_trim::{ChartLoop, chart_loop, exclusion_loop};

/// Multiple of the linear tolerance within which a point counts as on a
/// wire, whatever the outline's own reach: the margin phase EF gives planar
/// and NURBS outlines.
const BOUNDARY_BAND: f64 = 10.0;

/// Chord error of the refined outlines, as a fraction of the outline's
/// extent.
const REFINED_ERROR_RATIO: f64 = 1e-4;

/// Rounding of a foot and of the distances compared with it, as a multiple of
/// the unit roundoff at the largest coordinate read: some twenty operations
/// on coordinates and unit vectors.
const FOOT_ROUNDING: f64 = 64.0 * f64::EPSILON;

/// Largest share of a wire's distance from the cone's axis its reach may be.
const REACH_SHARE: f64 = 0.25;

/// Which side of a wire, or of a face's whole boundary, a carrier point is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// Certainly enclosed by the wire, or on the face.
    Inside,
    /// Certainly not enclosed by the wire, or off the face, and not on the
    /// boundary.
    Outside,
    /// Too near the boundary to tell, or not readable.
    Unknown,
}

/// One nappe of a cone: `1` along its axis, `-1` against it.
#[derive(Clone, Copy)]
struct Nappe(f64);

const NAPPES: [Nappe; 2] = [Nappe(1.0), Nappe(-1.0)];

/// The foot of a point on one nappe of a cone.
struct Foot {
    /// Slant distance from the apex, negative on the lower nappe.
    v: f64,
    /// Distance of the point from this nappe's generator, and from the other
    /// nappe's in the same half-plane through the axis.
    off: f64,
    off_other: f64,
    /// Bound on the rounding of the foot and of these distances.
    rounding: f64,
}

impl Foot {
    fn of(cone: &ConicalSurface, nappe: Nappe, p: Point3) -> Self {
        let to_point = p - cone.apex();
        let along = cone.axis().dot(to_point);
        let h = nappe.0 * along;
        let r = (to_point - cone.axis() * along).length();
        let (sin, cos) = cone.half_angle().sin_cos();
        let scale =
            p.0.iter()
                .chain(&cone.apex().0)
                .fold(0.0_f64, |scale, x| scale.max(x.abs()));
        Self {
            v: nappe.0 * r.mul_add(cos, h * sin),
            off: h.mul_add(cos, -(r * sin)).abs(),
            off_other: h.mul_add(cos, r * sin).abs(),
            rounding: FOOT_ROUNDING * scale,
        }
    }

    /// `None` for a point on this nappe and clear of the other. Otherwise the
    /// side of a wire on this nappe it lies on: outside when it is on the
    /// other nappe and clear of this one, unknown when it is on both or on
    /// neither.
    fn elsewhere(&self, band: f64) -> Option<Side> {
        let near = band + self.rounding;
        match (self.off <= near, self.off_other <= near) {
            (true, false) => None,
            (false, true) => Some(Side::Outside),
            // Also for distances that are not numbers.
            (true, true) | (false, false) => Some(Side::Unknown),
        }
    }
}

/// One wire's outline, on one nappe of the cone, and how far its polygon can
/// be trusted.
struct Outline {
    /// The wire's samples, `uv` their feet.
    chart: ChartLoop,
    nappe: Nappe,
    band: f64,
    /// Points whose feet are farther than this from the outline are decided
    /// by its polygon.
    reach: f64,
}

impl Outline {
    /// `chart` as a certified outline on `cone`; `None` when it comes too
    /// near the cone's axis for its reach.
    fn certified(cone: &ConicalSurface, mut chart: ChartLoop, band: f64) -> Option<Self> {
        // The nappe the samples stand off the least.
        let read = |nappe| {
            let feet: Vec<Foot> = chart
                .pts
                .iter()
                .map(|&p| Foot::of(cone, nappe, p))
                .collect();
            let off = feet
                .iter()
                .fold(0.0_f64, |off, foot| off.max(foot.off + foot.rounding));
            (nappe, feet, off)
        };
        let [upper, lower] = NAPPES.map(read);
        let (nappe, feet, off) = if upper.2 <= lower.2 { upper } else { lower };

        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for (uv, foot) in chart.uv.iter_mut().zip(&feet) {
            *uv = Point2::new(uv.x(), foot.v);
            (lo, hi) = (lo.min(foot.v), hi.max(foot.v));
        }
        chart.lo = Point2::new(chart.lo.x(), lo);
        chart.hi = Point2::new(chart.hi.x(), hi);

        let n = chart.uv.len();
        let mut lift = 0.0_f64;
        for i in 0..n {
            let (a, b) = (chart.uv[i], chart.uv[(i + 1) % n]);
            let (du, dv) = ((b.x() - a.x()).abs(), (b.y() - a.y()).abs());
            let v = a.y().abs().max(b.y().abs());
            lift = lift.max((2.0 * du).mul_add(dv, v * du * du) / 8.0);
        }
        let reach = 2.0f64.mul_add(chart.sagitta + lift + off, band);
        // Every foot's slant distance is positive on the nappe itself.
        let nearest = (nappe.0 * lo).min(nappe.0 * hi);
        // Also false for a reach that is not a number.
        (reach <= REACH_SHARE * nearest * cone.half_angle().cos()).then_some(Self {
            chart,
            nappe,
            band,
            reach,
        })
    }

    fn side(&self, cone: &ConicalSurface, p: Point3, u: f64) -> Side {
        let foot = Foot::of(cone, self.nappe, p);
        if let Some(side) = foot.elsewhere(self.band) {
            return side;
        }
        let near = self.chart.distance(p);
        if near.is_nan() || near <= self.reach + foot.off + 2.0 * foot.rounding {
            Side::Unknown
        } else if self.chart.contains((u, foot.v), false) {
            Side::Inside
        } else {
            Side::Outside
        }
    }
}

/// A face's outer wire: an outline, or the whole nappe from the apex to one
/// parallel, whose chart outline would run through the apex.
enum Outer {
    Outline(Outline),
    Pointed {
        nappe: Nappe,
        /// Slant distance of the rim's foot, negative on the lower nappe.
        rim: f64,
        /// Slant distance from the rim or the apex within which a point is
        /// not decided.
        band: f64,
    },
}

impl Outer {
    fn side(&self, cone: &ConicalSurface, p: Point3, u: f64) -> Side {
        match self {
            Self::Outline(outline) => outline.side(cone, p, u),
            Self::Pointed { nappe, rim, band } => {
                let foot = Foot::of(cone, *nappe, p);
                if let Some(side) = foot.elsewhere(*band) {
                    return side;
                }
                let band = band + foot.off + foot.rounding;
                // Slant distance inward of the rim, and up from the apex.
                let up = nappe.0 * foot.v;
                let inward = nappe.0 * rim - up;
                if inward > band && up > band {
                    Side::Inside
                } else if inward < -band || up < -band {
                    Side::Outside
                } else {
                    Side::Unknown
                }
            }
        }
    }
}

/// A cone face's wires read at one chord error. A wire with no certified
/// outline is `None` and says nothing.
pub struct ConeOutlines {
    outer: Option<Outer>,
    holes: Vec<Option<Outline>>,
}

impl ConeOutlines {
    /// The outlines of `face` at a fine chord error, for a face the band and
    /// angular-patch models do not describe: one with holes, or one whose
    /// outer outline is not a rectangle in the chart. `None` for any other
    /// face, and when any wire has no certified outline.
    pub fn of_trimmed_face(
        topo: &Topology,
        face: &Face,
        cone: &ConicalSurface,
        tol: Tolerance,
    ) -> Option<Self> {
        if face.inner_wires().is_empty()
            && chart_loop(topo, face.surface(), face.outer_wire(), tol)
                .is_none_or(|outline| outline.is_chart_rectangle())
        {
            return None;
        }
        let outlines = Self::read(topo, face, cone, tol, true);
        (outlines.outer.is_some() && outlines.holes.iter().all(Option::is_some)).then_some(outlines)
    }

    fn read(
        topo: &Topology,
        face: &Face,
        cone: &ConicalSurface,
        tol: Tolerance,
        refine: bool,
    ) -> Self {
        let outline = |wire| read_outline(topo, face.surface(), cone, wire, tol, refine);
        let outer = face.outer_wire();
        Self {
            outer: outline(outer)
                .map(Outer::Outline)
                .or_else(|| pointed_lateral(topo, cone, outer, tol)),
            holes: face
                .inner_wires()
                .iter()
                .map(|&wire| outline(wire))
                .collect(),
        }
    }

    /// Which side of the face's boundary the carrier point `p` lies on.
    pub fn side(&self, cone: &ConicalSurface, p: Point3) -> Side {
        let (u, _) = cone.project_point(p);
        let mut on_face = true;
        match self.outer.as_ref().map(|outer| outer.side(cone, p, u)) {
            Some(Side::Outside) => return Side::Outside,
            Some(Side::Inside) => {}
            Some(Side::Unknown) | None => on_face = false,
        }
        for hole in &self.holes {
            match hole.as_ref().map(|outline| outline.side(cone, p, u)) {
                Some(Side::Inside) => return Side::Outside,
                Some(Side::Outside) => {}
                Some(Side::Unknown) | None => on_face = false,
            }
        }
        if on_face { Side::Inside } else { Side::Unknown }
    }

    /// Largest distance of the face from the cone's axis.
    pub fn largest_radius(&self, cone: &ConicalSurface) -> f64 {
        let slant = match &self.outer {
            Some(Outer::Outline(outline)) => {
                outline.chart.lo.y().abs().max(outline.chart.hi.y().abs())
            }
            Some(Outer::Pointed { rim, .. }) => rim.abs(),
            None => 0.0,
        };
        cone.radius_at(slant)
    }

    /// Number of holes read, for diagnostics.
    pub const fn hole_count(&self) -> usize {
        self.holes.len()
    }
}

/// How far a boundary may stand from where `wire` states it.
fn stated_tolerance(topo: &Topology, wire: WireId, tol: Tolerance) -> Option<f64> {
    let mut stated = tol.linear;
    for oe in topo.wire(wire).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        stated = stated.max(edge.tolerance().unwrap_or(0.0));
        for vertex in [edge.start(), edge.end()] {
            stated = stated.max(topo.vertex(vertex).ok()?.tolerance());
        }
    }
    Some(stated)
}

fn read_outline(
    topo: &Topology,
    surface: &FaceSurface,
    cone: &ConicalSurface,
    wire: WireId,
    tol: Tolerance,
    refine: bool,
) -> Option<Outline> {
    let band = BOUNDARY_BAND * stated_tolerance(topo, wire, tol)?;
    let mut chart = chart_loop(topo, surface, wire, tol)?;
    if refine {
        let first = *chart.pts.first()?;
        let extent = chart
            .pts
            .iter()
            .map(|&p| (p - first).length())
            .fold(0.0, f64::max);
        let error = (REFINED_ERROR_RATIO * extent).max(BOUNDARY_BAND * tol.linear);
        chart = exclusion_loop(topo, surface, wire, error)?;
    }
    Outline::certified(cone, chart, band)
}

/// `wire` as the boundary of a whole nappe down to one parallel: arcs of one
/// circle about the axis making one turn, and straight seams to the apex run
/// once each way.
fn pointed_lateral(
    topo: &Topology,
    cone: &ConicalSurface,
    wire: WireId,
    tol: Tolerance,
) -> Option<Outer> {
    let stated = stated_tolerance(topo, wire, tol)?;
    let mut rim: Option<(Nappe, Foot)> = None;
    let mut turned = 0.0;
    let mut reaches_apex = false;
    let mut seams: Vec<(EdgeId, bool)> = Vec::new();
    for oe in topo.wire(wire).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let to_centre = circle.center() - cone.apex();
                let off_axis = to_centre - cone.axis() * cone.axis().dot(to_centre);
                let tilt = circle.normal().cross(cone.axis()).length() * circle.radius();
                let start = circle.evaluate(0.0);
                let [upper, lower] = NAPPES.map(|nappe| (nappe, Foot::of(cone, nappe, start)));
                let arc = if upper.1.off <= lower.1.off {
                    upper
                } else {
                    lower
                };
                let (v, off) = (arc.1.v, arc.1.off);
                if off_axis.length() > stated
                    || tilt > stated
                    || off > stated
                    || (rim.get_or_insert(arc).1.v - v).abs() > stated
                {
                    return None;
                }
                let (t0, t1) = edge.strict_domain().ok()?;
                turned += if oe.is_forward() { t1 - t0 } else { t0 - t1 }
                    * circle.normal().dot(cone.axis()).signum();
            }
            EdgeCurve::Line => {
                for vertex in [edge.start(), edge.end()] {
                    let p = topo.vertex(vertex).ok()?.point();
                    reaches_apex |= (p - cone.apex()).length() <= stated;
                }
                seams.push((oe.edge(), oe.is_forward()));
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    let paired = seams.iter().all(|&(edge, forward)| {
        seams.iter().filter(|&&(other, _)| other == edge).count() == 2
            && seams.contains(&(edge, !forward))
    });
    // A seam run both ways encloses nothing, wherever it goes.
    let (nappe, foot) = rim?;
    // Every arc's feet lie within a few stated tolerances of this one's.
    let band = BOUNDARY_BAND * stated + foot.rounding;
    (paired && reaches_apex && (turned.abs() - TAU).abs() <= 1e-9 && nappe.0 * foot.v > 2.0 * band)
        .then_some(Outer::Pointed {
            nappe,
            rim: foot.v,
            band,
        })
}

/// The trim of one cone face for phase EF, read on first use and refined only
/// for a point the coarse outlines leave undecided.
pub struct ConeTrim {
    cone: ConicalSurface,
    face: FaceId,
    tol: Tolerance,
    coarse: OnceCell<Option<ConeOutlines>>,
    refined: OnceCell<Option<ConeOutlines>>,
}

impl ConeTrim {
    /// The trim of `face`, whose surface is `cone`.
    pub const fn new(face: FaceId, cone: ConicalSurface, tol: Tolerance) -> Self {
        Self {
            cone,
            face,
            tol,
            coarse: OnceCell::new(),
            refined: OnceCell::new(),
        }
    }

    /// The trim of `face` when its `surface` is a cone.
    pub fn of_face(face: FaceId, surface: &FaceSurface, tol: Tolerance) -> Option<Self> {
        match surface {
            FaceSurface::Cone(cone) => Some(Self::new(face, cone.clone(), tol)),
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => None,
        }
    }

    /// Whether `p`, a point of the carrier to within a few linear
    /// tolerances, is certainly neither on the face nor on its boundary.
    pub fn excludes(&self, topo: &Topology, p: Point3) -> bool {
        self.side(topo, p) == Side::Outside
    }

    /// Whether `p`, such a point, is certainly on the face and not on its
    /// boundary.
    pub fn includes(&self, topo: &Topology, p: Point3) -> bool {
        self.side(topo, p) == Side::Inside
    }

    fn side(&self, topo: &Topology, p: Point3) -> Side {
        let read = |cell: &OnceCell<Option<ConeOutlines>>, refine| {
            cell.get_or_init(|| {
                let face = topo.face(self.face).ok()?;
                Some(ConeOutlines::read(topo, face, &self.cone, self.tol, refine))
            })
            .as_ref()
            .map_or(Side::Unknown, |outlines| outlines.side(&self.cone, p))
        };
        match read(&self.coarse, false) {
            Side::Unknown => read(&self.refined, true),
            decided => decided,
        }
    }
}

#[cfg(test)]
#[path = "cone_trim/fixtures.rs"]
pub mod fixtures;

#[cfg(test)]
#[path = "cone_trim/tests.rs"]
mod tests;
