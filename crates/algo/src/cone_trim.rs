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
//! A wire is read as a polyline of samples lifted continuously into the
//! cone's `(u, v)` chart ([`ChartLoop`]). Write `L` for the model-space
//! polyline, `s` for its certified deviation from the wire, and `X` for the
//! curve on the cone whose chart image is the polygon of the lifted samples.
//! On one chord the cone's parametrization `apex + v g(u)`, with `|g'|` and
//! `|g''|` at most 1, gives `|X''| <= 2 |du dv| + |v| du^2`, so `X` stays
//! within `e = max (2 |du dv| + |v| du^2) / 8` of `L`. The straight homotopy
//! from the wire to `X` therefore stays within `s + e` of `L`, and its
//! nearest points on the cone within twice that. While that reach is well
//! under the wire's distance from the cone's axis, the nearest point is
//! unique and continuous, so a carrier point farther than the reach from `L`
//! is on the same side of the wire as of the polygon.

use std::cell::OnceCell;
use std::f64::consts::TAU;

use remus_math::surfaces::ConicalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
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

/// One wire's outline, on one nappe of the cone, and how far its polygon can
/// be trusted.
struct Outline {
    chart: ChartLoop,
    /// Points farther than this from the outline are decided by its polygon.
    reach: f64,
}

impl Outline {
    /// `chart` as a certified outline on `cone`; `None` when it comes too
    /// near the cone's axis for its reach, or lies on both nappes.
    fn certified(cone: &ConicalSurface, chart: ChartLoop, band: f64) -> Option<Self> {
        let n = chart.uv.len();
        let mut lift = 0.0_f64;
        for i in 0..n {
            let (a, b) = (chart.uv[i], chart.uv[(i + 1) % n]);
            let (du, dv) = ((b.x() - a.x()).abs(), (b.y() - a.y()).abs());
            let v = a.y().abs().max(b.y().abs());
            lift = lift.max((2.0 * du).mul_add(dv, v * du * du) / 8.0);
        }
        let reach = 2.0f64.mul_add(chart.sagitta + lift, band);
        let nearest = if chart.lo.y() > 0.0 {
            chart.lo.y()
        } else {
            -chart.hi.y()
        };
        // Also false for a reach that is not a number.
        (reach <= REACH_SHARE * nearest * cone.half_angle().cos()).then_some(Self { chart, reach })
    }

    fn side(&self, p: Point3, uv: (f64, f64)) -> Side {
        let near = self.chart.distance(p);
        if near.is_nan() || near <= self.reach {
            Side::Unknown
        } else if self.chart.contains(uv, false) {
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
        /// Slant distance of the rim, negative on the lower nappe.
        rim: f64,
        /// Slant distance from the rim or the apex within which a point is
        /// not decided.
        band: f64,
    },
}

impl Outer {
    fn side(&self, p: Point3, uv: (f64, f64)) -> Side {
        match self {
            Self::Outline(outline) => outline.side(p, uv),
            Self::Pointed { rim, band } => {
                // Slant distance inward of the rim, and up from the apex.
                let (inward, up) = (rim.abs() - uv.1 * rim.signum(), uv.1 * rim.signum());
                if inward > *band && up > *band {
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
        let uv = cone.project_point(p);
        let mut on_face = true;
        match self.outer.as_ref().map(|outer| outer.side(p, uv)) {
            Some(Side::Outside) => return Side::Outside,
            Some(Side::Inside) => {}
            Some(Side::Unknown) | None => on_face = false,
        }
        for hole in &self.holes {
            match hole.as_ref().map(|outline| outline.side(p, uv)) {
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
    let mut rim: Option<f64> = None;
    let mut turned = 0.0;
    let mut reaches_apex = false;
    let mut seams: Vec<(EdgeId, bool)> = Vec::new();
    for oe in topo.wire(wire).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let to_centre = circle.center() - cone.apex();
                let off_axis = to_centre - cone.axis() * cone.axis().dot(to_centre);
                let (_, v) = cone.project_point(circle.evaluate(0.0));
                let tilt = circle.normal().cross(cone.axis()).length() * circle.radius();
                if off_axis.length() > stated
                    || tilt > stated
                    || (cone.radius_at(v).abs() - circle.radius()).abs() > stated
                    || (*rim.get_or_insert(v) - v).abs() > stated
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
    let rim = rim?;
    let band = BOUNDARY_BAND * stated / cone.half_angle().sin().abs();
    (paired && reaches_apex && (turned.abs() - TAU).abs() <= 1e-9 && rim.abs() > 2.0 * band)
        .then_some(Outer::Pointed { rim, band })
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
