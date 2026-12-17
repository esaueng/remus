//! Closed-form sharp geometry of blend supports: the edge two supports meet
//! in, and the points where that edge meets a third face.
//!
//! Only intersections with an exact elementary answer are offered: plane,
//! cylinder and sphere pairs whose section is a line or a circle. Anything
//! else (an oblique plane through a cylinder, a torus or cone support) is a
//! refusal; this module never samples or iterates.
//!
//! Cone and torus supports stay excluded on purpose: a cone meets a plane
//! or another quadric in a conic or a quartic with no line/circle form in
//! general, and the cheap, obviously sound rounding bounds below
//! ([`conditioning`]) are stated for line and circle sections only.

use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;

/// Relative scale used to decide that two directions are parallel or that a
/// discriminant vanishes.
const PARALLEL: f64 = 1e-12;

/// The placement envelope: the largest coordinate, offset or radius a
/// blend group's sharp geometry is read from.
///
/// Sections, meets and projections are computed in a local frame at the
/// band they restore ([`Carrier::local`]), so their own arithmetic rounds
/// at the scale of the features, never at the scale of where the part
/// lies. What placement still costs is the rounding of the coordinates
/// themselves: a result moved back into place is rounded once, which is
/// [`placement_rounding`], at most `ε·M` for coordinates of magnitude `M`.
/// The envelope is where that one rounding still fits the rounding
/// [`budget`], a sixteenth of the linear tolerance:
///
/// `ε · M ≤ tol / 16`, so `M = tol / (16 · ε)` ≈ 2.8e7 for `tol = 1e-7`.
///
/// Past it a coordinate cannot be stored to that fraction of the tolerance,
/// and anything outside is refused (typed) before any arithmetic. Inside
/// it every construction is still gated on its own bound ([`condition`]),
/// placement rounding included, so a group nearer the edge can still be
/// refused where a construction amplifies it.
pub(super) fn envelope() -> f64 {
    budget() / f64::EPSILON
}

/// Bound on the rounding of storing a point in place, or moving a local
/// result back into place, at `point`: one rounding of each coordinate,
/// half a unit in the last place of each, `√3/2` of the largest one's in
/// length, which is at most `ε` times that coordinate (taken as at least a
/// unit).
pub(super) fn placement_rounding(point: Point3) -> f64 {
    f64::EPSILON * largest(point).max(1.0)
}

/// Whether `value` is finite and within the [`envelope`].
fn within(value: f64) -> bool {
    value.is_finite() && value.abs() <= envelope()
}

/// Whether every coordinate of `point` is within the [`envelope`].
pub(super) fn point_within(point: Point3) -> bool {
    within(point.x()) && within(point.y()) && within(point.z())
}

/// Whether `direction` is a stored normal or axis the envelope reads:
/// finite, no subnormal component, and of length in `[0.5, 2]`, so that
/// normalising it rounds it by a few units of `f64::EPSILON`.
fn direction_within(direction: Vec3) -> bool {
    let parts = [direction.x(), direction.y(), direction.z()];
    let length = direction.length();
    parts
        .iter()
        .all(|part| part.is_finite() && !part.is_subnormal())
        && (0.5..=2.0).contains(&length)
}

/// Whether a radius is positive, not subnormal and within the envelope.
fn radius_within(radius: f64) -> bool {
    radius > 0.0 && radius.is_normal() && within(radius)
}

/// Whether every vector of an analytic frame (normals, axes, `u`/`v`
/// directions) passes [`direction_within`].
fn frame_within(vectors: &[Vec3]) -> bool {
    vectors.iter().all(|vector| direction_within(*vector))
}

/// Whether every weight of a rational curve or surface is positive and not
/// subnormal, so every point of it lies in the convex hull of its control
/// points (which the envelope bounds).
fn weights_within<'a>(weights: impl IntoIterator<Item = &'a f64>) -> bool {
    weights
        .into_iter()
        .all(|weight| *weight > 0.0 && weight.is_normal())
}

/// Reason given for a frame vector outside `[0.5, 2]`.
const FRAME: &str = "a frame vector it stores is not of a length in [0.5, 2]";

/// Why a face carrier lies outside the [`envelope`], or `None` when every
/// number stored with it is inside: every point, offset and radius within
/// the envelope, and every frame vector (normal, axis, `x`/`y`/`z`
/// direction) of a length in `[0.5, 2]` with no subnormal component, so
/// no evaluation of the carrier leaves a few envelopes.
pub(super) fn surface_outside(surface: &FaceSurface) -> Option<&'static str> {
    let fits = match surface {
        FaceSurface::Plane { normal, d } => {
            if !direction_within(*normal) {
                return Some("its plane normal is not of a length in [0.5, 2]");
            }
            within(d / normal.length())
        }
        FaceSurface::Cylinder(cylinder) => {
            if !direction_within(cylinder.axis()) {
                return Some("its cylinder axis is not of a length in [0.5, 2]");
            }
            if !frame_within(&[cylinder.x_axis(), cylinder.y_axis()]) {
                return Some(FRAME);
            }
            point_within(cylinder.origin()) && radius_within(cylinder.radius())
        }
        FaceSurface::Cone(cone) => {
            if !direction_within(cone.axis()) {
                return Some("its cone axis is not of a length in [0.5, 2]");
            }
            if !frame_within(&[cone.x_axis(), cone.y_axis()]) {
                return Some(FRAME);
            }
            point_within(cone.apex())
        }
        FaceSurface::Sphere(sphere) => {
            if !frame_within(&[sphere.x_axis(), sphere.y_axis(), sphere.z_axis()]) {
                return Some(FRAME);
            }
            point_within(sphere.center()) && radius_within(sphere.radius())
        }
        FaceSurface::Torus(torus) => {
            if !direction_within(torus.z_axis()) {
                return Some("its torus axis is not of a length in [0.5, 2]");
            }
            if !frame_within(&[torus.x_axis(), torus.y_axis()]) {
                return Some(FRAME);
            }
            point_within(torus.center())
                && radius_within(torus.major_radius())
                && radius_within(torus.minor_radius())
        }
        FaceSurface::Nurbs(surface) => {
            if !weights_within(surface.weights().iter().flatten()) {
                return Some("a weight it stores is not positive and normal");
            }
            surface
                .control_points()
                .iter()
                .flatten()
                .all(|point| point_within(*point))
        }
    };
    (!fits).then_some("it stores a number outside the placement envelope")
}

/// Why an edge curve lies outside the [`envelope`], or `None`: as
/// [`surface_outside`], every centre, vertex and size within it and every
/// frame vector (normal, `u`/`v` axis, parabola axis) of a length in
/// `[0.5, 2]`, so samples of the curve stay within a few envelopes.
pub(super) fn curve_outside(curve: &EdgeCurve) -> Option<&'static str> {
    let fits = match curve {
        EdgeCurve::Line => true,
        EdgeCurve::Circle(circle) => {
            if !frame_within(&[circle.normal(), circle.u_axis(), circle.v_axis()]) {
                return Some(FRAME);
            }
            point_within(circle.center()) && radius_within(circle.radius())
        }
        EdgeCurve::Ellipse(ellipse) => {
            if !frame_within(&[ellipse.normal(), ellipse.u_axis(), ellipse.v_axis()]) {
                return Some(FRAME);
            }
            point_within(ellipse.center())
                && radius_within(ellipse.semi_major())
                && radius_within(ellipse.semi_minor())
        }
        EdgeCurve::Hyperbola(hyperbola) => {
            if !frame_within(&[hyperbola.normal(), hyperbola.u_axis(), hyperbola.v_axis()]) {
                return Some(FRAME);
            }
            point_within(hyperbola.center())
                && radius_within(hyperbola.semi_major())
                && radius_within(hyperbola.semi_minor())
        }
        EdgeCurve::Parabola(parabola) => {
            if !frame_within(&[parabola.axis_dir(), parabola.u_axis()]) {
                return Some(FRAME);
            }
            point_within(parabola.vertex()) && radius_within(parabola.focal_length())
        }
        EdgeCurve::PerpendicularCylinderSection(section) => {
            let data = section.data();
            if !frame_within(&[data.small_axis, data.large_axis]) {
                return Some(FRAME);
            }
            point_within(data.center)
                && radius_within(data.small_radius)
                && radius_within(data.large_radius)
        }
        EdgeCurve::NurbsCurve(curve) => {
            if !weights_within(curve.weights()) {
                return Some("a weight it stores is not positive and normal");
            }
            curve
                .control_points()
                .iter()
                .all(|point| point_within(*point))
        }
    };
    (!fits).then_some("it stores a number outside the placement envelope")
}

/// Elementary carrier of a support face, orientation ignored.
#[derive(Clone, Copy, Debug)]
pub(super) enum Carrier {
    /// Points with `normal · p = d`, `normal` unit: the plane stored as
    /// `stored · p = stored_d`, normalised. Normalising rounds the normal
    /// and the offset (each by about `f64::EPSILON` relative), which
    /// misplaces a point by that much of its own coordinates and of the
    /// offset. [`Carrier::local`] therefore reduces the *stored* offset to
    /// the local frame first and normalises after, so in a local frame the
    /// normalisation rounds at the scale of the local offset and the local
    /// points, which [`Carrier::magnitude`] and the callers' scales carry.
    Plane {
        normal: Vec3,
        d: f64,
        stored: Vec3,
        stored_d: f64,
    },
    /// Points at `radius` from the line through `origin` along unit `axis`.
    Cylinder {
        origin: Point3,
        axis: Vec3,
        radius: f64,
    },
    /// Points at `radius` from `center`.
    Sphere { center: Point3, radius: f64 },
}

impl Carrier {
    /// The carrier of `surface`, or `None` when it has no line/circle
    /// sections or lies outside the placement [`envelope`] (so every path
    /// that reads a carrier, third faces included, stays inside it).
    pub(super) fn of(surface: &FaceSurface) -> Option<Self> {
        if surface_outside(surface).is_some() {
            return None;
        }
        match surface {
            FaceSurface::Plane { normal, d } => {
                let length = normal.length();
                (length > 0.0).then(|| Self::Plane {
                    normal: *normal * (1.0 / length),
                    d: d / length,
                    stored: *normal,
                    stored_d: *d,
                })
            }
            FaceSurface::Cylinder(cylinder) => Some(Self::Cylinder {
                origin: cylinder.origin(),
                axis: cylinder.axis(),
                radius: cylinder.radius(),
            }),
            FaceSurface::Sphere(sphere) => Some(Self::Sphere {
                center: sphere.center(),
                radius: sphere.radius(),
            }),
            // A torus or cone support meets its neighbours in curves with no
            // line/circle form in general; NURBS has no closed form at all.
            FaceSurface::Torus(_) | FaceSurface::Cone(_) | FaceSurface::Nurbs(_) => None,
        }
    }

    /// The largest magnitude among the carrier's stored numbers: a plane's
    /// offset, a cylinder's origin coordinates and radius, a sphere's centre
    /// coordinates and radius. A distance to the carrier, or to a section
    /// built from it, computed at a point near the carrier cancels terms
    /// this large (an origin far along a cylinder's axis), so its rounding
    /// scales with this, not only with the point.
    pub(super) fn magnitude(self) -> f64 {
        let largest = |point: Point3| point.x().abs().max(point.y().abs()).max(point.z().abs());
        match self {
            Self::Plane { d, .. } => d.abs(),
            Self::Cylinder { origin, radius, .. } => largest(origin).max(radius),
            Self::Sphere { center, radius } => largest(center).max(radius),
        }
    }

    /// The carrier with `anchor` moved to the origin: every stored number
    /// expressed relative to `anchor`, computed without cancellation, so a
    /// distance read in that frame rounds at the scale of the points near
    /// `anchor`, never at the scale of where the carrier happens to be
    /// stored. A cylinder's origin is first slid along its own axis to the
    /// foot of `anchor` (any parameter names a point of the axis; only the
    /// slid point is computed exactly), a plane's *stored* offset is reduced
    /// by `stored · anchor` in double-double arithmetic and only then
    /// normalised (so the normalisation rounds at the local offset's size,
    /// not the stored one's), and a sphere's centre is subtracted (one
    /// subtraction rounds relative to its result).
    pub(super) fn local(self, anchor: Point3) -> Self {
        match self {
            Self::Plane {
                normal,
                stored,
                stored_d,
                ..
            } => {
                let (mut sum, mut error) = (stored_d, 0.0);
                for (n, a) in [
                    (stored.x(), anchor.x()),
                    (stored.y(), anchor.y()),
                    (stored.z(), anchor.z()),
                ] {
                    let (product, low) = two_product(n, a);
                    let (next, carry) = two_sum(sum, -product);
                    sum = next;
                    error += carry - low;
                }
                let reduced = sum + error;
                Self::Plane {
                    normal,
                    d: reduced / stored.length(),
                    stored,
                    stored_d: reduced,
                }
            }
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let travel = (anchor - origin).dot(axis);
                // `origin + axis·travel − anchor`, one coordinate at a time,
                // as an unevaluated sum of exact terms rounded once.
                let coordinate = |o: f64, a: f64, c: f64| {
                    let (difference, low_difference) = two_sum(o, -c);
                    let (step, low_step) = two_product(a, travel);
                    let (sum, low_sum) = two_sum(difference, step);
                    sum + (low_difference + low_step + low_sum)
                };
                Self::Cylinder {
                    origin: Point3::new(
                        coordinate(origin.x(), axis.x(), anchor.x()),
                        coordinate(origin.y(), axis.y(), anchor.y()),
                        coordinate(origin.z(), axis.z(), anchor.z()),
                    ),
                    axis,
                    radius,
                }
            }
            Self::Sphere { center, radius } => Self::Sphere {
                center: at(center - anchor),
                radius,
            },
        }
    }

    /// Unsigned distance from `point` to the carrier.
    pub(super) fn distance(self, point: Point3) -> f64 {
        match self {
            Self::Plane { normal, d, .. } => (normal.dot(position(point)) - d).abs(),
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => (radial(point - origin, axis).length() - radius).abs(),
            Self::Sphere { center, radius } => ((point - center).length() - radius).abs(),
        }
    }

    /// Signed distance from `point` to the carrier, positive along the
    /// carrier's own normal at the nearest point (the plane's normal, away
    /// from a cylinder's axis or a sphere's centre), with that unit normal.
    /// `None` on a cylinder's axis or at a sphere's centre, where no nearest
    /// point is unique.
    pub(super) fn signed(self, point: Point3) -> Option<(f64, Vec3)> {
        match self {
            Self::Plane { normal, d, .. } => Some((normal.dot(position(point)) - d, normal)),
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let planar = radial(point - origin, axis);
                let length = planar.length();
                (length > 0.0).then(|| (length - radius, planar * (1.0 / length)))
            }
            Self::Sphere { center, radius } => {
                let offset = point - center;
                let length = offset.length();
                (length > 0.0).then(|| (length - radius, offset * (1.0 / length)))
            }
        }
    }

    pub(super) const fn name(self) -> &'static str {
        match self {
            Self::Plane { .. } => "plane",
            Self::Cylinder { .. } => "cylinder",
            Self::Sphere { .. } => "sphere",
        }
    }
}

/// Whether two carriers along one axis, read in one local frame, stay clear
/// of each other by more than `margin`: a plane farther from a cylinder's
/// axis than its radius, or two cylinders farther apart than their radii
/// reach, or one inside the other without touching. Two planes are never
/// called clear (parallel only within a tolerance, they still meet
/// somewhere), nor is a sphere. The caller's `margin` carries everything
/// the stored carriers leave open; nothing is added here.
pub(super) fn clear(first: Carrier, second: Carrier, margin: f64) -> bool {
    match (first, second) {
        (Carrier::Plane { normal, d, .. }, Carrier::Cylinder { origin, radius, .. })
        | (Carrier::Cylinder { origin, radius, .. }, Carrier::Plane { normal, d, .. }) => {
            (normal.dot(position(origin)) - d).abs() > radius + margin
        }
        (
            Carrier::Cylinder {
                origin: o1,
                axis,
                radius: r1,
            },
            Carrier::Cylinder {
                origin: o2,
                radius: r2,
                ..
            },
        ) => {
            let distance = radial(o2 - o1, axis).length();
            distance > r1 + r2 + margin || distance < (r1 - r2).abs() - margin
        }
        (Carrier::Plane { .. }, Carrier::Plane { .. })
        | (Carrier::Sphere { .. }, _)
        | (_, Carrier::Sphere { .. }) => false,
    }
}

/// The exact section of two supports near a band.
#[derive(Clone, Copy, Debug)]
pub(super) enum Section {
    /// The line through `point` along unit `direction`.
    Line { point: Point3, direction: Vec3 },
    /// The circle about unit `axis` through `center`.
    Circle {
        center: Point3,
        axis: Vec3,
        radius: f64,
    },
}

impl Section {
    /// Distance from `point` to the section.
    pub(super) fn distance(self, point: Point3) -> f64 {
        match self {
            Self::Line {
                point: base,
                direction,
            } => radial(point - base, direction).length(),
            Self::Circle {
                center,
                axis,
                radius,
            } => {
                let offset = point - center;
                let height = offset.dot(axis);
                (radial(offset, axis).length() - radius).hypot(height)
            }
        }
    }

    /// Whether two sections are one line or one circle: positions agree to
    /// `1e-7` of the section's size (at least a unit) plus the rounding of
    /// storing them where they lie (64 units of `f64::EPSILON` of their
    /// largest coordinate). The bound never grows with placement beyond that
    /// rounding, so two distinct branches of one pair of carriers (circles a
    /// setback apart) are never one section however far out they lie.
    pub(super) fn same(self, other: Self) -> bool {
        let scale = |point: Point3, size: f64| {
            let placement = point.x().abs().max(point.y().abs()).max(point.z().abs());
            1e-7 * size.max(1.0) + 64.0 * f64::EPSILON * placement
        };
        match (self, other) {
            (
                Self::Line { point, direction },
                Self::Line {
                    point: other_point,
                    direction: other_direction,
                },
            ) => {
                direction.cross(other_direction).length() <= 1e-9
                    && radial(other_point - point, direction).length() <= scale(point, 1.0)
            }
            (
                Self::Circle {
                    center,
                    axis,
                    radius,
                },
                Self::Circle {
                    center: other_center,
                    axis: other_axis,
                    radius: other_radius,
                },
            ) => {
                axis.cross(other_axis).length() <= 1e-9
                    && (center - other_center).length() <= scale(center, radius)
                    && (radius - other_radius).abs() <= scale(center, radius)
            }
            (Self::Line { .. }, Self::Circle { .. }) | (Self::Circle { .. }, Self::Line { .. }) => {
                false
            }
        }
    }

    /// The section translated by `by` (back out of a local frame).
    pub(super) fn moved(self, by: Vec3) -> Self {
        match self {
            Self::Line { point, direction } => Self::Line {
                point: point + by,
                direction,
            },
            Self::Circle {
                center,
                axis,
                radius,
            } => Self::Circle {
                center: center + by,
                axis,
                radius,
            },
        }
    }

    /// The largest number the section stores: its point's or centre's
    /// coordinates, and a circle's radius.
    pub(super) fn scale(self) -> f64 {
        match self {
            Self::Line { point, .. } => largest(point),
            Self::Circle { center, radius, .. } => largest(center).max(radius),
        }
    }

    /// [`Section::project`] through [`condition`]: the foot of `point` on a
    /// circle is `center + planar · radius / |planar|`, which amplifies the
    /// rounding of `planar` by `radius / |planar|`; on a line by one.
    pub(super) fn projected(self, point: Point3, carried: f64) -> Result<Point3, String> {
        let factor = match self {
            Self::Line { .. } => Some(1.0),
            Self::Circle {
                center,
                axis,
                radius,
            } => {
                let length = radial(point - center, axis).length();
                (length > 0.0).then(|| radius / length)
            }
        };
        let scale = self.scale().max(largest(point));
        condition("the projection onto the sharp edge", factor, carried, scale)?;
        self.project(point)
            .ok_or_else(|| "the point lies on the sharp circle's axis".into())
    }

    /// [`Section::projected`] of a section stored in place (far from the
    /// origin): read in the frame at the section's own point or centre, so
    /// the projection's arithmetic rounds at the scale of the section and
    /// the point's offset from it, and the result is moved back once.
    /// `carried` is the stored section's bound, its placement rounding
    /// included.
    pub(super) fn projected_in_place(self, point: Point3, carried: f64) -> Result<Point3, String> {
        let base = match self {
            Self::Line { point, .. } => point,
            Self::Circle { center, .. } => center,
        };
        let origin = Point3::new(0.0, 0.0, 0.0);
        let image = self
            .moved(origin - base)
            .projected(origin + (point - base), carried)?;
        Ok(base + (image - origin))
    }

    /// Closest point of the section to `point`, ungated: callers outside
    /// this module use [`Section::projected`].
    fn project(self, point: Point3) -> Option<Point3> {
        match self {
            Self::Line {
                point: base,
                direction,
            } => Some(base + direction * (point - base).dot(direction)),
            Self::Circle {
                center,
                axis,
                radius,
            } => {
                let planar = radial(point - center, axis);
                let length = planar.length();
                (length > PARALLEL * radius.max(1.0)).then(|| center + planar * (radius / length))
            }
        }
    }
}

fn radial(vector: Vec3, axis: Vec3) -> Vec3 {
    vector - axis * vector.dot(axis)
}

/// `a·b` as the unevaluated sum `product + low`, exactly.
fn two_product(a: f64, b: f64) -> (f64, f64) {
    let product = a * b;
    (product, remus_math::fma::fma(a, b, -product))
}

/// `a + b` as the unevaluated sum `sum + low`, exactly (Knuth's two-sum).
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let b_part = sum - a;
    let a_part = sum - b_part;
    (sum, (a - a_part) + (b - b_part))
}

/// Which of a section's branches a point names: the branch's position in the
/// order its construction lists them (fixed by the carriers' stored axes
/// and normals alone, never by the point), and the margin by which the next
/// nearest branch is farther (infinite when there is one branch).
#[derive(Clone, Copy, Debug)]
pub(super) struct Branch {
    pub(super) index: usize,
    pub(super) margin: f64,
}

const ONLY: Branch = Branch {
    index: 0,
    margin: f64::INFINITY,
};

/// The point nearest `reference` (the first of equals, as `min_by` picks),
/// with its [`Branch`].
fn nearest(points: Vec<Point3>, reference: Point3) -> Option<(Point3, Branch)> {
    let distances: Vec<f64> = points
        .iter()
        .map(|point| (*point - reference).length())
        .collect();
    let (index, &best) = distances
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.total_cmp(b.1))?;
    let margin = distances
        .iter()
        .enumerate()
        .filter(|&(other, _)| other != index)
        .map(|(_, distance)| distance - best)
        .fold(f64::INFINITY, f64::min);
    Some((points[index], Branch { index, margin }))
}

/// The rounding budget every computed section, meet and projection is held
/// to: a sixteenth of the linear tolerance. The [`envelope`] keeps a
/// construction of factor one within it; [`condition`] refuses any
/// construction whose amplified rounding exceeds it.
pub(super) fn budget() -> f64 {
    remus_math::tolerance::Tolerance::new().linear / 16.0
}

/// Bound on the rounding of a closed form whose stored inputs reach
/// `scale` (at least a unit): [`super::CHAMFER_ROUNDING`] units of
/// `f64::EPSILON` of it.
pub(super) fn rounding(scale: f64) -> f64 {
    super::CHAMFER_ROUNDING * f64::EPSILON * scale.max(1.0)
}

/// The largest coordinate of `point`.
fn largest(point: Point3) -> f64 {
    point.x().abs().max(point.y().abs()).max(point.z().abs())
}

/// A computed section, meet or projection's conditioning: the factor (at
/// least 1) by which it amplifies the rounding of what it is computed from,
/// and the resulting bound on its distance from the exact answer.
#[derive(Clone, Copy, Debug)]
pub(super) struct Conditioned {
    pub(super) factor: f64,
    pub(super) error: f64,
}

/// The one conditioning gate. A result computed from inputs that are
/// themselves `carried` from exact (zero for stored carriers) and whose
/// own arithmetic rounds at `scale` lies within
/// `factor · (carried + rounding(scale))` of the exact answer, where
/// `factor` is the construction's amplification: `R / √(R² − r²)` for a
/// square root of a difference of squares (a plane or sphere cutting a
/// cylinder or sphere near tangency, a line through a quadric), `1 / sin²θ`
/// for two planes at angle `θ`, `1 / |n·d|` for a line of direction `d`
/// meeting a plane of normal `n`, and products of these for chained
/// constructions. Refused (`Err`, the caller abstains or refuses typed)
/// when the factor is unknown (no closed form to rounding) or that bound
/// exceeds [`budget`].
pub(super) fn condition(
    what: &str,
    factor: Option<f64>,
    carried: f64,
    scale: f64,
) -> Result<Conditioned, String> {
    let Some(factor) = factor.filter(|factor| factor.is_finite()) else {
        return Err(format!(
            "{what} has no line or circle form to rounding here"
        ));
    };
    let factor = factor.max(1.0);
    let error = factor * (carried + rounding(scale));
    if error.is_finite() && error <= budget() {
        Ok(Conditioned { factor, error })
    } else {
        Err(format!(
            "{what} amplifies its rounding {factor:.3e} times, past a sixteenth of the tolerance"
        ))
    }
}

/// An exact section of two carriers as computed, with the branch its
/// reference names and its [`Conditioned`] bound.
#[derive(Clone, Copy, Debug)]
pub(super) struct Placed {
    pub(super) section: Section,
    pub(super) branch: Branch,
    pub(super) bound: Conditioned,
}

/// The section of two support carriers nearest `reference` (a point on the
/// band the section replaces), through [`condition`] with the pair's
/// [`conditioning`] at the scale of their stored numbers and `reference`.
/// This is the only way a section is computed.
pub(super) fn placed(first: Carrier, second: Carrier, reference: Point3) -> Result<Placed, String> {
    let scale = first
        .magnitude()
        .max(second.magnitude())
        .max(largest(reference));
    let what = format!("the {} x {} section", first.name(), second.name());
    let bound = condition(&what, conditioning(first, second), 0.0, scale)?;
    let (section, branch) = ranked(first, second, reference)?;
    Ok(Placed {
        section,
        branch,
        bound,
    })
}

/// [`placed`]'s section alone.
#[cfg(test)]
pub(super) fn section(
    first: Carrier,
    second: Carrier,
    reference: Point3,
) -> Result<Section, String> {
    placed(first, second, reference).map(|placed| placed.section)
}

/// The points where `section` meets a third carrier, through [`condition`]
/// with the meeting's own factor. `carried` is the section's own
/// [`Conditioned`] bound: its `error` places it at its base point (a
/// line's point, a circle's centre), and its `factor` bounds how much its
/// direction or axis is tilted, relative to the rounding, so a meeting at
/// distance `reach` from the base carries `factor · rounding(reach)` more
/// (the travel of a line through a plane, measured from the line's point).
/// The meeting's arithmetic rounds at the scale of the section, the
/// carrier and that reach. This is the only way a sharp vertex is
/// computed.
pub(super) fn meet_placed(
    section: Section,
    carried: Conditioned,
    carrier: Carrier,
) -> Result<(Vec<Point3>, Conditioned), String> {
    let (points, factor) = meeting(section, carrier)?;
    let base = match section {
        Section::Line { point, .. } => point,
        Section::Circle { center, .. } => center,
    };
    let reach = points
        .iter()
        .map(|point| (*point - base).length())
        .fold(0.0, f64::max);
    let scale = section.scale().max(carrier.magnitude()).max(reach);
    let what = format!("the meeting of the sharp edge with a {}", carrier.name());
    // The section's tilt over the reach, and the third carrier's own stored
    // numbers (rounded at its magnitude), come in with the section's error.
    let carried = carried.error + carried.factor * rounding(reach) + rounding(carrier.magnitude());
    let bound = condition(&what, factor, carried, scale)?;
    Ok((points, bound))
}

/// The clearance a face must exceed to be read as missed, in linear
/// tolerances (with [`MISS_FRACTION`], whichever is larger): deliberately
/// coarse, so that only a face far from the sharp edge is dropped and
/// anything near it is kept (and refused downstream).
const MISS_TOLERANCES: f64 = 1000.0;
/// The same clearance as a fraction of the scale of the numbers compared.
const MISS_FRACTION: f64 = 1e-6;
/// Smallest sine between a line and a cylinder's axis for which their
/// skew distance is measured. A parallel miss needs an exact axis proof.
const MISS_ANGLE: f64 = 1e-6;

/// Whether the support carriers prove that a line's direction is exactly
/// a coordinate axis. The computed direction alone can hide a nonzero
/// tilt. Verify the zero components against the stored support data.
pub(super) fn has_exact_axis(section: Section, supports: [Carrier; 2]) -> bool {
    let Section::Line { direction, .. } = section else {
        return false;
    };
    let Some(axis) = coordinate_axis(direction) else {
        return false;
    };
    supports.into_iter().all(|support| match support {
        Carrier::Plane { stored, .. } => component(stored, axis) == 0.0,
        Carrier::Cylinder { axis: cylinder, .. } => coordinate_axis(cylinder) == Some(axis),
        Carrier::Sphere { .. } => false,
    })
}

fn component(vector: Vec3, axis: usize) -> f64 {
    [vector.x(), vector.y(), vector.z()][axis]
}

fn coordinate_axis(vector: Vec3) -> Option<usize> {
    let mut nonzero = [vector.x(), vector.y(), vector.z()]
        .into_iter()
        .enumerate()
        .filter(|(_, value)| *value != 0.0);
    let (axis, _) = nonzero.next()?;
    nonzero.next().is_none().then_some(axis)
}

/// Whether the exact section stays clear of `carrier` everywhere, by the
/// coarse margin plus the carried error and the gap's amplified rounding.
/// A parallel line/plane or line/cylinder miss requires exact parallelism
/// from the stored carriers. A small nonzero tilt can produce an endpoint
/// arbitrarily far away, including outside the placement envelope.
pub(super) fn misses(
    section: Section,
    carried: Conditioned,
    carrier: Carrier,
    axial: bool,
) -> bool {
    let scale = section.scale().max(carrier.magnitude());
    let linear = remus_math::tolerance::Tolerance::new().linear;
    let coarse = (MISS_TOLERANCES * linear).max(MISS_FRACTION * scale);
    let tilted = carried.factor.mul_add(rounding(scale), rounding(scale));
    let axial_gap = match section {
        Section::Line { point, direction } if axial => {
            coordinate_axis(direction).and_then(|axis| match carrier {
                Carrier::Plane {
                    stored, normal, d, ..
                } if component(stored, axis) == 0.0 => {
                    Some((normal.dot(position(point)) - d).abs())
                }
                Carrier::Cylinder {
                    origin,
                    axis: cylinder,
                    radius,
                } if coordinate_axis(cylinder) == Some(axis) => {
                    Some(radial(point - origin, cylinder).length() - radius)
                }
                _ => None,
            })
        }
        _ => None,
    };
    if let Some(gap) = axial_gap {
        return gap > coarse + carried.error + tilted;
    }
    clearance(section, carrier)
        .is_some_and(|(gap, amplification)| gap > coarse + carried.error + amplification * tilted)
}

/// The distance between `section` and `carrier` where it has a
/// well-conditioned closed form, zero when they meet, with the factor by
/// which that closed form amplifies the rounding and tilt of a direction
/// (one, but `2 / sin θ` for a line's skew distance from a cylinder's axis
/// at angle `θ`): a circle against a plane or sphere (zero for a circle
/// inside the sphere, which is not measured), a line against a sphere, a
/// line against a cylinder whose axis it crosses at a sine of at least
/// [`MISS_ANGLE`] (zero for a line through the cylinder). `None` for a line
/// against a plane, a line nearer parallel to a cylinder's axis than
/// [`MISS_ANGLE`], and a circle against a cylinder.
fn clearance(section: Section, carrier: Carrier) -> Option<(f64, f64)> {
    match (section, carrier) {
        (Section::Line { .. }, Carrier::Plane { .. })
        | (Section::Circle { .. }, Carrier::Cylinder { .. }) => None,
        (
            Section::Circle {
                center,
                axis,
                radius,
            },
            Carrier::Plane { normal, d, .. },
        ) => {
            // The circle's points lie within `radius · |n − (n·a) a|` of its
            // centre's distance from the plane.
            let reach = radius * radial(normal, axis).length();
            Some((
                ((normal.dot(position(center)) - d).abs() - reach).max(0.0),
                1.0,
            ))
        }
        (Section::Line { .. } | Section::Circle { .. }, Carrier::Sphere { center, radius }) => {
            Some(((section.distance(center) - radius).max(0.0), 1.0))
        }
        (
            Section::Line { point, direction },
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
        ) => {
            let across = direction.cross(axis);
            let sine = across.length();
            if sine < MISS_ANGLE {
                return None;
            }
            // Tilting the direction by `δ` turns the unit common normal
            // by at most `2δ / sin θ`.
            let distance = (point - origin).dot(across).abs() / sine;
            Some(((distance - radius).max(0.0), 2.0 / sine))
        }
    }
}

/// [`meet_placed`] of an exact section.
#[cfg(test)]
pub(super) fn meet(section: Section, carrier: Carrier) -> Result<Vec<Point3>, String> {
    meet_placed(section, EXACT_SECTION, carrier).map(|(points, _)| points)
}

/// The bound of an exact (stored, not computed) section: no error, no
/// tilt beyond its own rounding.
#[cfg(test)]
pub(super) const EXACT_SECTION: Conditioned = Conditioned {
    factor: 1.0,
    error: 0.0,
};

/// The section of two carriers with the [`Branch`] `reference` names.
fn ranked(first: Carrier, second: Carrier, reference: Point3) -> Result<(Section, Branch), String> {
    let refuse = || {
        format!(
            "{} x {} has no line or circle section here",
            first.name(),
            second.name()
        )
    };
    match (first, second) {
        (
            Carrier::Plane {
                normal: n1, d: d1, ..
            },
            Carrier::Plane {
                normal: n2, d: d2, ..
            },
        ) => {
            let direction = n1.cross(n2);
            let square = direction.dot(direction);
            if square < PARALLEL {
                return Err("parallel planes have no sharp edge".into());
            }
            let point = at((n2.cross(direction) * d1 + direction.cross(n1) * d2) * (1.0 / square));
            Ok((
                Section::Line {
                    point,
                    direction: direction * (1.0 / square.sqrt()),
                },
                ONLY,
            ))
        }
        (
            Carrier::Plane { normal, d, .. },
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
        )
        | (
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
            Carrier::Plane { normal, d, .. },
        ) => {
            let along = normal.dot(axis);
            if (along.abs() - 1.0).abs() < 1e-9 {
                let travel = (d - normal.dot(position(origin))) / along;
                return Ok((
                    Section::Circle {
                        center: origin + axis * travel,
                        axis,
                        radius,
                    },
                    ONLY,
                ));
            }
            if along.abs() > 1e-9 {
                return Err(refuse());
            }
            let height = normal.dot(position(origin)) - d;
            let square = radius.mul_add(radius, -height * height);
            if square < -PARALLEL * radius * radius {
                return Err("plane misses the cylinder".into());
            }
            let half = square.max(0.0).sqrt();
            let base = origin - normal * height;
            let lateral = axis.cross(normal);
            let lines = vec![base + lateral * half, base - lateral * half];
            let (point, branch) = nearest(
                lines
                    .into_iter()
                    .map(|line| line + axis * (reference - line).dot(axis))
                    .collect(),
                reference,
            )
            .ok_or_else(refuse)?;
            Ok((
                Section::Line {
                    point,
                    direction: axis,
                },
                branch,
            ))
        }
        (Carrier::Plane { normal, d, .. }, Carrier::Sphere { center, radius })
        | (Carrier::Sphere { center, radius }, Carrier::Plane { normal, d, .. }) => {
            let height = normal.dot(position(center)) - d;
            let square = radius.mul_add(radius, -height * height);
            if square <= 0.0 {
                return Err("plane misses the sphere".into());
            }
            Ok((
                Section::Circle {
                    center: center - normal * height,
                    axis: normal,
                    radius: square.sqrt(),
                },
                ONLY,
            ))
        }
        (
            Carrier::Cylinder {
                origin: o1,
                axis: a1,
                radius: r1,
            },
            Carrier::Cylinder {
                origin: o2,
                axis: a2,
                radius: r2,
            },
        ) => {
            if a1.cross(a2).length() > 1e-9 {
                return Err(refuse());
            }
            let points =
                circle_circle(o1, r1, o2 + a1 * (o1 - o2).dot(a1), r2, a1).ok_or_else(refuse)?;
            let (point, branch) = nearest(
                points
                    .into_iter()
                    .map(|line| line + a1 * (reference - line).dot(a1))
                    .collect(),
                reference,
            )
            .ok_or_else(refuse)?;
            Ok((
                Section::Line {
                    point,
                    direction: a1,
                },
                branch,
            ))
        }
        (
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
            Carrier::Sphere {
                center,
                radius: sphere,
            },
        )
        | (
            Carrier::Sphere {
                center,
                radius: sphere,
            },
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
        ) => {
            if radial(center - origin, axis).length() > 1e-9 * radius.max(1.0) || sphere <= radius {
                return Err(refuse());
            }
            let offset = sphere.mul_add(sphere, -radius * radius).sqrt();
            let centers = vec![center + axis * offset, center - axis * offset];
            let (center, branch) = nearest(centers, reference).ok_or_else(refuse)?;
            Ok((
                Section::Circle {
                    center,
                    axis,
                    radius,
                },
                branch,
            ))
        }
        (
            Carrier::Sphere {
                center: c1,
                radius: r1,
            },
            Carrier::Sphere {
                center: c2,
                radius: r2,
            },
        ) => {
            let between = c2 - c1;
            let distance = between.length();
            if distance <= PARALLEL || distance >= r1 + r2 || distance <= (r1 - r2).abs() {
                return Err(refuse());
            }
            let axis = between * (1.0 / distance);
            let along = (distance * distance + r1 * r1 - r2 * r2) / (2.0 * distance);
            Ok((
                Section::Circle {
                    center: c1 + axis * along,
                    axis,
                    radius: r1.mul_add(r1, -along * along).sqrt(),
                },
                ONLY,
            ))
        }
    }
}

/// Factor (at least 1) by which constructing the section of `first` and
/// `second` (both in a local frame) amplifies the rounding of their stored
/// numbers: `f64::EPSILON` times [`Carrier::magnitude`] times this bounds,
/// up to a small constant, how far the computed section lies from the
/// exact one. It grows as the section degenerates: a square root of a
/// difference of squares (`√(R² − r²)` near tangency) rounds like
/// `ε·R²/√(R² − r²)`, and two planes meeting at a shallow angle `θ` place
/// their line like `ε/sin²θ`. `None` when the configuration has no line or
/// circle section to rounding: a plane not square to or along a cylinder's
/// axis, cylinders whose axes are not parallel, a sphere off a cylinder's
/// axis, each beyond 16 units of `f64::EPSILON` (relative). The caller
/// abstains then, as when the bound is too large to certify a setback.
fn conditioning(first: Carrier, second: Carrier) -> Option<f64> {
    const EXACT: f64 = 16.0 * f64::EPSILON;
    let ratio = |big: f64, small: f64| (small > 0.0).then(|| (big / small).max(1.0));
    match (first, second) {
        (Carrier::Plane { normal: n1, .. }, Carrier::Plane { normal: n2, .. }) => {
            let square = n1.cross(n2).dot(n1.cross(n2));
            (square >= PARALLEL).then(|| (1.0 / square).max(1.0))
        }
        (
            Carrier::Plane { normal, d, .. },
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
        )
        | (
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
            Carrier::Plane { normal, d, .. },
        ) => {
            if normal.cross(axis).length() <= EXACT {
                return Some(1.0);
            }
            if normal.dot(axis).abs() > EXACT {
                return None;
            }
            let height = normal.dot(position(origin)) - d;
            let half = radius.mul_add(radius, -height * height);
            ratio(radius, half.max(0.0).sqrt())
        }
        (Carrier::Plane { normal, d, .. }, Carrier::Sphere { center, radius })
        | (Carrier::Sphere { center, radius }, Carrier::Plane { normal, d, .. }) => {
            let height = normal.dot(position(center)) - d;
            ratio(
                radius,
                radius.mul_add(radius, -height * height).max(0.0).sqrt(),
            )
        }
        (
            Carrier::Cylinder {
                origin: o1,
                axis: a1,
                radius: r1,
            },
            Carrier::Cylinder {
                origin: o2,
                axis: a2,
                radius: r2,
            },
        ) => {
            if a1.cross(a2).length() > EXACT {
                return None;
            }
            let distance = radial(o2 - o1, a1).length();
            circle_pair(distance, r1, r2)
        }
        (
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
            Carrier::Sphere {
                center,
                radius: sphere,
            },
        )
        | (
            Carrier::Sphere {
                center,
                radius: sphere,
            },
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
        ) => {
            let scale = first.magnitude().max(second.magnitude()).max(1.0);
            if radial(center - origin, axis).length() > EXACT * scale {
                return None;
            }
            ratio(
                sphere,
                sphere.mul_add(sphere, -radius * radius).max(0.0).sqrt(),
            )
        }
        (
            Carrier::Sphere {
                center: c1,
                radius: r1,
            },
            Carrier::Sphere {
                center: c2,
                radius: r2,
            },
        ) => circle_pair((c2 - c1).length(), r1, r2),
    }
}

/// [`conditioning`] of the meeting of two coplanar circles of radii `r1`
/// and `r2` whose centres are `distance` apart: the foot along the centre
/// line divides by `distance`, the half chord is a square root of a
/// difference of squares.
fn circle_pair(distance: f64, r1: f64, r2: f64) -> Option<f64> {
    let big = r1.max(r2);
    if distance <= 0.0 {
        return None;
    }
    let along = (distance * distance + r1 * r1 - r2 * r2) / (2.0 * distance);
    let half = r1.mul_add(r1, -along * along).max(0.0).sqrt();
    (half > 0.0).then(|| (big / distance).max(1.0) * (big / half).max(1.0))
}

/// Intersections of two circles in one plane (both about `axis`).
fn circle_circle(c1: Point3, r1: f64, c2: Point3, r2: f64, axis: Vec3) -> Option<Vec<Point3>> {
    let between = radial(c2 - c1, axis);
    let distance = between.length();
    if distance <= PARALLEL * r1.max(r2).max(1.0) {
        return None;
    }
    let scale = r1.max(r2).max(1.0);
    if distance > r1 + r2 + 1e-9 * scale || distance < (r1 - r2).abs() - 1e-9 * scale {
        return None;
    }
    let toward = between * (1.0 / distance);
    let along = (distance * distance + r1 * r1 - r2 * r2) / (2.0 * distance);
    let half = r1.mul_add(r1, -along * along).max(0.0).sqrt();
    let across = axis.cross(toward);
    let foot = c1 + toward * along;
    Some(vec![foot + across * half, foot - across * half])
}

/// Points where a section meets a third carrier, with the meeting's
/// conditioning factor (`None` when it has no closed form to rounding):
/// `1 / |n·d|` for a line through a plane; `R / (s·√(R² − h²))` for a line
/// at distance `h` from a cylinder's axis whose direction leaves the axis
/// at sine `s`, `R / √(R² − h²)` through a sphere; a circle through a plane
/// is the plane–plane line (`1 / sin²θ`) through the circle; a circle
/// through a coaxial cylinder or sphere is two coplanar circles meeting
/// (and, for a sphere, its section circle first).
fn meeting(section: Section, carrier: Carrier) -> Result<(Vec<Point3>, Option<f64>), String> {
    let quadric = |offset: Vec3, direction: Vec3, radius: f64, sine: f64| {
        let along = offset.dot(direction);
        let height = (offset - direction * along).length();
        let half = radius.mul_add(radius, -height * height).max(0.0).sqrt();
        (half > 0.0 && sine > 0.0).then(|| radius / (half * sine))
    };
    match (section, carrier) {
        (Section::Line { point, direction }, Carrier::Plane { normal, d, .. }) => {
            let denominator = normal.dot(direction);
            if denominator.abs() < 1e-12 {
                return Ok((Vec::new(), None));
            }
            let travel = (d - normal.dot(position(point))) / denominator;
            Ok((
                vec![point + direction * travel],
                Some(1.0 / denominator.abs()),
            ))
        }
        (
            Section::Line { point, direction },
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
        ) => {
            let across = radial(direction, axis);
            let sine = across.length();
            if sine <= 0.0 {
                return Ok((Vec::new(), None));
            }
            // Solved from the line's point nearest the axis, so the
            // quadratic's constant term cancels numbers of the radius's
            // size, not of the line point's distance from the axis.
            let point =
                point + direction * (-radial(point - origin, axis).dot(across) / (sine * sine));
            let offset = radial(point - origin, axis);
            let factor = quadric(offset, across * (1.0 / sine), radius, sine);
            Ok((
                line_quadric(offset, across, radius)
                    .into_iter()
                    .map(|travel| point + direction * travel)
                    .collect(),
                factor,
            ))
        }
        (Section::Line { point, direction }, Carrier::Sphere { center, radius }) => {
            // Solved from the line's point nearest the centre.
            let point = point + direction * (center - point).dot(direction);
            Ok((
                line_quadric(point - center, direction, radius)
                    .into_iter()
                    .map(|travel| point + direction * travel)
                    .collect(),
                quadric(point - center, direction, radius, 1.0),
            ))
        }
        (
            Section::Circle {
                center,
                axis,
                radius,
            },
            Carrier::Plane { normal, d, .. },
        ) => {
            let direction = axis.cross(normal);
            let square = direction.dot(direction);
            if square < PARALLEL {
                return Ok((Vec::new(), None));
            }
            let own = axis.dot(position(center));
            let point =
                at((normal.cross(direction) * own + direction.cross(axis) * d) * (1.0 / square));
            let direction = direction * (1.0 / square.sqrt());
            // Solved from the meeting line's point nearest the circle's
            // centre, not the frame's origin (#2167).
            let point = point + direction * (center - point).dot(direction);
            let factor = quadric(point - center, direction, radius, 1.0).map(|f| f / square);
            Ok((
                line_quadric(point - center, direction, radius)
                    .into_iter()
                    .map(|travel| point + direction * travel)
                    .collect(),
                factor,
            ))
        }
        (
            Section::Circle {
                center,
                axis,
                radius,
            },
            Carrier::Cylinder {
                origin,
                axis: cylinder_axis,
                radius: cylinder_radius,
            },
        ) => {
            if axis.cross(cylinder_axis).length() > 1e-9 {
                return Err("circle meets an oblique cylinder".into());
            }
            let foot = origin + axis * (center - origin).dot(axis);
            let factor = (axis.cross(cylinder_axis).length() <= 16.0 * f64::EPSILON)
                .then(|| {
                    circle_pair(
                        radial(foot - center, axis).length(),
                        radius,
                        cylinder_radius,
                    )
                })
                .flatten();
            Ok((
                circle_circle(center, radius, foot, cylinder_radius, axis).unwrap_or_default(),
                factor,
            ))
        }
        (
            Section::Circle {
                center,
                axis,
                radius,
            },
            Carrier::Sphere {
                center: sphere_center,
                radius: sphere_radius,
            },
        ) => {
            let height = axis.dot(sphere_center - center);
            let square = sphere_radius.mul_add(sphere_radius, -height * height);
            if square <= 0.0 {
                return Ok((Vec::new(), None));
            }
            let small = square.sqrt();
            let foot = sphere_center - axis * height;
            let factor = circle_pair(radial(foot - center, axis).length(), radius, small)
                .map(|pair| pair * sphere_radius / small);
            Ok((
                circle_circle(center, radius, foot, small, axis).unwrap_or_default(),
                factor,
            ))
        }
    }
}

/// Real roots `t` of `|offset + t·direction|² = radius²`, with a vanishing
/// discriminant (a tangent meeting) read as one double root.
fn line_quadric(offset: Vec3, direction: Vec3, radius: f64) -> Vec<f64> {
    let a = direction.dot(direction);
    if a < PARALLEL {
        return Vec::new();
    }
    let b = offset.dot(direction);
    let c = offset.dot(offset) - radius * radius;
    let discriminant = b.mul_add(b, -a * c);
    let scale = b.mul_add(b, (a * c).abs()).max(PARALLEL);
    if discriminant < -1e-9 * scale {
        return Vec::new();
    }
    let root = discriminant.max(0.0).sqrt();
    if root <= 1e-9 * scale.sqrt() {
        return vec![-b / a];
    }
    vec![(-b - root) / a, (-b + root) / a]
}

const fn position(point: Point3) -> Vec3 {
    Vec3::new(point.x(), point.y(), point.z())
}

const fn at(vector: Vec3) -> Point3 {
    Point3::new(vector.x(), vector.y(), vector.z())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use remus_math::compact_sort::CompactSort;

    const LOCAL: Point3 = Point3::new(0.0, 0.0, 0.0);

    /// [`ranked`] in the local frame at `reference`, moved back.
    fn section_near(
        first: Carrier,
        second: Carrier,
        reference: Point3,
    ) -> Result<(Section, Branch), String> {
        ranked(first.local(reference), second.local(reference), LOCAL)
            .map(|(section, branch)| (section.moved(reference - LOCAL), branch))
    }

    fn upright(x: f64, y: f64, radius: f64) -> Carrier {
        Carrier::Cylinder {
            origin: Point3::new(x, y, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius,
        }
    }

    fn wall(normal: Vec3, d: f64) -> Carrier {
        Carrier::of(&FaceSurface::Plane { normal, d }).unwrap()
    }

    /// [`clear`]: carriers along one axis that share no line, by more than
    /// the margin, in either order; a touch or a crossing is not clear.
    #[test]
    fn carriers_along_one_axis_are_clear_only_when_they_share_no_line() {
        const MARGIN: f64 = 1e-7;
        let both = |a: Carrier, b: Carrier| {
            let forward = clear(a, b, MARGIN);
            assert_eq!(forward, clear(b, a, MARGIN), "order");
            forward
        };
        // Two r1.5 cylinders: apart, apart by less than and by just more
        // than the margin, touching, crossing.
        assert!(both(upright(0.0, 0.0, 1.5), upright(4.0, 0.0, 1.5)));
        assert!(!both(upright(0.0, 0.0, 1.5), upright(3.0 + 5e-8, 0.0, 1.5)));
        assert!(both(upright(0.0, 0.0, 1.5), upright(3.0 + 2e-7, 0.0, 1.5)));
        assert!(!both(upright(0.0, 0.0, 1.5), upright(3.0, 0.0, 1.5)));
        assert!(!both(upright(0.0, 0.0, 1.5), upright(2.0, 0.0, 1.5)));
        // One inside the other: free, free by less than the margin, touching
        // from inside, the same one.
        assert!(both(upright(0.0, 0.0, 5.0), upright(1.0, 0.0, 1.5)));
        assert!(!both(upright(0.0, 0.0, 5.0), upright(3.5 - 5e-8, 0.0, 1.5)));
        assert!(!both(upright(0.0, 0.0, 5.0), upright(3.5, 0.0, 1.5)));
        assert!(!both(upright(0.0, 0.0, 5.0), upright(0.0, 0.0, 5.0)));
        // A plane beside, tangent to and through a cylinder, on either side
        // and with its normal stored at another length.
        for scale in [1.0, 2.0, -1.0] {
            let plane = |d: f64| wall(Vec3::new(scale, 0.0, 0.0), scale * d);
            assert!(both(plane(2.0), upright(0.0, 0.0, 1.5)), "{scale}");
            assert!(both(plane(-2.0), upright(0.0, 0.0, 1.5)), "{scale}");
            assert!(!both(plane(1.5 + 5e-8), upright(0.0, 0.0, 1.5)), "{scale}");
            assert!(!both(plane(1.5), upright(0.0, 0.0, 1.5)), "{scale}");
            assert!(!both(plane(0.5), upright(0.0, 0.0, 1.5)), "{scale}");
        }
        // Planes meet somewhere unless exactly parallel, which a stored
        // normal does not prove; a sphere is not along any axis.
        assert!(!both(
            wall(Vec3::new(1.0, 0.0, 0.0), 0.0),
            wall(Vec3::new(1.0, 0.0, 0.0), 5.0)
        ));
        let ball = Carrier::Sphere {
            center: Point3::new(9.0, 0.0, 0.0),
            radius: 1.0,
        };
        assert!(!both(ball, upright(0.0, 0.0, 1.5)));
    }

    /// A cylinder whose origin is stored `2⁴⁰` along its axis is, in the
    /// local frame at a point on it, the same cylinder to the rounding of
    /// that point's coordinates, and its stored numbers are of the point's
    /// size, not the origin's.
    #[test]
    fn a_far_cylinder_origin_is_slid_back_exactly() {
        let far = Carrier::Cylinder {
            origin: Point3::new(50.0, 50.0, 2f64.powi(40) + 40.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 20.0,
        };
        let point = Point3::new(70.0, 50.0, 43.0);
        let local = far.local(point);
        assert!(local.magnitude() <= 20.0 + 1e-12, "{}", local.magnitude());
        assert!(local.distance(LOCAL) <= 0.0, "{}", local.distance(LOCAL));

        // An oblique axis with an exactly representable far origin.
        let axis = Vec3::new(0.6, 0.8, 0.0);
        let shift = axis * 2f64.powi(33);
        let far = Carrier::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.9) + shift,
            axis,
            radius: 20.0,
        };
        let side = axis.cross(Vec3::new(0.0, 0.0, 1.0));
        let point = Point3::new(0.0, 0.0, 0.9) + side * 20.0 + axis * 7.0;
        let local = far.local(point);
        assert!(local.distance(LOCAL) <= 1e-13, "{}", local.distance(LOCAL));
    }

    /// A plane's offset is reduced in double-double: a plane `2⁴⁰` from the
    /// origin, read at a point on it, passes through the local origin.
    #[test]
    fn a_far_plane_offset_is_reduced_exactly() {
        let normal = Vec3::new(0.6, 0.8, 0.0);
        let point = Point3::new(0.6 * 2f64.powi(40), 0.8 * 2f64.powi(40), 3.0);
        let d = 0.6f64.mul_add(point.x(), 0.8 * point.y());
        let local = Carrier::Plane {
            normal,
            d,
            stored: normal,
            stored_d: d,
        }
        .local(point);
        assert!(local.distance(LOCAL) <= 1e-3, "{}", local.distance(LOCAL));
        assert!(local.magnitude() <= 1e-3, "{}", local.magnitude());
    }

    /// Re-check 2 of #2159: an R25 sphere and a coaxial R24 cylinder 2e8
    /// from the origin meet in circles at `z = ±7`. Points on the two sides
    /// name different branch indices, with margins far above rounding,
    /// and the two circles are not one section.
    #[test]
    fn far_sphere_cylinder_branches_are_told_apart_by_index() {
        let center = Point3::new(2e8, 0.0, 0.0);
        let sphere = Carrier::Sphere {
            center,
            radius: 25.0,
        };
        let bore = Carrier::Cylinder {
            origin: center,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 24.0,
        };
        let foot = 17.0f64.mul_add(-2f64.sqrt(), 7.0);
        let (upper, above) = section_near(sphere, bore, Point3::new(2e8 + 7.0, 0.0, 24.0)).unwrap();
        let (lower, below) =
            section_near(sphere, bore, Point3::new(2e8 + 24.0, 0.0, foot)).unwrap();
        assert_ne!(above.index, below.index);
        assert!(above.margin > 1.0 && below.margin > 1.0);
        assert!(!upper.same(lower), "circles 14 apart are one section");
        assert!(upper.same(upper.moved(Vec3::new(1e-7, 0.0, 0.0))));
        let Section::Circle { center, .. } = upper else {
            panic!("a circle")
        };
        assert!((center.z() - 7.0).abs() <= 1e-12, "{}", center.z());
    }
    /// Re-check 3 of #2159: a sphere of radius 100000.1 and a coaxial
    /// cylinder of radius 100000.0999999 meet in circles at
    /// `z = ±√(R² − r²) ≈ ±0.1414`. The difference of squares rounds like
    /// `ε·R²`, so the computed circle lies 2.4e-6 off the exact one, far
    /// past a setback tolerance of 1e-7; a bound scaled by the carriers'
    /// magnitudes alone (1.4e-9) certified it. With the section's
    /// conditioning carried in the bound the setback is not certified, and
    /// whenever a bound is given the error is within it.
    #[test]
    fn a_near_tangent_sphere_and_cylinder_carry_their_conditioning() {
        let (big, small) = (100_000.1_f64, 100_000.099_999_9_f64);
        // `big − small` is exact (Sterbenz); the product rounds once.
        let exact = ((big - small) * (big + small)).sqrt();
        let anchor = Point3::new(small, 0.0, exact);
        let sphere = Carrier::Sphere {
            center: LOCAL,
            radius: big,
        }
        .local(anchor);
        let wall = Carrier::Cylinder {
            origin: LOCAL,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: small,
        }
        .local(anchor);
        let (section, branch) = ranked(sphere, wall, LOCAL).unwrap();
        assert_eq!(branch.index, 0);
        let Section::Circle { center, .. } = section else {
            panic!("a circle")
        };
        // The exact circle passes through the anchor: its centre is at
        // local height 0 (to the rounding of `exact`, 1e-17).
        let error = center.z().abs();
        assert!(error > 1e-6, "the computed circle is {error} off");
        // The gate refuses the section outright (its factor, `7e5`, times
        // the rounding of the centre `1e5` away is past the budget); any
        // bound it did give would have to hold.
        let placed = placed(sphere, wall, LOCAL);
        assert!(placed.is_err(), "{placed:?}");
        for setback in [1e-3, 1.0, 10.0] {
            let bound = placed.as_ref().ok().and_then(|placed| {
                let extent = super::super::pair_extent(sphere, wall, placed.bound.factor);
                super::super::setback_tolerance(setback, LOCAL, extent)
            });
            assert!(
                bound.is_none_or(|tolerance| error <= tolerance),
                "setback {setback}: certified within {bound:?}, off by {error}"
            );
        }
    }

    /// Re-check 3 of #2159: cylinders whose axes are `9e-10` from parallel
    /// have no line section; within the old `1e-9` test they were read as
    /// parallel and a point named different branches in different frames.
    /// Only axes parallel to rounding are certified.
    #[test]
    fn skew_cylinders_have_no_certified_section() {
        let tilt = Vec3::new(0.0, -9e-10, 1.0);
        let tilt = tilt * (1.0 / tilt.length());
        let first = Carrier::Cylinder {
            origin: LOCAL,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 20.0,
        };
        let skew = Carrier::Cylinder {
            origin: Point3::new(10.0, 0.0, 0.0),
            axis: tilt,
            radius: 20.0,
        };
        assert!(conditioning(first, skew).is_none());
        let parallel = Carrier::Cylinder {
            origin: Point3::new(10.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 20.0,
        };
        let factor = conditioning(first, parallel).unwrap();
        assert!((1.0..=4.0).contains(&factor), "{factor}");
    }

    /// Re-check 3 of #2159 (#2165): a plane stored with a non-unit normal
    /// is normalised with a rounding of its offset's size. Read in a local
    /// frame, its *stored* offset is reduced first and normalised after, so
    /// that rounding is of the local offset's size: `(0, 0, 1.9)·p = 1.9·z`
    /// read at a point on it passes through the local origin to the
    /// rounding of storing that point, from `2¹⁷` out to the envelope's
    /// edge, as the unit plane does. Past the envelope (`2⁴⁰`) it is not read at all.
    #[test]
    fn a_normalised_plane_is_read_exactly_in_a_local_frame() {
        let far = -(2f64.powi(40));
        assert!(
            Carrier::of(&FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.9),
                d: 1.9 * far,
            })
            .is_none()
        );
        for near in [-(2f64.powi(17)), -(2f64.powi(22)), -2.5e7] {
            let stored = FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.9),
                d: 1.9 * near,
            };
            // `1.9 · near` rounds: the stored plane lies at `d / 1.9`,
            // which the point sits on to the rounding of `near`.
            let exact = 1.9 * near / 1.9;
            let point = Point3::new(70.0, 50.0, exact);
            // The point itself is the plane's offset rounded once, at most
            // its placement rounding off the plane.
            let within = placement_rounding(point);
            let local = Carrier::of(&stored).unwrap().local(point);
            assert!(local.magnitude() <= within, "{near}: {}", local.magnitude());
            let miss = local.distance(LOCAL);
            assert!(miss <= within, "{near}: {miss}");
            let tolerance = super::super::setback_tolerance(3.0, LOCAL, local.magnitude()).unwrap();
            assert!(miss <= tolerance, "{miss} > {tolerance}");
        }
        let near = -(2f64.powi(17));
        let unit = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: near,
        };
        let local = Carrier::of(&unit)
            .unwrap()
            .local(Point3::new(70.0, 50.0, near));
        assert!(local.magnitude() <= 0.0, "{}", local.magnitude());
    }

    /// Re-check 4 of #2159: a plane through the origin stored with a
    /// non-unit normal, read at a far point on it. `(1, 3, 0)·p = 0` (the
    /// reviewer's encoding, a normal of length √10) is outside the
    /// envelope's normal lengths; `(0.5, 1.5, 0)·p = 0` read at
    /// `(3·k, −k, 0)` passes through the local origin exactly at every
    /// `k` inside the envelope, since the stored offset is reduced before
    /// the normal is normalised.
    #[test]
    fn a_normalised_plane_through_the_origin_is_read_exactly() {
        assert!(
            Carrier::of(&FaceSurface::Plane {
                normal: Vec3::new(1.0, 3.0, 0.0),
                d: 0.0,
            })
            .is_none()
        );
        let stored = FaceSurface::Plane {
            normal: Vec3::new(0.5, 1.5, 0.0),
            d: 0.0,
        };
        for near in [2f64.powi(17), 2f64.powi(22)] {
            let anchor = Point3::new(3.0 * near, -near, 0.0);
            let local = Carrier::of(&stored).unwrap().local(anchor);
            let miss = local.distance(LOCAL);
            assert!(miss <= 1e-12, "{near}: {miss}");
            assert!(local.magnitude() <= 1e-12, "{near}: {}", local.magnitude());
        }
    }

    /// The envelope's bound: one rounding of its largest coordinate (half a
    /// unit in the last place of each, at most `ε` of it in length) fits
    /// in the rounding budget, a sixteenth of the linear tolerance.
    #[test]
    fn the_envelope_keeps_rounding_below_the_tolerance() {
        let tolerance = remus_math::tolerance::Tolerance::new().linear;
        let edge = Point3::new(envelope(), -envelope(), envelope());
        assert!(placement_rounding(edge) <= tolerance / 16.0 * (1.0 + 1e-12));
        assert!((2.5e7..3.0e7).contains(&envelope()), "{}", envelope());
        assert!(point_within(edge));
        assert!(!point_within(Point3::new(envelope().next_up(), 0.0, 0.0)));
        // A unit in the last place of the envelope's coordinates, and so
        // the rounding of any point stored inside it, is within the bound.
        let ulp = envelope().next_up() - envelope();
        assert!(3f64.sqrt() / 2.0 * ulp <= placement_rounding(edge));
    }

    /// Re-check 5 of #2159, finding 3: a plane normal `(0, 1.25·2⁻⁵³⁷, 0)`
    /// squares to a subnormal, so its normalised `y` came out 0.8839, and
    /// with an R2 cylinder along `z` through `(0, 1, 0)` the restored line
    /// landed at `y = 0.21875`, not `0`. The envelope refuses a stored
    /// normal whose length is outside `[0.5, 2]` or with a subnormal
    /// component.
    #[test]
    fn a_subnormal_plane_normal_is_not_read() {
        let tiny = 1.25 * 2f64.powi(-537);
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, tiny, 0.0),
            d: 0.0,
        };
        assert!(surface_outside(&plane).is_some());
        assert!(Carrier::of(&plane).is_none());
        // A unit normal with a subnormal component is refused too.
        let plane = FaceSurface::Plane {
            normal: Vec3::new(f64::MIN_POSITIVE / 4.0, 1.0, 0.0),
            d: 0.0,
        };
        assert!(Carrier::of(&plane).is_none());
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 1.0, 0.0),
            d: 0.0,
        };
        assert!(Carrier::of(&plane).is_some());
    }

    /// Re-check 5 of #2159, finding 4: a unit plane at `z = next_up(2¹²⁰)`,
    /// `n = (0.5, 0.5, √0.5)`, `d = round(n_z·z)`. At the anchor
    /// `(2, −2·low, z)`, `low = fma(n_z, z, −d)`, the exact local offset is
    /// `−1`, but the shifted plane came back with offset 0 and no rounding
    /// recorded. Such a plane, and such an anchor, lie outside the envelope
    /// and are not read.
    #[test]
    fn a_far_unit_plane_is_not_read() {
        let normal = Vec3::new(0.5, 0.5, 0.5f64.sqrt());
        let z = 2f64.powi(120).next_up();
        let d = normal.z() * z;
        let low = remus_math::fma::fma(normal.z(), z, -d);
        let anchor = Point3::new(2.0, -2.0 * low, z);
        let plane = FaceSurface::Plane { normal, d };
        assert!(surface_outside(&plane).is_some());
        assert!(Carrier::of(&plane).is_none());
        assert!(!point_within(anchor));
    }

    /// Re-check 6 of #2159, finding 1: a sharp line `z = 0`,
    /// `1.9·y = 400000.123456` meeting the plane
    /// `2e-12·x + y = 210526.38076631582`. Normalising the wall's normal
    /// moves the line by `6.78e-12`, and dividing by `n·d = 2e-12` turns
    /// that into a vertex units away from the exact `x = 11.163` (`14.55`
    /// on the reviewer's path, `0` here, on e467d40 and on main); the wrong
    /// point lies on all three planes to about `1e-11`, so no residual sees
    /// it. The meeting amplifies rounding `5e11` times and is refused.
    #[test]
    fn a_shallow_third_face_meet_is_refused() {
        let floor = Carrier::of(&FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        })
        .unwrap();
        let wall = Carrier::of(&FaceSurface::Plane {
            normal: Vec3::new(0.0, 1.9, 0.0),
            d: 400_000.123_456,
        })
        .unwrap();
        let third = Carrier::of(&FaceSurface::Plane {
            normal: Vec3::new(2e-12, 1.0, 0.0),
            d: 210_526.380_766_315_82,
        })
        .unwrap();
        let line = section(floor, wall, Point3::new(10.0, 210_526.38, 0.0)).unwrap();
        let met = meet(line, third);
        if let Ok(points) = &met {
            panic!("the shallow meeting was placed at {points:?}, not x = 11.163");
        }
        assert!(met.is_err());
    }

    /// Re-check 6 of #2159, finding 2: the R100000.1 cylinder about `z`
    /// cut by the plane `x = 100000.0999999`. The two lines lie at
    /// `y = ±0.1414219653732`; the section was computed at
    /// `±0.1414195378566`, `2.43e-6` off. The square root of a difference
    /// of squares amplifies rounding `R / √(R² − h²)` ≈ `7.1e5` times, past
    /// the budget, and the section is refused, for a fillet's assembly as
    /// for a chamfer's recognition.
    #[test]
    fn a_near_tangent_plane_section_is_refused() {
        let radius = 100_000.1;
        let offset = 100_000.099_999_9;
        let cylinder = Carrier::of(&FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                radius,
            )
            .unwrap(),
        ))
        .unwrap();
        let plane = Carrier::of(&FaceSurface::Plane {
            normal: Vec3::new(1.0, 0.0, 0.0),
            d: offset,
        })
        .unwrap();
        // `radius − offset` is exact (Sterbenz), so this half chord is
        // correct to a few units of `f64::EPSILON`.
        let exact = ((radius - offset) * (radius + offset)).sqrt();
        for reference in [
            Point3::new(offset, 0.14, 5.0),
            Point3::new(offset, -0.14, 5.0),
        ] {
            let computed = section(plane, cylinder, reference);
            if let Ok(Section::Line { point, .. }) = &computed {
                panic!(
                    "the near-tangent section was placed at y = {}, {:.3e} from ±{exact}",
                    point.y(),
                    (point.y().abs() - exact).abs()
                );
            }
            assert!(computed.is_err());
        }
    }

    /// Re-check 6 of #2159, finding 3: a circle stored with a `u` axis
    /// `1e12` long, trimmed to `π/2..3π/2`. Its ends `(0, ±1, 0)` lie in the
    /// envelope, but its samples reach `x = −1e12`. Every frame vector of
    /// an analytic curve or surface now has the plane normal's length
    /// gate.
    #[test]
    fn a_curve_frame_far_from_unit_is_not_read() {
        let frame = |u: Vec3| {
            EdgeCurve::Circle(
                remus_math::curves::Circle3D::with_axes(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    u,
                    Vec3::new(0.0, 1.0, 0.0),
                )
                .unwrap(),
            )
        };
        let far = frame(Vec3::new(1e12, 0.0, 0.0));
        assert!(curve_outside(&far).is_some());
        assert!(curve_outside(&frame(Vec3::new(1.0, 0.0, 0.0))).is_none());
        assert!(curve_outside(&frame(Vec3::new(f64::MIN_POSITIVE / 4.0, 1.0, 0.0))).is_some());
    }

    /// Every factor the gate is handed: a factor-one construction at the
    /// envelope's edge passes, and twice that rounding does not.
    #[test]
    fn the_gate_refuses_amplified_rounding() {
        // The scale at which a factor-one construction uses the budget.
        let edge = budget() / rounding(1.0);
        assert!(condition("a section", Some(1.0), 0.0, edge).is_ok());
        assert!(condition("a section", Some(2.0), 0.0, edge).is_err());
        assert!(condition("a section", None, 0.0, 1.0).is_err());
        assert!(condition("a section", Some(f64::INFINITY), 0.0, 1.0).is_err());
        let carried = condition("a meet", Some(3.0), 1e-12, 10.0).unwrap();
        assert!(carried.error >= 3.0 * 1e-12, "{}", carried.error);
    }

    /// The world-frame meeting of a circle `center` + `radius` in `z = 0`
    /// (the section of `support` with the floor) with the plane `y = 0`:
    /// the two points, sorted along `x`.
    fn crossings_of(support: Carrier, center: Point3) -> Vec<Point3> {
        let floor = Carrier::of(&FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        })
        .unwrap();
        let wall = Carrier::of(&FaceSurface::Plane {
            normal: Vec3::new(0.0, 1.0, 0.0),
            d: 0.0,
        })
        .unwrap();
        let circle = section(support, floor, center + Vec3::new(0.0, 1e-3, 0.0)).unwrap();
        let mut points = meet(circle, wall).unwrap();
        points.compact_sort_by(|a, b| a.x().total_cmp(&b.x()));
        points
    }

    /// #2167, re-check 7 finding 1: an R0.01 cylinder about a vertical axis
    /// through `(200000.123456, 0, 0)`, cut by `z = 0` and met with `y = 0`.
    /// The meeting line was solved from its point nearest the world origin,
    /// so `|offset|² − r²` cancelled `4e10` against `1e-4`: the roots landed
    /// `2.03e-4` off. Solved from the line's point nearest the circle's
    /// centre, the roots are the centre `± r` to the rounding of the
    /// centre's coordinates.
    #[test]
    fn a_far_small_circle_meets_a_plane_at_its_own_scale() {
        let center = Point3::new(200_000.123_456, 0.0, 0.0);
        let cylinder = Carrier::of(&FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::new(center, Vec3::new(0.0, 0.0, 1.0), 0.01)
                .unwrap(),
        ))
        .unwrap();
        let points = crossings_of(cylinder, center);
        assert_eq!(points.len(), 2, "{points:?}");
        for (point, side) in points.iter().zip([-1.0, 1.0]) {
            let exact = Point3::new(center.x() + side * 0.01, 0.0, 0.0);
            assert!(
                (*point - exact).length() <= 4.0 * placement_rounding(center),
                "{point:?} vs {exact:?}"
            );
        }
    }

    /// #2167, re-check 7 finding 1: an R0.001 sphere at the same centre,
    /// cut by `z = 0` and met with `y = 0`. The far-origin quadratic merged
    /// its two crossings into one point; carrier-centred, they are the
    /// centre `± 0.001`.
    #[test]
    fn a_far_small_sphere_section_keeps_both_crossings() {
        let center = Point3::new(200_000.123_456, 0.0, 0.0);
        let sphere = Carrier::of(&FaceSurface::Sphere(
            remus_math::surfaces::SphericalSurface::new(center, 0.001).unwrap(),
        ))
        .unwrap();
        let points = crossings_of(sphere, center);
        assert_eq!(points.len(), 2, "{points:?}");
        assert!((points[1] - points[0]).length() > 0.0019, "{points:?}");
        for (point, side) in points.iter().zip([-1.0, 1.0]) {
            let exact = Point3::new(center.x() + side * 0.001, 0.0, 0.0);
            assert!(
                (*point - exact).length() <= 4.0 * placement_rounding(center),
                "{point:?} vs {exact:?}"
            );
        }
    }

    /// #2167: a line through a far small cylinder or sphere is solved from
    /// its point nearest the carrier's axis or centre, never the world
    /// origin, so the crossings keep their separation.
    #[test]
    fn a_line_through_a_far_small_quadric_is_solved_at_its_own_scale() {
        let center = Point3::new(200_000.123_456, 3.0, 0.0);
        let line = Section::Line {
            point: Point3::new(0.0, 3.0, 0.0),
            direction: Vec3::new(1.0, 0.0, 0.0),
        };
        for carrier in [
            Carrier::Cylinder {
                origin: center,
                axis: Vec3::new(0.0, 0.0, 1.0),
                radius: 0.01,
            },
            Carrier::Sphere {
                center,
                radius: 0.01,
            },
        ] {
            let (mut points, _) = meeting(line, carrier).unwrap();
            points.compact_sort_by(|a, b| a.x().total_cmp(&b.x()));
            assert_eq!(points.len(), 2, "{} {points:?}", carrier.name());
            for (point, side) in points.iter().zip([-1.0, 1.0]) {
                let exact = Point3::new(center.x() + side * 0.01, 3.0, 0.0);
                assert!(
                    (*point - exact).length() <= 4.0 * placement_rounding(center),
                    "{}: {point:?} vs {exact:?}",
                    carrier.name()
                );
            }
        }
    }

    /// #2167, re-check 7 finding 2: the supports `z = 0` and `x − y = 0`
    /// met with `x − 0.99998·y = 0.8`, at `x = y ≈ 40000`. The line meets
    /// the plane at `|n·d| ≈ 1e-5`, so the travel's rounding is amplified
    /// `1e5` times: the meeting was accepted `1.5e-7` off with the section
    /// at a reference at the origin. Its bound now carries the reach, so
    /// it is exact to its bound or refused, at every reference, as
    /// assembly computes it (in the local frame at the reference).
    #[test]
    fn a_shallow_meet_far_along_its_line_carries_the_reach() {
        let plane = |normal: Vec3, d: f64| Carrier::of(&FaceSurface::Plane { normal, d }).unwrap();
        let floor = plane(Vec3::new(0.0, 0.0, 1.0), 0.0);
        let diagonal = plane(Vec3::new(1.0, -1.0, 0.0), 0.0);
        let third = plane(Vec3::new(1.0, -0.999_98, 0.0), 0.8);
        // `1 − 0.99998` is exact (Sterbenz): one rounding in the division.
        let exact = 0.8 / (1.0 - 0.999_98);
        for reference in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1e3, 1e3, 0.0),
            Point3::new(2e4, 2e4, 0.0),
        ] {
            let Ok(placed) = placed(floor.local(reference), diagonal.local(reference), LOCAL)
            else {
                continue;
            };
            match meet_placed(placed.section, placed.bound, third.local(reference)) {
                Err(_) => {}
                Ok((points, bound)) => {
                    let [point] = points.as_slice() else {
                        panic!("{points:?}");
                    };
                    let point = reference + (*point - LOCAL);
                    let miss = (point.x() - exact).abs().max((point.y() - exact).abs());
                    assert!(
                        miss <= bound.error + placement_rounding(point) + exact * f64::EPSILON,
                        "reference {reference:?}: {point:?} is {miss:.3e} off, bound {:.3e}",
                        bound.error
                    );
                }
            }
        }
    }

    /// #2167, re-check 7 finding 3: removal projects onto a recorded sharp
    /// circle in that circle's own frame, so a far circle's projection
    /// rounds at its radius and the point's offset, not at its placement,
    /// and is gated with the circle's carried error.
    #[test]
    fn a_far_circle_is_projected_in_place() {
        let center = Point3::new(1.5e7 + 0.123_456, -2.5e6, 7.0);
        let circle = Section::Circle {
            center,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 0.3,
        };
        let point = center + Vec3::new(0.12, 0.16, 0.0);
        let foot = circle.projected_in_place(point, 0.0).unwrap();
        let exact = center + Vec3::new(0.18, 0.24, 0.0);
        assert!(
            (foot - exact).length() <= 2.0 * placement_rounding(center),
            "{foot:?} vs {exact:?}"
        );
        // A carried error past the budget is refused.
        assert!(circle.projected_in_place(point, budget()).is_err());
    }

    /// [`misses`]: the r22.5 sharp circle at z = 15 of #2298 misses the
    /// block's far side `x = 60` (37.5 clear) and a plane well past its
    /// reach; a plane it crosses (`x = 20`, `y = 0`), touches, clears by
    /// less than the coarse margin, or lies in is kept. A line misses a
    /// plane or a cylinder parallel to it only when its direction is proven
    /// exact, and a cylinder it is
    /// clearly skew to when its skew distance clears it. A circle against a
    /// cylinder has no closed-form gap and is never a miss.
    #[test]
    fn a_section_misses_only_what_it_clears_by_the_coarse_margin() {
        let exact =
            |section: Section, carrier: Carrier| misses(section, EXACT_SECTION, carrier, true);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let circle = Section::Circle {
            center: Point3::new(0.0, 0.0, 15.0),
            axis: z,
            radius: 22.5,
        };
        assert!(exact(circle, wall(x, 60.0)));
        assert!(exact(circle, wall(x, 22.5 + 1e-3)));
        assert!(!exact(circle, wall(x, 22.5 + 1e-5)), "within the margin");
        assert!(!exact(circle, wall(x, 22.5 + 1e-8)), "within the margin");
        assert!(!exact(circle, wall(x, 22.5)), "a touch");
        assert!(!exact(circle, wall(x, 20.0)));
        assert!(!exact(circle, wall(y, 0.0)));
        assert!(!exact(circle, wall(z, 15.0)), "the plane it lies in");
        assert!(exact(circle, wall(z, 16.0)), "a parallel plane");
        let tilted = Vec3::new(1.0, 0.0, 1.0).normalize().unwrap();
        // The tilted plane through (30, 0, 15) reaches the circle's plane
        // 30 out, past its radius.
        assert!(exact(
            circle,
            wall(tilted, tilted.dot(Vec3::new(30.0, 0.0, 15.0)))
        ));
        assert!(!exact(
            circle,
            wall(tilted, tilted.dot(Vec3::new(20.0, 0.0, 15.0)))
        ));

        let line = Section::Line {
            point: Point3::new(0.0, 0.0, 15.0),
            direction: x,
        };
        assert!(!exact(line, wall(x, 60.0)), "a line meets a crossing plane");
        assert!(exact(line, wall(z, 16.0)), "parallel, clear");
        assert!(!exact(line, wall(z, 15.0)));
        // A crossing remains a crossing even outside the placement envelope.
        let pitched = |slope: f64| {
            let normal = Vec3::new(0.0, 0.0, 1.0) + x * slope;
            let length = normal.length();
            wall(normal * (1.0 / length), 16.0 / length)
        };
        assert!(!exact(line, pitched(-1e-7)), "a meeting 1e7 along");
        assert!(!exact(line, pitched(-1e-9)), "a meeting 1e9 along");
        assert!(
            !misses(line, EXACT_SECTION, wall(z, 16.0), false),
            "unproven axis"
        );
        assert!(exact(line, upright(0.0, 5.0, 2.0)), "skew, clear");
        assert!(!exact(line, upright(0.0, 2.0, 2.0)), "a touch");
        assert!(!exact(line, upright(0.0, 0.0, 2.0)));
        let along = Section::Line {
            point: Point3::new(3.0, 0.0, 0.0),
            direction: z,
        };
        assert!(exact(along, upright(0.0, 0.0, 2.0)), "parallel, outside");
        // A tilted line meets the cylinder even when the crossing is far away.
        let lean = |slope: f64| Section::Line {
            point: Point3::new(3.0, 0.0, 0.0),
            direction: Vec3::new(-slope, 0.0, 1.0).normalize().unwrap(),
        };
        assert!(!exact(lean(1e-7), upright(0.0, 0.0, 2.0)), "reached 1e7 up");
        assert!(
            !exact(lean(1e-10), upright(0.0, 0.0, 2.0)),
            "reached 1e10 up"
        );
        assert!(!exact(along, upright(0.0, 0.0, 4.0)), "parallel, inside");
        let steep = Section::Line {
            point: Point3::new(3.0, 0.0, 0.0),
            direction: Vec3::new(0.0, 1e-3, 1.0).normalize().unwrap(),
        };
        assert!(exact(steep, upright(0.0, 0.0, 2.0)), "clearly skew, clear");
        let nearly = Section::Line {
            point: Point3::new(3.0, 0.0, 0.0),
            direction: Vec3::new(0.0, 1e-7, 1.0).normalize().unwrap(),
        };
        assert!(
            !exact(nearly, upright(0.0, 0.0, 2.0)),
            "nearer parallel than the miss angle: kept"
        );

        let ball = |c: Point3, r: f64| Carrier::Sphere {
            center: c,
            radius: r,
        };
        assert!(exact(circle, ball(Point3::new(0.0, 0.0, 30.0), 2.0)));
        assert!(
            exact(circle, ball(Point3::new(0.0, 0.0, 15.0), 1.0)),
            "round its centre"
        );
        assert!(!exact(circle, ball(Point3::new(22.5, 0.0, 16.0), 2.0)));
        assert!(
            !exact(circle, ball(Point3::new(0.0, 0.0, 15.0), 30.0)),
            "a circle inside the sphere is not measured"
        );
        assert!(exact(line, ball(Point3::new(0.0, 5.0, 15.0), 2.0)));
        assert!(!exact(line, ball(Point3::new(0.0, 1.0, 15.0), 2.0)));

        assert!(
            !exact(circle, upright(100.0, 0.0, 1.0)),
            "no closed-form gap"
        );
    }

    /// The review's reproducers for [`misses`] (#2299): faces the section
    /// really reaches, or comes within a tenth of a micrometre of, are
    /// kept.
    #[test]
    fn near_degenerate_sections_never_miss_a_face_they_reach() {
        // A line along z against the plane x + 5e-13 z = 1e-6: it meets it
        // at z = 2e6, though it runs 1e-6 from it at the origin.
        let up = Section::Line {
            point: Point3::new(0.0, 0.0, 0.0),
            direction: Vec3::new(0.0, 0.0, 1.0),
        };
        let normal = Vec3::new(1.0, 0.0, 5e-13);
        let length = normal.length();
        assert!(!misses(
            up,
            EXACT_SECTION,
            wall(normal * (1.0 / length), 1e-6 / length),
            true,
        ));

        // A line from (1 + 1e-6, 0, 0) along (-5e-13, 0, 1) reaches the
        // unit cylinder round z.
        let leaning = Section::Line {
            point: Point3::new(1.0 + 1e-6, 0.0, 0.0),
            direction: Vec3::new(-5e-13, 0.0, 1.0).normalize().unwrap(),
        };
        assert!(!misses(
            leaning,
            EXACT_SECTION,
            upright(0.0, 0.0, 1.0),
            false
        ));

        // A line along (1, 1 + 4e-12, 1) against the unit cylinder along
        // (1, 1, 1), offset so that it clears it by about 9.9999e-8: the
        // skew distance divides by a sine of about 2e-12.
        let axis = Vec3::new(1.0, 1.0, 1.0).normalize().unwrap();
        let tube = Carrier::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis,
            radius: 1.0,
        };
        let skew = Section::Line {
            point: Point3::new(0.707_106_851_896_518_5, -0.000_05, -0.707_106_851_896_518_5),
            direction: Vec3::new(1.0, 1.0 + 4e-12, 1.0).normalize().unwrap(),
        };
        assert!(!misses(skew, EXACT_SECTION, tube, false));

        // The circle an R1000 sphere leaves on z = 999.9954998098724 (radius
        // about 3.00006, computed some 8.5e-12 small) against the plane
        // x = 3.0000600999807845, within 1e-7 of the exact circle: the
        // section's own certified error is part of the margin.
        let sphere = Carrier::Sphere {
            center: Point3::new(0.0, 0.0, 0.0),
            radius: 1000.0,
        };
        let cap = wall(Vec3::new(0.0, 0.0, 1.0), 999.995_499_809_872_4);
        let placed = placed(sphere, cap, Point3::new(3.0, 0.0, 999.995_499_809_872_4)).unwrap();
        assert!(!misses(
            placed.section,
            placed.bound,
            wall(Vec3::new(1.0, 0.0, 0.0), 3.000_060_099_980_784_5),
            false,
        ));
    }

    #[test]
    fn a_far_crossing_prevents_the_singleton_end_retry() {
        let first = wall(Vec3::new(1.0, 0.0, 0.0), 0.0);
        let second = wall(Vec3::new(0.0, 1.0, 0.0), 0.0);
        let line = placed(first, second, Point3::new(0.0, 0.0, 0.0)).unwrap();
        let axial = has_exact_axis(line.section, [first, second]);
        assert!(axial);
        let pitched = Vec3::new(1.0, 0.0, 1e-9).normalize().unwrap();
        let thirds = [wall(pitched, 1.0), wall(Vec3::new(0.0, 0.0, 1.0), 10.0)];
        let plausible = |third: &Carrier| !misses(line.section, line.bound, *third, axial);
        assert_eq!(thirds.iter().filter(|third| plausible(third)).count(), 2);
        let parallel = wall(Vec3::new(1.0, 0.0, 0.0), 1.0);
        assert!(!plausible(&parallel));

        let nearly = placed(wall(pitched, 0.0), second, Point3::new(0.0, 0.0, 0.0)).unwrap();
        assert!(!has_exact_axis(
            nearly.section,
            [wall(pitched, 0.0), second]
        ));
    }

    #[test]
    fn skew_gap_carries_the_common_normal_amplification() {
        let line = Section::Line {
            point: Point3::new(1.0002, 2.0, 0.0),
            direction: Vec3::new(0.0, 2e-6, 1.0).normalize().unwrap(),
        };
        let tube = upright(0.0, 0.0, 1.0);
        let bound = Conditioned {
            factor: 1e5,
            error: budget(),
        };
        let (gap, _) = clearance(line, tube).unwrap();
        let scale = line.scale().max(tube.magnitude());
        let coarse = MISS_TOLERANCES * remus_math::tolerance::Tolerance::new().linear;
        let unamplified = bound.factor.mul_add(rounding(scale), rounding(scale));
        assert!(gap > coarse + bound.error + unamplified);
        assert!(!misses(line, bound, tube, false));
    }

    #[test]
    fn a_circle_miss_includes_the_carried_section_error() {
        let circle = Section::Circle {
            center: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 2.0,
        };
        let bound = Conditioned {
            factor: 1.0,
            error: budget(),
        };
        let coarse = MISS_TOLERANCES * remus_math::tolerance::Tolerance::new().linear;
        let plane = wall(Vec3::new(1.0, 0.0, 0.0), 2.0 + coarse + 0.5 * bound.error);
        assert!(misses(circle, EXACT_SECTION, plane, false));
        assert!(!misses(circle, bound, plane, false));
    }
}
