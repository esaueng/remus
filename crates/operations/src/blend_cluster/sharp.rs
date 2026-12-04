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
/// Every closed-form distance here is rounded by at most
/// [`super::CHAMFER_ROUNDING`] units of `f64::EPSILON` of the largest
/// number it cancels. Inside the envelope that rounding is at most a
/// sixteenth of the linear tolerance:
///
/// `M · 64 · ε ≤ tol / 16`, so `M = tol / (16 · 64 · ε)` ≈ 4.4e5 for
/// `tol = 1e-7`.
///
/// Past it, each finer certificate (error-free shifts, normalisation terms,
/// join allowances) was found to leak at some extreme placement or
/// encoding. So anything outside is refused before any arithmetic, rather
/// than certified.
pub(super) fn envelope() -> f64 {
    remus_math::tolerance::Tolerance::new().linear / (16.0 * super::CHAMFER_ROUNDING * f64::EPSILON)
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

/// Why a face carrier lies outside the [`envelope`], or `None` when every
/// number stored with it is inside.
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
            point_within(cylinder.origin()) && radius_within(cylinder.radius())
        }
        FaceSurface::Cone(cone) => {
            if !direction_within(cone.axis()) {
                return Some("its cone axis is not of a length in [0.5, 2]");
            }
            point_within(cone.apex())
        }
        FaceSurface::Sphere(sphere) => {
            point_within(sphere.center()) && radius_within(sphere.radius())
        }
        FaceSurface::Torus(torus) => {
            if !direction_within(torus.z_axis()) {
                return Some("its torus axis is not of a length in [0.5, 2]");
            }
            point_within(torus.center())
                && radius_within(torus.major_radius())
                && radius_within(torus.minor_radius())
        }
        FaceSurface::Nurbs(surface) => surface
            .control_points()
            .iter()
            .flatten()
            .all(|point| point_within(*point)),
    };
    (!fits).then_some("it stores a number outside the placement envelope")
}

/// Why an edge curve lies outside the [`envelope`], or `None`.
pub(super) fn curve_outside(curve: &EdgeCurve) -> Option<&'static str> {
    let fits = match curve {
        EdgeCurve::Line => true,
        EdgeCurve::Circle(circle) => {
            point_within(circle.center()) && radius_within(circle.radius())
        }
        EdgeCurve::Ellipse(ellipse) => {
            point_within(ellipse.center())
                && radius_within(ellipse.semi_major())
                && radius_within(ellipse.semi_minor())
        }
        EdgeCurve::Hyperbola(hyperbola) => {
            point_within(hyperbola.center())
                && radius_within(hyperbola.semi_major())
                && radius_within(hyperbola.semi_minor())
        }
        EdgeCurve::Parabola(parabola) => {
            point_within(parabola.vertex()) && radius_within(parabola.focal_length())
        }
        EdgeCurve::NurbsCurve(curve) => curve
            .control_points()
            .iter()
            .all(|point| point_within(*point)),
    };
    (!fits).then_some("it stores a number outside the placement envelope")
}

/// Elementary carrier of a support face, orientation ignored.
#[derive(Clone, Copy, Debug)]
pub(super) enum Carrier {
    /// Points with `normal · p = d`, `normal` unit. `rounded` when the
    /// stored normal was not unit: normalising rounded the normal and the
    /// offset (each by about `f64::EPSILON` relative), which misplaces a
    /// point by that much of its own coordinates and of the offset. `scale`
    /// is then the largest of those numbers (the stored offset, then each
    /// local frame's anchor coordinates, whether or not the offset is zero),
    /// so [`Carrier::magnitude`] carries that rounding; zero when the stored
    /// plane was already unit (read exactly).
    Plane {
        normal: Vec3,
        d: f64,
        rounded: bool,
        scale: f64,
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
                // An already unit normal is used as stored: dividing by a
                // length of exactly 1 changes nothing. Any other length
                // rounds the normal and the offset (each by about
                // `f64::EPSILON` relative), which moves the plane by that
                // much of the offset's size.
                (length > 0.0).then(|| {
                    #[allow(clippy::float_cmp)]
                    let exact = length == 1.0;
                    let d = d / length;
                    Self::Plane {
                        normal: *normal * (1.0 / length),
                        d,
                        rounded: !exact,
                        scale: if exact { 0.0 } else { d.abs() },
                    }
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
            Self::Plane { d, scale, .. } => d.abs().max(scale),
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
    /// slid point is computed exactly), a plane's offset is reduced by
    /// `normal · anchor` in double-double arithmetic, and a sphere's centre
    /// is subtracted (one subtraction rounds relative to its result). A
    /// normalised plane's rounding is carried along: its offset was rounded
    /// at its stored size and its normal by about `f64::EPSILON`, which the
    /// reduction multiplies by the anchor's coordinates.
    pub(super) fn local(self, anchor: Point3) -> Self {
        match self {
            Self::Plane {
                normal,
                d,
                rounded,
                scale,
            } => {
                let (mut sum, mut error) = (d, 0.0);
                for (n, a) in [
                    (normal.x(), anchor.x()),
                    (normal.y(), anchor.y()),
                    (normal.z(), anchor.z()),
                ] {
                    let (product, low) = two_product(n, a);
                    let (next, carry) = two_sum(sum, -product);
                    sum = next;
                    error += carry - low;
                }
                let reach = anchor.x().abs().max(anchor.y().abs()).max(anchor.z().abs());
                Self::Plane {
                    normal,
                    d: sum + error,
                    rounded,
                    // The rounded normal misplaces the anchor by its own
                    // coordinates' rounding, even through a zero offset.
                    scale: if rounded { scale + reach } else { 0.0 },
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

    const fn name(self) -> &'static str {
        match self {
            Self::Plane { .. } => "plane",
            Self::Cylinder { .. } => "cylinder",
            Self::Sphere { .. } => "sphere",
        }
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

    /// Closest point of the section to `point`.
    pub(super) fn project(self, point: Point3) -> Option<Point3> {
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

/// The exact section of two support carriers, choosing the branch nearest
/// `reference` (a point on the band the section replaces).
pub(super) fn section(
    first: Carrier,
    second: Carrier,
    reference: Point3,
) -> Result<Section, String> {
    ranked(first, second, reference).map(|(section, _)| section)
}

/// [`section`] with the [`Branch`] `reference` names.
pub(super) fn ranked(
    first: Carrier,
    second: Carrier,
    reference: Point3,
) -> Result<(Section, Branch), String> {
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
pub(super) fn conditioning(first: Carrier, second: Carrier) -> Option<f64> {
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

/// Points where a section meets a third carrier.
pub(super) fn meet(section: Section, carrier: Carrier) -> Result<Vec<Point3>, String> {
    match (section, carrier) {
        (Section::Line { point, direction }, Carrier::Plane { normal, d, .. }) => {
            let denominator = normal.dot(direction);
            if denominator.abs() < 1e-12 {
                return Ok(Vec::new());
            }
            let travel = (d - normal.dot(position(point))) / denominator;
            Ok(vec![point + direction * travel])
        }
        (
            Section::Line { point, direction },
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            },
        ) => Ok(line_quadric(
            radial(point - origin, axis),
            radial(direction, axis),
            radius,
        )
        .into_iter()
        .map(|travel| point + direction * travel)
        .collect()),
        (Section::Line { point, direction }, Carrier::Sphere { center, radius }) => {
            Ok(line_quadric(point - center, direction, radius)
                .into_iter()
                .map(|travel| point + direction * travel)
                .collect())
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
                return Ok(Vec::new());
            }
            let own = axis.dot(position(center));
            let point =
                at((normal.cross(direction) * own + direction.cross(axis) * d) * (1.0 / square));
            let direction = direction * (1.0 / square.sqrt());
            Ok(line_quadric(point - center, direction, radius)
                .into_iter()
                .map(|travel| point + direction * travel)
                .collect())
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
            Ok(circle_circle(
                center,
                radius,
                origin + axis * (center - origin).dot(axis),
                cylinder_radius,
                axis,
            )
            .unwrap_or_default())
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
                return Ok(Vec::new());
            }
            Ok(circle_circle(
                center,
                radius,
                sphere_center - axis * height,
                square.sqrt(),
                axis,
            )
            .unwrap_or_default())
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
            rounded: false,
            scale: 0.0,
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
        for setback in [1e-3, 1.0, 10.0] {
            let bound = super::super::pair_extent(sphere, wall)
                .and_then(|extent| super::super::setback_tolerance(setback, LOCAL, extent));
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

    /// Re-check 3 of #2159: a plane stored with a non-unit normal is
    /// normalised with a rounding of its offset's size, which the carrier
    /// keeps in its magnitude in every local frame. Re-check 5 put the
    /// placement envelope in front: `(0, 0, 1.9)·p = −1.9·2⁴⁰` (the encoding
    /// that hid an unequal bevel) is not read at all. Inside the envelope
    /// (`2¹⁷` out) the normalisation's rounding is within the setback
    /// tolerance it certifies, and stored unit the plane is read exactly.
    #[test]
    fn a_normalised_plane_keeps_its_rounding() {
        let far = -(2f64.powi(40));
        assert!(
            Carrier::of(&FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.9),
                d: 1.9 * far,
            })
            .is_none()
        );
        let near = -(2f64.powi(17));
        let stored = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.9),
            d: 1.9 * near,
        };
        let point = Point3::new(70.0, 50.0, near);
        let local = Carrier::of(&stored).unwrap().local(point);
        assert!(local.magnitude() >= 2f64.powi(17), "{}", local.magnitude());
        let miss = local.distance(LOCAL);
        let tolerance = super::super::setback_tolerance(3.0, LOCAL, local.magnitude()).unwrap();
        assert!(miss <= tolerance, "{miss} > {tolerance}");
        let unit = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: near,
        };
        let local = Carrier::of(&unit).unwrap().local(point);
        assert!(local.magnitude() <= 0.0, "{}", local.magnitude());
        assert!(super::super::setback_tolerance(3.0, LOCAL, local.magnitude()).is_some());
    }

    /// Re-check 4 of #2159: a plane through the origin stored with a
    /// non-unit normal misplaces a far point by its own coordinates'
    /// rounding even though its offset is zero, so each local frame adds
    /// the anchor's coordinates to the plane's rounding. `(1, 3, 0)·p = 0`
    /// at `(3·2⁴⁰, −2⁴⁰, 0)` was the reviewer's case; re-check 5's envelope
    /// refuses that normal's length (√10) outright. `(0.5, 1.5, 0)·p = 0`
    /// at `(3·2¹⁷, −2¹⁷, 0)` is inside: the miss is within the tolerance
    /// certified against it.
    #[test]
    fn a_normalised_plane_through_the_origin_keeps_its_rounding() {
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
        let near = 2f64.powi(17);
        let anchor = Point3::new(3.0 * near, -near, 0.0);
        let local = Carrier::of(&stored).unwrap().local(anchor);
        let miss = local.distance(LOCAL);
        assert!(local.magnitude() >= near, "{}", local.magnitude());
        let tolerance = super::super::setback_tolerance(3.0, LOCAL, local.magnitude()).unwrap();
        assert!(
            miss <= tolerance,
            "a setback certified against a plane {miss} off"
        );
    }

    /// The envelope's bound: its rounding is a sixteenth of the linear
    /// tolerance, and at its edge a setback is still certified.
    #[test]
    fn the_envelope_keeps_rounding_below_the_tolerance() {
        let tolerance = remus_math::tolerance::Tolerance::new().linear;
        let rounding = super::super::CHAMFER_ROUNDING * f64::EPSILON * envelope();
        assert!(rounding <= tolerance / 16.0 * (1.0 + 1e-12), "{rounding}");
        assert!((4.0e5..5.0e5).contains(&envelope()), "{}", envelope());
        let edge = Point3::new(envelope(), -envelope(), envelope());
        assert!(point_within(edge));
        assert!(!point_within(Point3::new(envelope().next_up(), 0.0, 0.0)));
        assert!(super::super::setback_tolerance(1e-3, edge, envelope()).is_some());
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
}
