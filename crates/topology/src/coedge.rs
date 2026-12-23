//! Coedge — one directed use of an edge by one face boundary.
//!
//! A coedge is the per-use identity a shared 3D edge lacks: a periodic
//! face's seam edge is one [`Edge`](crate::edge::Edge) but **two** coedges,
//! one per parameter-space branch, each able to carry its own p-curve. See
//! `docs/design/rfc-0002-coedge-architecture.md`.
//!
//! Coedges are the authoritative per-use boundary records. The owning
//! [`Loop`](crate::face_loop::Loop) defines boundary order; face wires are a
//! compatibility view kept synchronized by topology-owned mutation APIs.
//! Direct legacy `Face`/`Wire` mutation can still diverge until the 2.0g
//! facade-removal gate, and strict validation refuses that state.

use remus_math::tolerance::Tolerance;
use remus_math::vec::Point2;

use crate::arena;
use crate::edge::EdgeId;
use crate::face::FaceSurface;
use crate::face_loop::LoopId;
use crate::pcurve::PCurve;

/// Typed handle for a [`Coedge`] stored in an [`Arena`](crate::Arena).
pub type CoedgeId = arena::Id<Coedge>;

/// Integer periodic lifts carried by one surface-boundary use.
///
/// `u` and `v` count full parameter-space periods relative to the pcurve's
/// base branch. Most analytic faces are periodic only in `u`; the second
/// component keeps the representation truthful for tori and periodic NURBS.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PeriodicWinding {
    u: i32,
    v: i32,
}

impl PeriodicWinding {
    /// The zero-lift branch.
    pub const ZERO: Self = Self { u: 0, v: 0 };

    /// Creates explicit periodic lift counts.
    #[must_use]
    pub const fn new(u: i32, v: i32) -> Self {
        Self { u, v }
    }

    /// Number of full `u` periods.
    #[must_use]
    pub const fn u(self) -> i32 {
        self.u
    }

    /// Number of full `v` periods.
    #[must_use]
    pub const fn v(self) -> i32 {
        self.v
    }

    /// The lift count of a use whose pcurve runs between `ends` and whose
    /// oriented vertices project to `principal` on `surface`: per periodic
    /// direction, the whole periods between each end and its vertex, kept
    /// when both ends agree and zero otherwise.
    ///
    /// An end is a lift of its vertex when turning it onto the nearest
    /// whole period moves its surface point by at most `tolerance` (a
    /// length), or when the two differ by no more than rounding. Where half
    /// the parallel of the end or of its vertex is no longer than the linear
    /// tolerance (a sphere's pole, a cone's apex) an angle that is no such
    /// rounding says nothing about the lift, and the other end alone decides
    /// it: there the two parallels' radii may differ by `tolerance`, and the
    /// angle is not measured. A `tolerance` of zero admits rounding only, at
    /// a pole or an apex too.
    ///
    /// This is the one rule for STEP import, STEP export and transforms.
    /// `tolerance` says only whether there is a count, never which one, so a
    /// count one of them stamps is the count the others derive.
    ///
    /// # Errors
    ///
    /// [`UncertifiedLift`] with the first coordinate that is not a lift of
    /// its vertex's, or is too large for its rounding to tell.
    pub fn of_use(
        surface: &FaceSurface,
        ends: (Point2, Point2),
        principal: (Point2, Point2),
        tolerance: f64,
    ) -> Result<Self, UncertifiedLift> {
        let parallel = |end: Point2, vertex: Point2| {
            let radius = surface.parallel_radius(end.y())?;
            let at_vertex = surface.parallel_radius(vertex.y())?;
            Some(if is_point(radius) || is_point(at_vertex) {
                Circle::Point {
                    apart: (radius - at_vertex).abs(),
                }
            } else {
                Circle::Round { radius }
            })
        };
        let (Some(start_parallel), Some(end_parallel)) =
            (parallel(ends.0, principal.0), parallel(ends.1, principal.1))
        else {
            return Ok(Self::ZERO);
        };
        let agree = |start: Option<i32>, end: Option<i32>| match (start, end) {
            (Some(start), Some(end)) if start == end => start,
            (Some(only), None) | (None, Some(only)) => only,
            (Some(_), Some(_)) | (None, None) => 0,
        };
        let u = agree(
            whole_turns(ends.0.x(), principal.0.x(), start_parallel, tolerance)?,
            whole_turns(ends.1.x(), principal.1.x(), end_parallel, tolerance)?,
        );
        let v = if let FaceSurface::Torus(torus) = surface {
            let radius = torus.minor_radius();
            let meridian = if is_point(radius) {
                Circle::Point { apart: 0.0 }
            } else {
                Circle::Round { radius }
            };
            agree(
                whole_turns(ends.0.y(), principal.0.y(), meridian, tolerance)?,
                whole_turns(ends.1.y(), principal.1.y(), meridian, tolerance)?,
            )
        } else {
            0
        };
        Ok(Self { u, v })
    }
}

/// A pcurve end's periodic coordinate that is not a whole number of periods
/// from its vertex's principal coordinate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UncertifiedLift {
    /// The pcurve end's coordinate.
    pub value: f64,
    /// The vertex's principal coordinate.
    pub principal: f64,
}

/// The circle a pcurve end's periodic coordinate turns on.
#[derive(Clone, Copy)]
enum Circle {
    /// Wide enough for an angle on it to be a distance.
    Round { radius: f64 },
    /// One point to the linear tolerance, at the end or at its vertex, whose
    /// circles' radii differ by `apart`.
    Point { apart: f64 },
}

/// Whether a circle of `radius` is one point to the linear tolerance: no two
/// of its points lie further apart along it.
fn is_point(radius: f64) -> bool {
    radius * std::f64::consts::PI <= Tolerance::new().linear
}

/// Whole turns from `principal` to `value` on `circle`; `None` where it is a
/// point and `value` is no lift up to rounding.
fn whole_turns(
    value: f64,
    principal: f64,
    circle: Circle,
    tolerance: f64,
) -> Result<Option<i32>, UncertifiedLift> {
    use std::f64::consts::TAU;
    /// Angle two evaluations of one lift may differ by, in radians. A
    /// coordinate whose own rounding passes it cannot name a lift.
    const ROUNDING: f64 = 1e-10;
    let refused = UncertifiedLift { value, principal };
    let turns = (value - principal) / TAU;
    let nearest = turns.round();
    if !turns.is_finite()
        || 8.0 * f64::EPSILON * value.abs().max(principal.abs()).max(TAU) > ROUNDING
        || nearest.abs() > f64::from(i32::MAX)
    {
        return Err(refused);
    }
    let residual = (turns - nearest).abs() * TAU;
    if residual > ROUNDING {
        // Zero tolerance admits rounding only, also at an apex, where the
        // radius is zero too. A NaN radius or tolerance refuses.
        let moved = match circle {
            Circle::Round { radius } => radius * residual,
            Circle::Point { apart } => apart,
        };
        let on_vertex = tolerance > 0.0 && moved <= tolerance;
        if !on_vertex {
            return Err(refused);
        }
        if matches!(circle, Circle::Point { .. }) {
            return Ok(None);
        }
    }
    #[allow(clippy::cast_possible_truncation)] // Range-checked above.
    Ok(Some(nearest as i32))
}

/// One directed use of an edge by one face boundary loop.
#[derive(Debug, Clone)]
pub struct Coedge {
    /// The underlying 3D edge.
    edge: EdgeId,
    /// Traversal orientation relative to the edge's natural direction.
    forward: bool,
    /// The loop this use belongs to.
    parent_loop: LoopId,
    /// This use's curve in the owning face's parameter space.
    pcurve: Option<PCurve>,
    /// Integer lifts of the pcurve branch on periodic surface directions.
    periodic_winding: PeriodicWinding,
}

impl Coedge {
    /// Creates a new coedge use.
    #[must_use]
    pub const fn new(edge: EdgeId, forward: bool, parent_loop: LoopId) -> Self {
        Self::with_pcurve(edge, forward, parent_loop, None)
    }

    /// Creates a new coedge use with embedded pcurve authority.
    #[must_use]
    pub const fn with_pcurve(
        edge: EdgeId,
        forward: bool,
        parent_loop: LoopId,
        pcurve: Option<PCurve>,
    ) -> Self {
        Self {
            edge,
            forward,
            parent_loop,
            pcurve,
            periodic_winding: PeriodicWinding::ZERO,
        }
    }

    /// The underlying 3D edge.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// `true` if the edge is traversed in its natural direction.
    #[must_use]
    pub const fn is_forward(&self) -> bool {
        self.forward
    }

    /// The loop this use belongs to.
    #[must_use]
    pub const fn parent_loop(&self) -> LoopId {
        self.parent_loop
    }

    /// This use's p-curve, if one is required and stored.
    #[must_use]
    pub const fn pcurve(&self) -> Option<&PCurve> {
        self.pcurve.as_ref()
    }

    /// This use's periodic parameter-space lift counts.
    #[must_use]
    pub const fn periodic_winding(&self) -> PeriodicWinding {
        self.periodic_winding
    }

    /// Replaces this use's p-curve and returns the previous value.
    pub(crate) fn replace_pcurve(&mut self, pcurve: Option<PCurve>) -> Option<PCurve> {
        std::mem::replace(&mut self.pcurve, pcurve)
    }

    /// Replaces this use's periodic winding and returns the previous value.
    pub(crate) fn replace_periodic_winding(&mut self, winding: PeriodicWinding) -> PeriodicWinding {
        std::mem::replace(&mut self.periodic_winding, winding)
    }

    /// Flips the traversal direction and clears the parameter-space trace,
    /// whose endpoint convention follows the direction.
    pub(crate) fn reverse_direction(&mut self) {
        self.forward = !self.forward;
        self.pcurve = None;
        self.periodic_winding = PeriodicWinding::ZERO;
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;

    #[test]
    fn periodic_winding_reports_u_and_v_independently() {
        // u and v are distinct and neither 0, 1 nor -1, so each accessor is
        // pinned to its own field and to the stored magnitude.
        let winding = PeriodicWinding::new(3, -4);
        assert_eq!(winding.u(), 3);
        assert_eq!(winding.v(), -4);

        let swapped = PeriodicWinding::new(-4, 3);
        assert_eq!(swapped.u(), -4);
        assert_eq!(swapped.v(), 3);

        assert_eq!(PeriodicWinding::ZERO.u(), 0);
        assert_eq!(PeriodicWinding::ZERO.v(), 0);
        assert_eq!(PeriodicWinding::default(), PeriodicWinding::ZERO);
    }

    fn origin() -> remus_math::vec::Point3 {
        remus_math::vec::Point3::new(0.0, 0.0, 0.0)
    }

    fn up() -> remus_math::vec::Vec3 {
        remus_math::vec::Vec3::new(0.0, 0.0, 1.0)
    }

    fn cylinder(radius: f64) -> FaceSurface {
        FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::new(origin(), up(), radius).unwrap(),
        )
    }

    fn sphere(radius: f64) -> FaceSurface {
        FaceSurface::Sphere(remus_math::surfaces::SphericalSurface::new(origin(), radius).unwrap())
    }

    /// The lift count of a use between `ends` whose vertices project to `at`.
    fn count(
        surface: &FaceSurface,
        ends: ((f64, f64), (f64, f64)),
        at: ((f64, f64), (f64, f64)),
    ) -> Result<PeriodicWinding, UncertifiedLift> {
        let point = |(u, v)| Point2::new(u, v);
        PeriodicWinding::of_use(
            surface,
            (point(ends.0), point(ends.1)),
            (point(at.0), point(at.1)),
            1e-7,
        )
    }

    /// One angle is a lift on a small cylinder and a miss on a large one:
    /// what counts is how far the surface point moves.
    #[test]
    fn a_lift_is_told_by_distance_not_by_angle() {
        use std::f64::consts::TAU;
        let at = ((0.0, 0.0), (0.0, 1.0));
        let turned = |off: f64| ((TAU + off, 0.0), (TAU + off, 1.0));
        for off in [0.0, 5e-9, -5e-9, 5e-8] {
            assert_eq!(
                count(&cylinder(1.0), turned(off), at),
                Ok(PeriodicWinding::new(1, 0)),
                "{off}"
            );
        }
        assert!(count(&cylinder(1.0), turned(2e-7), at).is_err());
        assert!(count(&cylinder(0.1), turned(2e-7), at).is_ok());
        assert!(count(&cylinder(100.0), turned(5e-9), at).is_err());
        // Rounding is no miss at any radius.
        assert!(count(&cylinder(1e5), turned(5e-11), at).is_ok());
        assert_eq!(
            count(&cylinder(1.0), ((1.0, 0.0), (0.0, 1.0)), at),
            Err(UncertifiedLift {
                value: 1.0,
                principal: 0.0
            })
        );
    }

    /// A coordinate whose own rounding is wider than a lift can be told by
    /// is refused however close it lands, and so is one that is no number.
    #[test]
    fn a_coordinate_too_large_to_resolve_a_turn_is_no_lift() {
        let at = ((0.0, 0.0), (0.0, 1.0));
        for value in [1e15, -1e15, f64::INFINITY, f64::NAN] {
            for radius in [1.0, 1e-9] {
                assert!(
                    count(&cylinder(radius), ((value, 0.0), (value, 1.0)), at).is_err(),
                    "{value} {radius}"
                );
            }
        }
    }

    /// At a pole every longitude is the same point, so the use's other end
    /// decides the lift; elsewhere two ends on different lifts give none.
    #[test]
    fn an_end_at_a_pole_leaves_the_lift_to_the_other() {
        use std::f64::consts::{FRAC_PI_2, PI, TAU};
        let ball = sphere(5.0);
        let at = ((2.0, 0.0), (0.0, FRAC_PI_2));
        for turns in [0, 1, -2] {
            let u = f64::from(turns).mul_add(TAU, 2.0);
            let expected = Ok(PeriodicWinding::new(turns, 0));
            assert_eq!(count(&ball, ((u, 0.0), (u, FRAC_PI_2)), at), expected);
            let swapped = (at.1, at.0);
            assert_eq!(count(&ball, ((u, FRAC_PI_2), (u, 0.0)), swapped), expected);
        }
        // Without a tolerance the pole is held to rounding as well.
        let point = |(u, v)| Point2::new(u, v);
        let strict = |u: f64| {
            let ends = (Point2::new(2.0, 0.0), Point2::new(u, FRAC_PI_2));
            PeriodicWinding::of_use(&ball, ends, (point(at.0), point(at.1)), 0.0)
        };
        assert!(strict(2.0).is_err());
        assert_eq!(strict(0.0), Ok(PeriodicWinding::ZERO));
        // A cone's apex, whose circle has no radius at all.
        let cone = FaceSurface::Cone(
            remus_math::surfaces::ConicalSurface::new(origin(), up(), 0.5).unwrap(),
        );
        let ends = (Point2::new(PI, 0.0), Point2::new(PI, 1.0));
        let at_apex = (Point2::new(0.0, 0.0), Point2::new(PI, 1.0));
        assert_eq!(
            PeriodicWinding::of_use(&cone, ends, at_apex, 1e-7),
            Ok(PeriodicWinding::ZERO)
        );
        assert!(PeriodicWinding::of_use(&cone, ends, at_apex, 0.0).is_err());
        // Just below the pole the parallel is wide enough to tell.
        let below = FRAC_PI_2 - 1e-6;
        assert!(
            count(
                &ball,
                ((2.0, 0.0), (2.0, below)),
                ((2.0, 0.0), (0.0, below))
            )
            .is_err()
        );
        // Just short of the pole, or of a vertex on it: still no word on the
        // lift, at any tolerance that admits the end.
        let small = sphere(2.0);
        let short = FRAC_PI_2 - 4e-8;
        for (end, vertex) in [(short, FRAC_PI_2), (FRAC_PI_2, short)] {
            let ends = (Point2::new(-0.5, 0.0), Point2::new(-0.5, end));
            let at = (Point2::new(TAU - 0.5, 0.0), Point2::new(0.0, vertex));
            for tolerance in [1e-7, 1e-5, 1e-3] {
                // Whatever longitude the vertex at the pole projects to.
                for longitude in [0.0, 1.0, 2.5, -3.0] {
                    let at = (at.0, Point2::new(longitude, at.1.y()));
                    assert_eq!(
                        PeriodicWinding::of_use(&small, ends, at, tolerance),
                        Ok(PeriodicWinding::new(-1, 0)),
                        "{end} {vertex} {tolerance} {longitude}"
                    );
                }
            }
            // An end off the pole by more than the tolerance is not there.
            assert!(PeriodicWinding::of_use(&small, ends, at, 7e-8).is_err());
        }
        // Both ends at poles, on no lift either end names.
        let at = ((0.0, -FRAC_PI_2), (0.0, FRAC_PI_2));
        assert_eq!(
            count(&ball, ((2.0, -FRAC_PI_2), (2.0, FRAC_PI_2)), at),
            Ok(PeriodicWinding::ZERO)
        );
        assert_eq!(
            count(
                &cylinder(1.0),
                ((0.0, 0.0), (TAU, 1.0)),
                ((0.0, 0.0), (0.0, 1.0))
            ),
            Ok(PeriodicWinding::ZERO)
        );
    }

    /// A torus counts both directions, each on its own circle.
    #[test]
    fn a_torus_counts_each_direction_on_its_own_circle() {
        use std::f64::consts::{PI, TAU};
        let torus = FaceSurface::Torus(
            remus_math::surfaces::ToroidalSurface::new(origin(), 100.0, 0.5).unwrap(),
        );
        let at = ((0.0, PI), (1.0, PI));
        let ends = |du: f64, dv: f64| ((TAU + du, dv - TAU + PI), (TAU + 1.0 + du, dv - TAU + PI));
        assert_eq!(
            count(&torus, ends(0.0, 1e-7), at),
            Ok(PeriodicWinding::new(1, -1))
        );
        assert!(count(&torus, ends(0.0, 1e-6), at).is_err());
        assert!(count(&torus, ends(1e-7, 0.0), at).is_err());
    }
}
