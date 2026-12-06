//! A planar face bounded by one whole circle and nothing else (a disc cap),
//! read in closed form against a circle lying in its plane, to prove spans
//! of that circle off the cap.
//!
//! The split-circle writer keeps a span when its midpoint lies in both
//! faces' boxes. A disc's box holds its corners, so a span from the cap's
//! rim to a split point just past it (the partner wall's seam) reads as on
//! the cap: a sliver arc off both faces. This module decides such spans
//! exactly for a disc cap only. Every other outline (polygonal, composite,
//! holed, mixed) is not read, and the writer keeps its box decision.
//!
//! For a section circle `S(t) = c + r (cos t · u + sin t · v)` and a rim of
//! radius `R` about `o` in the same plane, with `D = c − o`,
//!
//! ```text
//! |S(t) − o|² = K + M cos(t − φ),  K = |D|² + r²,  M = 2 r |D|,
//! φ = atan2(D·v, D·u).
//! ```
//!
//! The distance is greatest at `φ` and least at `φ + π`, and is at least a
//! radius `ρ` exactly on the one closed arc `φ ± acos((ρ² − K) / M)`.

use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceId;

use crate::section_tolerance::SectionTolerance;

/// A disc cap against a section circle in its plane, where the circle
/// crosses the rim transversally or misses the disc by more than the band.
#[derive(Clone, Debug)]
pub(super) struct DiscCap {
    section: Circle3D,
    /// The disc's centre.
    centre: Point3,
    /// `|S(t) − o|² = k + m cos(t − phase)`.
    k: f64,
    m: f64,
    phase: f64,
    /// The rim's radius less the band, and plus it.
    inner: f64,
    outer: f64,
    /// A bound on the rounding error of a squared distance read from the
    /// sinusoid or from an evaluated point, as a fraction of `m`: a
    /// threshold within it of `±1` is not decided.
    slack: f64,
}

impl DiscCap {
    /// Read `face` against `section`: `None` unless the face has no holes
    /// and its outer loop is one edge, a whole circle, lying in the
    /// section's plane, and the section neither runs concentric with the rim
    /// nor comes within the band of tangency to it (inside or out). `None`
    /// means "not decided here": the caller keeps its own decision.
    pub(super) fn read(
        topo: &Topology,
        face: FaceId,
        section: &Circle3D,
        tol: Tolerance,
    ) -> Option<Self> {
        let face = topo.face(face).ok()?;
        if !face.inner_wires().is_empty() {
            return None;
        }
        let [oriented] = topo.wire(face.outer_wire()).ok()?.edges() else {
            return None;
        };
        let edge = topo.edge(oriented.edge()).ok()?;
        let EdgeCurve::Circle(rim) = edge.curve() else {
            return None;
        };
        if !edge.is_closed()
            || edge
                .trim()
                .is_some_and(|(a, b)| (b - a).abs() < TAU - tol.angular)
        {
            return None;
        }
        let r = section.radius();
        let coord = (section.center() - Point3::new(0.0, 0.0, 0.0)).length() + r;
        let band = SectionTolerance::at(tol.linear, coord).band;
        // The rim lies in the section's plane: parallel normals, and its
        // centre on the plane.
        let normal = section.normal();
        if normal.cross(rim.normal()).length() > tol.angular
            || normal.dot(rim.center() - section.center()).abs() > band
        {
            return None;
        }
        let rim_radius = rim.radius();
        let (inner, outer) = (rim_radius - band, rim_radius + band);
        let d = section.center() - rim.center();
        let (du, dv) = (d.dot(section.u_axis()), d.dot(section.v_axis()));
        let apart = du.hypot(dv);
        // Concentric, or within the band of it: the distance is constant to
        // within the band and no span is told from another. A rim within
        // the band of its centre bounds no disc to read.
        if !apart.is_finite() || apart <= band || inner <= 0.0 {
            return None;
        }
        let (nearest, farthest) = ((apart - r).abs(), apart + r);
        // Within the band of tangency to the rim (either side), the two
        // crossings cannot be told from one touch.
        if (nearest - rim_radius).abs() <= band || (farthest - rim_radius).abs() <= band {
            return None;
        }
        let (k, m) = (apart.mul_add(apart, r * r), 2.0 * r * apart);
        // The squared distance carries rounding of a few ulps of `k + m`
        // from the sinusoid, and of `2 (apart + r)` times the rounding of
        // the centres' offset (a few ulps of the coordinates) from either
        // reading. Unless that is well under the band's own margin in
        // squared distance, `R² − (R − band)²`, the decision cannot be
        // trusted, and the disc is not read: a section circle vastly larger
        // than the disc, or far from the origin against a small one, keeps
        // the writer's own decision.
        let extent = (section.center() - Point3::new(0.0, 0.0, 0.0)).length()
            + (rim.center() - Point3::new(0.0, 0.0, 0.0)).length();
        let error = 16.0 * f64::EPSILON * (k + m + 2.0 * (apart + r) * extent);
        let margin = band * (2.0 * rim_radius - band);
        if !(error.is_finite() && error <= 0.25 * margin) {
            return None;
        }
        Some(Self {
            section: section.clone(),
            centre: rim.center(),
            k,
            m,
            phase: dv.atan2(du),
            inner,
            outer,
            slack: error / m,
        })
    }

    /// The squared distance from the disc centre to the section at `t`,
    /// read from the sinusoid and from the evaluated point; the smaller.
    fn squared(&self, t: f64) -> f64 {
        let point = self.section.evaluate(t) - self.centre;
        self.m
            .mul_add((t - self.phase).cos(), self.k)
            .min(point.dot(point))
    }

    /// Whether the span `(t0, t1)` of the section (its parameters, at most
    /// a turn apart) is proved off the disc.
    ///
    /// The squared distance is a sinusoid, so the section lies at least
    /// `R − band` from the disc centre exactly on one closed arc about its
    /// farthest point, `phase ± acos(((R − band)² − k) / m)` (the whole
    /// turn when its nearest point is that far). The span is off the disc
    /// when it lies wholly on that arc and its middle lies more than the
    /// band past the rim.
    ///
    /// - An end on the rim (a split at a crossing) is at distance `R`
    ///   within rounding, inside that arc: it ends the span there. No other
    ///   allowance is made at the ends.
    /// - A span reaching into the disc deeper than the band anywhere is not
    ///   on the arc, and is never proved off, whichever split points bound
    ///   it: the disc's inside is one arc of the section, so a span can
    ///   only enter it through an end or hold it whole.
    /// - The middle's clearance keeps a span lying within the band of the
    ///   rim throughout (a hair beside a crossing). It is read both from the
    ///   sinusoid and from the evaluated point, and both must clear.
    /// - A threshold within rounding of `±1` keeps the span.
    pub(super) fn span_off(&self, (t0, t1): (f64, f64)) -> bool {
        let length = t1 - t0;
        // The writer validates its spans as at most a turn; a whole turn
        // may round a hair past `τ`.
        if !(length > 0.0 && length.is_finite()) {
            return false;
        }
        let threshold = self.inner.mul_add(self.inner, -self.k) / self.m;
        // At a tangency of the circle `R − band` the arc's ends are not
        // decided: keep the span.
        if (threshold.abs() - 1.0).abs() <= self.slack || threshold.is_nan() {
            return false;
        }
        if threshold > -1.0 {
            // The arc `phase ± reach`; never the whole turn here.
            let reach = threshold.min(1.0).acos();
            let from = (t0 - (self.phase - reach)).rem_euclid(TAU);
            if from + length > 2.0 * reach {
                return false;
            }
        }
        self.squared(0.5 * (t0 + t1)) > self.outer * self.outer
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use std::f64::consts::TAU;

    use remus_math::curves::Circle3D;
    use remus_math::tolerance::Tolerance;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::super::plane_hole_tests::{circle_wire, plane_at, polygon_wire, vertex};
    use super::DiscCap;

    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// A circle of radius `r` about `(x, y)` in the plane `z = 0`.
    fn circle((x, y): (f64, f64), r: f64) -> Circle3D {
        Circle3D::new(Point3::new(x, y, 0.0), Z, r).unwrap()
    }

    /// The parameter of `section` at `degrees` about its own centre.
    fn at(section: &Circle3D, degrees: f64) -> f64 {
        let (s, c) = degrees.to_radians().sin_cos();
        let p = section.center() + Vec3::new(c, s, 0.0) * section.radius();
        section.project(p)
    }

    /// The span of `section` from `from` to `to` degrees, counterclockwise.
    fn span(section: &Circle3D, from: f64, to: f64) -> (f64, f64) {
        let t0 = at(section, from);
        let mut t1 = t0 + (at(section, to) - t0).rem_euclid(TAU);
        if to - from >= 360.0 {
            t1 += TAU;
        }
        (t0, t1)
    }

    /// A ⌀16 disc cap about the origin, its rim run either way.
    fn cap(topo: &mut Topology, forward: bool) -> remus_topology::face::FaceId {
        let wire = circle_wire(topo, &circle((0.0, 0.0), 8.0), forward);
        topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)))
    }

    /// A ⌀6 hole centred on the ⌀16 cap's rim. It crosses the rim at
    /// `±acos(3/16)` about its own centre; its seam side, past `90°`, lies
    /// off the disc though inside its box. The spans between those
    /// crossings and the seam are off the cap, the one through the cap's
    /// inside is not, nor is any span holding a crossing inside it or
    /// reaching past one deeper than the band.
    #[test]
    fn a_sliver_past_the_rim_is_proved_off_the_disc() {
        let tol = Tolerance::new();
        let hole = circle((-8.0, 0.0), 3.0);
        let crossing = 0.1875_f64.acos().to_degrees();
        for forward in [true, false] {
            let mut topo = Topology::new();
            let face = cap(&mut topo, forward);
            let disc = DiscCap::read(&topo, face, &hole, tol).expect("a disc cap");
            let case = format!("forward {forward}");
            for (from, to, off) in [
                (crossing, 90.0, true),
                (90.0, 360.0 - crossing, true),
                (crossing, 360.0 - crossing, true),
                (-crossing, crossing, false),
                (90.0, 420.0, false),
                (0.0, 90.0, false),
                // Past the crossing into the disc by about 1e-5: deeper
                // than the band.
                (crossing - 2e-4, 90.0, false),
                (90.0, 360.0 - crossing + 2e-4, false),
            ] {
                assert_eq!(
                    disc.span_off(span(&hole, from, to)),
                    off,
                    "{case}: span {from}° .. {to}°"
                );
            }
        }
    }

    /// A circle wholly past the disc by more than the band is off it
    /// everywhere; one wholly inside is off it nowhere.
    #[test]
    fn a_circle_clear_of_the_rim_is_decided_whole() {
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let face = cap(&mut topo, true);
        let past = circle((12.0, 0.0), 3.0);
        let disc = DiscCap::read(&topo, face, &past, tol).expect("clear of the disc");
        for (from, to) in [(0.0, 90.0), (10.0, 370.0), (200.0, 300.0)] {
            assert!(disc.span_off(span(&past, from, to)), "{from}..{to}");
        }
        let within = circle((1.0, 0.0), 3.0);
        let disc = DiscCap::read(&topo, face, &within, tol).expect("inside the disc");
        for (from, to) in [(0.0, 90.0), (10.0, 370.0), (200.0, 300.0)] {
            assert!(!disc.span_off(span(&within, from, to)), "{from}..{to}");
        }
    }

    /// Nothing is read within the band of tangency to the rim, outside or
    /// inside, nor concentric with it: those spans keep the writer's own
    /// decision.
    #[test]
    fn a_near_tangent_or_concentric_circle_is_not_read() {
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let face = cap(&mut topo, true);
        for (centre, r) in [
            ((-11.0 + 5e-8, 0.0), 3.0),
            ((-11.0 - 5e-8, 0.0), 3.0),
            ((-5.0 - 5e-8, 0.0), 3.0),
            ((-5.0 + 5e-8, 0.0), 3.0),
            ((0.0, 0.0), 3.0),
            ((5e-8, 0.0), 9.0),
        ] {
            assert!(
                DiscCap::read(&topo, face, &circle(centre, r), tol).is_none(),
                "{centre:?} r {r}"
            );
        }
        // Just past the band either way, the crossings are read.
        assert!(DiscCap::read(&topo, face, &circle((-11.0 + 1e-6, 0.0), 3.0), tol).is_some());
    }

    /// A section circle a billion times the disc's size, centred
    /// `1e9 + 0.125` from the disc's centre: the span `π ± 4.84e-10` runs
    /// through the disc, its middle 0.125 from the centre of a disc of
    /// radius 0.5, yet `k + m cos` cancels its two `4e18` terms there to
    /// nothing like that accuracy. The disc either declines to read such a
    /// circle or keeps the span; it never drops it.
    #[test]
    fn a_span_through_the_disc_is_never_dropped_by_cancellation() {
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let wire = circle_wire(&mut topo, &circle((0.0, 0.0), 0.5), true);
        let face = topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)));
        let huge = Circle3D::new_with_ref(
            Point3::new(1e9 + 0.125, 0.0, 0.0),
            Z,
            1e9,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let half = 4.841_229_18e-10;
        let through = (std::f64::consts::PI - half, std::f64::consts::PI + half);
        let middle = huge.evaluate(std::f64::consts::PI) - Point3::new(0.0, 0.0, 0.0);
        assert!(middle.length() < 0.25, "the span's middle is in the disc");
        let disc = DiscCap::read(&topo, face, &huge, tol);
        assert!(
            disc.as_ref().is_none_or(|disc| !disc.span_off(through)),
            "a span through the disc dropped: {disc:?}"
        );
    }

    /// Only a disc is read: a polygon, a disc with a hole, a rim of two
    /// arcs, a circle in another plane, and an arc that is not a whole
    /// turn all keep the writer's own decision.
    #[test]
    fn only_a_whole_disc_in_the_plane_is_read() {
        let tol = Tolerance::new();
        let hole = circle((-8.0, 0.0), 3.0);
        let mut topo = Topology::new();
        let square = polygon_wire(
            &mut topo,
            &[(-8.0, -8.0), (8.0, -8.0), (8.0, 8.0), (-8.0, 8.0)],
            0.0,
        );
        let face = topo.add_face(Face::new(square, Vec::new(), plane_at(0.0)));
        assert!(DiscCap::read(&topo, face, &hole, tol).is_none(), "a square");

        let outer = circle_wire(&mut topo, &circle((0.0, 0.0), 8.0), true);
        let inner = circle_wire(&mut topo, &circle((0.0, 0.0), 1.0), false);
        let face = topo.add_face(Face::new(outer, vec![inner], plane_at(0.0)));
        assert!(
            DiscCap::read(&topo, face, &hole, tol).is_none(),
            "a holed disc"
        );

        let rim = circle((0.0, 0.0), 8.0);
        let (a, b) = (
            vertex(&mut topo, rim.evaluate(0.0)),
            vertex(&mut topo, rim.evaluate(3.0)),
        );
        let mut halves = Vec::new();
        for (from, to, range) in [(a, b, (0.0, 3.0)), (b, a, (3.0, TAU))] {
            let mut edge = Edge::new(from, to, EdgeCurve::Circle(rim.clone()));
            edge.set_trim(Some(range));
            halves.push(OrientedEdge::new(topo.add_edge(edge), true));
        }
        let wire = topo.add_wire(Wire::new(halves, true).unwrap());
        let face = topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)));
        assert!(DiscCap::read(&topo, face, &hole, tol).is_none(), "two arcs");

        let face = cap(&mut topo, true);
        let lifted = Circle3D::new(Point3::new(-8.0, 0.0, 1.0), Z, 3.0).unwrap();
        assert!(
            DiscCap::read(&topo, face, &lifted, tol).is_none(),
            "another plane"
        );

        let v = vertex(&mut topo, rim.evaluate(0.0));
        let mut edge = Edge::new(v, v, EdgeCurve::Circle(rim));
        edge.set_trim(Some((0.0, 3.0)));
        let edge = topo.add_edge(edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let face = topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)));
        assert!(
            DiscCap::read(&topo, face, &hole, tol).is_none(),
            "a part turn"
        );
    }
}
