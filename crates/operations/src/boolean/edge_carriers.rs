//! Whether a boolean result's exact edges lie on the faces they bound.
//!
//! A face split along a section that was lost can still close up: its shell
//! is closed and manifold, its counts add up, and the strict checks pass,
//! while one of its edges was borrowed from a face that is missing. A drill
//! whose end cap reaches 0.018 into a bar's wall left the bar's wall bounded
//! by the drill's own rim, without the lens of the end cap between them, and
//! the cut came out 0.09 too large.
//!
//! Only lines, circles and ellipses are read: a boolean carries them over
//! exactly, so one that leaves the surface of a face it bounds was never its
//! boundary. A fitted section may stand off its faces by its fit. Bodies read
//! from a file may have such edges themselves, off by more than they state;
//! a result's edge may leave a face where an operand's own edge runs through
//! the same points, as far off a surface of the same kind.

use std::cell::OnceCell;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::mem::discriminant;

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// How many points of an edge are read.
const SAMPLES: u32 = 8;

/// The operands of a boolean, and the edges of theirs that leave a face they
/// bound: read once, and only when a result has such an edge.
pub(super) struct OperandEdges<'a> {
    operands: &'a [SolidId],
    limit: f64,
    stray: OnceCell<(Vec<Stray>, Bvh)>,
}

/// An edge off the surface of a face it bounds, at some of its points.
struct Stray {
    curve: EdgeCurve,
    /// Where the curve itself starts and ends: a vertex may stand off it.
    ends: [Point3; 2],
    /// The stretch of its curve that the edge covers, from the lower
    /// parameter to the higher.
    trim: (f64, f64),
    surface: FaceSurface,
    /// The points read, and what the edge and its ends state.
    points: Vec<Point3>,
    stated: f64,
}

impl<'a> OperandEdges<'a> {
    pub(super) const fn new(operands: &'a [SolidId], tol: Tolerance) -> Self {
        Self {
            operands,
            limit: 10.0 * tol.linear,
            stray: OnceCell::new(),
        }
    }

    /// Whether every line, circle and ellipse in the boundary of `result`
    /// keeps to the surfaces of the faces it bounds, within ten linear
    /// tolerances past what the edge and its vertices state, or leaves them
    /// where an operand's edge does. A result that cannot be read counts as
    /// keeping to them.
    pub(super) fn admit(&self, topo: &Topology, result: SolidId) -> bool {
        let Ok(strays) = strays(topo, result, self.limit, true) else {
            return true;
        };
        if strays.is_empty() {
            return true;
        }
        let (own, tree) = self.stray.get_or_init(|| self.read(topo));
        let mut near = Vec::new();
        strays.iter().all(|stray| {
            stray.points.iter().all(|&point| {
                let reach = self.limit + stray.stated + rounding(point);
                let around = Aabb3::from_points([point]).expanded(reach);
                tree.query_overlap_into(&around, &mut near);
                let taken = near
                    .iter()
                    .any(|&i| own[i].runs_through(point, &stray.surface, reach));
                if !taken {
                    log::debug!("a boolean result bounds a face by an edge off it");
                }
                taken
            })
        })
    }

    /// The operands' own edges that leave their faces, whatever they state: a
    /// result need not carry the tolerance over.
    fn read(&self, topo: &Topology) -> (Vec<Stray>, Bvh) {
        let own: Vec<Stray> = self
            .operands
            .iter()
            .filter_map(|&operand| strays(topo, operand, self.limit, false).ok())
            .flatten()
            .collect();
        let boxes: Vec<(usize, Aabb3)> = own.iter().map(Stray::bounds).enumerate().collect();
        let tree = Bvh::build(&boxes);
        (own, tree)
    }
}

impl Stray {
    /// Whether the edge comes within `reach` of a point off `surface`, and its
    /// own surface, of the same kind, lies as far from there.
    fn runs_through(&self, point: Point3, surface: &FaceSurface, reach: f64) -> bool {
        #[cfg(test)]
        tests::COMPARED.with(|n| n.set(n.get() + 1));
        let [off, own] = [surface, &self.surface].map(|s| distance_to_surface(s, point));
        discriminant(surface) == discriminant(&self.surface)
            && off
                .zip(own)
                .is_some_and(|(off, own)| (off - own).abs() <= reach)
            && self.comes_within(reach, point)
    }

    /// Whether the edge, over its own stretch, comes within `reach` of
    /// `point`, as far as its own numbers tell.
    fn comes_within(&self, reach: f64, point: Point3) -> bool {
        let to_end = self.ends.map(|end| (point - end).length());
        let (centre, axes, sizes) = match &self.curve {
            EdgeCurve::Circle(c) => (
                c.center(),
                [c.u_axis(), c.v_axis()],
                [c.radius(), c.radius()],
            ),
            EdgeCurve::Ellipse(c) => (
                c.center(),
                [c.u_axis(), c.v_axis()],
                [c.semi_major(), c.semi_minor()],
            ),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => {
                // From the nearer end: a line is as well known there as that
                // end is, and less so the farther from it.
                let near = usize::from(to_end[1] < to_end[0]);
                let (from, to) = (self.ends[near], self.ends[1 - near]);
                let (run, out) = (to - from, point - from);
                let reach_along = reach + unsettled(farthest(from) + to_end[near]);
                return to_end[near] <= reach
                    || out.dot(run) > 0.0 && out.cross(run).length() <= reach_along * run.length();
            }
        };
        let reach = reach + self.unsettled();
        if to_end.iter().any(|&away| away <= reach) {
            return true;
        }
        let from = point - centre;
        let [x, y] = shares(axes, from);
        let [a, b] = sizes;
        // Where the whole curve has its lows.
        let lows = if a.to_bits() == b.to_bits() {
            let out = x.hypot(y);
            [(out > 0.0).then(|| [x / out, y / out]), None]
        } else {
            lows([a, b], [x, y])
        };
        let (low, high) = self.trim;
        lows.into_iter().flatten().any(|[c, s]| {
            let turn = (s.atan2(c) - low.midpoint(high)).rem_euclid(TAU);
            let off = from - axes[0] * (a * c) - axes[1] * (b * s);
            2.0 * turn.min(TAU - turn) <= high - low && off.length() <= reach
        })
    }

    /// What an arc's own numbers leave open: its centre, its size and where
    /// it ends.
    fn unsettled(&self) -> f64 {
        let (centre, size) = match &self.curve {
            EdgeCurve::Circle(c) => (c.center(), c.radius()),
            EdgeCurve::Ellipse(c) => (c.center(), c.semi_major().max(c.semi_minor())),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return 0.0,
        };
        let turned = self.trim.0.abs().max(self.trim.1.abs());
        unsettled(size.mul_add(1.0 + turned, farthest(centre)))
    }

    fn at(&self, parameter: f64) -> Point3 {
        point_at(&self.curve, parameter, self.ends)
    }

    /// A box round the edge, for what its numbers leave open too: round points
    /// of it, wider by what an arc can bow between two of them.
    fn bounds(&self) -> Aabb3 {
        let radius = match &self.curve {
            EdgeCurve::Circle(c) => c.radius(),
            EdgeCurve::Ellipse(c) => c.semi_major().max(c.semi_minor()),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => {
                let [start, end] = self.ends;
                let size = farthest(start).max(farthest(end)) + (end - start).length();
                return Aabb3::from_points(self.ends).expanded(unsettled(size));
            }
        };
        let (low, high) = self.trim;
        let step = (high - low) / f64::from(SAMPLES);
        Aabb3::from_points((0..=SAMPLES).map(|i| self.at(step.mul_add(f64::from(i), low))))
            .expanded(radius * step * step / 8.0 + self.unsettled())
    }
}

/// How much of either axis leads to the foot of `from` in their plane. Stored
/// axes are square to one another and of length one to rounding alone, which on
/// a large circle is a length of its own.
fn shares([u, v]: [Vec3; 2], from: Vec3) -> [f64; 2] {
    let (x, y) = (from.dot(u), from.dot(v));
    let (long, wide, lean) = (u.length_squared(), v.length_squared(), u.dot(v));
    let square = long * wide - lean * lean;
    [
        (x * wide - y * lean) / square,
        (y * long - x * lean) / square,
    ]
}

/// Where the distance from a point `(x, y)` to an ellipse about the origin,
/// `a` along x and `b` along y, has its lows, as the cosine and sine of its
/// parameter: one in the point's own quadrant and, for a point within the
/// ellipse's evolute, one across the long axis. Round any stretch without one
/// of them it is least at an end.
fn lows([a, b]: [f64; 2], [x, y]: [f64; 2]) -> [Option<[f64; 2]>; 2] {
    if a < b {
        return lows([b, a], [y, x]).map(|low| low.map(|[c, s]| [s, c]));
    }
    let (along, across, flat) = (a * x.abs(), b * y.abs(), (a - b) * (a + b));
    // Between `from`, measured from the long axis, and the short one the
    // distance falls and then grows; `side` is -1 across the long axis.
    let low = |mut from: f64, side: f64| {
        let mut to = FRAC_PI_2;
        for _ in 0..60 {
            let middle = from.midpoint(to);
            let (sine, cosine) = middle.sin_cos();
            let slope = along * sine - side * across * cosine - flat * sine * cosine;
            if slope > 0.0 {
                to = middle;
            } else {
                from = middle;
            }
        }
        let (sine, cosine) = to.sin_cos();
        [cosine.copysign(x), sine.copysign(side * y)]
    };
    let (root_along, root_across) = (along.cbrt(), across.cbrt());
    let twice = root_along * root_along + root_across * root_across < flat.cbrt().powi(2);
    [
        Some(low(0.0, 1.0)),
        twice.then(|| low(root_across.atan2(root_along), -1.0)),
    ]
}

/// The point of an edge's curve at `parameter`. A line is read from the nearer
/// of its `ends`: a step from one far off is rounded as that end's own
/// coordinates are, and would miss the other.
fn point_at(curve: &EdgeCurve, parameter: f64, ends: [Point3; 2]) -> Point3 {
    let [start, end] = ends;
    if !matches!(curve, EdgeCurve::Line) {
        curve.evaluate_with_endpoints(parameter, start, end)
    } else if parameter > 0.5 {
        end - (end - start) * (1.0 - parameter)
    } else {
        start + (end - start) * parameter
    }
}

/// The edges of `solid` that leave the surface of a face they bound by more
/// than `limit`, past the tolerances they state where `stated` says so, each
/// with the points where it does.
fn strays(
    topo: &Topology,
    solid: SolidId,
    limit: f64,
    stated: bool,
) -> Result<Vec<Stray>, crate::OperationsError> {
    let mut found = Vec::new();
    for face in solid_faces(topo, solid)? {
        let face = topo.face(face)?;
        if matches!(face.surface(), FaceSurface::Nurbs(_)) {
            continue;
        }
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                found.extend(stray(topo, edge, face.surface(), limit, stated)?);
            }
        }
    }
    Ok(found)
}

/// Where `edge` leaves `surface` by more than it may.
fn stray(
    topo: &Topology,
    edge: &Edge,
    surface: &FaceSurface,
    limit: f64,
    allow_stated: bool,
) -> Result<Option<Stray>, crate::OperationsError> {
    if !matches!(
        edge.curve(),
        EdgeCurve::Line | EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)
    ) {
        return Ok(None);
    }
    let (Ok(trim), start, end) = (
        edge.strict_domain(),
        topo.vertex(edge.start())?,
        topo.vertex(edge.end())?,
    ) else {
        return Ok(None);
    };
    let stated = edge
        .tolerance()
        .unwrap_or(0.0)
        .max(start.tolerance())
        .max(end.tolerance());
    let allowed = limit + if allow_stated { stated } else { 0.0 };
    let at = |t: f64| point_at(edge.curve(), t, [start.point(), end.point()]);
    let points: Vec<Point3> = (0..=SAMPLES)
        .map(|i| at((trim.1 - trim.0).mul_add(f64::from(i) / f64::from(SAMPLES), trim.0)))
        .filter(|&point| {
            distance_to_surface(surface, point).is_some_and(|off| off > allowed + rounding(point))
        })
        .collect();
    Ok((!points.is_empty()).then(|| Stray {
        curve: edge.curve().clone(),
        ends: [at(trim.0), at(trim.1)],
        trim: (trim.0.min(trim.1), trim.0.max(trim.1)),
        surface: surface.clone(),
        points,
        stated,
    }))
}

/// What a point's own coordinates round by, with room for the arithmetic.
fn rounding(point: Point3) -> f64 {
    64.0 * f64::EPSILON * farthest(point)
}

/// A point's largest coordinate.
fn farthest(point: Point3) -> f64 {
    point.x().abs().max(point.y().abs()).max(point.z().abs())
}

/// How far apart two readings of one place on an edge may come out where it is
/// stored in numbers of this size: a few of their last places.
fn unsettled(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// The distance from `point` to the whole surface a face is cut from; `None`
/// for a surface with no closed form, or a point it has none for.
fn distance_to_surface(surface: &FaceSurface, point: Point3) -> Option<f64> {
    let off = match surface {
        FaceSurface::Plane { normal, d } => {
            let from_origin = point - Point3::new(0.0, 0.0, 0.0);
            (normal.dot(from_origin) - d).abs() / normal.length()
        }
        FaceSurface::Cylinder(s) => {
            let axis = s.axis();
            let from = point - s.origin();
            ((from - axis * from.dot(axis)).length() - s.radius()).abs()
        }
        FaceSurface::Cone(s) => {
            let axis = s.axis();
            let from = point - s.apex();
            let along = from.dot(axis);
            let out = (from - axis * along).length();
            // The nearer of the carrier's two nappes.
            let (sine, cosine) = s.half_angle().sin_cos();
            out.mul_add(sine, -(along.abs() * cosine)).abs()
        }
        FaceSurface::Sphere(s) => ((point - s.center()).length() - s.radius()).abs(),
        FaceSurface::Torus(s) => {
            let axis = s.z_axis();
            let from = point - s.center();
            let along = from.dot(axis);
            let out = (from - axis * along).length();
            // The tube's section on this side of the axis, and the one on the
            // other side, which reaches over it where the tube is thicker
            // than the ring.
            let to = |ring: f64| (ring.hypot(along) - s.minor_radius()).abs();
            to(out - s.major_radius()).min(to(out + s.major_radius()))
        }
        FaceSurface::Nurbs(_) => return None,
    };
    off.is_finite().then_some(off)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::cell::Cell;

    use std::f64::consts::PI;

    use remus_math::curves::{Circle3D, Ellipse3D};
    use remus_math::mat::Mat4;
    use remus_math::surfaces::ToroidalSurface;

    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::*;
    use crate::extrude::extrude;
    use crate::primitives::make_cylinder;
    use crate::transform::transform_solid;

    thread_local! {
        /// How many operand edges the test's thread has held a point to.
        pub(super) static COMPARED: Cell<usize> = const { Cell::new(0) };
    }

    /// Unit cylinders 3 apart, each upper cap's plane `by` over its rim.
    fn row_of_cylinders(topo: &mut Topology, count: u32, by: f64) -> Vec<SolidId> {
        (0..count)
            .map(|i| {
                let solid = make_cylinder(topo, 1.0, 2.0).unwrap();
                let place = Mat4::translation(3.0 * f64::from(i), 0.0, 0.0);
                transform_solid(topo, solid, &place).unwrap();
                lift_cap(topo, solid, by);
                solid
            })
            .collect()
    }

    /// Moves the plane of the upper cap `by` over its rim.
    fn lift_cap(topo: &mut Topology, solid: SolidId, by: f64) {
        for face in solid_faces(topo, solid).unwrap() {
            let face = topo.face_mut(face).unwrap();
            if let FaceSurface::Plane { normal, d } = *face.surface()
                && normal.z() > 0.5
            {
                face.set_surface(FaceSurface::Plane { normal, d: d + by });
            }
        }
    }

    /// A prism 2 high over the arcs of a circle or an ellipse between
    /// `cuts`, closed by a chord where they do not go once round, with its
    /// upper cap's plane 1e-5 over its rim.
    fn loose_prism(topo: &mut Topology, curve: &EdgeCurve, cuts: &[f64]) -> SolidId {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let round = (cuts[cuts.len() - 1] - cuts[0] - TAU).abs() < 1e-12;
        let mut corners: Vec<_> = cuts
            .iter()
            .map(|&t| {
                let point = curve.evaluate_with_endpoints(t, origin, origin);
                topo.add_vertex(Vertex::new(point, 1e-7))
            })
            .collect();
        if round {
            let last = corners.len() - 1;
            corners[last] = corners[0];
        }
        let mut uses: Vec<OrientedEdge> = Vec::new();
        for (ends, trim) in corners.windows(2).zip(cuts.windows(2)) {
            let mut edge = Edge::new(ends[0], ends[1], curve.clone());
            edge.set_trim(Some((trim[0], trim[1])));
            uses.push(OrientedEdge::new(topo.add_edge(edge), true));
        }
        if !round {
            let chord = Edge::new(corners[corners.len() - 1], corners[0], EdgeCurve::Line);
            uses.push(OrientedEdge::new(topo.add_edge(chord), true));
        }
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let up = Vec3::new(0.0, 0.0, 1.0);
        let base = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane { normal: up, d: 0.0 },
        ));
        let solid = extrude(topo, base, up, 2.0).unwrap();
        lift_cap(topo, solid, 1e-5);
        solid
    }

    fn unit_circle() -> EdgeCurve {
        let up = Vec3::new(0.0, 0.0, 1.0);
        EdgeCurve::Circle(Circle3D::new(Point3::new(0.0, 0.0, 0.0), up, 1.0).unwrap())
    }

    /// The other half of the same circle is not the edge the result carries.
    #[test]
    fn an_arc_excuses_only_its_own_stretch() {
        let mut topo = Topology::new();
        let circle = unit_circle();
        let near = loose_prism(&mut topo, &circle, &[0.0, PI]);
        let far = loose_prism(&mut topo, &circle, &[PI, TAU]);
        let part = loose_prism(&mut topo, &circle, &[0.5, 2.0]);
        let whole = loose_prism(&mut topo, &circle, &[-1.0, 2.0, TAU - 1.0]);
        let admits = |operand: SolidId, result: SolidId| {
            OperandEdges::new(&[operand], Tolerance::new()).admit(&topo, result)
        };
        assert!(admits(near, near) && admits(far, far) && admits(whole, whole));
        assert!(!admits(far, near) && !admits(near, far) && !admits(part, near));
        assert!(!admits(near, whole));
        // Both halves together hold the whole rim, wherever that is cut; the
        // chords they were cut along are no edges of it.
        assert!(OperandEdges::new(&[near, far], Tolerance::new()).admit(&topo, whole));
    }

    /// An ellipse a thousand times as long as it is wide, cut beside its tip.
    #[test]
    fn a_flat_ellipse_excuses_itself() {
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        for (cut, wide) in [(-0.035, 0.01), (0.0, 0.01), (1.3, 0.01), (-0.035, 1e-3)] {
            let ellipse = EdgeCurve::Ellipse(Ellipse3D::new(origin, up, 10.0, wide).unwrap());
            let mut topo = Topology::new();
            let solid = loose_prism(&mut topo, &ellipse, &[cut, cut + PI, cut + TAU]);
            let half = loose_prism(&mut topo, &ellipse, &[cut, cut + PI]);
            let admits = |operand: SolidId, result: SolidId| {
                OperandEdges::new(&[operand], Tolerance::new()).admit(&topo, result)
            };
            assert!(admits(solid, solid), "{cut} {wide}");
            assert!(!admits(half, solid), "{cut} {wide}");
        }
    }

    /// A vertex may stand off its edge by its tolerance: a result's edge
    /// through the vertex alone is no copy of the operand's.
    #[test]
    fn a_vertex_off_its_edge_excuses_nothing() {
        let mut topo = Topology::new();
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let operand = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
        lift_cap(&mut topo, operand, 1e-5);
        for face in solid_faces(&topo, operand).unwrap() {
            let wire = topo.face(face).unwrap().outer_wire();
            for oriented in topo.wire(wire).unwrap().edges().to_vec() {
                let start = topo.edge(oriented.edge()).unwrap().start();
                let at = topo.vertex(start).unwrap().point();
                let moved = Point3::new(1.0 - 5e-6, 0.0, at.z());
                let vertex = topo.vertex_mut(start).unwrap();
                vertex.set_point(moved);
                vertex.set_tolerance(6e-6).unwrap();
            }
        }
        for (radius, admitted) in [(1.0 - 5e-6, false), (1.0, true)] {
            let circle = EdgeCurve::Circle(Circle3D::new(origin, up, radius).unwrap());
            let sliver = loose_prism(&mut topo, &circle, &[-8e-7, 8e-7]);
            let read = OperandEdges::new(&[operand], Tolerance::new()).admit(&topo, sliver);
            assert_eq!(read, admitted, "{radius}");
        }
    }

    /// Both sides of an ellipse may pass a point, one of them outside the
    /// stretch the edge covers, and its tips turn in far less than the reach.
    #[test]
    fn a_flat_ellipse_is_read_beside_it() {
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        for wide in [1e-3, 1e-6] {
            let ellipse = |aside: f64| {
                let centre = origin + Vec3::new(0.0, aside, 0.0);
                let ahead = Vec3::new(1.0, 0.0, 0.0);
                EdgeCurve::Ellipse(Ellipse3D::new_with_ref(centre, up, 10.0, wide, ahead).unwrap())
            };
            for (aside, admitted) in [(8e-7, true), (-8e-7, true), (3e-6, false)] {
                let mut topo = Topology::new();
                let cuts = [1e-3, PI - 1e-3];
                let operand = loose_prism(&mut topo, &ellipse(0.0), &cuts);
                let result = loose_prism(&mut topo, &ellipse(aside), &cuts);
                let read = OperandEdges::new(&[operand], Tolerance::new()).admit(&topo, result);
                assert_eq!(read, admitted, "{wide} {aside}");
            }
        }
    }

    /// A stray edge along `curve` with nothing but its place.
    fn placed(curve: EdgeCurve, ends: [Point3; 2], trim: (f64, f64)) -> Stray {
        Stray {
            curve,
            ends,
            trim,
            surface: FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
            points: Vec::new(),
            stated: 0.0,
        }
    }

    /// The distance to an arc against the least of 20,001 points of it, from
    /// points beside, within and over circles and ellipses down to a
    /// thousandth as wide as long, for stretches that hold both lows, one or
    /// neither.
    #[test]
    fn an_arc_is_as_far_as_its_nearest_point() {
        const STEPS: u32 = 20_000;
        let (centre, up) = (Point3::new(3.0, -2.0, 1.0), Vec3::new(0.6, 0.0, 0.8));
        for wide in [2.0, 1.999, 1.5, 0.4, 0.002] {
            let round = Ellipse3D::new(centre, up, 2.0, wide).unwrap();
            let (u, v) = (round.u_axis(), round.v_axis());
            let tall = Ellipse3D::with_axes(centre, up, wide, 2.0, u, v).unwrap();
            for curve in [round, tall] {
                for (low, span) in [(0.0, TAU), (0.4, 2.0), (-2.0, 1.0), (4.0, 5.5), (12.0, 0.3)] {
                    let trim = (low, low + span);
                    let ends = [curve.evaluate(trim.0), curve.evaluate(trim.1)];
                    let edge = placed(EdgeCurve::Ellipse(curve.clone()), ends, trim);
                    for i in 0..60_u32 {
                        let turn = 2.4 * f64::from(i);
                        let out = 0.05 * f64::from(i % 50);
                        let point = centre
                            + curve.u_axis() * (out * turn.cos())
                            + curve.v_axis() * (out * wide * turn.sin())
                            + up * (0.1 * f64::from(i % 3));
                        let step = span / f64::from(STEPS);
                        let least = (0..=STEPS)
                            .map(|k| curve.evaluate(step.mul_add(f64::from(k), low)))
                            .map(|on| (point - on).length())
                            .fold(f64::INFINITY, f64::min);
                        let what = format!("{wide} {trim:?} {i}: {least}");
                        assert!(edge.comes_within(least + 1e-12, point), "{what}");
                        assert!(!edge.comes_within(least - 2.0 * step, point), "{what}");
                    }
                }
            }
        }
    }

    /// Seen from its centre a rim is as far everywhere.
    #[test]
    fn a_rim_is_read_from_its_centre() {
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        for trim in [(0.0, TAU), (2.0, 3.0)] {
            let rim = Circle3D::new(origin, up, 1.1011e-6).unwrap();
            let ends = [rim.evaluate(trim.0), rim.evaluate(trim.1)];
            let edge = placed(EdgeCurve::Circle(rim), ends, trim);
            assert!(!edge.comes_within(1.1e-6, origin));
            assert!(edge.comes_within(1.1012e-6, origin));
        }
    }

    /// The same place read twice on an edge of numbers around 1e10 comes out a
    /// few of their last places apart, whichever way the edge runs: a trim
    /// ending an ulp short of the point, an arc's own middle, a line's.
    #[test]
    fn a_far_flung_edge_runs_through_its_own_points() {
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let ahead = Vec3::new(1.0, 0.0, 0.0);
        let arc = |x: f64, y: f64| {
            let centre = Point3::new(x, y, 0.0);
            EdgeCurve::Circle(Circle3D::new_with_ref(centre, up, 1e10, ahead).unwrap())
        };
        let level = |tip: f64| Point3::new(tip, 0.0, 0.0);
        let from = [-17_179_869_184.000_023, 17_179_869_183.999_99].map(level);
        let edges = [
            (
                arc(9_975_966_094.699_97, 692_892_832.548_167_3),
                (3.210_937_500_000_000_4, 3.335_937_5),
                origin,
            ),
            (
                arc(-8_973_665_178.661_53, -4_412_859_986.593_451),
                (0.332_031_25, 0.582_031_25),
                origin,
            ),
            (EdgeCurve::Line, (0.0, 1.0), level(-4e-6)),
        ];
        for (curve, trim, point) in edges {
            let ends = [trim.0, trim.1].map(|t| curve.evaluate_with_endpoints(t, from[0], from[1]));
            for ends in [ends, [ends[1], ends[0]]] {
                let edge = placed(curve.clone(), ends, trim);
                assert!(edge.comes_within(1.1e-6, point), "{curve:?}");
                let aside = |by: f64| point + up * by;
                assert!(edge.comes_within(1.1e-6, aside(1e-6)), "{curve:?}");
                assert!(!edge.comes_within(1.1e-6, aside(1e-3)), "{curve:?}");
                let around = Aabb3::from_points([point]).expanded(1.1e-6);
                assert!(edge.bounds().intersects(around), "{curve:?}");
            }
        }
    }

    /// The axes of a moved circle lean towards each other by a rounding or a
    /// few, which on a large one is a length: its own points are on it, and one
    /// beside it is as far off as it is.
    #[test]
    fn a_large_rim_is_read_on_its_own_axes() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let ahead = Vec3::new(1.0, 0.0, 0.0);
        let middle = std::f64::consts::FRAC_PI_4;
        for lean in [2.0_f64.powi(-48), -(2.0_f64.powi(-48)), 1e-13] {
            let aside = Vec3::new(lean, 1.0, 0.0);
            for turn in [0.0, 0.3, middle, 2.0, 4.0] {
                let (sin, cos) = f64::sin_cos(turn);
                let centre = Point3::new(-1e10 * cos, -1e10 * sin, 0.0);
                let round = Circle3D::with_axes(centre, up, 1e10, ahead, aside).unwrap();
                let trim = (turn - 0.01, turn + 0.01);
                let ends = [round.evaluate(trim.0), round.evaluate(trim.1)];
                let edge = placed(EdgeCurve::Circle(round.clone()), ends, trim);
                let out = (round.evaluate(turn) - centre).normalize().unwrap();
                let out = out * (1.1 * (edge.unsettled() + 1.1e-6));
                for share in [-0.006, 0.0, 0.004] {
                    let on = round.evaluate(turn + share);
                    let what = format!("{lean:e} {turn} {share}");
                    assert!(edge.comes_within(1.1e-6, on), "{what}");
                    assert!(!edge.comes_within(1.1e-6, on - out), "{what}");
                    assert!(!edge.comes_within(1.1e-6, on + out), "{what}");
                }
            }
        }
    }

    /// An ellipse may be stored with its long axis second.
    #[test]
    fn an_ellipse_may_run_longer_along_its_second_axis() {
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let (u, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let trim = (-0.25, 0.25);
        let thin = Ellipse3D::with_axes(origin, up, 1e-6, 0.01, u, v).unwrap();
        let ends = [thin.evaluate(trim.0), thin.evaluate(trim.1)];
        let edge = placed(EdgeCurve::Ellipse(thin), ends, trim);
        for x in [-5e-8, 0.0, 5e-8] {
            let off = 1e-6 - x;
            let point = Point3::new(x, 0.0, 0.0);
            assert!(edge.comes_within(off + 1e-12, point), "{x}");
            assert!(!edge.comes_within(off - 1e-9, point), "{x}");
        }
    }

    /// A straight edge to a corner 2³⁴ off is read at its near end as that
    /// lies, whichever way the edge is stored.
    #[test]
    fn a_long_line_is_read_alike_both_ways() {
        let far = f64::from(1_u32 << 31) * 8.0;
        let wedge = |topo: &mut Topology, tip: f64, turned: bool| {
            let corners = [(tip, 0.0), (far, -1.0), (far, 1.0)]
                .map(|(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)));
            let uses = [0, 1, 2]
                .map(|i| {
                    let (from, to) = (corners[i], corners[(i + 1) % 3]);
                    let (start, end) = if turned { (to, from) } else { (from, to) };
                    let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
                    OrientedEdge::new(edge, !turned)
                })
                .to_vec();
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            // The plane stands 1e-5 under the tip alone.
            let lean = Vec3::new(-1e-5 / far, 0.0, 1.0);
            let surface = FaceSurface::Plane {
                normal: lean,
                d: -1e-5,
            };
            let face = topo.add_face(Face::new(wire, Vec::new(), surface));
            let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
            topo.add_solid(Solid::new(shell, Vec::new()))
        };
        for (own, tip, admitted) in [
            (-1.7e-6, -1.7e-6, true),
            (9e-7, 5e-7, true),
            (9e-7, -4e-7, false),
        ] {
            for ways in 0..4 {
                let mut topo = Topology::new();
                let operand = wedge(&mut topo, own, ways & 1 == 1);
                let result = wedge(&mut topo, tip, ways & 2 == 2);
                let read = OperandEdges::new(&[operand], Tolerance::new()).admit(&topo, result);
                assert_eq!(read, admitted, "{own} {tip} {ways}");
            }
        }
    }

    #[test]
    fn scaling_a_rim_in_many_arcs_is_read_arc_by_arc() {
        let mut topo = Topology::new();
        let cuts: Vec<f64> = (0..=1024).map(|i| TAU * f64::from(i) / 1024.0).collect();
        let solid = loose_prism(&mut topo, &unit_circle(), &cuts);
        COMPARED.with(|n| n.set(0));
        assert!(OperandEdges::new(&[solid], Tolerance::new()).admit(&topo, solid));
        // Its own arc and those beside it, at each point read.
        let compared = COMPARED.with(Cell::get);
        assert!(compared <= 1024 * 4 * (SAMPLES as usize + 1), "{compared}");
    }

    #[test]
    fn an_edge_may_leave_its_face_only_as_an_operand_edge_does() {
        let mut topo = Topology::new();
        let loose = row_of_cylinders(&mut topo, 1, 0.01)[0];
        let looser = row_of_cylinders(&mut topo, 1, 0.02)[0];
        let exact = row_of_cylinders(&mut topo, 1, 0.0)[0];
        let admits = |operand: SolidId, result: SolidId| {
            OperandEdges::new(&[operand], Tolerance::new()).admit(&topo, result)
        };
        assert!(admits(exact, exact) && admits(loose, exact) && admits(loose, loose));
        assert!(!admits(exact, loose));
        // Off by as much elsewhere, or by another distance, is no excuse.
        assert!(!admits(looser, loose) && !admits(loose, looser));
        let aside = row_of_cylinders(&mut topo, 2, 0.01)[1];
        assert!(!OperandEdges::new(&[aside], Tolerance::new()).admit(&topo, loose));
    }

    #[test]
    fn scaling_operand_edges_are_read_once_for_all_results() {
        let mut topo = Topology::new();
        let all = row_of_cylinders(&mut topo, 128, 1e-5);
        COMPARED.with(|n| n.set(0));
        let operands = OperandEdges::new(&all, Tolerance::new());
        assert!(all.iter().all(|&solid| operands.admit(&topo, solid)));
        // Each cylinder's own rim, at each point read of it.
        let compared = COMPARED.with(Cell::get);
        assert!(compared <= 128 * 2 * (SAMPLES as usize + 1), "{compared}");
    }

    /// A tube thicker than its ring crosses the axis: the circle it draws on
    /// the far side is on the surface, with either sense of the radius.
    #[test]
    fn a_spindle_torus_is_read_on_both_its_sheets() {
        let origin = Point3::new(1.0, -2.0, 0.5);
        let torus = ToroidalSurface::new(origin, 0.3, 2.0).unwrap();
        for u in [0.0, 1.1, 4.0] {
            for v in [0.0, 1.0, 2.0, std::f64::consts::PI, 4.5] {
                let point = torus.evaluate(u, v);
                let off = distance_to_surface(&FaceSurface::Torus(torus.clone()), point).unwrap();
                assert!(off < 1e-14, "{u} {v}: {off}");
            }
        }
        let ring = FaceSurface::Torus(ToroidalSurface::new(origin, 3.0, 1.0).unwrap());
        for (x, off) in [(0.0, 2.0), (3.0, 1.0), (3.5, 0.5), (5.0, 1.0)] {
            let point = Point3::new(origin.x() + x, origin.y(), origin.z());
            assert!((distance_to_surface(&ring, point).unwrap() - off).abs() < 1e-14);
        }
    }
}
