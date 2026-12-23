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
use std::mem::discriminant;

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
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
    /// `point`. Of an arc that stays between `1023/1024` of that and the whole
    /// of it away, it may say no.
    fn comes_within(&self, reach: f64, point: Point3) -> bool {
        let [from, to] = self.ends;
        if self.ends.iter().any(|&end| (point - end).length() <= reach) {
            return true;
        }
        let (along, across) = match &self.curve {
            EdgeCurve::Circle(c) => (c.radius(), c.radius()),
            EdgeCurve::Ellipse(c) => (c.semi_major(), c.semi_minor()),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => {
                let run = to - from;
                let share = (point - from).dot(run) / run.length_squared();
                return share > 0.0
                    && share < 1.0
                    && (point - (from + run * share)).length() <= reach;
            }
        };
        // A flat ellipse can pass a point more than once, and turn beside it
        // in less than `reach`: halve the stretch, and leave out each half
        // that is too short to come near enough.
        let mut stretches = vec![self.trim];
        while let Some((low, high)) = stretches.pop() {
            let middle = low.midpoint(high);
            let away = (point - self.at(middle)).length();
            if away <= reach {
                return true;
            }
            let half = 0.5 * (high - low);
            let (sine, cosine) = middle.sin_cos();
            let fastest = (along * (sine.abs() + half).min(1.0))
                .hypot(across * (cosine.abs() + half).min(1.0));
            let covered = fastest * half;
            if away - covered <= reach && covered > reach / 1024.0 && low < middle && middle < high
            {
                stretches.extend([(low, middle), (middle, high)]);
            }
        }
        false
    }

    fn at(&self, parameter: f64) -> Point3 {
        self.curve
            .evaluate_with_endpoints(parameter, self.ends[0], self.ends[1])
    }

    /// A box round the edge: round points of it, wider by what an arc can
    /// bow between two of them.
    fn bounds(&self) -> Aabb3 {
        let radius = match &self.curve {
            EdgeCurve::Circle(c) => c.radius(),
            EdgeCurve::Ellipse(c) => c.semi_major().max(c.semi_minor()),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Aabb3::from_points(self.ends),
        };
        let (low, high) = self.trim;
        let step = (high - low) / f64::from(SAMPLES);
        Aabb3::from_points((0..=SAMPLES).map(|i| self.at(step.mul_add(f64::from(i), low))))
            .expanded(radius * step * step / 8.0)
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
    let at = |t: f64| {
        edge.curve()
            .evaluate_with_endpoints(t, start.point(), end.point())
    };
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
    64.0 * f64::EPSILON * point.x().abs().max(point.y().abs()).max(point.z().abs())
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

    use std::f64::consts::{PI, TAU};

    use remus_math::curves::{Circle3D, Ellipse3D};
    use remus_math::mat::Mat4;
    use remus_math::surfaces::ToroidalSurface;
    use remus_math::vec::Vec3;
    use remus_topology::face::Face;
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
