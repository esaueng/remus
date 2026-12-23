//! One flat cap of the body, its boundary, and the walls standing on it.

use std::f64::consts::TAU;

use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::frame::Frame3;
use remus_math::vec::{Point3, Vec2, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, face_wires, solid_edges};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::corner::{Corner, Meeting, Trace, runs_on};

/// Two directions are parallel, or square, within this sine, or within what
/// leans a tenth of the linear tolerance over one radius where that is less.
const SQUARE: f64 = 1e-9;

/// The shape of a cap edge in the plan, run with the cap on its left.
#[derive(Clone, Copy, Debug)]
pub(super) enum Shape {
    Straight {
        along: Vec2,
        length: f64,
    },
    /// An arc of `radius` about `centre`, `sweep` long from `from`; positive
    /// sweeps run counter-clockwise and have their centre on the cap's side.
    Round {
        centre: Vec2,
        radius: f64,
        from: f64,
        sweep: f64,
    },
    /// Any other curve, known by the box it lies in only.
    Other,
}

impl Shape {
    /// How much an arc's radius grows a unit of inset.
    pub(super) fn growth(self) -> f64 {
        match self {
            Self::Round { sweep, .. } => -sweep.signum(),
            Self::Straight { .. } | Self::Other => 0.0,
        }
    }

    /// The length of the edge in its own parameter: metres, or radians.
    pub(super) fn length(self) -> f64 {
        match self {
            Self::Straight { length, .. } => length,
            Self::Round { sweep, .. } => sweep.abs(),
            Self::Other => 0.0,
        }
    }

    /// Model length a unit of parameter covers at inset `w`.
    pub(super) fn speed(self, w: f64) -> f64 {
        match self {
            Self::Round { radius, .. } => self.growth().mul_add(w, radius),
            Self::Straight { .. } | Self::Other => 1.0,
        }
    }
}

/// An edge of the cap.
#[derive(Clone, Debug)]
pub(super) struct Side {
    pub(super) edge: EdgeId,
    /// Whether the edge runs the way the cap's boundary does about the cap's
    /// outward normal.
    pub(super) with: bool,
    pub(super) wall: FaceId,
    /// First and last vertex, as the boundary runs.
    pub(super) ends: [VertexId; 2],
    /// The first vertex in the plan.
    pub(super) start: Vec2,
    pub(super) shape: Shape,
    pub(super) named: bool,
    /// The sides before and after it on its wire.
    pub(super) beside: [usize; 2],
    /// The corners at its ends that a round reaches.
    pub(super) corners: [Option<Corner>; 2],
}

impl Side {
    /// The edge at its first (`0`) or last (`1`) vertex.
    fn trace(&self, end: usize) -> Option<Trace> {
        Some(match self.shape {
            Shape::Straight { along, .. } => Trace {
                inward: left(along),
                curvature: 0.0,
            },
            Shape::Round {
                radius,
                from,
                sweep,
                ..
            } => {
                let at = if end == 0 { from } else { from + sweep };
                let (sin, cos) = at.sin_cos();
                Trace {
                    inward: Vec2::new(cos, sin) * -sweep.signum(),
                    curvature: -sweep.signum() / radius,
                }
            }
            Shape::Other => return None,
        })
    }

    /// Where the edge's own end moves to along it when its corner stands at
    /// `p` from that end's vertex.
    pub(super) fn slides(&self, end: usize, p: Vec2) -> Option<f64> {
        Some(match self.shape {
            Shape::Straight { along, .. } => along.dot(p),
            Shape::Round { sweep, .. } => {
                let trace = self.trace(end)?;
                let to = trace.inward + p * trace.curvature;
                super::corner::cross(trace.inward, to).atan2(trace.inward.dot(to)) * sweep.signum()
            }
            Shape::Other => return None,
        })
    }

    /// The point at parameter `t` of the edge moved `w` into the cap.
    pub(super) fn point(&self, t: f64, w: f64) -> Vec2 {
        match self.shape {
            Shape::Straight { along, .. } => self.start + along * t + left(along) * w,
            Shape::Round {
                centre,
                from,
                sweep,
                ..
            } => {
                let (sin, cos) = t.mul_add(sweep.signum(), from).sin_cos();
                centre + Vec2::new(cos, sin) * self.shape.speed(w)
            }
            Shape::Other => self.start,
        }
    }
}

pub(super) fn left(v: Vec2) -> Vec2 {
    Vec2::new(-v.y(), v.x())
}

/// The cap named edges lie on.
pub(super) struct Cap {
    pub(super) face: FaceId,
    /// A corner of the cap, where the plan's origin is.
    pub(super) origin: Point3,
    pub(super) across: Vec3,
    pub(super) over: Vec3,
    /// From the cap along the walls of the named edges.
    pub(super) rise: Vec3,
    /// Whether the named edges are convex: the walls run into the material's
    /// side of the cap.
    pub(super) convex: bool,
    pub(super) sides: Vec<Side>,
    /// The upright edge at each rounded corner between two walls, by vertex.
    pub(super) uprights: DetHashMap<VertexId, EdgeId>,
    square: f64,
    /// The largest coordinate the part may stand at.
    farthest: f64,
}

impl Cap {
    pub(super) fn lifted(&self, at: Vec2, height: f64) -> Point3 {
        self.origin + self.across * at.x() + self.over * at.y() + self.rise * height
    }

    /// Read `face` as the cap of the edges in `named` that lie on it. `None`
    /// unless the walls along them stand square on it, and each end of a run
    /// is a corner between two such walls.
    pub(super) fn read(
        topo: &Topology,
        solid: SolidId,
        face: FaceId,
        named: &DetHashSet<EdgeId>,
        radius: f64,
        linear: f64,
    ) -> Option<Self> {
        let up = topo
            .face(face)
            .ok()?
            .effective_plane_normal()?
            .normalize()
            .ok()?;
        let beside = edge_to_face_map(topo, solid).ok()?;
        let across_from = |edge: EdgeId| -> Option<FaceId> {
            match *beside.get(&edge.index())?.as_slice() {
                [a, b] if a == face && b != face => Some(b),
                [a, b] if b == face && a != face => Some(a),
                _ => None,
            }
        };
        let wires = face_wires(topo, face).ok()?;
        let first = topo.wire(*wires.first()?).ok()?.edges().first()?.edge();
        let origin = topo.vertex(topo.edge(first).ok()?.start()).ok()?.point();
        let frame = Frame3::from_normal(origin, up).ok()?;
        let mut cap = Self {
            face,
            origin,
            across: frame.x,
            over: frame.y,
            rise: -up,
            convex: true,
            sides: Vec::new(),
            uprights: DetHashMap::default(),
            square: SQUARE.min(0.1 * linear / radius),
            farthest: linear / (16.0 * f64::EPSILON),
        };
        let reversed = topo.face(face).ok()?.is_reversed();
        for wire in wires {
            let mut uses = topo.wire(wire).ok()?.edges().to_vec();
            if reversed {
                // Stored about the surface's normal; read about the face's.
                uses.reverse();
            }
            let base = cap.sides.len();
            let count = uses.len();
            for (index, used) in uses.into_iter().enumerate() {
                let side = cap.side(topo, up, used.edge(), used.is_forward() != reversed)?;
                cap.sides.push(Side {
                    wall: across_from(used.edge())?,
                    named: named.contains(&used.edge()),
                    beside: [
                        base + (index + count - 1) % count,
                        base + (index + 1) % count,
                    ],
                    ..side
                });
            }
        }
        cap.stand(topo, up, linear)?;
        cap.meet(topo, solid, named, radius, linear)?;
        Some(cap)
    }

    fn plan(&self, at: Point3) -> Vec2 {
        let from = at - self.origin;
        Vec2::new(self.across.dot(from), self.over.dot(from))
    }

    fn side(&self, topo: &Topology, up: Vec3, id: EdgeId, with: bool) -> Option<Side> {
        let edge = topo.edge(id).ok()?;
        let ends = if with {
            [edge.start(), edge.end()]
        } else {
            [edge.end(), edge.start()]
        };
        let at = |vertex: VertexId| {
            let at = topo.vertex(vertex).ok()?.point();
            // Out where a coordinate's own rounding is a part of the
            // tolerance, nothing below can be held to it.
            let far = at.x().abs().max(at.y().abs()).max(at.z().abs());
            (far <= self.farthest).then(|| self.plan(at))
        };
        let (start, end) = (at(ends[0])?, at(ends[1])?);
        let shape = match edge.curve() {
            EdgeCurve::Line => {
                let span = end - start;
                let length = span.length();
                (length > 0.0).then_some(())?;
                Shape::Straight {
                    along: span * (1.0 / length),
                    length,
                }
            }
            EdgeCurve::Circle(circle) if circle.normal().cross(up).length() <= self.square => {
                let (t0, t1) = edge.strict_domain().ok()?;
                let turning = (t1 - t0) * circle.normal().dot(up).signum();
                let sweep = if with { turning } else { -turning };
                let centre = self.plan(circle.center());
                let from = start - centre;
                (sweep != 0.0 && sweep.abs() <= TAU + 1e-9).then_some(())?;
                Shape::Round {
                    centre,
                    radius: circle.radius(),
                    from: from.y().atan2(from.x()),
                    sweep,
                }
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => Shape::Other,
        };
        Some(Side {
            edge: id,
            with,
            wall: self.face,
            ends,
            start,
            shape,
            named: false,
            beside: [0; 2],
            corners: [None; 2],
        })
    }

    /// Which way the walls of the named edges run from the cap: one way for
    /// all of them.
    fn stand(&mut self, topo: &Topology, up: Vec3, linear: f64) -> Option<()> {
        let mut convex = None;
        for side in self.sides.iter().filter(|side| side.named) {
            let facing = self.wall_facing(topo, side, up, linear)?;
            // The wall of a convex edge faces away from the cap.
            let here = facing < 0.0;
            (convex.is_none_or(|other| other == here)).then_some(())?;
            convex = Some(here);
        }
        self.convex = convex?;
        self.rise = if self.convex { -up } else { up };
        Some(())
    }

    /// Whether the wall of `side` stands square on the cap.
    pub(super) fn upright(&self, topo: &Topology, side: &Side, linear: f64) -> bool {
        self.wall_facing(topo, side, self.rise, linear).is_some()
    }

    /// `1` where the wall of `side` stands square on the cap and faces into
    /// it, `−1` where it faces away, along the whole edge.
    fn wall_facing(&self, topo: &Topology, side: &Side, up: Vec3, linear: f64) -> Option<f64> {
        let wall = topo.face(side.wall).ok()?;
        match (side.shape, wall.surface()) {
            (Shape::Straight { along, .. }, FaceSurface::Plane { .. }) => {
                let normal = wall.effective_plane_normal()?.normalize().ok()?;
                (normal.dot(up).abs() <= self.square).then_some(())?;
                let normal = Vec2::new(self.across.dot(normal), self.over.dot(normal));
                let facing = left(along).dot(normal);
                (facing.abs() >= 1.0 - 1e-9).then_some(facing.signum())
            }
            (
                Shape::Round {
                    centre,
                    radius,
                    sweep,
                    ..
                },
                FaceSurface::Cylinder(cylinder),
            ) => {
                (cylinder.axis().cross(up).length() <= self.square).then_some(())?;
                let off = (self.plan(cylinder.origin()) - centre).length();
                let grown = (cylinder.radius() - radius).abs();
                (off.max(grown) <= 0.1 * linear).then_some(())?;
                let outward = if wall.is_reversed() { -1.0 } else { 1.0 };
                Some(-sweep.signum() * outward)
            }
            (Shape::Straight { .. } | Shape::Round { .. } | Shape::Other, _) => None,
        }
    }

    /// Settle every corner a round reaches.
    fn meet(
        &mut self,
        topo: &Topology,
        solid: SolidId,
        named: &DetHashSet<EdgeId>,
        radius: f64,
        linear: f64,
    ) -> Option<()> {
        let mut at_vertex: DetHashMap<VertexId, Vec<EdgeId>> = DetHashMap::default();
        for id in solid_edges(topo, solid).ok()? {
            let edge = topo.edge(id).ok()?;
            at_vertex.entry(edge.start()).or_default().push(id);
            if edge.end() != edge.start() {
                at_vertex.entry(edge.end()).or_default().push(id);
            }
        }
        let up = if self.convex { -self.rise } else { self.rise };
        for index in 0..self.sides.len() {
            let next = self.sides[index].beside[1];
            let (before, after) = (self.sides[index].clone(), self.sides[next].clone());
            if !before.named && !after.named {
                continue;
            }
            // A rim of one closed edge has no corner here.
            (index != next && before.ends[1] == after.ends[0]).then_some(())?;
            // Every wall at a rounded corner stands on the cap the same way.
            let facing = if self.convex { -1.0 } else { 1.0 };
            for side in [&before, &after] {
                let here = self.wall_facing(topo, side, up, linear)?;
                ((here - facing).abs() < 0.5).then_some(())?;
            }
            let vertex = before.ends[1];
            let traces = [before.trace(1)?, after.trace(0)?];
            let smooth = runs_on(traces, radius, linear);
            let meeting = match (before.named, after.named) {
                (true, true) if smooth => Meeting::Smooth,
                (true, true) => Meeting::Mitre,
                // The chain runs on along an edge that is not named.
                _ if smooth => return None,
                (true, false) => Meeting::CutByNext,
                (false, _) => Meeting::CutByPrevious,
            };
            let others: Vec<EdgeId> = at_vertex
                .get(&vertex)?
                .iter()
                .copied()
                .filter(|edge| *edge != before.edge && *edge != after.edge)
                .collect();
            match others.as_slice() {
                [] => {
                    // One wall split at a vertex along its own rim.
                    (meeting == Meeting::Smooth && before.wall == after.wall).then_some(())?;
                }
                &[upright] => {
                    (!named.contains(&upright)).then_some(())?;
                    let edge = topo.edge(upright).ok()?;
                    matches!(edge.curve(), EdgeCurve::Line).then_some(())?;
                    let far = if edge.start() == vertex {
                        edge.end()
                    } else {
                        edge.start()
                    };
                    let span = topo.vertex(far).ok()?.point() - topo.vertex(vertex).ok()?.point();
                    let height = span.dot(self.rise);
                    let lean = (span - self.rise * height).length();
                    (height > radius + 10.0 * linear && lean <= 1e-9 * height + 0.01 * linear)
                        .then_some(())?;
                    self.uprights.insert(vertex, upright);
                }
                _ => return None,
            }
            let corner = Corner { traces, meeting };
            corner.crosses(radius).then_some(())?;
            self.sides[index].corners[1] = Some(corner);
            self.sides[next].corners[0] = Some(corner);
        }
        // An edge the cap touches twice at one vertex would be read as two
        // corners there.
        let mut seen = DetHashSet::default();
        for side in self.sides.iter().filter(|side| side.corners[1].is_some()) {
            seen.insert(side.ends[1]).then_some(())?;
        }
        Some(())
    }

    /// How far the wall of `side` reaches along its edge, as a span of the
    /// edge's own parameter, all of its height taken together. `None` for a
    /// curved wall that runs all the way round, or whose boundary is not
    /// rulings and level arcs.
    pub(super) fn reach(&self, topo: &Topology, side: &Side) -> Option<(f64, f64)> {
        let mut span = (0.0_f64, side.shape.length());
        match side.shape {
            Shape::Straight { along, .. } => {
                let hull = crate::push_pull::hull_sweep::FaceHull::read(topo, side.wall)?;
                for point in hull.points {
                    let at = along.dot(self.plan(point) - side.start);
                    span = (span.0.min(at), span.1.max(at));
                }
            }
            Shape::Round { sweep, .. } => {
                // Followed round the wall's outer boundary from the edge. The
                // others are holes in it.
                let wire = topo.face(side.wall).ok()?.outer_wire();
                let uses = topo.wire(wire).ok()?.edges();
                let first = uses.iter().position(|used| used.edge() == side.edge)?;
                let mut turned = 0.0;
                let mut run = (0.0_f64, 0.0_f64);
                let mut own = 0.0;
                for used in uses[first..].iter().chain(&uses[..first]) {
                    let edge = topo.edge(used.edge()).ok()?;
                    let turns = match edge.curve() {
                        EdgeCurve::Line => 0.0,
                        EdgeCurve::Circle(circle)
                            if circle.normal().cross(self.rise).length() <= self.square =>
                        {
                            let (t0, t1) = edge.strict_domain().ok()?;
                            let about = -circle.normal().dot(self.rise).signum();
                            let about = if self.convex { about } else { -about };
                            let ahead = if used.is_forward() { 1.0 } else { -1.0 };
                            (t1 - t0) * about * ahead * sweep.signum()
                        }
                        EdgeCurve::Circle(_)
                        | EdgeCurve::Ellipse(_)
                        | EdgeCurve::NurbsCurve(_)
                        | EdgeCurve::Hyperbola(_)
                        | EdgeCurve::Parabola(_) => return None,
                    };
                    if used.edge() == side.edge {
                        own += turns;
                    }
                    turned += turns;
                    run = (run.0.min(turned), run.1.max(turned));
                }
                // An edge the wire uses twice, or a wire that winds.
                ((own.abs() - side.shape.length()).abs() <= 1e-9 && turned.abs() <= 1e-6)
                    .then_some(())?;
                let start = if own < 0.0 { side.shape.length() } else { 0.0 };
                span = (span.0.min(start + run.0), span.1.max(start + run.1));
            }
            Shape::Other => return None,
        }
        Some(span)
    }

    /// The faces the round along a side lies against.
    pub(super) fn carries(&self, index: usize) -> [FaceId; 4] {
        let side = &self.sides[index];
        let [before, after] = side.beside;
        [
            self.face,
            side.wall,
            self.sides[before].wall,
            self.sides[after].wall,
        ]
    }
}
