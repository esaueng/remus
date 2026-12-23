//! The part of a body a section stands for, read from its topology.
//!
//! A section is exact in two layouts. An *upright* one: the edge is a line,
//! every face the round touches is a plane or cylinder along it, and each
//! ends in one plane square to the edge at either end of it. A *turned* one:
//! the edge is a whole circle and every face the round touches is a plane,
//! cylinder, cone, sphere or torus about its axis, between whole circles.

use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec2, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, face_wires};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::OrientedEdge;

use super::outline::{Piece, Trace, cross};
use super::plan::{Leaving, Section, Side};

/// A coordinate whose rounding passes a sixteenth of the tolerance places
/// nothing to it.
pub(super) fn placed_within(point: Point3, linear: f64) -> bool {
    let reach = linear / (16.0 * f64::EPSILON);
    point.0.iter().all(|x| x.abs() <= reach)
}

/// Where the section stands in space.
#[derive(Clone, Copy, Debug)]
pub(super) enum Stand {
    /// The section square to a straight edge, at its start: `up` runs along
    /// the edge, whose `length` the section holds for.
    Upright {
        origin: Point3,
        across: Vec3,
        over: Vec3,
        up: Vec3,
        length: f64,
        caps: [FaceId; 2],
    },
    /// The half plane from an axis: the first coordinate is the distance
    /// from the axis, the second the height along it.
    Turned { origin: Point3, up: Vec3 },
}

impl Stand {
    /// `point` in the section, and its height along an upright one or its
    /// direction from the axis of a turned one.
    pub(super) fn flat(&self, point: Point3) -> Vec2 {
        match *self {
            Self::Upright {
                origin,
                across,
                over,
                ..
            } => {
                let from = point - origin;
                Vec2::new(from.dot(across), from.dot(over))
            }
            Self::Turned { origin, up } => {
                let from = point - origin;
                let height = from.dot(up);
                Vec2::new((from - up * height).length(), height)
            }
        }
    }

    /// The direction `way`, read at `at`, in the section.
    fn turned(&self, way: Vec3, at: Point3) -> Option<Vec2> {
        Some(match *self {
            Self::Upright { across, over, .. } => Vec2::new(way.dot(across), way.dot(over)),
            Self::Turned { up, .. } => Vec2::new(way.dot(self.radial(at)?), way.dot(up)),
        })
    }

    /// The point of space at `at` of an upright section, `height` along it.
    pub(super) fn lifted(&self, at: Vec2, height: f64) -> Option<Point3> {
        let Self::Upright {
            origin,
            across,
            over,
            up,
            ..
        } = *self
        else {
            return None;
        };
        Some(origin + across * at.x() + over * at.y() + up * height)
    }

    /// The unit direction from the axis of a turned section to `at`.
    pub(super) fn radial(&self, at: Point3) -> Option<Vec3> {
        let Self::Turned { origin, up } = *self else {
            return None;
        };
        let from = at - origin;
        (from - up * from.dot(up)).normalize().ok()
    }
}

/// How many boundary uses reading a body for a round has visited.
pub(super) mod work {
    #[cfg(test)]
    std::thread_local! {
        static USES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }

    /// Record a pass over `uses` boundary uses.
    #[inline]
    pub(in crate::fillet::section_round) fn read(uses: usize) {
        #[cfg(test)]
        USES.with(|count| count.set(count.get() + uses));
        #[cfg(not(test))]
        let _ = uses;
    }

    /// The count since it was last taken.
    #[cfg(test)]
    pub(in crate::fillet::section_round) fn taken() -> usize {
        USES.with(std::cell::Cell::take)
    }
}

/// A circle about a turned section's axis where a face ends.
struct Ring {
    at: Vec2,
    /// The circle, or one arc of it.
    edge: EdgeId,
    /// Whether it is one edge.
    whole: bool,
}

/// An arc of a circle about a turned section's axis, as a face's boundary
/// walks it.
struct Arc {
    at: Vec2,
    edge: EdgeId,
    to: VertexId,
    /// How far it turns about the axis, signed.
    turned: f64,
}

pub(super) struct Body<'a> {
    pub(super) topo: &'a Topology,
    pub(super) edges: AdjacencyIndex,
    pub(super) stand: Stand,
    pub(super) linear: f64,
}

/// The unit normal of the stored surface at `at`, and the point of the
/// surface nearest to it.
pub(super) fn normal_at(surface: &FaceSurface, at: Point3) -> Option<(Vec3, Point3)> {
    if let FaceSurface::Plane { normal, d } = surface {
        let length = normal.length();
        let unit = normal.normalize().ok()?;
        let off = (at - Point3::new(0.0, 0.0, 0.0)).dot(unit) - d / length;
        return Some((unit, at - unit * off));
    }
    let (u, v) = surface.project_point(at)?;
    Some((
        surface.normal(u, v).normalize().ok()?,
        surface.evaluate(u, v)?,
    ))
}

impl<'a> Body<'a> {
    /// The body as a section square to `edge` reads it.
    pub(super) fn about(
        topo: &'a Topology,
        solid: SolidId,
        edge: EdgeId,
        linear: f64,
    ) -> Option<Self> {
        let edges = AdjacencyIndex::build(topo, solid).ok()?;
        let [a, b] = *edges.faces_for_edge(edge) else {
            return None;
        };
        let data = topo.edge(edge).ok()?;
        let start = topo.vertex(data.start()).ok()?.point();
        let stand = match data.curve() {
            EdgeCurve::Line => {
                let end = topo.vertex(data.end()).ok()?.point();
                let length = (end - start).length();
                (length > 10.0 * linear).then_some(())?;
                let up = (end - start).normalize().ok()?;
                let cap = |vertex: VertexId| -> Option<FaceId> {
                    let own = |face: FaceId| -> Option<Vec<FaceId>> {
                        let mut near = Vec::new();
                        for id in face_edges(topo, face).ok()? {
                            let other = topo.edge(id).ok()?;
                            if id != edge && (other.start() == vertex || other.end() == vertex) {
                                near.extend(edges.faces_for_edge(id));
                            }
                        }
                        Some(near)
                    };
                    let theirs = own(b)?;
                    let mut shared: Vec<FaceId> = own(a)?
                        .into_iter()
                        .filter(|&face| face != a && face != b && theirs.contains(&face))
                        .collect();
                    shared.dedup();
                    let [cap] = shared[..] else {
                        return None;
                    };
                    let FaceSurface::Plane { normal, .. } = topo.face(cap).ok()?.surface() else {
                        return None;
                    };
                    let lean = normal.normalize().ok()?.cross(up).length();
                    // How square the cap must stand is checked where the
                    // round meets it.
                    (lean <= 1e-6).then_some(cap)
                };
                let caps = [cap(data.start())?, cap(data.end())?];
                let across = [
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                ]
                .into_iter()
                .find(|axis| axis.dot(up).abs() < 0.6)?
                .cross(up)
                .normalize()
                .ok()?;
                Stand::Upright {
                    origin: start,
                    across,
                    over: up.cross(across),
                    up,
                    length,
                    caps,
                }
            }
            EdgeCurve::Circle(circle) => {
                // The axis stands nearest the edge's own centre.
                Stand::Turned {
                    origin: circle.center(),
                    up: circle.normal(),
                }
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        };
        let body = Self {
            topo,
            edges,
            stand,
            linear,
        };
        body.boundary(edge)?;
        Some(body)
    }

    /// The edges that bound `face`, each once.
    pub(super) fn edges_of(&self, face: FaceId) -> Option<Vec<EdgeId>> {
        let edges = face_edges(self.topo, face).ok()?;
        work::read(edges.len());
        Some(edges)
    }

    /// Whether a line through `point` along `way` is the section's own
    /// direction and, for a turned section, its axis.
    fn along(&self, point: Point3, way: Vec3) -> bool {
        let (Stand::Upright { origin, up, .. } | Stand::Turned { origin, up }) = self.stand;
        let Ok(way) = way.normalize() else {
            return false;
        };
        let lean = way.cross(up).length();
        let from = point - origin;
        let off = (from - up * from.dot(up)).length();
        match self.stand {
            // Leaning by this much, the carrier leaves the ruling by less
            // than a tenth of the tolerance over the edge.
            Stand::Upright { length, .. } => lean * length <= 0.1 * self.linear,
            Stand::Turned { .. } => {
                lean * (1.0 + from.length()) <= 0.1 * self.linear && off <= 0.1 * self.linear
            }
        }
    }

    /// The section's trace of `face`, near the point `at` of it.
    fn trace(&self, face: FaceId, at: Point3) -> Option<Trace> {
        let data = self.topo.face(face).ok()?;
        let surface = data.surface();
        let upright = matches!(self.stand, Stand::Upright { .. });
        let (normal, foot) = normal_at(surface, at)?;
        ((foot - at).length() <= self.linear).then_some(())?;
        let out = if data.is_reversed() { -normal } else { normal };
        let line = || {
            let flat = self.stand.turned(out, at)?;
            // Square to the section's plane the normal would name no line.
            ((flat.length() - 1.0).abs() <= 1e-9).then_some(())?;
            Some(Trace::Line {
                point: self.stand.flat(foot),
                out: flat.normalize().ok()?,
            })
        };
        let arc = |centre: Vec2, radius: f64| {
            let flat = self.stand.turned(out, at)?;
            let away = self.stand.flat(foot) - centre;
            Some(Trace::Arc {
                centre,
                radius,
                convex: flat.dot(away) > 0.0,
            })
        };
        match surface {
            FaceSurface::Plane { .. } => {
                let (Stand::Upright { up, .. } | Stand::Turned { up, .. }) = self.stand;
                if upright {
                    let Stand::Upright { length, .. } = self.stand else {
                        return None;
                    };
                    (normal.dot(up).abs() * length <= 0.1 * self.linear).then_some(())?;
                } else {
                    let reach = 1.0 + self.stand.flat(at).x();
                    (normal.cross(up).length() * reach <= 0.1 * self.linear).then_some(())?;
                }
                line()
            }
            FaceSurface::Cylinder(cylinder) => {
                if upright {
                    self.along(cylinder.origin(), cylinder.axis())
                        .then_some(())?;
                    arc(self.stand.flat(cylinder.origin()), cylinder.radius())
                } else {
                    self.along(cylinder.origin(), cylinder.axis())
                        .then_some(())?;
                    line()
                }
            }
            FaceSurface::Cone(cone) if !upright => {
                self.along(cone.apex(), cone.axis()).then_some(())?;
                line()
            }
            FaceSurface::Sphere(sphere) if !upright => {
                let centre = self.stand.flat(sphere.center());
                (centre.x() <= 0.1 * self.linear).then_some(())?;
                arc(Vec2::new(0.0, centre.y()), sphere.radius())
            }
            FaceSurface::Torus(torus) if !upright => {
                self.along(torus.center(), torus.z_axis()).then_some(())?;
                let height = self.stand.flat(torus.center()).y();
                arc(
                    Vec2::new(torus.major_radius(), height),
                    torus.minor_radius(),
                )
            }
            FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => None,
        }
    }

    /// Where the boundary `edge` stands in the section, if it is one: a line
    /// between the caps of an upright section, a whole circle about the axis
    /// of a turned one. Also a point of it in space.
    pub(super) fn boundary(&self, edge: EdgeId) -> Option<(Vec2, Point3)> {
        let data = self.topo.edge(edge).ok()?;
        let start = self.topo.vertex(data.start()).ok()?.point();
        let end = self.topo.vertex(data.end()).ok()?.point();
        if !placed_within(start, self.linear) || !placed_within(end, self.linear) {
            return None;
        }
        let at = self.stand.flat(start);
        match (self.stand, data.curve()) {
            (
                Stand::Upright {
                    origin, up, length, ..
                },
                EdgeCurve::Line,
            ) => {
                let mut heights = [(start - origin).dot(up), (end - origin).dot(up)];
                if heights[0] > heights[1] {
                    heights.swap(0, 1);
                }
                let level =
                    heights[0].abs() <= self.linear && (heights[1] - length).abs() <= self.linear;
                let straight = (self.stand.flat(end) - at).length() <= self.linear;
                (level && straight).then_some((at, start))
            }
            (Stand::Turned { .. }, EdgeCurve::Circle(_)) => {
                let whole = data.is_closed()
                    && data
                        .strict_domain()
                        .is_ok_and(|(a, b)| ((b - a).abs() - std::f64::consts::TAU).abs() <= 1e-9);
                whole.then(|| self.about_axis(edge)).flatten()
            }
            (
                Stand::Upright { .. } | Stand::Turned { .. },
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
            ) => None,
        }
    }

    /// Where a circle about a turned section's axis, or an arc of one, stands
    /// in the section, and the point of space it starts at.
    pub(super) fn about_axis(&self, edge: EdgeId) -> Option<(Vec2, Point3)> {
        let data = self.topo.edge(edge).ok()?;
        let (Stand::Turned { .. }, EdgeCurve::Circle(circle)) = (self.stand, data.curve()) else {
            return None;
        };
        for vertex in [data.start(), data.end()] {
            let point = self.topo.vertex(vertex).ok()?.point();
            placed_within(point, self.linear).then_some(())?;
        }
        let start = self.topo.vertex(data.start()).ok()?.point();
        let at = self.stand.flat(start);
        let on = (at.x() - circle.radius()).abs() <= self.linear;
        (on && self.along(circle.center(), circle.normal())).then_some((at, start))
    }

    /// The rings among the boundary `uses` of a face of a turned section:
    /// each a whole circle about the axis, or arcs of one that follow each
    /// other round it once. An edge used twice is a seam within the face and
    /// bounds nothing.
    fn rings(&self, uses: &[OrientedEdge], times: &DetHashMap<EdgeId, u32>) -> Option<Vec<Ring>> {
        let Stand::Turned { up, .. } = self.stand else {
            return None;
        };
        let mut rings = Vec::new();
        // The arcs, each under the vertex it is walked from.
        let mut arcs: DetHashMap<VertexId, Arc> = DetHashMap::default();
        let mut order = Vec::new();
        for use_ in uses {
            let edge = use_.edge();
            if times.get(&edge) != Some(&1) {
                continue;
            }
            if let Some((at, _)) = self.boundary(edge) {
                rings.push(Ring {
                    at,
                    edge,
                    whole: true,
                });
                continue;
            }
            let Some((at, _)) = self.about_axis(edge) else {
                continue;
            };
            let data = self.topo.edge(edge).ok()?;
            let EdgeCurve::Circle(circle) = data.curve() else {
                continue;
            };
            let (t0, t1) = data.strict_domain().ok()?;
            let ahead = use_.is_forward();
            let (from, to) = if ahead {
                (data.start(), data.end())
            } else {
                (data.end(), data.start())
            };
            let turned = (t1 - t0) * circle.normal().dot(up).signum();
            let arc = Arc {
                at,
                edge,
                to,
                turned: if ahead { turned } else { -turned },
            };
            arcs.insert(from, arc);
            order.push(from);
        }
        for first in order {
            let Some(start) = arcs.remove(&first) else {
                continue;
            };
            let (mut to, mut turned) = (start.to, start.turned);
            while to != first {
                let Some(next) = arcs.remove(&to) else {
                    break;
                };
                if (next.at - start.at).length() > self.linear
                    || next.turned.signum() != start.turned.signum()
                {
                    break;
                }
                turned += next.turned;
                to = next.to;
            }
            // The arcs meet at their vertices, so together they turn a whole
            // number of times, but for what the vertices leave between them.
            if to == first && (turned.abs() - std::f64::consts::TAU).abs() <= 1e-3 {
                rings.push(Ring {
                    at: start.at,
                    edge: start.edge,
                    whole: false,
                });
            }
        }
        Some(rings)
    }

    /// The uses that bound `face`, and how often each edge is used.
    fn uses_of(&self, face: FaceId) -> Option<(Vec<OrientedEdge>, DetHashMap<EdgeId, u32>)> {
        let mut times: DetHashMap<EdgeId, u32> = DetHashMap::default();
        let mut own = Vec::new();
        for wire in face_wires(self.topo, face).ok()? {
            let uses = self.topo.wire(wire).ok()?.edges();
            work::read(uses.len());
            for use_ in uses {
                *times.entry(use_.edge()).or_insert(0) += 1;
                own.push(*use_);
            }
        }
        Some((own, times))
    }

    /// What `face` of a turned section holds of it: from one ring that ends
    /// it to the other or to the axis. Whatever else bounds the face lies
    /// between.
    pub(super) fn across(&self, face: FaceId) -> Option<Piece> {
        let (uses, times) = self.uses_of(face)?;
        // A face about the axis has two ends at most.
        self.rings(&uses, &times)?
            .into_iter()
            .take(2)
            .find_map(|ring| Some(self.side(face, ring.edge)?.piece))
    }

    /// The one use of `edge` in the boundary of `face`, with the uses either
    /// side of it in its wire and how many the wire has.
    fn use_of(
        &self,
        face: FaceId,
        edge: EdgeId,
    ) -> Option<(OrientedEdge, [OrientedEdge; 2], usize)> {
        let mut found = None;
        for wire in face_wires(self.topo, face).ok()? {
            let uses = self.topo.wire(wire).ok()?.edges();
            work::read(uses.len());
            for (index, use_) in uses.iter().enumerate() {
                if use_.edge() != edge {
                    continue;
                }
                if found.is_some() {
                    return None;
                }
                let count = uses.len();
                let near = [uses[(index + count - 1) % count], uses[(index + 1) % count]];
                found = Some((*use_, near, count));
            }
        }
        found
    }

    /// The side of `face` between two caps, entered over the ruling `over`.
    fn upright_side(&self, leaving: &Leaving, over: EdgeId) -> Option<Side> {
        let Stand::Upright { caps, .. } = self.stand else {
            return None;
        };
        let face = leaving.face;
        let (_, near, count) = self.use_of(face, over)?;
        let rule = self.topo.edge(over).ok()?;
        let mut pieces = Vec::with_capacity(2);
        let mut far = Vec::with_capacity(2);
        for use_ in near {
            let edge = self.topo.edge(use_.edge()).ok()?;
            let own = [edge.start(), edge.end()];
            let from = own
                .into_iter()
                .find(|vertex| [rule.start(), rule.end()].contains(vertex))?;
            let to = if own[0] == from { own[1] } else { own[0] };
            let cap = caps
                .into_iter()
                .find(|cap| self.edges.faces_for_edge(use_.edge()).contains(cap))?;
            (far.is_empty() || far.iter().all(|&(_, _, other)| other != cap)).then_some(())?;
            pieces.push(self.cap_piece(leaving, use_.edge(), from, to)?);
            far.push((to, use_.edge(), cap));
        }
        let strip = count == 4 && self.topo.face(face).ok()?.inner_wires().is_empty();
        let to = if strip {
            self.edges_of(face)?.into_iter().find(|&id| {
                id != over
                    && far.iter().all(|&(_, edge, _)| edge != id)
                    && self.boundary(id).is_some()
                    && self.topo.edge(id).is_ok_and(|edge| {
                        far.iter()
                            .all(|&(to, _, _)| edge.start() == to || edge.end() == to)
                    })
            })
        } else {
            None
        };
        let curved = matches!(leaving.trace, Trace::Arc { .. });
        if to.is_none() && curved {
            return None;
        }
        let piece = if pieces[0].length() <= pieces[1].length() {
            pieces[0]
        } else {
            pieces[1]
        };
        if to.is_some() && (pieces[0].length() - pieces[1].length()).abs() > self.linear {
            return None;
        }
        Some(Side {
            face,
            trace: leaving.trace,
            from: over,
            to,
            piece,
        })
    }

    /// The boundary `edge` of a cap as a piece of the section, walked from
    /// its vertex `from`.
    fn cap_piece(
        &self,
        leaving: &Leaving,
        edge: EdgeId,
        from: VertexId,
        to: VertexId,
    ) -> Option<Piece> {
        let data = self.topo.edge(edge).ok()?;
        let a = self.stand.flat(self.topo.vertex(from).ok()?.point());
        let b = self.stand.flat(self.topo.vertex(to).ok()?.point());
        ((a - leaving.at).length() <= self.linear).then_some(())?;
        let piece = match (leaving.trace, data.curve()) {
            (Trace::Line { point, out }, EdgeCurve::Line) => {
                ((b - point).dot(out).abs() <= self.linear).then_some(())?;
                Piece::Segment {
                    from: leaving.at,
                    to: b,
                }
            }
            (Trace::Arc { centre, radius, .. }, EdgeCurve::Circle(circle)) => {
                let on = (self.stand.flat(circle.center()) - centre).length() <= self.linear
                    && (circle.radius() - radius).abs() <= self.linear;
                on.then_some(())?;
                let (t0, t1) = data.strict_domain().ok()?;
                let start = leaving.at - centre;
                let ccw = cross(start, leaving.way) > 0.0;
                Piece::Arc {
                    centre,
                    radius,
                    start: start.y().atan2(start.x()),
                    sweep: if ccw { 1.0 } else { -1.0 } * (t1 - t0).abs(),
                }
            }
            (
                Trace::Line { .. } | Trace::Arc { .. },
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
            ) => return None,
        };
        ((piece.to() - b).length() <= 2.0 * self.linear && piece.length() > self.linear)
            .then_some(())?;
        (piece.leaves()?.dot(leaving.way) > 0.5).then_some(piece)
    }

    /// The side of `face` between two rings, or to the axis.
    fn turned_side(&self, leaving: &Leaving, over: EdgeId) -> Option<Side> {
        let face = leaving.face;
        self.use_of(face, over)?;
        // As far as the axis, or round a tube once.
        let whole = match leaving.trace {
            Trace::Line { .. } => {
                let run = if leaving.way.x() < -1e-9 {
                    leaving.at.x() / -leaving.way.x()
                } else {
                    f64::MAX
                };
                Piece::Segment {
                    from: leaving.at,
                    to: leaving.at + leaving.way * run.min(1e9),
                }
            }
            Trace::Arc { centre, radius, .. } => {
                let start = leaving.at - centre;
                let angle = start.y().atan2(start.x());
                let ccw = cross(start, leaving.way) > 0.0;
                // A sphere is walked to its pole.
                let sweep = if centre.x() == 0.0 {
                    if ccw {
                        std::f64::consts::FRAC_PI_2 - angle
                    } else {
                        -std::f64::consts::FRAC_PI_2 - angle
                    }
                } else if ccw {
                    std::f64::consts::TAU
                } else {
                    -std::f64::consts::TAU
                };
                Piece::Arc {
                    centre,
                    radius,
                    start: angle,
                    sweep,
                }
            }
        };
        // The boundary is read once, however many holes the face has.
        let (uses, times) = self.uses_of(face)?;
        let rings = self.rings(&uses, &times)?;
        let mut nearest: Option<(f64, EdgeId)> = None;
        for ring in &rings {
            let walked = whole.walk(ring.at);
            if ring.edge != over
                && walked > self.linear
                && nearest.is_none_or(|(near, _)| walked < near)
            {
                nearest = Some((walked, ring.edge));
            }
        }
        // Nothing else bounds a side that is taken whole, but a seam.
        let plain = rings.len() == 2
            && rings.iter().all(|ring| ring.whole)
            && uses.iter().all(|use_| {
                let edge = use_.edge();
                let seam = times.get(&edge) != Some(&1);
                seam != rings.iter().any(|ring| ring.edge == edge)
                    && !(seam && self.about_axis(edge).is_some())
            });
        let piece = nearest.map_or(whole, |(walked, _)| whole.first(walked));
        if let Some((_, far)) = nearest {
            // The face comes back from its other end toward this one.
            let back = self.leaving(face, far)?.way;
            (back.dot(piece.arrives()?) < 0.0).then_some(())?;
        } else {
            // Only the axis can end it then: a tube has no end there.
            let reaches_axis = match leaving.trace {
                Trace::Line { .. } => leaving.way.x() < -1e-9,
                Trace::Arc { centre, .. } => centre.x() == 0.0,
            };
            reaches_axis.then_some(())?;
        }
        Some(Side {
            face,
            trace: leaving.trace,
            from: over,
            // A side that holds more than its two circles and its seam can
            // be shortened but not taken whole.
            to: nearest.filter(|_| plain).map(|(_, edge)| edge),
            piece,
        })
    }

    pub(super) fn vertex_flat(&self, vertex: VertexId) -> Option<Vec2> {
        Some(self.stand.flat(self.topo.vertex(vertex).ok()?.point()))
    }
}

impl Section for Body<'_> {
    fn beside(&self, edge: EdgeId) -> Option<[FaceId; 2]> {
        let [a, b] = *self.edges.faces_for_edge(edge) else {
            return None;
        };
        (a != b).then_some([a, b])
    }

    fn leaving(&self, face: FaceId, over: EdgeId) -> Option<Leaving> {
        // An arc of a circle about the axis is left as the circle is.
        let (at, point) = self.boundary(over).or_else(|| self.about_axis(over))?;
        let (use_, _, _) = self.use_of(face, over)?;
        let data = self.topo.edge(over).ok()?;
        let start = self.topo.vertex(data.start()).ok()?.point();
        let end = self.topo.vertex(data.end()).ok()?.point();
        let (t0, t1) = data.strict_domain().ok()?;
        let along = data.curve().tangent_with_endpoints(t0, start, end);
        // The edge runs down its parameter where its trim descends.
        let onward = use_.is_forward() == (t1 > t0);
        let along = if onward { along } else { -along };
        let (normal, _) = normal_at(self.topo.face(face).ok()?.surface(), point)?;
        // A stored wire keeps its face on its left about the stored normal.
        let way = self
            .stand
            .turned(normal.cross(along).normalize().ok()?, point)?
            .normalize()
            .ok()?;
        Some(Leaving {
            face,
            trace: self.trace(face, point)?,
            at,
            way,
        })
    }

    fn side(&self, face: FaceId, over: EdgeId) -> Option<Side> {
        let leaving = self.leaving(face, over)?;
        match self.stand {
            Stand::Upright { .. } => self.upright_side(&leaving, over),
            Stand::Turned { .. } => self.turned_side(&leaving, over),
        }
    }
}
