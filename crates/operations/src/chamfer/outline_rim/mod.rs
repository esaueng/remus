//! Chamfers along a whole smooth outline of a cap whose walls stand square.
//!
//! Where a planar face meets walls that run along its normal, a prism's rim,
//! a hole's, or a boss's foot on a plate, the chamfer's section is the same
//! right triangle all the way round: one contact lies `cap` back from the
//! edge in the cap, on the outline's parallel curve, the other `wall` along
//! the wall, on the outline moved along the normal. The cut is the straight
//! line between the two in every plane square to the edge: a plane along a
//! straight edge, a cone along an arc, a ruled surface along a spline or an
//! ellipse. Only a spline's parallel curve is not exact, and it is fitted
//! within a proven bound ([`fit_planar_offset`]).
//!
//! This is an attempt made once every other chamfer engine has refused, so
//! it changes no chamfer built without it. It declines, and the engines' own
//! refusal stands, unless the outline is one closed smooth boundary of the
//! cap and not a circle (which has engines of its own: what they refuse stays
//! refused), the cut covers the cap once and reaches none of its other
//! boundaries ([`strip`]), every wall runs on past the cut, and no other face
//! of the body comes near what is cut off or filled in.

mod strip;

use std::collections::hash_map::Entry;

use remus_blend::{BlendEngine, BlendFaceOrigins, BlendResult};
use remus_math::compact_sort::CompactSort;
use remus_math::context::{OperationContext, WorkBudgets};
use remus_math::curves::Circle3D;
use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::nurbs::knot_ops::curve_split;
use remus_math::nurbs::planar_offset::{PlanarOffsetOptions, fit_planar_offset};
use remus_math::surfaces::ConicalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec2, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, face_wires, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::distance::exact_trim::{self, Frame};
use crate::push_pull::hull_sweep::{FaceHull, edge_hull};
use strip::{Flat, Obstacle};

/// The most one arc of the cut turns through.
const ARC_TURN: f64 = 2.5;
/// How often a spline is halved to turn little enough for its parallel curve
/// to be fitted in one piece.
const MOST_SPLITS: u32 = 5;

/// The two setbacks: across the cap, and along the wall.
#[derive(Clone, Copy)]
struct Setbacks {
    cap: f64,
    wall: f64,
}

/// The cap's plane, about a point of the outline.
struct Plane {
    frame: Frame,
    /// The cap's outward normal, and two directions in it, right-handed.
    up: Vec3,
    x: Vec3,
    y: Vec3,
}

/// One stretch of the outline, in the direction that keeps the cap on the
/// left, about the plane's origin and in the plane.
enum Run {
    Line {
        from: Vec3,
        to: Vec3,
    },
    /// `centre + radius (u cos t + v sin t)` for `t` rising through `span`.
    Arc {
        centre: Vec3,
        u: Vec3,
        v: Vec3,
        radius: f64,
        span: (f64, f64),
        /// Whether it bends toward the cap's material.
        toward: bool,
    },
    /// The outline and its parallel curve on one parameter.
    Spline {
        outline: NurbsCurve,
        parallel: NurbsCurve,
    },
}

/// One edge of the outline.
struct Side {
    edge: EdgeId,
    /// Whether the edge runs with the cap on its left.
    along: bool,
    wall: FaceId,
    runs: Vec<Run>,
}

/// Everything read from the body and proven before it is rebuilt.
struct Plan {
    cap: FaceId,
    /// Which of the cap's boundaries the outline is.
    wire: WireId,
    plane: Plane,
    sides: Vec<Side>,
    size: Setbacks,
    /// `-1.0` where the walls drop from the cap, `1.0` where they rise.
    rise: f64,
    /// The edge down each wall joint from a vertex of the outline.
    stubs: Vec<(VertexId, EdgeId)>,
}

/// Chamfer the smooth outlines `edges` form by `d1` along the first face of
/// each edge and `d2` along the second, in the order the body's adjacency
/// gives them. Every edge of an outline has to be named.
///
/// `None` when the selection is not made of such outlines or any part of the
/// proof is missing; the caller owns the transaction and every check of the
/// result.
pub fn try_chamfer(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    (d1, d2): (f64, f64),
) -> Option<BlendResult> {
    let least = 10.0 * Tolerance::new().linear;
    (d1.is_finite() && d2.is_finite() && d1.min(d2) > least).then_some(())?;
    let mut left = edges.to_vec();
    let mut done = Vec::new();
    let mut current = solid;
    let mut origins: Option<BlendFaceOrigins> = None;
    // Outline by outline, each proven on the body the last one left: the
    // others' edges and the order of the faces beside them stand.
    while let Some(&first) = left.first() {
        let adjacency = topo.build_adjacency(current).ok()?;
        let &[one, two] = adjacency.faces_for_edge(first) else {
            return None;
        };
        (one != two).then_some(())?;
        let plan = [
            (one, Setbacks { cap: d1, wall: d2 }),
            (two, Setbacks { cap: d2, wall: d1 }),
        ]
        .into_iter()
        .find_map(|(cap, size)| Plan::read(topo, current, &adjacency, &left, cap, size))?;
        let (made, step) = plan.build(topo, current)?;
        current = made;
        origins = Some(match origins {
            None => step,
            Some(before) => before.then(&step)?,
        });
        done.extend(plan.sides.iter().map(|side| side.edge));
        left.retain(|edge| !done.contains(edge));
    }
    Some(BlendResult {
        solid: current,
        succeeded: done,
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: Some(origins?),
        engine: BlendEngine::Walking,
    })
}

impl Plane {
    fn of(topo: &Topology, cap: FaceId, at: Point3) -> Option<Self> {
        let up = topo.face(cap).ok()?.effective_plane_normal()?;
        let up = up.normalize().ok()?;
        let axes = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let flattest = axes
            .into_iter()
            .min_by(|a, b| a.dot(up).abs().total_cmp(&b.dot(up).abs()))?;
        let x = (flattest - up * flattest.dot(up)).normalize().ok()?;
        Some(Self {
            frame: Frame::at(at),
            up,
            x,
            y: up.cross(x),
        })
    }

    /// `at` from the origin.
    fn local(&self, at: Point3) -> Vec3 {
        at - self.frame.origin
    }

    /// `at` from the origin, dropped onto the plane.
    fn dropped(&self, at: Point3) -> Vec3 {
        let at = self.local(at);
        at - self.up * at.dot(self.up)
    }

    fn height(&self, at: Point3) -> f64 {
        self.local(at).dot(self.up)
    }

    fn world(&self, at: Vec3) -> Point3 {
        self.frame.origin + at
    }

    fn flat(&self, at: Vec3) -> Vec2 {
        Vec2::new(at.dot(self.x), at.dot(self.y))
    }

    /// Control points in the plane's own coordinates.
    fn flat_net(&self, piece: &[exact_trim::Homogeneous]) -> Vec<Flat> {
        piece
            .iter()
            .map(|p| {
                let at = Vec3::new(p[0], p[1], p[2]);
                [at.dot(self.x), at.dot(self.y), p[3]]
            })
            .collect()
    }

    /// A curve's Bézier pieces; its points are taken from the origin.
    fn flat_curve(&self, curve: &NurbsCurve) -> Option<Vec<Vec<Flat>>> {
        let segments = curve_to_bezier_segments(curve).ok()?;
        Some(
            segments
                .iter()
                .map(|segment| {
                    let points = segment.control_points().iter().zip(segment.weights());
                    points
                        .map(|(&p, &w)| {
                            let at = self.flat(p - Point3::new(0.0, 0.0, 0.0));
                            [at.x() * w, at.y() * w, w]
                        })
                        .collect()
                })
                .collect(),
        )
    }
}

/// The edge's own curve over exactly its trim, from its start to its end.
fn trimmed(edge: &Edge, curve: &NurbsCurve) -> Option<NurbsCurve> {
    let (from, to) = edge.strict_domain().ok()?;
    let (low, high) = (from.min(to), from.max(to));
    let mut cut = curve.clone();
    let (start, end) = cut.domain();
    if high < end {
        cut = curve_split(&cut, high).ok()?.0;
    }
    if low > start {
        cut = curve_split(&cut, low).ok()?.1;
    }
    Some(if from <= to { cut } else { cut.reversed() })
}

/// Whether the surface runs along `up`: every line along it through a point
/// of the surface lies on it, to well within the tolerance over `length`.
fn runs_along(surface: &FaceSurface, up: Vec3, length: f64) -> bool {
    let leans = |sine: f64| sine.abs() * length <= 0.1 * Tolerance::new().linear;
    match surface {
        FaceSurface::Plane { normal, .. } => normal.normalize().is_ok_and(|n| leans(n.dot(up))),
        FaceSurface::Cylinder(cylinder) => leans(cylinder.axis().cross(up).length()),
        FaceSurface::Nurbs(_) => remus_blend::is_extrusion_along(surface, up),
        FaceSurface::Cone(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => false,
    }
}

impl Plan {
    fn read(
        topo: &Topology,
        solid: SolidId,
        adjacency: &AdjacencyIndex,
        named: &[EdgeId],
        cap: FaceId,
        size: Setbacks,
    ) -> Option<Self> {
        let linear = Tolerance::new().linear;
        let face = topo.face(cap).ok()?;
        matches!(face.surface(), FaceSurface::Plane { .. }).then_some(())?;
        let first = *named.first()?;
        let wire = face_wires(topo, cap).ok()?.into_iter().find(|&wire| {
            topo.wire(wire)
                .is_ok_and(|wire| wire.edges().iter().any(|use_| use_.edge() == first))
        })?;
        let mut uses = topo.wire(wire).ok()?.edges().to_vec();
        let rim: DetHashSet<EdgeId> = uses.iter().map(OrientedEdge::edge).collect();
        (rim.len() == uses.len() && !one_circle(topo, &rim)?).then_some(())?;
        // The setbacks lie on the same side of every edge named.
        let place = |edge: EdgeId| {
            adjacency
                .faces_for_edge(edge)
                .iter()
                .position(|&f| f == cap)
        };
        let at = place(first)?;
        named
            .iter()
            .filter(|edge| rim.contains(edge))
            .all(|&edge| size.cap.to_bits() == size.wall.to_bits() || place(edge) == Some(at))
            .then_some(())?;
        rim.iter().all(|edge| named.contains(edge)).then_some(())?;

        // The way round that keeps the cap on the left of its outward normal.
        if face.is_reversed() {
            uses.reverse();
        }
        let start = topo.edge(uses.first()?.edge()).ok()?.start();
        let plane = Plane::of(topo, cap, topo.vertex(start).ok()?.point())?;
        let mut sides = Vec::with_capacity(uses.len());
        let mut outline = Vec::new();
        for use_ in &uses {
            let &[a, b] = adjacency.faces_for_edge(use_.edge()) else {
                return None;
            };
            let wall = if a == cap { b } else { a };
            (wall != cap).then_some(())?;
            runs_along(topo.face(wall).ok()?.surface(), plane.up, size.wall).then_some(())?;
            let along = use_.is_forward() != face.is_reversed();
            outline.extend(edge_net(topo, &plane, use_.edge(), along)?);
            sides.push(Side {
                edge: use_.edge(),
                along,
                wall,
                runs: Vec::new(),
            });
        }

        let walls: DetHashSet<FaceId> = sides.iter().map(|side| side.wall).collect();
        let (rise, stubs) = stand(topo, adjacency, &plane, &rim, &walls, size.wall)?;
        let mut obstacles = Vec::new();
        for id in face_wires(topo, cap).ok()? {
            if id != wire {
                for use_ in topo.wire(id).ok()?.edges() {
                    boundary(topo, &plane, use_.edge(), &mut obstacles)?;
                }
            }
        }
        for face in solid_faces(topo, solid).ok()? {
            if face != cap && !walls.contains(&face) {
                beside(topo, &plane, face, rise, size.wall, &mut obstacles)?;
            }
        }
        let margin = 2.0 * linear + plane.frame.error;
        let turns = strip::proven(&outline, size.cap, &obstacles, margin, kink(size.cap))?;
        // The cap lies inside its outer boundary and outside every other.
        let outer = topo.face(cap).ok()?.outer_wire() == wire;
        ((turns > 0.0) == outer).then_some(())?;

        for side in &mut sides {
            side.runs = runs(topo, &plane, side.edge, side.along, size.cap)?;
        }
        Some(Self {
            cap,
            wire,
            plane,
            sides,
            size,
            rise,
            stubs,
        })
    }
}

/// Whether the edges are all arcs of one circle.
fn one_circle(topo: &Topology, rim: &DetHashSet<EdgeId>) -> Option<bool> {
    let linear = Tolerance::new().linear;
    let mut first: Option<&Circle3D> = None;
    for &edge in rim {
        let EdgeCurve::Circle(circle) = topo.edge(edge).ok()?.curve() else {
            return Some(false);
        };
        let of = *first.get_or_insert(circle);
        if (circle.center() - of.center()).length() > linear
            || (circle.radius() - of.radius()).abs() > linear
        {
            return Some(false);
        }
    }
    Some(true)
}

/// The turn between two edges that still moves the parallel curve's end by
/// less than a tenth of the tolerance.
fn kink(width: f64) -> f64 {
    (0.1 * Tolerance::new().linear / width).min(1e-6)
}

/// An edge's Bézier pieces in the plane, run through with the cap on the
/// left. `None` when one of them leaves the plane.
fn edge_net(topo: &Topology, plane: &Plane, edge: EdgeId, along: bool) -> Option<Vec<Vec<Flat>>> {
    let pieces = exact_trim::edge_pieces(topo, edge, &plane.frame).ok()??;
    let linear = Tolerance::new().linear;
    let mut net = Vec::with_capacity(pieces.len());
    for piece in &pieces {
        piece
            .iter()
            .all(|p| {
                let at = Vec3::new(p[0], p[1], p[2]) * (1.0 / p[3]);
                at.dot(plane.up).abs() <= linear
            })
            .then_some(())?;
        net.push(plane.flat_net(piece));
    }
    // The pieces run up the edge's parameter.
    let edge = topo.edge(edge).ok()?;
    let rising = match edge.curve() {
        EdgeCurve::Line => true,
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => {
            let (from, to) = edge.strict_domain().ok()?;
            from <= to
        }
    };
    if rising != along {
        net.reverse();
        for piece in &mut net {
            piece.reverse();
        }
    }
    Some(net)
}

/// Which way the walls stand, and the edge down each of their joints, once
/// every wall is known to run on past the cut.
fn stand(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    plane: &Plane,
    rim: &DetHashSet<EdgeId>,
    walls: &DetHashSet<FaceId>,
    depth: f64,
) -> Option<(f64, Vec<(VertexId, EdgeId)>)> {
    let linear = Tolerance::new().linear;
    let mut corners = DetHashSet::default();
    for &edge in rim {
        let edge = topo.edge(edge).ok()?;
        corners.extend([edge.start(), edge.end()]);
    }
    // Nothing but the outline and one edge down the walls meets a corner.
    let mut stubs: DetHashMap<VertexId, EdgeId> = DetHashMap::default();
    let mut met: Vec<EdgeId> = Vec::new();
    for (id, faces) in adjacency.edge_faces_iter() {
        if rim.contains(&id) {
            continue;
        }
        let edge = topo.edge(id).ok()?;
        for vertex in [edge.start(), edge.end()] {
            if corners.contains(&vertex) {
                (matches!(edge.curve(), EdgeCurve::Line)
                    && faces.iter().all(|face| walls.contains(face))
                    && stubs.insert(vertex, id).is_none())
                .then_some(())?;
                met.push(id);
            }
        }
    }
    let mut rise = 0.0_f64;
    for &wall in walls {
        for id in remus_topology::explorer::face_edges(topo, wall).ok()? {
            if rim.contains(&id) || met.contains(&id) {
                continue;
            }
            for at in edge_hull(topo, topo.edge(id).ok()?)? {
                let height = plane.height(at);
                if rise == 0.0 {
                    rise = height.signum();
                }
                (height * rise > depth + 10.0 * linear).then_some(())?;
            }
        }
    }
    (rise != 0.0).then_some(())?;
    let mut down = Vec::with_capacity(stubs.len());
    for (&vertex, &id) in &stubs {
        let edge = topo.edge(id).ok()?;
        let other = if edge.start() == vertex {
            edge.end()
        } else {
            edge.start()
        };
        (!corners.contains(&other)).then_some(())?;
        let fall = topo.vertex(other).ok()?.point() - topo.vertex(vertex).ok()?.point();
        let height = fall.dot(plane.up) * rise;
        (height > depth + 10.0 * linear
            && (fall - plane.up * (rise * height)).length() * depth <= 0.1 * linear * height)
            .then_some(())?;
        down.push((vertex, id));
    }
    down.compact_sort_unstable_by_key(|&(vertex, _)| vertex.index());
    Some((rise, down))
}

/// An edge as an obstacle in the plane.
fn boundary(
    topo: &Topology,
    plane: &Plane,
    edge: EdgeId,
    obstacles: &mut Vec<Obstacle>,
) -> Option<()> {
    match exact_trim::edge_pieces(topo, edge, &plane.frame).ok()? {
        Some(pieces) => obstacles.extend(
            pieces
                .iter()
                .map(|piece| Obstacle::Curve(plane.flat_net(piece))),
        ),
        None => return None,
    }
    Some(())
}

/// What another face of the body puts in the way of the cut, whose material
/// lies between the cap's plane and `depth` from it on the walls' side.
fn beside(
    topo: &Topology,
    plane: &Plane,
    face: FaceId,
    rise: f64,
    depth: f64,
    obstacles: &mut Vec<Obstacle>,
) -> Option<()> {
    let linear = Tolerance::new().linear;
    let hull = FaceHull::read(topo, face)?;
    let (low, high) = hull
        .points
        .iter()
        .map(|&at| plane.height(at) * rise)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), at| {
            (low.min(at), high.max(at))
        });
    if high <= linear || low >= depth + linear {
        return Some(());
    }
    if runs_along(topo.face(face).ok()?.surface(), plane.up, high - low) {
        // Every line along the normal through the face ends on its boundary.
        for edge in remus_topology::explorer::face_edges(topo, face).ok()? {
            boundary(topo, plane, edge, obstacles)?;
        }
    } else {
        obstacles.push(Obstacle::Hull(
            hull.points
                .iter()
                .map(|&at| plane.flat(plane.local(at)))
                .collect(),
        ));
    }
    Some(())
}

/// The stretches one edge is cut along.
fn runs(topo: &Topology, plane: &Plane, id: EdgeId, along: bool, width: f64) -> Option<Vec<Run>> {
    let edge = topo.edge(id).ok()?;
    let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(|v| plane.dropped(v.point())));
    let [Ok(start), Ok(end)] = ends else {
        return None;
    };
    match edge.curve() {
        EdgeCurve::Line => {
            let (from, to) = if along { (start, end) } else { (end, start) };
            Some(vec![Run::Line { from, to }])
        }
        EdgeCurve::Circle(circle) => {
            let (from, to) = edge.strict_domain().ok()?;
            let (mut v, mut from, mut to) = (circle.v_axis(), from, to);
            if !along {
                (from, to) = (to, from);
            }
            if from > to {
                (v, from, to) = (-v, -from, -to);
            }
            let u = circle.u_axis();
            let toward = u.cross(v).dot(plane.up) > 0.0;
            (!toward || circle.radius() > width + 10.0 * Tolerance::new().linear).then_some(())?;
            let count = ((to - from) / ARC_TURN).ceil().max(1.0);
            (count <= 4.0).then_some(())?;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let pieces = count as u32;
            Some(
                (0..pieces)
                    .map(|i| {
                        let at = |i: u32| (to - from).mul_add(f64::from(i) / count, from);
                        Run::Arc {
                            centre: plane.dropped(circle.center()),
                            u,
                            v,
                            radius: circle.radius(),
                            span: (at(i), if i + 1 == pieces { to } else { at(i + 1) }),
                            toward,
                        }
                    })
                    .collect(),
            )
        }
        EdgeCurve::NurbsCurve(curve) => {
            let cut = trimmed(edge, curve)?;
            let cut = if along { cut } else { cut.reversed() };
            let points = cut
                .control_points()
                .iter()
                .map(|&p| Point3::new(0.0, 0.0, 0.0) + plane.dropped(p))
                .collect();
            let local = NurbsCurve::new(
                cut.degree(),
                cut.knots().to_vec(),
                points,
                cut.weights().to_vec(),
            )
            .ok()?;
            let mut out = Vec::new();
            splines(plane, local, width, 0, &mut out)?;
            Some(out)
        }
        EdgeCurve::Ellipse(_) => {
            let mut out = Vec::new();
            for net in edge_net(topo, plane, id, along)? {
                let points = net
                    .iter()
                    .map(|p| {
                        Point3::new(0.0, 0.0, 0.0)
                            + plane.x * (p[0] / p[2])
                            + plane.y * (p[1] / p[2])
                    })
                    .collect::<Vec<_>>();
                let degree = points.len() - 1;
                let mut knots = vec![0.0; degree + 1];
                knots.extend(vec![1.0; degree + 1]);
                let weights = net.iter().map(|p| p[2]).collect();
                let curve = NurbsCurve::new(degree, knots, points, weights).ok()?;
                splines(plane, curve, width, 0, &mut out)?;
            }
            Some(out)
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
    }
}

/// Fit the parallel curve of a spline, in as many pieces as its turning
/// takes.
fn splines(
    plane: &Plane,
    outline: NurbsCurve,
    width: f64,
    depth: u32,
    out: &mut Vec<Run>,
) -> Option<()> {
    let spread = strip::spread(&plane.flat_curve(&outline)?, kink(width));
    if spread.is_some_and(|spread| spread < ARC_TURN) {
        // Relative to the cut, so a small part is no coarser than a large one.
        let tolerance = (0.1 * Tolerance::new().linear).min(1e-7 * width);
        let options = PlanarOffsetOptions {
            max_work: 16_000_000,
            max_segments: 1364,
            max_depth: 14,
            ..PlanarOffsetOptions::new(tolerance)
        };
        let context = OperationContext::new().with_budgets(
            WorkBudgets::new()
                .with_segments(options.max_segments)
                .with_subdivision_depth(options.max_depth),
        );
        match fit_planar_offset(&outline, plane.up, width, &options, &context) {
            Ok(fit) => {
                log::debug!(
                    target: "remus_approx",
                    "outline chamfer: parallel curve within {} in {} cubic pieces",
                    fit.position_bound,
                    fit.segments
                );
                out.push(Run::Spline {
                    outline,
                    parallel: fit.curve,
                });
                return Some(());
            }
            Err(error) => {
                log::debug!("outline chamfer: parallel curve refused: {error}");
                // Tangents within a quarter turn of each other are within
                // one of the chord: a shorter piece would fare no better.
                (spread.is_some_and(|spread| spread > std::f64::consts::FRAC_PI_2)).then_some(())?;
            }
        }
    }
    (depth < MOST_SPLITS).then_some(())?;
    let (from, to) = outline.domain();
    let middle = from.midpoint(to);
    // At a knot, where a rational carrier's weights match, if there is one.
    let at = outline
        .knots()
        .iter()
        .copied()
        .filter(|&knot| knot > from && knot < to)
        .min_by(|a, b| (a - middle).abs().total_cmp(&(b - middle).abs()))
        .unwrap_or(middle);
    let (one, two) = curve_split(&outline, at).ok()?;
    splines(plane, one, width, depth + 1, out)?;
    splines(plane, two, width, depth + 1, out)
}

impl Run {
    /// Where the stretch starts or ends, and where its parallel curve does.
    fn end(&self, up: Vec3, width: f64, last: bool) -> Option<(Vec3, Vec3)> {
        let zero = Point3::new(0.0, 0.0, 0.0);
        Some(match self {
            Self::Line { from, to } => {
                let aside = up.cross(*to - *from).normalize().ok()? * width;
                let at = if last { *to } else { *from };
                (at, at + aside)
            }
            Self::Arc {
                centre,
                u,
                v,
                radius,
                span,
                toward,
            } => {
                let (sin, cos) = if last { span.1 } else { span.0 }.sin_cos();
                let way = *u * cos + *v * sin;
                let inner = if *toward {
                    radius - width
                } else {
                    radius + width
                };
                (*centre + way * *radius, *centre + way * inner)
            }
            Self::Spline { outline, parallel } => {
                let at = |curve: &NurbsCurve| {
                    let (from, to) = curve.domain();
                    curve.evaluate(if last { to } else { from }) - zero
                };
                (at(outline), at(parallel))
            }
        })
    }
}

/// A stretch's two contacts and the face between them.
struct Band {
    /// In the cap and on the wall, both running with the cap on the left.
    contacts: [EdgeId; 2],
    face: FaceId,
}

impl Plan {
    /// Rebuild the body with the cut in place of the outline.
    fn build(&self, topo: &mut Topology, solid: SolidId) -> Option<(SolidId, BlendFaceOrigins)> {
        let faces = solid_faces(topo, solid).ok()?;
        let crossings = self.crossings(topo)?;
        let mut bands = Vec::with_capacity(crossings.len());
        for (side, run) in self.stretches() {
            let index = bands.len();
            let next = &crossings[(index + 1) % crossings.len()];
            bands.push((side, self.band(topo, run, &crossings[index], next)?));
        }

        let mut shortened: DetHashMap<EdgeId, EdgeId> = DetHashMap::default();
        for &(vertex, id) in &self.stubs {
            let lowered = crossings.iter().find(|c| c.over == Some(vertex))?.ends[1];
            let edge = topo.edge(id).ok()?.clone();
            let ends = [edge.start(), edge.end()].map(|v| if v == vertex { lowered } else { v });
            let mut cut = Edge::new(ends[0], ends[1], EdgeCurve::Line);
            if let Some(tolerance) = edge.tolerance() {
                cut.set_tolerance(Some(tolerance)).ok()?;
            }
            shortened.insert(id, topo.add_edge(cut));
        }

        let mut image: DetHashMap<FaceId, FaceId> = DetHashMap::default();
        image.insert(self.cap, self.trimmed_cap(topo, &bands)?);
        for side in &self.sides {
            if let Entry::Vacant(place) = image.entry(side.wall) {
                place.insert(self.trimmed_wall(topo, side.wall, &bands, &shortened)?);
            }
        }
        let made = self.assembled(topo, solid, &image, &bands)?;
        // Every edge is used by two faces: nothing was left open.
        let uses = edge_to_face_map(topo, made).ok()?;
        uses.values().all(|faces| faces.len() == 2).then_some(())?;
        Some((
            made,
            BlendFaceOrigins {
                survived: faces
                    .iter()
                    .map(|&face| (face, image.get(&face).copied().unwrap_or(face)))
                    .collect(),
                deleted: Vec::new(),
                created: bands
                    .iter()
                    .map(|(side, band)| (band.face, vec![self.cap, self.sides[*side].wall]))
                    .collect(),
                created_unattributed: Vec::new(),
            },
        ))
    }

    /// Every stretch with the side it belongs to, in order.
    fn stretches(&self) -> impl Iterator<Item = (usize, &Run)> {
        self.sides
            .iter()
            .enumerate()
            .flat_map(|(index, side)| side.runs.iter().map(move |run| (index, run)))
    }

    /// The straight edge across the cut where each stretch starts.
    fn crossings(&self, topo: &mut Topology) -> Option<Vec<Crossing>> {
        let linear = Tolerance::new().linear;
        let up = self.plane.up;
        let slack = 0.3 * linear + self.plane.frame.error;
        let runs: Vec<(usize, &Run)> = self.stretches().collect();
        let mut out = Vec::with_capacity(runs.len());
        for (index, &(side, run)) in runs.iter().enumerate() {
            let before = runs[(index + runs.len() - 1) % runs.len()];
            let (at, inner) = run.end(up, self.size.cap, false)?;
            let (last, meets) = before.1.end(up, self.size.cap, true)?;
            ((at - last).length() <= linear && (inner - meets).length() <= slack).then_some(())?;
            // A stretch that starts its edge starts at the edge's vertex.
            let first = index == 0 || before.0 != side;
            let over = if first {
                let side = &self.sides[side];
                let edge = topo.edge(side.edge).ok()?;
                Some(if side.along { edge.start() } else { edge.end() })
            } else {
                None
            };
            let foot = match over {
                Some(vertex) => {
                    let foot = topo.vertex(vertex).ok()?.point();
                    ((self.plane.local(foot) - at).length() <= linear).then_some(())?;
                    foot
                }
                None => self.plane.world(at),
            };
            let inner = self.plane.world((inner + meets) * 0.5);
            let outer = foot + up * (self.rise * self.size.wall);
            let ends = [inner, outer].map(|at| topo.add_vertex(Vertex::new(at, linear)));
            let edge = topo.add_edge(Edge::new(ends[0], ends[1], EdgeCurve::Line));
            out.push(Crossing { over, ends, edge });
        }
        Some(out)
    }

    /// The cut along one stretch.
    fn band(&self, topo: &mut Topology, run: &Run, from: &Crossing, to: &Crossing) -> Option<Band> {
        let Setbacks { cap, wall } = self.size;
        let up = self.plane.up;
        let drop = up * (self.rise * wall);
        let placed = |curve: &NurbsCurve, shift: Vec3| {
            let shift = (self.plane.frame.origin - Point3::new(0.0, 0.0, 0.0)) + shift;
            NurbsCurve::new(
                curve.degree(),
                curve.knots().to_vec(),
                curve.control_points().iter().map(|&p| p + shift).collect(),
                curve.weights().to_vec(),
            )
            .ok()
        };
        let (curves, span, surface) = match run {
            Run::Line { from, to } => {
                let aside = up.cross(*to - *from).normalize().ok()?;
                let normal = (up * cap + aside * (self.rise * wall)).normalize().ok()?;
                let on = self.plane.world(*from + drop);
                let surface = FaceSurface::Plane {
                    normal,
                    d: normal.dot(on - Point3::new(0.0, 0.0, 0.0)),
                };
                ([EdgeCurve::Line, EdgeCurve::Line], None, surface)
            }
            Run::Arc {
                centre,
                u,
                v,
                radius,
                span,
                toward,
            } => {
                let inner = if *toward { radius - cap } else { radius + cap };
                let axis = u.cross(*v);
                let circle = |centre: Vec3, radius: f64| {
                    Circle3D::with_axes(self.plane.world(centre), axis, radius, *u, *v)
                        .ok()
                        .map(EdgeCurve::Circle)
                };
                // The apex lies past the smaller circle, on the common axis.
                let (small, least, opens) = if *toward {
                    (*centre, inner, drop)
                } else {
                    (*centre + drop, *radius, -drop)
                };
                let opens = opens.normalize().ok()?;
                let apex = small - opens * (least * wall / cap);
                let cone = ConicalSurface::new(self.plane.world(apex), opens, wall.atan2(cap));
                (
                    [circle(*centre, inner)?, circle(*centre + drop, *radius)?],
                    Some(*span),
                    FaceSurface::Cone(cone.ok()?),
                )
            }
            Run::Spline { outline, parallel } => {
                let zero = Vec3::new(0.0, 0.0, 0.0);
                let contacts = [placed(parallel, zero)?, placed(outline, drop)?];
                let surface = remus_blend::ruled_surface(&contacts[0], &contacts[1]).ok()?;
                let span = outline.domain();
                (
                    contacts.map(EdgeCurve::NurbsCurve),
                    Some(span),
                    FaceSurface::Nurbs(surface),
                )
            }
        };
        let mut contacts = [from.edge; 2];
        for (k, curve) in curves.into_iter().enumerate() {
            let mut edge = Edge::new(from.ends[k], to.ends[k], curve);
            edge.set_trim(span);
            contacts[k] = topo.add_edge(edge);
        }

        // About the outward normal the cap runs its contact forward and the
        // wall runs its own back, so the cut does the opposite.
        let mut uses = vec![
            OrientedEdge::new(contacts[0], false),
            OrientedEdge::new(from.edge, true),
            OrientedEdge::new(contacts[1], true),
            OrientedEdge::new(to.edge, false),
        ];
        let reversed = self.faces_in(topo, &surface, run, from)?;
        if reversed {
            uses = backward(&uses);
        }
        let wire = topo.add_wire(Wire::new(uses, true).ok()?);
        let spline = matches!(surface, FaceSurface::Nurbs(_));
        let mut face = Face::new(wire, Vec::new(), surface);
        face.set_reversed(reversed);
        let face = topo.add_face(face);
        if spline {
            remus_blend::register_chamfer_pcurves(topo, &[face]).ok()?;
        }
        Some(Band { contacts, face })
    }

    /// Whether the cut's surface has its own normal into the material.
    fn faces_in(
        &self,
        topo: &Topology,
        surface: &FaceSurface,
        run: &Run,
        from: &Crossing,
    ) -> Option<bool> {
        let up = self.plane.up;
        let (at, inner) = run.end(up, self.size.cap, false)?;
        let aside = (inner - at).normalize().ok()?;
        let outward = up * self.size.cap + aside * (self.rise * self.size.wall);
        let normal = match surface {
            FaceSurface::Plane { normal, .. } => *normal,
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => {
                let ends = from.ends.map(|v| topo.vertex(v).map(Vertex::point));
                let [Ok(a), Ok(b)] = ends else {
                    return None;
                };
                let (u, v) = surface.project_point(a + (b - a) * 0.5)?;
                surface.normal(u, v)
            }
        };
        let way = normal.dot(outward) / (normal.length() * outward.length());
        (way.abs() > 0.999).then_some(way < 0.0)
    }

    /// The cap with the cut's contacts for its outline.
    fn trimmed_cap(&self, topo: &mut Topology, bands: &[(usize, Band)]) -> Option<FaceId> {
        let source = topo.face(self.cap).ok()?.clone();
        let mut uses: Vec<OrientedEdge> = bands
            .iter()
            .map(|(_, band)| OrientedEdge::new(band.contacts[0], true))
            .collect();
        if source.is_reversed() {
            uses = backward(&uses);
        }
        let made = topo.add_wire(Wire::new(uses, true).ok()?);
        let swap = |wire: WireId| if wire == self.wire { made } else { wire };
        let mut face = Face::new(
            swap(source.outer_wire()),
            source
                .inner_wires()
                .iter()
                .map(|&wire| swap(wire))
                .collect(),
            source.surface().clone(),
        );
        face.set_reversed(source.is_reversed());
        let face = topo.add_face(face);
        remus_blend::carry_unchanged_uses(topo, self.cap, face).ok()?;
        Some(face)
    }

    /// A wall with the cut's contacts for its part of the outline and its
    /// joints cut short.
    fn trimmed_wall(
        &self,
        topo: &mut Topology,
        wall: FaceId,
        bands: &[(usize, Band)],
        shortened: &DetHashMap<EdgeId, EdgeId>,
    ) -> Option<FaceId> {
        let source = topo.face(wall).ok()?.clone();
        let mut wires = Vec::new();
        // Each use made anew, with the one whose place it takes.
        let mut moved = Vec::new();
        for id in face_wires(topo, wall).ok()? {
            let uses = topo.wire(id).ok()?.edges().to_vec();
            let mut made = Vec::with_capacity(uses.len());
            let mut changed = false;
            for use_ in &uses {
                if let Some(&cut) = shortened.get(&use_.edge()) {
                    let new = OrientedEdge::new(cut, use_.is_forward());
                    moved.push((*use_, new));
                    made.push(new);
                    changed = true;
                    continue;
                }
                let Some(index) = self.sides.iter().position(|side| side.edge == use_.edge())
                else {
                    made.push(*use_);
                    continue;
                };
                let contacts: Vec<OrientedEdge> = bands
                    .iter()
                    .filter(|(side, _)| *side == index)
                    .map(|(_, band)| OrientedEdge::new(band.contacts[1], true))
                    .collect();
                let contacts = if use_.is_forward() == self.sides[index].along {
                    contacts
                } else {
                    backward(&contacts)
                };
                made.extend(contacts);
                changed = true;
            }
            wires.push(if changed {
                topo.add_wire(Wire::new(made, true).ok()?)
            } else {
                id
            });
        }
        let mut wires = wires.into_iter();
        let mut face = Face::new(wires.next()?, wires.collect(), source.surface().clone());
        face.set_reversed(source.is_reversed());
        let face = topo.add_face(face);
        remus_blend::carry_unchanged_uses(topo, wall, face).ok()?;
        for (old, new) in moved {
            self.carry_ruling(topo, (wall, old), (face, new))?;
        }
        Some(face)
    }

    /// Give a shortened wall joint the part of its source's parameter line it
    /// keeps. A use without such a line keeps none.
    fn carry_ruling(
        &self,
        topo: &mut Topology,
        (wall, old): (FaceId, OrientedEdge),
        (face, new): (FaceId, OrientedEdge),
    ) -> Option<()> {
        if !self.stubs.iter().any(|&(_, id)| id == old.edge()) {
            return Some(());
        }
        let Some(source) = topo.pcurve_oriented(old.edge(), wall, old.is_forward()) else {
            return Some(());
        };
        if !matches!(source.curve(), Curve2D::Line(_)) {
            return Some(());
        }
        let ends = [source.t_start(), source.t_end()].map(|t| source.evaluate(t));
        let length = |topo: &Topology, id: EdgeId| -> Option<f64> {
            let edge = topo.edge(id).ok()?;
            let [Ok(a), Ok(b)] = [edge.start(), edge.end()].map(|v| topo.vertex(v)) else {
                return None;
            };
            Some((b.point() - a.point()).length())
        };
        let kept = length(topo, new.edge())? / length(topo, old.edge())?;
        let edge = topo.edge(old.edge()).ok()?;
        let top = self
            .stubs
            .iter()
            .any(|&(vertex, id)| id == old.edge() && vertex == old.oriented_start(edge));
        // From the end that stays to the one that moves.
        let (stays, moves) = if top {
            (ends[1], ends[0])
        } else {
            (ends[0], ends[1])
        };
        let moves = stays + (moves - stays) * kept;
        let (from, to) = if top { (moves, stays) } else { (stays, moves) };
        let way = to - from;
        let line = Line2D::new(Point2::new(from.x(), from.y()), way).ok()?;
        let made = PCurve::new(Curve2D::Line(line), 0.0, way.length());
        topo.set_pcurve_oriented(new.edge(), face, new.is_forward(), made)
            .ok()
    }

    /// The shells with their faces' images and the cut beside the cap.
    fn assembled(
        &self,
        topo: &mut Topology,
        solid: SolidId,
        image: &DetHashMap<FaceId, FaceId>,
        bands: &[(usize, Band)],
    ) -> Option<SolidId> {
        let source = topo.solid(solid).ok()?;
        let shells: Vec<_> = std::iter::once(source.outer_shell())
            .chain(source.inner_shells().iter().copied())
            .collect();
        let mut made = Vec::with_capacity(shells.len());
        for id in shells {
            let own = topo.shell(id).ok()?.faces().to_vec();
            let mut faces: Vec<FaceId> = own
                .iter()
                .map(|face| image.get(face).copied().unwrap_or(*face))
                .collect();
            if own.contains(&self.cap) {
                faces.extend(bands.iter().map(|(_, band)| band.face));
            }
            made.push(if faces == own {
                id
            } else {
                topo.add_shell(Shell::new(faces).ok()?)
            });
        }
        let outer = made.remove(0);
        Some(topo.add_solid(Solid::new(outer, made)))
    }
}

/// The straight edge across the cut where two stretches meet.
struct Crossing {
    /// The outline's vertex it starts from, where it is one.
    over: Option<VertexId>,
    /// In the cap and on the wall.
    ends: [VertexId; 2],
    edge: EdgeId,
}

/// A boundary run the other way.
fn backward(uses: &[OrientedEdge]) -> Vec<OrientedEdge> {
    uses.iter()
        .rev()
        .map(|use_| OrientedEdge::new(use_.edge(), !use_.is_forward()))
        .collect()
}
