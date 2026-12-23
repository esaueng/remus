//! Rebuild a body with planned rounds or chamfer cuts in its section.
//!
//! Every face a round shortens or takes is known from the plan, so the body
//! is rewritten boundary by boundary: a boundary the round moves is replaced
//! in each face that uses it, the faces taken whole go, and one band face a
//! round comes in. Faces the rounds do not touch are carried as they are.

use std::f64::consts::TAU;

use remus_blend::BlendFaceOrigins;
use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec2, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, face_wires, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::body::{Body, Stand, normal_at};
use super::outline::Piece;
use super::plan::{Round, Section};

/// Where one side of a round's band meets the body, before anything is built.
struct Landing {
    /// The boundary the band shares with the body: an existing one the round
    /// ends at, or the one a new boundary replaces.
    edge: EdgeId,
    /// The face across it.
    face: FaceId,
    /// Where the new boundary stands, when there is one.
    moved: Option<Vec2>,
}

/// A round with everything read from the body it needs to be built.
struct Order {
    round: Round,
    landings: [Landing; 2],
    /// The vertices of each landing's boundary: by cap for an upright
    /// section, the one vertex twice for a turned one.
    ends: [[VertexId; 2]; 2],
    /// The direction from a turned section's axis the band's seam stands in.
    radial: Option<Vec3>,
}

pub(super) struct Built {
    pub(super) solid: SolidId,
    pub(super) origins: BlendFaceOrigins,
}

/// Edges with an end moved, by edge: the new start and end.
type Moved = DetHashMap<EdgeId, [Option<VertexId>; 2]>;

struct Rebuild {
    /// The boundary that takes another's place in one face.
    swapped: DetHashMap<(FaceId, EdgeId), EdgeId>,
    moved: Moved,
    gone: DetHashSet<EdgeId>,
    taken: DetHashSet<FaceId>,
    /// The arcs a round leaves in a cap.
    arcs: Vec<(FaceId, EdgeId)>,
    /// Band faces with the faces each was built between.
    bands: Vec<(FaceId, Vec<FaceId>, FaceId)>,
}

/// Read what building each round takes.
fn orders(body: &Body<'_>, rounds: Vec<Round>) -> Option<Vec<Order>> {
    rounds
        .into_iter()
        .map(|round| {
            let mut landings = Vec::with_capacity(2);
            for (sides, end) in round.sides.iter().zip(round.ends) {
                let side = sides[end.side];
                landings.push(if end.whole {
                    let edge = side.to?;
                    let [a, b] = body.beside(edge)?;
                    Landing {
                        edge,
                        face: if a == side.face { b } else { a },
                        moved: None,
                    }
                } else {
                    Landing {
                        edge: side.from,
                        face: side.face,
                        moved: Some(end.at),
                    }
                });
            }
            let landings: [Landing; 2] = landings.try_into().ok()?;
            let ends_of = |landing: &Landing| -> Option<[VertexId; 2]> {
                let edge = body.topo.edge(landing.edge).ok()?;
                let ends = [edge.start(), edge.end()];
                let Stand::Upright { origin, up, .. } = body.stand else {
                    return Some(ends);
                };
                let height = |vertex: VertexId| {
                    Some((body.topo.vertex(vertex).ok()?.point() - origin).dot(up))
                };
                Some(if height(ends[0])? <= height(ends[1])? {
                    ends
                } else {
                    [ends[1], ends[0]]
                })
            };
            let ends = [ends_of(&landings[0])?, ends_of(&landings[1])?];
            let radial = match body.stand {
                Stand::Upright { .. } => None,
                Stand::Turned { .. } => Some(seam_direction(body, &round, &landings, ends)?),
            };
            Some(Order {
                round,
                landings,
                ends,
                radial,
            })
        })
        .collect()
}

/// The direction from the axis a turned band's seam stands in: where a kept
/// boundary has its vertex or a shortened wall its seam, which must agree,
/// and otherwise where the rounded edge has its vertex.
fn seam_direction(
    body: &Body<'_>,
    round: &Round,
    landings: &[Landing; 2],
    ends: [[VertexId; 2]; 2],
) -> Option<Vec3> {
    let at = |vertex: VertexId| body.stand.radial(body.topo.vertex(vertex).ok()?.point());
    let mut fixed: Option<Vec3> = None;
    for (landing, ends) in landings.iter().zip(ends) {
        if landing.moved.is_some() && seam_of(body.topo, landing.face, ends[0])?.is_none() {
            continue;
        }
        let way = at(ends[0])?;
        if let Some(other) = fixed {
            let apart = (way - other).length() * round.outline_reach();
            (apart <= 0.1 * body.linear).then_some(())?;
        } else {
            fixed = Some(way);
        }
    }
    match fixed {
        Some(way) => Some(way),
        None => at(body.topo.edge(*round.edges.first()?).ok()?.start()),
    }
}

impl Round {
    /// The unit normal out of the material of a straight cut: toward the
    /// corner it takes, or away from the one it fills.
    fn cut_out(&self) -> Option<Vec2> {
        let along = self.arc.leaves()?;
        let square = Vec2::new(-along.y(), along.x());
        let corner = self.sides[0].first()?.piece.from() - self.arc.from();
        Some(if (square.dot(corner) > 0.0) == self.convex {
            square
        } else {
            -square
        })
    }

    /// The farthest the round reaches from the section's origin line.
    fn outline_reach(&self) -> f64 {
        self.outline()
            .iter()
            .flat_map(Piece::hull)
            .map(|at| at.x().abs())
            .fold(0.0, f64::max)
    }
}

/// The seam of a wall at `vertex`: the edge its boundary uses twice there.
/// `None` within for a face with no edge there but whole circles.
#[allow(clippy::option_option)]
fn seam_of(topo: &Topology, face: FaceId, vertex: VertexId) -> Option<Option<EdgeId>> {
    let mut uses: DetHashMap<EdgeId, u32> = DetHashMap::default();
    for wire in face_wires(topo, face).ok()? {
        for use_ in topo.wire(wire).ok()?.edges() {
            let edge = topo.edge(use_.edge()).ok()?;
            if !edge.is_closed() && (edge.start() == vertex || edge.end() == vertex) {
                *uses.entry(use_.edge()).or_insert(0) += 1;
            }
        }
    }
    let mut uses = uses.into_iter();
    match (uses.next(), uses.next()) {
        (None, _) => Some(None),
        (Some((edge, 2)), None) => Some(Some(edge)),
        _ => None,
    }
}

/// Build every round at once.
pub(super) fn built(topo: &mut Topology, solid: SolidId, plan: Planned) -> Option<Built> {
    let Planned { orders, stand } = plan;
    let mut work = Rebuild {
        swapped: DetHashMap::default(),
        moved: Moved::default(),
        gone: DetHashSet::default(),
        taken: DetHashSet::default(),
        arcs: Vec::new(),
        bands: Vec::new(),
    };
    for order in &orders {
        for side in order.round.taken() {
            work.taken.insert(side.face);
        }
    }
    for order in &orders {
        match stand {
            Stand::Upright { .. } => upright_band(topo, stand, order, &mut work)?,
            Stand::Turned { .. } => turned_band(topo, stand, order, &mut work)?,
        }
    }
    let faces = solid_faces(topo, solid).ok()?;
    // The boundaries of what is taken go, unless a round ends at one.
    let kept: DetHashSet<EdgeId> = orders
        .iter()
        .flat_map(|order| &order.landings)
        .filter(|landing| landing.moved.is_none())
        .map(|landing| landing.edge)
        .collect();
    for order in &orders {
        for edge in order
            .round
            .taken()
            .flat_map(|side| [Some(side.from), side.to])
        {
            work.gone.extend(edge.filter(|edge| !kept.contains(edge)));
        }
    }
    let boundaries = |topo: &Topology, face: FaceId| -> Option<Vec<OrientedEdge>> {
        let mut uses = Vec::new();
        for wire in face_wires(topo, face).ok()? {
            uses.extend_from_slice(topo.wire(wire).ok()?.edges());
        }
        Some(uses)
    };
    for &face in &faces {
        if work.taken.contains(&face) {
            for use_ in boundaries(topo, face)? {
                if !kept.contains(&use_.edge()) {
                    work.gone.insert(use_.edge());
                }
            }
        }
    }
    let shortened = shorten(topo, &work.moved)?;
    let mut survived = Vec::with_capacity(faces.len());
    let mut deleted = Vec::new();
    let mut image: DetHashMap<FaceId, FaceId> = DetHashMap::default();
    for &face in &faces {
        if work.taken.contains(&face) {
            deleted.push(face);
            continue;
        }
        let touched = boundaries(topo, face)?.iter().any(|use_| {
            let edge = use_.edge();
            work.gone.contains(&edge)
                || work.moved.contains_key(&edge)
                || work.swapped.contains_key(&(face, edge))
        });
        let to = if touched {
            rewritten(topo, face, &work, &shortened)?
        } else {
            face
        };
        image.insert(face, to);
        survived.push((face, to));
    }
    let solid = assembled(topo, solid, &image, &work)?;
    // Every edge is used once each way: the plan accounted for every use.
    let uses = edge_to_face_map(topo, solid).ok()?;
    uses.values().all(|faces| faces.len() == 2).then_some(())?;
    Some(Built {
        solid,
        origins: BlendFaceOrigins {
            survived,
            deleted,
            created: work
                .bands
                .into_iter()
                .map(|(band, from, _)| (band, from))
                .collect(),
            created_unattributed: Vec::new(),
        },
    })
}

/// The shells with their faces' images and each band beside the face it was
/// built on.
fn assembled(
    topo: &mut Topology,
    solid: SolidId,
    image: &DetHashMap<FaceId, FaceId>,
    work: &Rebuild,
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
            .filter_map(|face| image.get(face).copied())
            .collect();
        faces.extend(
            work.bands
                .iter()
                .filter(|(_, _, on)| own.contains(on))
                .map(|&(band, _, _)| band),
        );
        made.push(if faces == own {
            id
        } else {
            topo.add_shell(Shell::new(faces).ok()?)
        });
    }
    let outer = made.remove(0);
    Some(topo.add_solid(Solid::new(outer, made)))
}

/// The edges with an end moved, each on its own curve.
fn shorten(topo: &mut Topology, moved: &Moved) -> Option<DetHashMap<EdgeId, EdgeId>> {
    let mut ids: Vec<EdgeId> = moved.keys().copied().collect();
    ids.compact_sort_unstable_by_key(|edge| edge.index());
    let mut shortened = DetHashMap::default();
    for id in ids {
        let [start, end] = moved[&id];
        let edge = topo.edge(id).ok()?.clone();
        let (start, end) = (
            start.unwrap_or_else(|| edge.start()),
            end.unwrap_or_else(|| edge.end()),
        );
        let mut cut = Edge::new(start, end, edge.curve().clone());
        match edge.curve() {
            EdgeCurve::Line => {}
            EdgeCurve::Circle(circle) => {
                let (t0, t1) = edge.strict_domain().ok()?;
                // The way round the edge runs, from its own start.
                let turn = (t1 - t0).signum();
                let along = |vertex: VertexId| -> Option<f64> {
                    let at = circle.project(topo.vertex(vertex).ok()?.point());
                    Some((turn * (at - t0)).rem_euclid(TAU))
                };
                let from = if start == edge.start() {
                    0.0
                } else {
                    along(start)?
                };
                let to = if end == edge.end() {
                    (t1 - t0).abs()
                } else {
                    along(end)?
                };
                (from < to && to <= (t1 - t0).abs() + 1e-9).then_some(())?;
                cut.set_trim(Some((turn.mul_add(from, t0), turn.mul_add(to, t0))));
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
        if let Some(tolerance) = edge.tolerance() {
            cut.set_tolerance(Some(tolerance)).ok()?;
        }
        shortened.insert(id, topo.add_edge(cut));
    }
    Some(shortened)
}

/// `face` with its boundaries as the rounds leave them.
fn rewritten(
    topo: &mut Topology,
    face: FaceId,
    work: &Rebuild,
    shortened: &DetHashMap<EdgeId, EdgeId>,
) -> Option<FaceId> {
    let source = topo.face(face).ok()?.clone();
    let mut wires = Vec::new();
    for id in face_wires(topo, face).ok()? {
        let uses = topo.wire(id).ok()?.edges().to_vec();
        let mut left: Vec<OrientedEdge> = Vec::with_capacity(uses.len());
        let mut changed = false;
        for use_ in &uses {
            let edge = use_.edge();
            let to = work
                .swapped
                .get(&(face, edge))
                .or_else(|| shortened.get(&edge));
            if let Some(&to) = to {
                changed = true;
                left.push(OrientedEdge::new(to, use_.is_forward()));
            } else if work.gone.contains(&edge) {
                changed = true;
            } else {
                left.push(*use_);
            }
        }
        if !changed {
            wires.push(id);
            continue;
        }
        // A cap is left open where a round took its boundary: the round's
        // own arc closes it.
        let ends = |use_: &OrientedEdge| -> Option<(VertexId, VertexId)> {
            let edge = topo.edge(use_.edge()).ok()?;
            Some((use_.oriented_start(edge), use_.oriented_end(edge)))
        };
        let mut closed = Vec::with_capacity(left.len() + 1);
        for (index, use_) in left.iter().enumerate() {
            closed.push(*use_);
            let (_, end) = ends(use_)?;
            let (start, _) = ends(&left[(index + 1) % left.len()])?;
            if start == end {
                continue;
            }
            let arc = work
                .arcs
                .iter()
                .filter(|(cap, _)| *cap == face)
                .find_map(|&(_, arc)| {
                    let edge = topo.edge(arc).ok()?;
                    if (edge.start(), edge.end()) == (end, start) {
                        Some(OrientedEdge::new(arc, true))
                    } else if (edge.end(), edge.start()) == (end, start) {
                        Some(OrientedEdge::new(arc, false))
                    } else {
                        None
                    }
                })?;
            closed.push(arc);
        }
        wires.push(topo.add_wire(Wire::new(closed, true).ok()?));
    }
    let mut wires = wires.into_iter();
    let mut made = Face::new(wires.next()?, wires.collect(), source.surface().clone());
    made.set_reversed(source.is_reversed());
    let made = topo.add_face(made);
    remus_blend::carry_unchanged_uses(topo, face, made).ok()?;
    Some(made)
}

/// Whether `face` uses `edge` forward about its outward normal.
fn outward_sense(topo: &Topology, face: FaceId, edge: EdgeId) -> Option<bool> {
    let reversed = topo.face(face).ok()?.is_reversed();
    face_wires(topo, face).ok()?.into_iter().find_map(|wire| {
        topo.wire(wire)
            .ok()?
            .edges()
            .iter()
            .find(|use_| use_.edge() == edge)
            .map(|use_| use_.is_forward() != reversed)
    })
}

/// The cylinder band of a round along a straight edge, or the plane of a cut.
fn upright_band(
    topo: &mut Topology,
    stand: Stand,
    order: &Order,
    work: &mut Rebuild,
) -> Option<()> {
    let Stand::Upright {
        across,
        over,
        up,
        length,
        caps,
        ..
    } = stand
    else {
        return None;
    };
    let linear = remus_math::tolerance::Tolerance::new().linear;
    let round = &order.round;
    // The rulings either side of the band, each from the first cap to the
    // second as its corners list them.
    let mut rulings = Vec::with_capacity(2);
    let mut corners = Vec::with_capacity(2);
    for (landing, ends) in order.landings.iter().zip(order.ends) {
        let Some(at) = landing.moved else {
            rulings.push(landing.edge);
            corners.push(ends);
            continue;
        };
        let new = [
            topo.add_vertex(Vertex::new(stand.lifted(at, 0.0)?, linear)),
            topo.add_vertex(Vertex::new(stand.lifted(at, length)?, linear)),
        ];
        // The boundary the new one replaces keeps its direction.
        let forward = topo.edge(landing.edge).ok()?.start() == ends[0];
        let ruling = if forward {
            Edge::new(new[0], new[1], EdgeCurve::Line)
        } else {
            Edge::new(new[1], new[0], EdgeCurve::Line)
        };
        let ruling = topo.add_edge(ruling);
        work.swapped.insert((landing.face, landing.edge), ruling);
        // The side's cap edges end at the new corners.
        for wire in face_wires(topo, landing.face).ok()? {
            for use_ in topo.wire(wire).ok()?.edges() {
                let edge = topo.edge(use_.edge()).ok()?;
                if use_.edge() == landing.edge {
                    continue;
                }
                for (old, new) in ends.into_iter().zip(new) {
                    let slot = work.moved.entry(use_.edge());
                    if edge.start() == old {
                        slot.or_default()[0] = Some(new);
                    } else if edge.end() == old {
                        slot.or_default()[1] = Some(new);
                    }
                }
            }
        }
        rulings.push(ruling);
        corners.push(new);
    }
    let mut arcs = Vec::with_capacity(2);
    let (surface, reversed) = if let Piece::Arc { radius, sweep, .. } = round.arc {
        // Positive turns run counter-clockwise about `up`.
        let turning = if sweep > 0.0 { up } else { -up };
        let from = round.arc.from() - round.centre;
        let reference = across * from.x() + over * from.y();
        for (which, height) in [0.0, length].into_iter().enumerate() {
            let circle = Circle3D::new_with_ref(
                stand.lifted(round.centre, height)?,
                turning,
                radius,
                reference,
            )
            .ok()?;
            arcs.push(curved_edge(
                topo,
                corners[0][which],
                corners[1][which],
                circle,
                (0.0, sweep.abs()),
            )?);
        }
        let origin = stand.lifted(round.centre, 0.0)?;
        let surface = CylindricalSurface::with_ref_dir(origin, up, radius, reference).ok()?;
        (FaceSurface::Cylinder(surface), !round.convex)
    } else {
        for which in 0..2 {
            let line = Edge::new(corners[0][which], corners[1][which], EdgeCurve::Line);
            arcs.push(topo.add_edge(line));
        }
        let out = round.cut_out()?;
        let normal = (across * out.x() + over * out.y()).normalize().ok()?;
        let d = (stand.lifted(round.centre, 0.0)? - Point3::new(0.0, 0.0, 0.0)).dot(normal);
        (FaceSurface::Plane { normal, d }, false)
    };
    work.arcs.extend(caps.into_iter().zip(arcs.iter().copied()));
    // Each neighbour runs the other way along what it shares with the band.
    let sense = |topo: &Topology, which: usize| -> Option<bool> {
        let landing = &order.landings[which];
        let edge = topo.edge(rulings[which]).ok()?;
        let rising = edge.start() == corners[which][0];
        // Up the first cap to the second, as the face across uses it.
        Some((outward_sense(topo, landing.face, landing.edge)? == rising) != reversed)
    };
    // The band runs up the ruling its neighbour runs down.
    let (first, second) = (!sense(topo, 0)?, !sense(topo, 1)?);
    (first != second).then_some(())?;
    let ruling = |which: usize, up: bool| -> Option<OrientedEdge> {
        let rising = topo.edge(rulings[which]).ok()?.start() == corners[which][0];
        Some(OrientedEdge::new(rulings[which], rising == up))
    };
    let uses = if first {
        vec![
            ruling(0, true)?,
            OrientedEdge::new(arcs[1], true),
            ruling(1, false)?,
            OrientedEdge::new(arcs[0], false),
        ]
    } else {
        vec![
            ruling(1, true)?,
            OrientedEdge::new(arcs[1], false),
            ruling(0, false)?,
            OrientedEdge::new(arcs[0], true),
        ]
    };
    let wire = topo.add_wire(Wire::new(uses, true).ok()?);
    add_band(topo, wire, surface, reversed, order, work);
    Some(())
}

fn add_band(
    topo: &mut Topology,
    wire: remus_topology::wire::WireId,
    surface: FaceSurface,
    reversed: bool,
    order: &Order,
    work: &mut Rebuild,
) {
    push_band(
        topo,
        Face::new(wire, Vec::new(), surface),
        reversed,
        order,
        work,
    );
}

fn push_band(
    topo: &mut Topology,
    mut band: Face,
    reversed: bool,
    order: &Order,
    work: &mut Rebuild,
) {
    band.set_reversed(reversed);
    let band = topo.add_face(band);
    work.bands.push((
        band,
        order.round.supports.to_vec(),
        order.round.sides[0][0].face,
    ));
}

/// An edge of `circle` from `start` to `end`, checked against both.
fn curved_edge(
    topo: &mut Topology,
    start: VertexId,
    end: VertexId,
    circle: Circle3D,
    domain: (f64, f64),
) -> Option<EdgeId> {
    for (vertex, t) in [(start, domain.0), (end, domain.1)] {
        let vertex = topo.vertex(vertex).ok()?;
        let off = (circle.evaluate(t) - vertex.point()).length();
        (off <= vertex.tolerance()).then_some(())?;
    }
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some(domain));
    Some(topo.add_edge(edge))
}

/// The torus band of a round about a whole circle, or the cone, cylinder or
/// plane of a cut.
fn turned_band(topo: &mut Topology, stand: Stand, order: &Order, work: &mut Rebuild) -> Option<()> {
    let Stand::Turned { origin, up } = stand else {
        return None;
    };
    let linear = remus_math::tolerance::Tolerance::new().linear;
    let round = &order.round;
    let radial = order.radial?;
    let mut rings = Vec::with_capacity(2);
    let mut corners = Vec::with_capacity(2);
    for (landing, ends) in order.landings.iter().zip(order.ends) {
        let Some(at) = landing.moved else {
            rings.push(landing.edge);
            corners.push(ends[0]);
            continue;
        };
        // The boundary the new one replaces keeps its direction.
        let like = topo.edge(landing.edge).ok()?;
        let (t0, t1) = like.strict_domain().ok()?;
        let EdgeCurve::Circle(circle) = like.curve() else {
            return None;
        };
        let along = (circle.normal().dot(up) > 0.0) == (t1 > t0);
        let normal = if along { up } else { -up };
        let circle = Circle3D::new_with_ref(origin + up * at.y(), normal, at.x(), radial).ok()?;
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), linear));
        let seam = seam_of(topo, landing.face, ends[0])?;
        if let Some(seam) = seam {
            on_seam(topo, seam, vertex, linear)?;
            let edge = topo.edge(seam).ok()?;
            let slot = usize::from(edge.start() != ends[0]);
            work.moved.entry(seam).or_default()[slot] = Some(vertex);
        }
        let ring = curved_edge(topo, vertex, vertex, circle, (0.0, TAU))?;
        work.swapped.insert((landing.face, landing.edge), ring);
        rings.push(ring);
        corners.push(vertex);
    }
    let (surface, reversed, seam) = if let Piece::Arc { radius, sweep, .. } = round.arc {
        let centre = origin + radial * round.centre.x() + up * round.centre.y();
        // In the half plane of `radial` and `up` a counter-clockwise turn is
        // one about their cross product.
        let turning = if sweep > 0.0 {
            radial.cross(up)
        } else {
            up.cross(radial)
        };
        let from = round.arc.from() - round.centre;
        let seam =
            Circle3D::new_with_ref(centre, turning, radius, radial * from.x() + up * from.y())
                .ok()?;
        let seam = curved_edge(topo, corners[0], corners[1], seam, (0.0, sweep.abs()))?;
        let torus = ToroidalSurface::with_axis_and_ref_dir(
            origin + up * round.centre.y(),
            round.centre.x(),
            radius,
            up,
            radial,
        )
        .ok()?;
        (FaceSurface::Torus(torus), !round.convex, Some(seam))
    } else {
        let (surface, reversed) = turned_cut(round, origin, up, radial, linear)?;
        for &corner in &corners {
            let at = topo.vertex(corner).ok()?.point();
            let (_, foot) = normal_at(&surface, at)?;
            ((foot - at).length() <= linear).then_some(())?;
        }
        // A flat ring needs no seam between its two circles.
        let seam = (!matches!(surface, FaceSurface::Plane { .. }))
            .then(|| topo.add_edge(Edge::new(corners[0], corners[1], EdgeCurve::Line)));
        (surface, reversed, seam)
    };
    let sense = |topo: &Topology, which: usize| -> Option<bool> {
        let landing = &order.landings[which];
        Some(outward_sense(topo, landing.face, landing.edge)? == reversed)
    };
    let (first, second) = (sense(topo, 0)?, sense(topo, 1)?);
    let rings = [
        OrientedEdge::new(rings[0], first),
        OrientedEdge::new(rings[1], second),
    ];
    let Some(seam) = seam else {
        let outer = usize::from(round.arc.to().x() > round.arc.from().x());
        let wires = [outer, 1 - outer].map(|which| Wire::new(vec![rings[which]], true));
        let [Ok(outer), Ok(inner)] = wires else {
            return None;
        };
        let (outer, inner) = (topo.add_wire(outer), topo.add_wire(inner));
        push_band(
            topo,
            Face::new(outer, vec![inner], surface),
            reversed,
            order,
            work,
        );
        return Some(());
    };
    let uses = vec![
        rings[0],
        OrientedEdge::new(seam, true),
        rings[1],
        OrientedEdge::new(seam, false),
    ];
    let wire = topo.add_wire(Wire::new(uses, true).ok()?);
    add_band(topo, wire, surface, reversed, order, work);
    Some(())
}

/// The surface a straight cut turned about the axis sweeps, and whether it
/// faces into the material.
fn turned_cut(
    round: &Round,
    origin: Point3,
    up: Vec3,
    radial: Vec3,
    linear: f64,
) -> Option<(FaceSurface, bool)> {
    let (from, to) = (round.arc.from(), round.arc.to());
    // On the axis the cut would end in a point.
    (from.x().min(to.x()) > 10.0 * linear).then_some(())?;
    let out = round.cut_out()?;
    let step = to - from;
    // Leaning by less than rounding over its own length, it is square.
    let square = 1e-3 * linear;
    if step.y().abs() <= square {
        let normal = if out.y() > 0.0 { up } else { -up };
        let at = origin + up * round.centre.y();
        let d = (at - Point3::new(0.0, 0.0, 0.0)).dot(normal);
        return Some((FaceSurface::Plane { normal, d }, false));
    }
    if step.x().abs() <= square {
        let wall = CylindricalSurface::with_ref_dir(origin, up, round.centre.x(), radial).ok()?;
        return Some((FaceSurface::Cylinder(wall), out.x() < 0.0));
    }
    // The cone opens away from its apex.
    let opens = step.y() * step.x() > 0.0;
    let axis = if opens { up } else { -up };
    let apex = origin + up * (from.x() * step.y()).mul_add(-1.0 / step.x(), from.y());
    let lean = step.y().abs().atan2(step.x().abs());
    let cone = ConicalSurface::with_ref_dir(apex, axis, lean, radial).ok()?;
    // Its own normal points away from the axis.
    Some((FaceSurface::Cone(cone), out.x() < 0.0))
}

/// Whether `vertex` stands on the curve of the wall's `seam`.
fn on_seam(topo: &Topology, seam: EdgeId, vertex: VertexId, linear: f64) -> Option<()> {
    let edge = topo.edge(seam).ok()?;
    let start = topo.vertex(edge.start()).ok()?.point();
    let end = topo.vertex(edge.end()).ok()?.point();
    let at = topo.vertex(vertex).ok()?.point();
    let foot = match edge.curve() {
        EdgeCurve::Line => {
            let along = (end - start).normalize().ok()?;
            start + along * (at - start).dot(along)
        }
        EdgeCurve::Circle(circle) => circle.evaluate(circle.project(at)),
        EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    };
    ((foot - at).length() <= linear).then_some(())
}

/// Rounds planned and read, ready to build without the body's borrow.
pub(super) struct Planned {
    orders: Vec<Order>,
    stand: Stand,
}

impl Planned {
    pub(super) fn new(body: &Body<'_>, rounds: Vec<Round>) -> Option<Self> {
        Some(Self {
            orders: orders(body, rounds)?,
            stand: body.stand,
        })
    }
}
