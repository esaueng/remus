//! Rebuild a body with rounds along one of its caps.
//!
//! Nothing but the cap, the walls at the rounds and the edges between them
//! changes: each rounded edge becomes two, one on the cap and one on its
//! wall, with a band between them, and every corner a crease the band shares
//! with the next band or with the wall that cuts it.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_blend::BlendFaceOrigins;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::NurbsCurve;
use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec2};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, face_wires, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::corner::{Corner, Meeting};
use super::read::{Cap, Shape, Side, left};

/// A corner of the cap as the rounds leave it.
struct Turned {
    /// On the upright, one radius off the cap.
    foot: VertexId,
    /// On the cap.
    head: VertexId,
    /// From `foot` to `head`.
    crease: EdgeId,
    /// The wall the crease is cut by, when only one side is rounded.
    wall: Option<FaceId>,
}

#[derive(Default)]
struct Work {
    corners: DetHashMap<VertexId, Turned>,
    /// The edge that takes another's place in one face.
    swapped: DetHashMap<(FaceId, EdgeId), EdgeId>,
    /// The edge that takes another's place in every face.
    recut: DetHashMap<EdgeId, EdgeId>,
}

/// Build the rounds. `None` when a crease cannot be carried exactly enough or
/// the body's boundary is not what the cap was read as.
pub(super) fn built(
    topo: &mut Topology,
    solid: SolidId,
    cap: &Cap,
    radius: f64,
    linear: f64,
) -> Option<(SolidId, BlendFaceOrigins)> {
    let mut work = Work::default();
    for side in &cap.sides {
        if let Some(corner) = side.corners[1] {
            let turned = turned(topo, cap, side, corner, radius, linear)?;
            work.corners.insert(side.ends[1], turned);
        }
    }
    let mut bands = Vec::new();
    for side in &cap.sides {
        if side.named {
            bands.push((band(topo, cap, side, radius, linear, &mut work)?, side.wall));
        } else if side.corners.iter().any(Option::is_some) {
            let ends = [0, 1].map(|end| {
                side.corners[end].and_then(|_| Some(work.corners.get(&side.ends[end])?.head))
            });
            let ends = if side.with { ends } else { [ends[1], ends[0]] };
            let cut = recut(topo, side.edge, ends)?;
            work.recut.insert(side.edge, cut);
        }
    }
    for (vertex, &upright) in &cap.uprights {
        let foot = Some(work.corners.get(vertex)?.foot);
        let edge = topo.edge(upright).ok()?;
        let ends = if edge.start() == *vertex {
            [foot, None]
        } else {
            [None, foot]
        };
        // An upright between two caps is cut at one end only.
        (!work.recut.contains_key(&upright)).then_some(())?;
        let cut = recut(topo, upright, ends)?;
        work.recut.insert(upright, cut);
    }

    let faces = solid_faces(topo, solid).ok()?;
    let mut image: DetHashMap<FaceId, FaceId> = DetHashMap::default();
    let mut survived = Vec::with_capacity(faces.len());
    for face in faces {
        let to = rewritten(topo, face, &work)?;
        image.insert(face, to);
        survived.push((face, to));
    }
    let solid = assembled(topo, solid, cap.face, &image, &bands)?;
    let uses = edge_to_face_map(topo, solid).ok()?;
    uses.values().all(|faces| faces.len() == 2).then_some(())?;
    let origins = BlendFaceOrigins {
        survived,
        deleted: Vec::new(),
        created: bands
            .into_iter()
            .map(|(band, wall)| (band, vec![cap.face, wall]))
            .collect(),
        created_unattributed: Vec::new(),
    };
    Some((solid, origins))
}

fn assembled(
    topo: &mut Topology,
    solid: SolidId,
    cap: FaceId,
    image: &DetHashMap<FaceId, FaceId>,
    bands: &[(FaceId, FaceId)],
) -> Option<SolidId> {
    let source = topo.solid(solid).ok()?;
    let shells: Vec<_> = std::iter::once(source.outer_shell())
        .chain(source.inner_shells().iter().copied())
        .collect();
    let mut made = Vec::with_capacity(shells.len());
    for id in shells {
        let own = topo.shell(id).ok()?.faces().to_vec();
        let mut faces = own
            .iter()
            .map(|face| image.get(face).copied())
            .collect::<Option<Vec<_>>>()?;
        if own.contains(&cap) {
            faces.extend(bands.iter().map(|&(band, _)| band));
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

/// The corner after `side`, with its two new vertices and the crease.
fn turned(
    topo: &mut Topology,
    cap: &Cap,
    side: &Side,
    corner: Corner,
    radius: f64,
    linear: f64,
) -> Option<Turned> {
    let next = &cap.sides[side.beside[1]];
    let vertex = next.start;
    let source = topo.vertex(side.ends[1]).ok()?;
    let (foot, loose) = (source.point() + cap.rise * radius, source.tolerance());
    let head = cap.lifted(vertex + corner.at(radius)?, 0.0);
    let foot = topo.add_vertex(Vertex::new(foot, loose.max(linear)));
    let head = topo.add_vertex(Vertex::new(head, linear));
    let (curve, domain) = crease(cap, corner, vertex, radius, linear)?;
    let crease = trimmed(topo, foot, head, curve, domain)?;
    Some(Turned {
        foot,
        head,
        crease,
        wall: match corner.meeting {
            Meeting::Smooth | Meeting::Mitre => None,
            Meeting::CutByNext => Some(next.wall),
            Meeting::CutByPrevious => Some(side.wall),
        },
    })
}

/// The crease over a corner, from the upright to the cap, over the angle the
/// ball's contact turns through: at angle `s` it stands `r(1 − cos s)` into
/// the cap and `r(1 − sin s)` off it.
fn crease(
    cap: &Cap,
    corner: Corner,
    vertex: Vec2,
    radius: f64,
    linear: f64,
) -> Option<(EdgeCurve, (f64, f64))> {
    let [first, second] = corner.traces;
    let square = first.inward.dot(second.inward).abs() <= 1e-12;
    // The crossing stands at `w` times one vector where both edges are
    // straight, where one section stands for both rounds, and where a
    // straight wall cuts an arc along its radius.
    let slope = match corner.meeting {
        Meeting::Smooth => Some(corner.shared()),
        Meeting::CutByNext if square && second.curvature == 0.0 => Some(first.inward),
        Meeting::CutByPrevious if square && first.curvature == 0.0 => Some(second.inward),
        _ if first.curvature == 0.0 && second.curvature == 0.0 => Some(corner.at(1.0)?),
        _ => None,
    };
    let Some(slope) = slope else {
        let curve = fitted(cap, corner, vertex, radius, linear)?;
        return Some((EdgeCurve::NurbsCurve(curve), (0.0, FRAC_PI_2)));
    };
    // `centre − slope·r·cos s − rise·r·sin s`: an ellipse on the upright and
    // the cap's diagonal, a circle where the slope is one.
    let centre = cap.lifted(vertex + slope * radius, radius);
    let long = slope.length();
    let along = (cap.across * slope.x() + cap.over * slope.y()) * (-1.0 / long);
    let normal = along.cross(-cap.rise);
    let curve = if (long - 1.0).abs() * radius <= 1e-3 * linear {
        EdgeCurve::Circle(Circle3D::new_with_ref(centre, normal, radius, along).ok()?)
    } else {
        (long > 1.0).then_some(())?;
        EdgeCurve::Ellipse(
            Ellipse3D::new_with_ref(centre, normal, long * radius, radius, along).ok()?,
        )
    };
    Some((curve, (0.0, FRAC_PI_2)))
}

/// A crease with no closed form as a curve: a quintic that keeps the crease's
/// place, direction and bend at every knot, with knots added until it lies
/// on both of its surfaces between them.
fn fitted(cap: &Cap, corner: Corner, vertex: Vec2, radius: f64, linear: f64) -> Option<NurbsCurve> {
    const MOST: u32 = 256;
    let close = (1e-9 * radius).clamp(1e-3 * linear, 1e-1 * linear);
    let lifted = |at: Vec2, height: f64| cap.lifted(vertex + at, height);
    let state = |s: f64| -> Option<[Point3; 3]> {
        let (sin, cos) = s.sin_cos();
        let [p, first, second] = corner.motion(radius * (1.0 - cos), radius * sin, radius * cos)?;
        // Derivatives as points about the plan's origin, to stay in one frame.
        Some([
            lifted(p, radius * (1.0 - sin)),
            cap.lifted(first, -radius * cos),
            cap.lifted(second, radius * sin),
        ])
    };
    let mut spans = 4;
    while spans <= MOST {
        let h = FRAC_PI_2 / f64::from(spans);
        let mut states = Vec::new();
        for knot in 0..=spans {
            let [at, first, second] = state(h * f64::from(knot))?;
            states.push((at, first - cap.origin, second - cap.origin));
        }
        let mut points = Vec::new();
        let mut knots = vec![0.0; 6];
        for (index, &(at, first, second)) in states.iter().enumerate() {
            let bend = second * (h * h / 20.0);
            let (out, two) = (first * (h / 5.0), first * (2.0 * h / 5.0));
            if index == 0 {
                points.extend([at, at + out, at + two + bend]);
            } else if index == states.len() - 1 {
                points.extend([at - two + bend, at - out, at]);
            } else {
                points.extend([at - two + bend, at - bend, at + two + bend]);
                #[allow(clippy::cast_precision_loss)]
                knots.extend([h * index as f64; 3]);
            }
        }
        knots.extend([FRAC_PI_2; 6]);
        let weights = vec![1.0; points.len()];
        let curve = NurbsCurve::new(5, knots, points, weights).ok()?;
        let base = cap.lifted(vertex, 0.0);
        let off = |s: f64| -> f64 {
            let from = curve.evaluate(s) - base;
            let p = Vec2::new(cap.across.dot(from), cap.over.dot(from));
            let height = cap.rise.dot(from);
            let to_band = |inset: f64| (radius - inset).hypot(radius - height) - radius;
            let insets = corner.traces.map(|trace| trace.inset(p));
            let offs = match corner.meeting {
                Meeting::Smooth | Meeting::Mitre => insets.map(to_band),
                Meeting::CutByNext => [to_band(insets[0]), insets[1]],
                Meeting::CutByPrevious => [insets[0], to_band(insets[1])],
            };
            offs[0].abs().max(offs[1].abs())
        };
        let on = (0..spans * 8)
            .map(|index| off(h * (f64::from(index) + 0.5) / 8.0))
            .all(|off| off <= close);
        if on {
            return Some(curve);
        }
        spans *= 2;
    }
    None
}

/// An edge from `start` to `end` over `domain` of `curve`, checked against
/// both.
fn trimmed(
    topo: &mut Topology,
    start: VertexId,
    end: VertexId,
    curve: EdgeCurve,
    domain: (f64, f64),
) -> Option<EdgeId> {
    let at = [start, end].map(|vertex| topo.vertex(vertex).ok());
    let [Some(from), Some(to)] = at else {
        return None;
    };
    for (vertex, t) in [(from, domain.0), (to, domain.1)] {
        let on = curve.evaluate_with_endpoints(t, from.point(), to.point());
        ((on - vertex.point()).length() <= vertex.tolerance()).then_some(())?;
    }
    let line = matches!(curve, EdgeCurve::Line);
    let mut edge = Edge::new(start, end, curve);
    if !line {
        edge.set_trim(Some(domain));
    }
    Some(topo.add_edge(edge))
}

/// `id` on its own curve with new ends where given.
fn recut(topo: &mut Topology, id: EdgeId, ends: [Option<VertexId>; 2]) -> Option<EdgeId> {
    let edge = topo.edge(id).ok()?.clone();
    let start = ends[0].unwrap_or_else(|| edge.start());
    let end = ends[1].unwrap_or_else(|| edge.end());
    let domain = match edge.curve() {
        EdgeCurve::Line => (0.0, 1.0),
        EdgeCurve::Circle(circle) => {
            let (t0, t1) = edge.strict_domain().ok()?;
            // An end slides by less than a half turn, either way.
            let slid = |vertex: Option<VertexId>, t: f64| -> Option<f64> {
                let Some(vertex) = vertex else {
                    return Some(t);
                };
                let to = circle.project(topo.vertex(vertex).ok()?.point());
                Some(t + (to - t + PI).rem_euclid(TAU) - PI)
            };
            let (from, to) = (slid(ends[0], t0)?, slid(ends[1], t1)?);
            ((to - from) * (t1 - t0) > 0.0).then_some(())?;
            (from, to)
        }
        EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    };
    let cut = trimmed(topo, start, end, edge.curve().clone(), domain)?;
    if let Some(tolerance) = edge.tolerance() {
        topo.edge_mut(cut)
            .ok()?
            .set_tolerance(Some(tolerance))
            .ok()?;
    }
    Some(cut)
}

/// The band along `side`, and its two edges in the cap and the wall.
fn band(
    topo: &mut Topology,
    cap: &Cap,
    side: &Side,
    radius: f64,
    linear: f64,
    work: &mut Work,
) -> Option<FaceId> {
    let [from, to] = [
        work.corners.get(&side.ends[0])?,
        work.corners.get(&side.ends[1])?,
    ];
    let (low, high) = ([from.foot, to.foot], [from.head, to.head]);
    let creases = [from.crease, to.crease];
    let contact = |topo: &mut Topology, ends: [VertexId; 2], inset: f64, height: f64| {
        let ends = if side.with { ends } else { [ends[1], ends[0]] };
        let (curve, domain) = match side.shape {
            Shape::Straight { .. } => (EdgeCurve::Line, (0.0, 1.0)),
            Shape::Round {
                centre,
                from,
                sweep,
                ..
            } => {
                // Run as the edge is: about the cap's plan or against it.
                let turning = if (sweep > 0.0) == side.with {
                    1.0
                } else {
                    -1.0
                };
                let (sin, cos) = from.sin_cos();
                let reference = cap.across * cos + cap.over * sin;
                let circle = Circle3D::new_with_ref(
                    cap.lifted(centre, height),
                    cap.across.cross(cap.over) * turning,
                    side.shape.speed(inset),
                    reference,
                )
                .ok()?;
                let middle = side.point(0.5 * sweep.abs(), inset);
                let middle = circle.project(cap.lifted(middle, height));
                let near = |vertex: VertexId| -> Option<f64> {
                    let at = circle.project(topo.vertex(vertex).ok()?.point());
                    Some(at - middle)
                };
                // The arc holds its middle and is less than a whole turn.
                let before = (near(ends[0])?).rem_euclid(TAU) - TAU;
                let after = (near(ends[1])?).rem_euclid(TAU);
                (after - before < TAU).then_some(())?;
                (EdgeCurve::Circle(circle), (middle + before, middle + after))
            }
            Shape::Other => return None,
        };
        trimmed(topo, ends[0], ends[1], curve, domain)
    };
    let on_wall = contact(topo, low, 0.0, radius)?;
    let on_cap = contact(topo, high, radius, 0.0)?;
    work.swapped.insert((cap.face, side.edge), on_cap);
    work.swapped.insert((side.wall, side.edge), on_wall);

    let surface = match side.shape {
        Shape::Straight { along, .. } => {
            let direction = cap.across * along.x() + cap.over * along.y();
            // The seam stands on the far side of the ball from the band.
            let inward = left(along);
            let across = cap.across * inward.x() + cap.over * inward.y();
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(
                    cap.lifted(side.point(0.0, radius), radius),
                    direction,
                    radius,
                    across + cap.rise,
                )
                .ok()?,
            )
        }
        Shape::Round { centre, sweep, .. } => {
            let major = side.shape.speed(radius);
            (major > linear).then_some(())?;
            // Seamed opposite the band's middle, and about an axis from the
            // wall to the cap, so the band stands in one quarter of the tube.
            let away = centre - side.point(0.5 * sweep.abs(), radius);
            FaceSurface::Torus(
                ToroidalSurface::with_axis_and_ref_dir(
                    cap.lifted(centre, radius),
                    major,
                    radius,
                    -cap.rise,
                    cap.across * away.x() + cap.over * away.y(),
                )
                .ok()?,
            )
        }
        Shape::Other => return None,
    };
    // About the ball's outward normal the band runs along its wall as the cap
    // did, up the last crease, back along the cap and down the first; seen
    // from the material's side of a filled round, the other way.
    let forward = [
        OrientedEdge::new(on_wall, side.with),
        OrientedEdge::new(creases[1], true),
        OrientedEdge::new(on_cap, !side.with),
        OrientedEdge::new(creases[0], false),
    ];
    let uses = if cap.convex {
        forward.to_vec()
    } else {
        forward
            .iter()
            .rev()
            .map(|used| OrientedEdge::new(used.edge(), !used.is_forward()))
            .collect()
    };
    let wire = topo.add_wire(Wire::new(uses, true).ok()?);
    let mut face = Face::new(wire, Vec::new(), surface);
    face.set_reversed(!cap.convex);
    Some(topo.add_face(face))
}

/// `face` with its boundaries as the rounds leave them, or itself.
fn rewritten(topo: &mut Topology, face: FaceId, work: &Work) -> Option<FaceId> {
    let source = topo.face(face).ok()?.clone();
    let mut wires = Vec::new();
    let mut any = false;
    for id in face_wires(topo, face).ok()? {
        let uses = topo.wire(id).ok()?.edges().to_vec();
        let mut changed = false;
        let left: Vec<OrientedEdge> = uses
            .iter()
            .map(|used| {
                let edge = used.edge();
                work.swapped
                    .get(&(face, edge))
                    .or_else(|| work.recut.get(&edge))
                    .map_or(*used, |&to| {
                        changed = true;
                        OrientedEdge::new(to, used.is_forward())
                    })
            })
            .collect();
        if !changed {
            wires.push(id);
            continue;
        }
        any = true;
        // A wall that cuts a round is left open between its upright and its
        // edge on the cap: the crease closes it.
        let ends = |used: &OrientedEdge| -> Option<(VertexId, VertexId)> {
            let edge = topo.edge(used.edge()).ok()?;
            Some((used.oriented_start(edge), used.oriented_end(edge)))
        };
        let mut closed = Vec::with_capacity(left.len() + 2);
        for (index, used) in left.iter().enumerate() {
            closed.push(*used);
            let (_, end) = ends(used)?;
            let (start, _) = ends(&left[(index + 1) % left.len()])?;
            if start == end {
                continue;
            }
            let crease = work.corners.values().find_map(|turned| {
                (turned.wall == Some(face)).then_some(())?;
                if (turned.foot, turned.head) == (end, start) {
                    Some(OrientedEdge::new(turned.crease, true))
                } else if (turned.head, turned.foot) == (end, start) {
                    Some(OrientedEdge::new(turned.crease, false))
                } else {
                    None
                }
            })?;
            closed.push(crease);
        }
        wires.push(topo.add_wire(Wire::new(closed, true).ok()?));
    }
    if !any {
        return Some(face);
    }
    let mut wires = wires.into_iter();
    let mut made = Face::new(wires.next()?, wires.collect(), source.surface().clone());
    made.set_reversed(source.is_reversed());
    let made = topo.add_face(made);
    remus_blend::carry_unchanged_uses(topo, face, made).ok()?;
    Some(made)
}
