//! Proof that nothing else of the body reaches what a round takes or fills.
//!
//! The faces the round rests against, takes or ends at are settled by the
//! plan. Every other face must be shown clear of the region, exactly where it
//! has a trace in the section and by a hull that holds it elsewhere.
//!
//! The ball must be able to stand where the plan puts it, too. A concave
//! round is filled by a ball that rolls in the air, so material anywhere
//! within the ball is in its way, whether or not the fill reaches it. A
//! convex round is cut from outside, and the ball in the material only draws
//! where the cut ends: a bore or the far side of a plate within the ball
//! changes nothing, and what the round takes is all that must be clear. When
//! the ball rides the end of a face, on either side of the boundary, only
//! that end holds it, so it must fit there whole: an air gap stops one that
//! rides inside the material as material stops one that rides in the air. A
//! concave round trimmed against the face past a smooth end stands with its
//! ball in that face, so it is refused by the same rule.
//!
//! A chamfer has no ball: only what its cut takes or fills must be clear.

use remus_math::vec::{Point3, Vec2, Vec3};
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::body::{Body, Stand};
use super::outline::{Piece, Region, cross};
use super::plan::{Round, Section};
use crate::push_pull::hull_sweep::{FaceHull, edge_hull};

/// Whether `round` provably meets nothing but the faces its plan names.
pub(super) fn proven(body: &Body<'_>, solid: SolidId, round: &Round) -> Option<()> {
    let region = Region {
        pieces: round.outline(),
    };
    let mut settled: Vec<FaceId> = round.sides.iter().flatten().map(|side| side.face).collect();
    for (side, over) in round.landings() {
        let [a, b] = body.beside(over)?;
        let next = if a == side.face { b } else { a };
        // The face the round ends at may leave it only to curl back.
        let (at, _) = body.boundary(over)?;
        let pieces = match body.stand {
            Stand::Upright { .. } => traces(body, next)?,
            Stand::Turned { .. } => vec![body.side(next, over)?.piece],
        };
        pieces
            .iter()
            .all(|piece| !round.arc.recrosses(piece, &[at], 0.1 * body.linear))
            .then_some(())?;
        settled.push(next);
    }
    for (side, end) in round.trimmed() {
        rest_of_side(body, side, side.piece.walk(end.at))?;
    }
    if let Stand::Upright { caps, length, .. } = body.stand {
        for (cap, height) in caps.into_iter().zip([0.0, length]) {
            cap_stands_square(body, cap, height, &region)?;
            rest_of_cap(body, cap, round, &region)?;
        }
        settled.extend(caps);
    }
    // A straight cut has no ball: what it takes or fills is all there is.
    let ball = round
        .arc_radius()
        .filter(|_| !round.convex || round.rides)
        .map(|radius| Ball {
            centre: round.centre,
            radius,
        });
    for face in solid_faces(body.topo, solid).ok()? {
        if !settled.contains(&face) {
            face_clears(body, face, &region)?;
        }
        if let Some(ball) = &ball
            && !ends_of(body).contains(&face)
        {
            ball_clears(body, face, ball)?;
        }
    }
    Some(())
}

/// The faces that end the stretch an upright round runs over: they bound it
/// and do not enter it.
fn ends_of(body: &Body<'_>) -> Vec<FaceId> {
    match body.stand {
        Stand::Upright { caps, .. } => caps.to_vec(),
        Stand::Turned { .. } => Vec::new(),
    }
}

/// The ball in the section, where the plan stands it.
struct Ball {
    centre: Vec2,
    radius: f64,
}

/// Whether `face` provably enters the ball by no more than the tolerance
/// anywhere along the stretch it rolls. What the ball rests against touches
/// it.
fn ball_clears(body: &Body<'_>, face: FaceId, ball: &Ball) -> Option<()> {
    let least = ball.radius - body.linear;
    let off = |piece: &Piece| piece.distance(ball.centre) >= least;
    if let Some(traces) = traces(body, face)
        && traces.iter().all(off)
    {
        return Some(());
    }
    if let Some(within) = within_stretch(body, face)
        && within.iter().all(off)
    {
        return Some(());
    }
    let hull = FaceHull::read(body.topo, face)?;
    let clear = match body.stand {
        Stand::Upright {
            origin, up, length, ..
        } => {
            let (low, high) = spread(hull.points.iter().map(|&at| (at - origin).dot(up)));
            low >= length - body.linear
                || high <= body.linear
                || parts(&flattened(body, &hull.points), ball.centre, least, |_| true)
        }
        Stand::Turned { origin, up } => {
            // On the axis's side of the ball: the distance from the axis is
            // convex, so against a way that leans to the axis the hull is
            // nearest at one of its points.
            let turned = flattened(body, &hull.points);
            let within = parts(&turned, ball.centre, least, |way| way.x() <= 0.0);
            // On the far side: no point is nearer the axis than it is along
            // one level way from it.
            let sum = hull
                .points
                .iter()
                .fold(Vec3::new(0.0, 0.0, 0.0), |sum, &at| sum + (at - origin));
            within
                || (sum - up * sum.dot(up)).normalize().is_ok_and(|level| {
                    let beyond: Vec<Vec2> = hull
                        .points
                        .iter()
                        .map(|&at| Vec2::new((at - origin).dot(level), (at - origin).dot(up)))
                        .collect();
                    parts(&beyond, ball.centre, least, |way| way.x() >= 0.0)
                })
        }
    };
    clear.then_some(())
}

/// What a plane along an upright section's edge holds of `face` between the
/// ends of the stretch: a segment over all of it, or no piece. A face that
/// runs on past an end may be wider there.
fn within_stretch(body: &Body<'_>, face: FaceId) -> Option<Vec<Piece>> {
    let topo = body.topo;
    let Stand::Upright {
        origin, up, length, ..
    } = body.stand
    else {
        return None;
    };
    let [Piece::Segment { from, to }] = traces(body, face)?[..] else {
        return None;
    };
    let along = (to - from).normalize().ok()?;
    let (low, high) = (body.linear, length - body.linear);
    // At any height the face ends on its boundary, so what the boundary
    // reaches between the two ends is all it reaches there.
    let mut reached = Vec::new();
    for id in body.edges_of(face)? {
        let edge = topo.edge(id).ok()?;
        let hull = edge_hull(topo, edge)?;
        let height = |at: Point3| (at - origin).dot(up);
        let (bottom, top) = spread(hull.iter().map(|&at| height(at)));
        if top <= low || bottom >= high {
            continue;
        }
        let straight = matches!(edge.curve(), EdgeCurve::Line) && top > bottom;
        if let ([a, b], true) = (&hull[..], straight) {
            let [t, u] = [low, high]
                .map(|level| ((level - height(*a)) / (height(*b) - height(*a))).clamp(0.0, 1.0));
            reached.extend([t, u].map(|t| *a + (*b - *a) * t));
        } else {
            reached.extend(hull);
        }
    }
    if reached.is_empty() {
        return Some(Vec::new());
    }
    let (first, last) = spread(
        flattened(body, &reached)
            .iter()
            .map(|&at| (at - from).dot(along)),
    );
    Some(vec![Piece::Segment {
        from: from + along * first,
        to: from + along * last,
    }])
}

/// Whether every one of `points` lies `radius` or more from `centre` along
/// one unit way out from it that is `allowed`: a line square to it parts
/// their hull from the circle.
///
/// The four ways along the section's own axes are tried first. The way to
/// the hull's nearest point clears the most, so where that is not allowed,
/// the best of those that lean to one side of the axis only is level with it
/// and is one of the four.
fn parts(points: &[Vec2], centre: Vec2, radius: f64, allowed: impl Fn(Vec2) -> bool) -> bool {
    let lowest = |way: Vec2| {
        points
            .iter()
            .map(|&at| at - centre)
            .min_by(|a, b| a.dot(way).total_cmp(&b.dot(way)))
    };
    let clears =
        |way: Vec2| allowed(way) && lowest(way).is_some_and(|lowest| lowest.dot(way) >= radius);
    if [(0.0, 1.0), (0.0, -1.0), (1.0, 0.0), (-1.0, 0.0)]
        .into_iter()
        .any(|(x, y)| clears(Vec2::new(x, y)))
    {
        return true;
    }
    // The point of the segment from `a` to `b` nearest the centre.
    let nearest = |a: Vec2, b: Vec2| {
        let step = b - a;
        let square = step.dot(step);
        if square > 0.0 {
            a + step * (-a.dot(step) / square).clamp(0.0, 1.0)
        } else {
            a
        }
    };
    let Some(&first) = points.first() else {
        return false;
    };
    // The side of the hull found so far that is nearest the centre.
    let mut side = [first - centre; 2];
    for _ in 0..64 {
        let near = nearest(side[0], side[1]);
        let Ok(way) = near.normalize() else {
            return false;
        };
        if clears(way) {
            return true;
        }
        let Some(next) = lowest(way) else {
            return false;
        };
        let [a, b] = side.map(|end| nearest(end, next));
        side[usize::from(a.length() <= b.length())] = next;
    }
    false
}

/// The least and greatest of `values`.
fn spread(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), at| {
        (low.min(at), high.max(at))
    })
}

impl Round {
    fn arc_radius(&self) -> Option<f64> {
        match self.arc {
            Piece::Arc { radius, .. } => Some(radius),
            Piece::Segment { .. } => None,
        }
    }
}

/// The rest of the boundary of a side the round shortens to `walked` lies
/// beyond where it ends.
fn rest_of_side(body: &Body<'_>, side: &super::plan::Side, walked: f64) -> Option<()> {
    let topo = body.topo;
    let seam_or_known = |id: EdgeId| -> Option<bool> {
        Some(
            id == side.from
                || Some(id) == side.to
                || body
                    .boundary(id)
                    .or_else(|| body.about_axis(id))
                    .is_some_and(|(at, _)| side.piece.walk(at) > walked + body.linear),
        )
    };
    let ends = {
        let edge = topo.edge(side.from).ok()?;
        [edge.start(), edge.end()]
    };
    let upright = matches!(body.stand, Stand::Upright { .. });
    for id in body.edges_of(side.face)? {
        if seam_or_known(id)? {
            continue;
        }
        let edge = topo.edge(id).ok()?;
        let touches = ends.contains(&edge.start()) || ends.contains(&edge.end());
        if touches {
            // The two cap edges of an upright side, or the seam of a turned
            // one, which the round shortens: each must reach past its end.
            for vertex in [edge.start(), edge.end()] {
                let reached = side.piece.walk(body.vertex_flat(vertex)?);
                (ends.contains(&vertex) || reached > walked + body.linear).then_some(())?;
            }
            (edge.start() != edge.end()).then_some(())?;
            continue;
        }
        let hull = edge_hull(topo, edge)?;
        let clear = if upright {
            // Only a flat side has other edges.
            let along = side.piece.leaves()?;
            hull.iter().all(|&at| {
                (body.stand.flat(at) - side.piece.from()).dot(along) > walked + body.linear
            })
        } else {
            let (across, along) = ring_of(&[side.piece.first(walked)]);
            ring_clears(body, &hull, across, along)
        };
        clear.then_some(())?;
    }
    Some(())
}

/// Whether the plane of `cap` holds the region at `height`: the round's own
/// boundary there is drawn square to its edge.
fn cap_stands_square(body: &Body<'_>, cap: FaceId, height: f64, region: &Region) -> Option<()> {
    let FaceSurface::Plane { normal, d } = body.topo.face(cap).ok()?.surface() else {
        return None;
    };
    let unit = normal.normalize().ok()?;
    let d = d / normal.length();
    let within = region.hull().into_iter().all(|at| {
        body.stand.lifted(at, height).is_some_and(|at| {
            let off = (at - Point3::new(0.0, 0.0, 0.0)).dot(unit) - d;
            off.abs() <= body.linear
        })
    });
    within.then_some(())
}

/// The rest of a cap's boundary lies clear of the region.
fn rest_of_cap(body: &Body<'_>, cap: FaceId, round: &Round, region: &Region) -> Option<()> {
    let topo = body.topo;
    let known: Vec<FaceId> = round.sides.iter().flatten().map(|side| side.face).collect();
    let landed: Vec<Vec2> = round
        .ends
        .iter()
        .filter(|end| end.whole)
        .map(|end| end.at)
        .collect();
    for id in body.edges_of(cap)? {
        if body
            .edges
            .faces_for_edge(id)
            .iter()
            .any(|face| known.contains(face))
        {
            continue;
        }
        let piece = cap_edge(body, id);
        let lands = piece.and_then(|piece| {
            landed.iter().find_map(|&at| {
                if (piece.from() - at).length() <= body.linear {
                    Some((piece, at))
                } else if (piece.to() - at).length() <= body.linear {
                    Some((piece.reversed(), at))
                } else {
                    None
                }
            })
        });
        let clear = match (piece, lands) {
            (_, Some((piece, at))) => leaves_clear(round, &piece, at, body.linear)?,
            (Some(piece), None) => region.clears(&piece, body.linear),
            (None, None) => {
                let hull = edge_hull(topo, topo.edge(id).ok()?)?;
                flat_hulls_part(&flattened(body, &hull), region, body.linear)
            }
        };
        clear.then_some(())?;
    }
    Some(())
}

/// Whether `piece`, which starts at the round's landing `at`, runs from it
/// outside the region.
fn leaves_clear(round: &Round, piece: &Piece, at: Vec2, linear: f64) -> Option<bool> {
    let which = usize::from((round.ends[1].at - at).length() <= linear);
    let back = -round.sides[which].last()?.piece.arrives()?;
    let arc = if which == 0 {
        round.arc.leaves()?
    } else {
        -round.arc.arrives()?
    };
    let way = piece.leaves()?;
    let open = cross(back, arc);
    // Between the side taken and the arc: the region itself.
    let within = open.abs() > 1e-9 && cross(back, way) * open > 0.0 && cross(way, arc) * open > 0.0;
    Some(!within && !round.arc.recrosses(piece, &[at], 0.1 * linear))
}

/// A line or circular arc in a plane square to an upright section's edge.
fn cap_edge(body: &Body<'_>, id: EdgeId) -> Option<Piece> {
    let edge = body.topo.edge(id).ok()?;
    let from = body.vertex_flat(edge.start())?;
    let to = body.vertex_flat(edge.end())?;
    match edge.curve() {
        EdgeCurve::Line => Some(Piece::Segment { from, to }),
        EdgeCurve::Circle(circle) => {
            let (Stand::Upright { up, .. } | Stand::Turned { up, .. }) = body.stand;
            let turn = circle.normal().dot(up);
            (turn.abs() > 1.0 - 1e-15).then_some(())?;
            let (t0, t1) = edge.strict_domain().ok()?;
            let centre = body.stand.flat(circle.center());
            let start = from - centre;
            Some(Piece::Arc {
                centre,
                radius: circle.radius(),
                start: start.y().atan2(start.x()),
                sweep: (t1 - t0) * turn.signum(),
            })
        }
        EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => None,
    }
}

fn flattened(body: &Body<'_>, points: &[Point3]) -> Vec<Vec2> {
    points.iter().map(|&at| body.stand.flat(at)).collect()
}

/// Whether a line parts the hull of `points` from the region by more than
/// `margin`.
fn flat_hulls_part(points: &[Vec2], region: &Region, margin: f64) -> bool {
    let own = region.hull();
    let mean = |points: &[Vec2]| {
        let sum = points.iter().fold(Vec2::new(0.0, 0.0), |sum, &at| sum + at);
        #[allow(clippy::cast_precision_loss)]
        let count = points.len() as f64;
        sum * (1.0 / count)
    };
    let mut ways = vec![
        Vec2::new(1.0, 0.0),
        Vec2::new(0.0, 1.0),
        mean(points) - mean(&own),
    ];
    ways.extend(own.windows(2).map(|pair| {
        let along = pair[1] - pair[0];
        Vec2::new(-along.y(), along.x())
    }));
    ways.into_iter()
        .filter_map(|way| way.normalize().ok())
        .any(|way| {
            let range = |points: &[Vec2]| spread(points.iter().map(|at| at.dot(way)));
            let ((low, high), (least, most)) = (range(points), range(&own));
            low - most > margin || least - high > margin
        })
}

/// How far from a turned section's axis, and how high, the `pieces` reach.
fn ring_of(pieces: &[Piece]) -> ((f64, f64), (f64, f64)) {
    let ring: Vec<Vec2> = pieces.iter().flat_map(Piece::hull).collect();
    (
        spread(ring.iter().map(|at| at.x())),
        spread(ring.iter().map(|at| at.y())),
    )
}

/// Whether the hull of `points` provably misses the ring about the section's
/// axis between the distances `near` and `far` from it and the heights `low`
/// and `high`.
fn ring_clears(
    body: &Body<'_>,
    points: &[Point3],
    (near, far): (f64, f64),
    (low, high): (f64, f64),
) -> bool {
    let Stand::Turned { origin, up } = body.stand else {
        return false;
    };
    let flat = flattened(body, points);
    let (bottom, top) = spread(flat.iter().map(|at| at.y()));
    if bottom > high + body.linear || top < low - body.linear {
        return true;
    }
    // Inside the ring: the hull of points nearer the axis stays nearer.
    if flat.iter().all(|at| at.x() < near - body.linear) {
        return true;
    }
    // Outside it: all on the far side of one plane along the axis.
    let sum = points
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |sum, &at| sum + (at - origin));
    (sum - up * sum.dot(up)).normalize().is_ok_and(|way| {
        points
            .iter()
            .all(|&at| (at - origin).dot(way) > far + body.linear)
    })
}

/// Whether `face`, which the plan does not name, provably misses the region.
fn face_clears(body: &Body<'_>, face: FaceId, region: &Region) -> Option<()> {
    let topo = body.topo;
    if let Some(traces) = traces(body, face)
        && traces.iter().all(|piece| region.clears(piece, body.linear))
    {
        return Some(());
    }
    let hull = FaceHull::read(topo, face)?;
    let clear = match body.stand {
        Stand::Upright {
            origin, up, length, ..
        } => {
            let (low, high) = spread(hull.points.iter().map(|&at| (at - origin).dot(up)));
            low > length + body.linear
                || high < -body.linear
                || flat_hulls_part(&flattened(body, &hull.points), region, body.linear)
        }
        Stand::Turned { .. } => {
            let (across, along) = ring_of(&region.pieces);
            ring_clears(body, &hull.points, across, along)
        }
    };
    clear.then_some(())
}

/// Pieces of the section that hold every point of `face`, for a face whose
/// carrier runs along an upright section or about a turned one's axis.
fn traces(body: &Body<'_>, face: FaceId) -> Option<Vec<Piece>> {
    let topo = body.topo;
    if matches!(body.stand, Stand::Turned { .. }) {
        return body.across(face).map(|piece| vec![piece]);
    }
    let edges = body.edges_of(face)?;
    let Stand::Upright { up, length, .. } = body.stand else {
        return None;
    };
    match topo.face(face).ok()?.surface() {
        FaceSurface::Plane { normal, .. } => {
            let out = normal.normalize().ok()?;
            (out.dot(up).abs() * length <= 0.1 * body.linear).then_some(())?;
            let hull = flattened(body, &FaceHull::read(topo, face)?.points);
            let along = up.cross(out);
            let along = body.stand.flat_way(along)?;
            let &first = hull.first()?;
            let (low, high) = hull
                .iter()
                .map(|&at| (at - first).dot(along))
                .fold((0.0_f64, 0.0_f64), |(low, high), at| {
                    (low.min(at), high.max(at))
                });
            Some(vec![Piece::Segment {
                from: first + along * low,
                to: first + along * high,
            }])
        }
        FaceSurface::Cylinder(cylinder) => {
            // Every ruling of the face ends on an arc of its boundary.
            let lean = cylinder.axis().cross(up).length();
            (lean * length <= 0.1 * body.linear).then_some(())?;
            let mut arcs = Vec::new();
            for id in edges {
                let edge = topo.edge(id).ok()?;
                match edge.curve() {
                    EdgeCurve::Circle(_) => arcs.push(cap_edge(body, id)?),
                    EdgeCurve::Line => {
                        let apart =
                            body.vertex_flat(edge.start())? - body.vertex_flat(edge.end())?;
                        (apart.length() <= body.linear).then_some(())?;
                    }
                    EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => return None,
                }
            }
            (!arcs.is_empty()).then_some(arcs)
        }
        FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

impl Stand {
    /// A direction square to an upright section's edge, in the section.
    fn flat_way(&self, way: Vec3) -> Option<Vec2> {
        let Self::Upright { across, over, .. } = *self else {
            return None;
        };
        Vec2::new(way.dot(across), way.dot(over)).normalize().ok()
    }
}
