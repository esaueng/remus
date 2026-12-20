//! A ridge that runs up onto the crease where two earlier rounds of one
//! radius meet with their axes crossing: a box's two top edges rounded with
//! a mitre, then the upright under the mitre rounded after them.
//!
//! The ball touches both rounds from inside, so its centre stays `R − r`
//! from both axes, and its path is the crease scaled by `(R − r) / R` about
//! the point `O` where the axes cross: the distance to a line through `O`
//! scales with the homothety. Each section then has a closed form. For the
//! crease point `X` the ball's centre is `O + (X − O)(R − r)/R`, and it
//! touches round `k` along that round's normal at `X`, `R` out from the axis
//! beside the centre. Those normals are square to the centre's path, so the
//! section's arc lies in the plane they span.
//!
//! The walker solves each section in the plane square to the spine at the
//! crease instead. The true section's plane is parallel to that one but
//! offset from it, so the walked circle cuts into the rounds. As `r` nears
//! `R` the true contacts move `R / (R − r)` times as far as the centre, and
//! the cut grows with them. So the march here stops at the chain vertex
//! where the crease starts, and the closed form lays the rest of the
//! sections down.
//!
//! Both sides may hand over to the rounds there (a box's square top
//! corner), or one side may reach its round earlier: when one wall leans,
//! one round touches its wall higher than the other, and the chain runs
//! down a straight upright between two planar walls, along that round's
//! section by the other wall, and into the crease. The walker's section
//! plane is not the true one on that section either, so the march stops
//! where the upright ends and lays the rest down in closed form: the ball
//! rolls on between the two walls until it reaches the higher round, then
//! about that round's axis on it and the other wall until it reaches the
//! lower round, where the crease starts.
//!
//! Those sections cost a few evaluations each, not a walker's solve, so
//! they are laid down closer than the walker lays its own (see
//! [`CLOSED_FORM_SAG`]).
//!
//! A ball of the rounds' radius or larger cannot roll on. At `R` it is the
//! rounds' common canal sphere about `O`, which the rolling-ball engine
//! builds exactly as the corner's octant; beyond `R` no ball touches either
//! round from inside. This route refuses both as a cliff.

use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};

use super::{MAX_SAG, MAX_STEP_FRACTION, MAX_TURN, March, MarchContext, Ridge, RunOut, Side};
use crate::BlendError;
use crate::rail_chain::{SupportSeam, shared_vertex, turn};
use crate::section::CircSection;
use crate::spine::Spine;
use crate::walker::section_arc;

/// The part of the walker's [`MAX_SAG`] that the band laid down in closed
/// form along the crease may sag off the true blend between stations, at
/// its contacts and across its sections' arcs.
///
/// The band is linear between stations, so on every span its contacts' chords
/// lie inside the rounds and its arcs inside the ball: the errors do not
/// cancel along the crease, they add up over the quarter turn the contacts
/// sweep round each round, and the gap the chords leave against the rounds'
/// trims enters every measurement of the result. The walker's bound weighs
/// that against a solve per section; these sections are closed form, so
/// they are spaced at half its step, a quarter of its sag (a ball just under
/// the rounds' radius came out 2.1e-3 short of the volume its balls keep at
/// the walker's sag, 5e-4 at this one).
const CLOSED_FORM_SAG: f64 = 0.25;

/// The two rounds the ridge ends on, and where it reaches them.
pub(super) struct Crease {
    /// Where the rounds' axes cross.
    origin: Point3,
    /// Each side's round axis (unit), in side order.
    axes: [Vec3; 2],
    /// The rounds' common radius.
    radius: f64,
    /// The first side's round, named when the ball does not fit.
    face: FaceId,
    /// March distance of the chain vertex where the crease starts.
    joint: f64,
    /// Where one side reaches its round before the crease.
    early: Option<Early>,
}

/// A crease one side reaches its round before: the chain runs down a
/// straight upright between two planar walls, then along that round's
/// section by the other side's wall.
struct Early {
    /// The side that reaches its round first.
    side: usize,
    /// March distance of the chain vertex where the upright ends.
    upright_end: f64,
    /// Each side's wall (unit normal, offset), in side order.
    walls: [(Vec3, f64); 2],
}

/// The crossed crease a ridge runs out on, or `None` when it does not end on
/// one.
///
/// It ends on one when its last edge, in march order, is the crease between
/// one side's last face and the other's, both faces are cylinders of one
/// radius, their axes cross, the edge lies on both cylinders, and each side
/// reaches its round at the vertex where the edge starts or, for one side
/// only and on a concave ridge only, along the edge before it (the round's
/// section by the other side's wall, which that wall hands over to the
/// other round there). The ball
/// rolls inside both rounds: a convex ridge's rounds hold the material
/// inside them (a box's rounded edges), a concave ridge's hold the air (the
/// room around such a box).
///
/// # Errors
///
/// Returns a topology lookup's error.
pub(super) fn locate(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    ridge: &Ridge,
    spine: &Spine,
) -> Result<Option<Crease>, BlendError> {
    if ridge.run_out != RunOut::AtEnd {
        return Ok(None);
    }
    let edges = spine.edges();
    let count = edges.len();
    if count < 2 || ridge.sides.iter().any(|side| side.faces.len() < 2) {
        return Ok(None);
    }
    let (last, before) = if ridge.reversed {
        (edges[0], edges[1])
    } else {
        (edges[count - 1], edges[count - 2])
    };
    let faces = [0, 1].map(|k| ridge.sides[k].faces[ridge.sides[k].faces.len() - 1]);
    let on_last = adjacency.faces_for_edge(last);
    if on_last.len() != 2 || faces.iter().any(|face| !on_last.contains(face)) {
        return Ok(None);
    }
    let on_before = adjacency.faces_for_edge(before);
    let on_round = [0, 1].map(|k| on_before.contains(&faces[k]));
    let early = match on_round {
        [false, false] => None,
        [true, true] => return Ok(None),
        // Only the room's leaning upright (a concave ridge) is qualified to
        // reach its round early; a convex one keeps the routes it had.
        _ if !ridge.concave => return Ok(None),
        _ => {
            let side = usize::from(on_round[1]);
            let Some(early) = early_round(topo, adjacency, ridge, spine, side)? else {
                return Ok(None);
            };
            Some(early)
        }
    };
    let mut cylinders = Vec::with_capacity(2);
    for face in faces {
        let face = topo.face(face)?;
        let FaceSurface::Cylinder(cylinder) = face.surface() else {
            return Ok(None);
        };
        if face.is_reversed() != ridge.concave {
            return Ok(None);
        }
        cylinders.push(cylinder.clone());
    }
    let linear = remus_math::tolerance::Tolerance::new().linear;
    let radius = cylinders[0].radius();
    if (radius - cylinders[1].radius()).abs() > linear {
        return Ok(None);
    }
    let axes = [cylinders[0].axis(), cylinders[1].axis()];
    let Some(origin) = crossing([cylinders[0].origin(), cylinders[1].origin()], axes, linear)
    else {
        return Ok(None);
    };
    let length = spine.length();
    let joint_station = if ridge.reversed {
        spine.edge_entry_station(1)
    } else {
        spine.edge_entry_station(count - 1)
    };
    let Some(joint_station) = joint_station else {
        return Ok(None);
    };
    let joint = if ridge.reversed {
        length - joint_station
    } else {
        joint_station
    };
    // The edge where the sides hand over starts at a vertex of the chain.
    shared_vertex(topo, before, last)?;
    let crease = Crease {
        origin,
        axes,
        radius,
        face: faces[0],
        joint,
        early,
    };
    // The crease lies on both rounds, so the homothety holds along it.
    for i in 0..=8 {
        let d = (length - joint).mul_add(f64::from(i) / 8.0, joint);
        let x = spine.evaluate(topo, station(ridge, length, d))?;
        for k in 0..2 {
            if ((x - crease.foot(k, x)).length() - radius).abs() > 10.0 * linear {
                return Ok(None);
            }
        }
    }
    Ok(Some(crease))
}

/// The upright and walls of a crease that side `side` reaches its round
/// before, or `None` when the chain is not one.
///
/// The edge before the crease must lie between that side's round and the
/// other side's wall, and the edge before that must be a straight upright
/// between the two sides' walls, both planes: the faces each side has just
/// before its round.
///
/// # Errors
///
/// Returns a topology lookup's error.
fn early_round(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    ridge: &Ridge,
    spine: &Spine,
    side: usize,
) -> Result<Option<Early>, BlendError> {
    let edges = spine.edges();
    let count = edges.len();
    if count < 3 {
        return Ok(None);
    }
    let walls = [0, 1].map(|k| {
        let faces = &ridge.sides[k].faces;
        faces[faces.len() - 2]
    });
    let (before, upright) = if ridge.reversed {
        (edges[1], edges[2])
    } else {
        (edges[count - 2], edges[count - 3])
    };
    let on_before = adjacency.faces_for_edge(before);
    let on_upright = adjacency.faces_for_edge(upright);
    if on_before.len() != 2
        || !on_before.contains(&walls[1 - side])
        || on_upright.len() != 2
        || walls.iter().any(|wall| !on_upright.contains(wall))
        || !matches!(topo.edge(upright)?.curve(), EdgeCurve::Line)
    {
        return Ok(None);
    }
    let mut planes = [(Vec3::new(0.0, 0.0, 0.0), 0.0); 2];
    for (plane, &wall) in planes.iter_mut().zip(&walls) {
        let FaceSurface::Plane { normal, d } = topo.face(wall)?.surface() else {
            return Ok(None);
        };
        let Ok(unit) = normal.normalize() else {
            return Ok(None);
        };
        *plane = (unit, d / normal.length());
    }
    // The upright ends where the edge before the crease starts.
    let length = spine.length();
    let station = if ridge.reversed {
        spine.edge_entry_station(2)
    } else {
        spine.edge_entry_station(count - 2)
    };
    let Some(station) = station else {
        return Ok(None);
    };
    Ok(Some(Early {
        side,
        upright_end: if ridge.reversed {
            length - station
        } else {
            station
        },
        walls: planes,
    }))
}

/// The spine station of march distance `d`.
fn station(ridge: &Ridge, length: f64, d: f64) -> f64 {
    if ridge.reversed { length - d } else { d }
}

/// The point where two lines cross, when they are not parallel and pass
/// within `tolerance` of each other.
fn crossing(origins: [Point3; 2], axes: [Vec3; 2], tolerance: f64) -> Option<Point3> {
    let normal = axes[0].cross(axes[1]);
    let square = normal.dot(normal);
    if square < 1e-12 {
        return None;
    }
    let between = origins[1] - origins[0];
    let along = |k: usize| between.cross(axes[1 - k]).dot(normal) / square;
    let points = [
        origins[0] + axes[0] * along(0),
        origins[1] + axes[1] * along(1),
    ];
    if (points[1] - points[0]).length() > tolerance {
        return None;
    }
    Some(Point3::new(
        f64::midpoint(points[0].x(), points[1].x()),
        f64::midpoint(points[0].y(), points[1].y()),
        f64::midpoint(points[0].z(), points[1].z()),
    ))
}

impl Crease {
    /// Refuse a ball that is not smaller than the rounds, less the linear
    /// tolerance, as a cliff reported at `edge`.
    ///
    /// # Errors
    ///
    /// [`BlendError::CliffEncountered`] for such a ball.
    pub(super) fn admit(&self, ball: f64, edge: EdgeId) -> Result<(), BlendError> {
        let linear = remus_math::tolerance::Tolerance::new().linear;
        if ball >= self.radius - linear {
            return Err(BlendError::CliffEncountered {
                edge,
                face: self.face,
                requested_radius: ball,
                available_radius: self.radius,
                margin_only: ball < self.radius,
            });
        }
        Ok(())
    }

    /// The foot of `point` on round `k`'s axis.
    fn foot(&self, k: usize, point: Point3) -> Point3 {
        self.origin + self.axes[k] * self.axes[k].dot(point - self.origin)
    }

    /// The ball of radius `ball` whose section passes through the crease
    /// point `x`: its centre and its contact on each round.
    fn ball_at(&self, x: Point3, ball: f64) -> Option<(Point3, [Point3; 2])> {
        let centre = self.origin + (x - self.origin) * ((self.radius - ball) / self.radius);
        let mut contacts = [centre; 2];
        for (k, contact) in contacts.iter_mut().enumerate() {
            let normal = (x - self.foot(k, x)).normalize().ok()?;
            *contact = self.foot(k, centre) + normal * self.radius;
        }
        Some((centre, contacts))
    }

    /// Whether one side reaches its round before the crease starts: the
    /// chain runs down a straight upright between two walls, one of which
    /// leans.
    pub(super) const fn leans(&self) -> bool {
        self.early.is_some()
    }

    /// The march: walked up to the vertex where the crease starts (or, when
    /// one side reaches its round first, where the upright ends), then laid
    /// down in closed form to the run-out vertex.
    /// A failed handover must decline this route. Walking straight through
    /// the qualified crease would cut into the two supports.
    pub(super) fn march(
        &self,
        context: &MarchContext<'_>,
        ball: f64,
        size: f64,
        run: impl Fn(&MarchContext<'_>) -> Result<March, BlendError>,
    ) -> Result<March, BlendError> {
        let ridge = context.ridge;
        let upto = Ridge {
            sides: [0, 1].map(|k| {
                let side = &ridge.sides[k];
                let kept = side.faces.len() - 1;
                Side {
                    faces: side.faces[..kept].to_vec(),
                    seams: side.seams[..kept - 1]
                        .iter()
                        .map(|seam| SupportSeam {
                            next: seam.next,
                            edge: seam.edge,
                        })
                        .collect(),
                }
            }),
            concave: ridge.concave,
            reversed: ridge.reversed,
            run_out: RunOut::Neither,
        };
        let surfaces = [0, 1].map(|k| context.sides[k][..context.sides[k].len() - 1].to_vec());
        let mut march = run(&MarchContext {
            ridge: &upto,
            sides: &surfaces,
            span: self
                .early
                .as_ref()
                .map_or(self.joint, |early| early.upright_end),
            ..*context
        })?;
        let rounds = [0, 1].map(|k| context.sides[k][context.sides[k].len() - 1]);
        let exact = self.section(context, rounds, ball, self.joint)?;
        if let Some(early) = &self.early {
            let walked = march.sections.len() - 1;
            let (tail, reached) = self.early_tail(
                context,
                early,
                rounds,
                ball,
                size,
                &march.sections[walked],
                &exact,
            )?;
            march.sections.extend(tail);
            march.switches[early.side].push(walked + reached);
            march.switches[1 - early.side].push(march.sections.len() - 1);
        } else {
            let at = march.sections.len() - 1;
            let walked = &march.sections[at];
            if let Some(residual) = handover_error(walked, &exact, size) {
                return Err(BlendError::WalkingFailure {
                    edge: context.spine.edges()[0],
                    t: exact.t,
                    residual,
                });
            }
            for switches in &mut march.switches {
                switches.push(at);
            }
        }
        march
            .sections
            .extend(self.sections(context, rounds, ball, size, exact)?);
        Ok(march)
    }

    /// The sections after `walked`, the walked ball where the upright ends,
    /// up to and with `exact`, the ball where the crease starts, and how many
    /// of them lead up to the ball that reaches the early side's round (none
    /// when `walked` already touches it), which is the last of those.
    ///
    /// The ball rolls on between the two walls, its centre along their
    /// offsets' line, until it lies `R − ball` from the early round's axis;
    /// then on that round and the other wall, its centre `ball` off the
    /// wall and `R − ball` from the axis, about the axis until it is
    /// `exact`.
    ///
    /// # Errors
    ///
    /// [`BlendError::WalkingFailure`] when `walked` or `exact` is not on
    /// that path, or the path does not reach the round onward.
    #[allow(clippy::too_many_arguments)]
    fn early_tail(
        &self,
        context: &MarchContext<'_>,
        early: &Early,
        rounds: [&dyn ParametricSurface; 2],
        ball: f64,
        size: f64,
        walked: &CircSection,
        exact: &CircSection,
    ) -> Result<(Vec<CircSection>, usize), BlendError> {
        let failure = |residual: f64| BlendError::WalkingFailure {
            edge: context.spine.edges()[0],
            t: exact.t,
            residual,
        };
        let join = 1e-5 * size.max(1.0);
        let at = |point: Point3| Vec3::new(point.x(), point.y(), point.z());
        // Each wall's normal toward the ball, and the level of its offset.
        let walls = early.walls.map(|(normal, d)| {
            let (normal, d) = if normal.dot(at(walked.center)) < d {
                (-normal, -d)
            } else {
                (normal, d)
            };
            (normal, d + ball)
        });
        for &(normal, level) in &walls {
            let gap = (normal.dot(at(walked.center)) - level).abs();
            if gap > join {
                return Err(failure(gap));
            }
        }
        let side = early.side;
        let axis = self.axes[side];
        let inner = self.radius - ball;
        // Along the line both offsets share, onward.
        let line = walls[0]
            .0
            .cross(walls[1].0)
            .normalize()
            .map_err(|_| failure(f64::NAN))?;
        let line = if line.dot(exact.center - walked.center) < 0.0 {
            -line
        } else {
            line
        };
        // The round is tangent to the early side's wall, so the line runs
        // tangent to the cylinder `R − ball` about its axis: the ball
        // reaches the round where the line comes nearest the axis. (Solved
        // as a quadratic its double root is lost to rounding.)
        let off_axis = |v: Vec3| v - axis * axis.dot(v);
        let (p0, pe) = (off_axis(walked.center - self.origin), off_axis(line));
        let across = pe.dot(pe);
        if across <= f64::EPSILON {
            return Err(failure(f64::NAN));
        }
        let reach = -p0.dot(pe) / across;
        let gap = ((p0 + pe * reach).length() - inner).abs();
        if reach < -join || gap > join {
            return Err(failure(gap));
        }
        let reach = reach.max(0.0);
        let length = context.spine.length();
        let surfaces = [0, 1].map(|k| context.sides[k][context.sides[k].len() - 2]);
        let on_walls = |center: Point3, t: f64| {
            let contacts = [0, 1].map(|k| center - walls[k].0 * ball);
            let uvs = [0, 1].map(|k| surfaces[k].project_point(contacts[k]));
            CircSection {
                p1: contacts[0],
                p2: contacts[1],
                center,
                radius: ball,
                uv1: uvs[0],
                uv2: uvs[1],
                t,
            }
        };
        // Its contacts run straight, so only the walker's step bounds it. A
        // ball that already touches the round where the upright ends rolls
        // no further here: `walked` is where it reaches the round.
        let count = roll_steps(reach, join, MAX_STEP_FRACTION * length);
        let mut sections = Vec::with_capacity(count);
        for i in 1..=count {
            #[allow(clippy::cast_precision_loss)]
            let fraction = i as f64 / count as f64;
            // Station labels between the upright's end and the crease's.
            let t = (exact.t - walked.t).mul_add(0.5 * fraction, walked.t);
            sections.push(on_walls(walked.center + line * (reach * fraction), t));
        }
        let from = sections.last().unwrap_or(walked).clone();
        // The round's section by the other wall has length: a ball that is
        // already at the crease start is no path this route can lay down.
        let gap = (exact.center - from.center).length();
        if gap <= join {
            return Err(failure(gap));
        }
        sections.extend(self.bridge(
            early,
            (&walls[1 - side], surfaces[1 - side]),
            rounds,
            ball,
            size,
            [&from, exact],
            &failure,
        )?);
        sections.push(exact.clone());
        Ok((sections, count))
    }

    /// The sections strictly between `from` and `to`, two balls of radius
    /// `ball` that touch the late side's planar wall and the early side's
    /// round: the ball's centre runs `ball` off the wall and `R − ball`
    /// from the round's axis, an angle about that axis apart at a time.
    ///
    /// # Errors
    ///
    /// `failure` when the round's axis lies along the wall or either ball
    /// is not on that path.
    #[allow(clippy::too_many_arguments)]
    fn bridge(
        &self,
        early: &Early,
        (wall, wall_surface): (&(Vec3, f64), &dyn ParametricSurface),
        rounds: [&dyn ParametricSurface; 2],
        ball: f64,
        size: f64,
        [from, to]: [&CircSection; 2],
        failure: &dyn Fn(f64) -> BlendError,
    ) -> Result<Vec<CircSection>, BlendError> {
        let (side, late) = (early.side, 1 - early.side);
        let &(normal, level) = wall;
        let axis = self.axes[side];
        let along = normal.dot(axis);
        if along.abs() < 1e-6 {
            return Err(failure(f64::NAN));
        }
        let inner = self.radius - ball;
        let join = 1e-5 * size.max(1.0);
        let at = |point: Point3| Vec3::new(point.x(), point.y(), point.z());
        for center in [from.center, to.center] {
            let wall_gap = (normal.dot(at(center)) - level).abs();
            let axis_gap = ((center - self.foot(side, center)).length() - inner).abs();
            if wall_gap.max(axis_gap) > join {
                return Err(failure(wall_gap.max(axis_gap)));
            }
        }
        let e1 = (from.center - self.foot(side, from.center))
            .normalize()
            .map_err(|_| failure(f64::NAN))?;
        let e2 = axis.cross(e1);
        let radial = to.center - self.foot(side, to.center);
        let sweep = radial.dot(e2).atan2(radial.dot(e1));
        // Steps that turn the contacts by at most the walker's turn, with
        // the round's contact within its sag of the chord.
        let sag = 2.0 * (1.0 - MAX_SAG * size / self.radius).clamp(-1.0, 1.0).acos();
        let limit = MAX_TURN.min(sag).max(1e-6);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = (sweep.abs() / limit).ceil().max(1.0) as usize;
        let origin = at(self.origin);
        let mut sections = Vec::with_capacity(count.saturating_sub(1));
        for i in 1..count {
            #[allow(clippy::cast_precision_loss)]
            let fraction = i as f64 / count as f64;
            let angle = sweep * fraction;
            let out = e1 * angle.cos() + e2 * angle.sin();
            let height = (level - normal.dot(origin) - inner * normal.dot(out)) / along;
            let center = self.origin + axis * height + out * inner;
            let mut contacts = [center - normal * ball; 2];
            contacts[side] = self.foot(side, center) + out * self.radius;
            let mut uvs = [wall_surface.project_point(contacts[late]); 2];
            uvs[side] = rounds[side].project_point(contacts[side]);
            sections.push(CircSection {
                p1: contacts[0],
                p2: contacts[1],
                center,
                radius: ball,
                uv1: uvs[0],
                uv2: uvs[1],
                t: (to.t - from.t).mul_add(fraction, from.t),
            });
        }
        Ok(sections)
    }

    /// The section through the crease point at march distance `d`, with
    /// its contacts' parameters on `rounds`.
    fn section(
        &self,
        context: &MarchContext<'_>,
        rounds: [&dyn ParametricSurface; 2],
        ball: f64,
        d: f64,
    ) -> Result<CircSection, BlendError> {
        let length = context.spine.length();
        let s = station(context.ridge, length, d);
        let x = context.spine.evaluate(context.topo, s)?;
        let (center, [p1, p2]) =
            self.ball_at(x, ball)
                .ok_or_else(|| BlendError::WalkingFailure {
                    edge: context.spine.edges()[0],
                    t: s / length,
                    residual: f64::NAN,
                })?;
        Ok(CircSection {
            p1,
            p2,
            center,
            radius: ball,
            uv1: rounds[0].project_point(p1),
            uv2: rounds[1].project_point(p2),
            t: s / length,
        })
    }

    /// The sections from the joint (`from`, left out) to the end of the
    /// march, spaced as the walker spaces its own, steps of at most
    /// [`MAX_STEP_FRACTION`] of the spine and turns of at most [`MAX_TURN`],
    /// but with the band between stations within [`CLOSED_FORM_SAG`] of
    /// [`MAX_SAG`] of the section solved halfway: at its contacts and
    /// across its arc ([`arc_sag`]), whose apex runs √2 times as fast as the
    /// contacts where the crease starts.
    fn sections(
        &self,
        context: &MarchContext<'_>,
        rounds: [&dyn ParametricSurface; 2],
        ball: f64,
        size: f64,
        from: CircSection,
    ) -> Result<Vec<CircSection>, BlendError> {
        let length = context.spine.length();
        let span = context.span;
        let min_step = 1e-9 * length.max(1.0);
        let max_step = MAX_STEP_FRACTION * length;
        let max_sag = CLOSED_FORM_SAG * MAX_SAG * size;
        let halfway = |a: Point3, b: Point3| {
            Point3::new(
                f64::midpoint(a.x(), b.x()),
                f64::midpoint(a.y(), b.y()),
                f64::midpoint(a.z(), b.z()),
            )
        };
        let mut sections = Vec::new();
        let mut d = self.joint;
        let mut current = from;
        let mut step = max_step;
        #[allow(clippy::while_float)]
        while span - d > min_step {
            let next_d = (d + step).min(span);
            let next = self.section(context, rounds, ball, next_d)?;
            if step > 64.0 * min_step {
                if turn(&current, &next) > MAX_TURN {
                    step *= 0.5;
                    continue;
                }
                let mid = self.section(context, rounds, ball, f64::midpoint(d, next_d))?;
                if (mid.p1 - halfway(current.p1, next.p1)).length() > max_sag
                    || (mid.p2 - halfway(current.p2, next.p2)).length() > max_sag
                    || arc_sag(&current, &next, &mid) > max_sag
                {
                    step *= 0.5;
                    continue;
                }
            }
            sections.push(next.clone());
            d = next_d;
            current = next;
            step = (step * 1.5).min(max_step);
        }
        Ok(sections)
    }
}

/// How far the band linear between the sections `a` and `b` lies, halfway
/// between them, from the section `mid` solved there: the largest distance,
/// a quarter, half and three quarters along the arcs, between `mid`'s arc
/// and the band's (each section's rational quadratic arc, its control
/// columns averaged with their weights, as the band interpolates them).
fn arc_sag(a: &CircSection, b: &CircSection, mid: &CircSection) -> f64 {
    let column = |section: &CircSection| {
        let (start, apex, end, weight) = section_arc(section);
        [(start, 1.0), (apex, weight), (end, 1.0)]
    };
    let columns = [column(a), column(b), column(mid)];
    let point = |of: &[usize], u: f64| {
        let basis = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u];
        let mut sum = Vec3::new(0.0, 0.0, 0.0);
        let mut weight = 0.0;
        for &k in of {
            for (&(point, w), b) in columns[k].iter().zip(basis) {
                sum += Vec3::new(point.x(), point.y(), point.z()) * (w * b);
                weight += w * b;
            }
        }
        sum * (1.0 / weight)
    };
    [0.25, 0.5, 0.75]
        .into_iter()
        .map(|u| (point(&[2], u) - point(&[0, 1], u)).length())
        .fold(0.0, f64::max)
}

fn handover_error(walked: &CircSection, exact: &CircSection, size: f64) -> Option<f64> {
    let join = 1e-5 * size.max(1.0);
    [
        walked.center - exact.center,
        walked.p1 - exact.p1,
        walked.p2 - exact.p2,
    ]
    .into_iter()
    .map(Vec3::length)
    .find(|&gap| !gap.is_finite() || gap > join)
}

#[test]
fn crease_handover_requires_both_contacts_and_the_ball() {
    let exact = CircSection {
        center: Point3::new(0., 0., 0.),
        p1: Point3::new(1., 0., 0.),
        p2: Point3::new(0., 1., 0.),
        radius: 1.,
        t: 0.5,
        uv1: (0., 0.),
        uv2: (0., 0.),
    };
    assert_eq!(handover_error(&exact, &exact, 1.), None);
    let shift = Vec3::new(0., 0., 0.001);
    for walked in [
        CircSection {
            center: exact.center + shift,
            ..exact.clone()
        },
        CircSection {
            p1: exact.p1 + shift,
            ..exact.clone()
        },
        CircSection {
            p2: exact.p2 + shift,
            ..exact.clone()
        },
    ] {
        assert!(handover_error(&walked, &exact, 1.).is_some());
    }
}

/// How many steps of at most `step` roll a ball `reach` along: none when
/// the reach is within `join`, so no section lands on the one it starts
/// from.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn roll_steps(reach: f64, join: f64, step: f64) -> usize {
    if reach <= join {
        0
    } else {
        (reach / step).ceil().max(1.0) as usize
    }
}

#[cfg(test)]
mod tests {
    use super::{CircSection, Point3, arc_sag, roll_steps};

    #[test]
    fn straight_contact_rails_can_hide_a_bowed_arc() {
        // A chord of length six on a radius-five circle stands one below
        // the arc. At the middle station the same chord on a radius-3.75
        // circle stands 1.5 below it. Both contact rails remain straight.
        let section = |t, radius, depth: f64| CircSection {
            p1: Point3::new(-3., 0., t),
            p2: Point3::new(3., 0., t),
            center: Point3::new(0., -depth, t),
            radius,
            uv1: (0., t),
            uv2: (1., t),
            t,
        };
        let a = section(0., 5., 4.);
        let b = section(1., 5., 4.);
        let straight = section(0.5, 5., 4.);
        let bowed = section(0.5, 3.75, 2.25);
        assert!(arc_sag(&a, &b, &straight) < 1e-12);
        assert!((arc_sag(&a, &b, &bowed) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn a_ball_at_the_round_takes_no_step() {
        // Within the join the ball has already reached the round: a step
        // would put a section on top of the walked one.
        for reach in [0.0, 1e-12, 5e-6, 1e-5] {
            assert_eq!(roll_steps(reach, 1e-5, 0.25), 0, "{reach}");
        }
        assert_eq!(roll_steps(1.1e-5, 1e-5, 0.25), 1);
        assert_eq!(roll_steps(0.25, 1e-5, 0.25), 1);
        assert_eq!(roll_steps(0.26, 1e-5, 0.25), 2);
        assert_eq!(roll_steps(1.0, 1e-5, 0.25), 4);
    }
}
