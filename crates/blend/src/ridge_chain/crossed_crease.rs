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
//! where both sides hand over to the rounds, and the closed form lays the
//! rest of the sections down.
//!
//! A ball of the rounds' radius or larger cannot roll on. At `R` it is the
//! rounds' common canal sphere about `O`, which the rolling-ball engine
//! builds exactly as the corner's octant; beyond `R` no ball touches either
//! round from inside. This route refuses both as a cliff.

use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};

use super::{MAX_SAG, MAX_STEP_FRACTION, MAX_TURN, March, MarchContext, Ridge, RunOut, Side};
use crate::BlendError;
use crate::rail_chain::{SupportSeam, shared_vertex, turn};
use crate::section::CircSection;
use crate::spine::Spine;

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
    /// March distance of the chain vertex where both sides hand over to the
    /// rounds.
    joint: f64,
}

/// The crossed crease a ridge runs out on, or `None` when it does not end on
/// one.
///
/// It ends on one when its last edge, in march order, is the crease between
/// one side's last face and the other's, both faces are cylinders of one
/// radius, their axes cross, the edge lies on both cylinders, and both sides
/// hand over to those faces at the vertex where the edge starts. The ball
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
    if adjacency
        .faces_for_edge(before)
        .iter()
        .any(|face| faces.contains(face))
    {
        return Ok(None);
    }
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

    /// The march: walked up to the vertex where the sides hand over to the
    /// rounds, then laid down in closed form to the run-out vertex.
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
            span: self.joint,
            ..*context
        })?;
        let rounds = [0, 1].map(|k| context.sides[k][context.sides[k].len() - 1]);
        let at = march.sections.len() - 1;
        let exact = self.section(context, rounds, ball, self.joint)?;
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
        march
            .sections
            .extend(self.sections(context, rounds, ball, size, exact)?);
        Ok(march)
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
    /// march, spaced as the walker spaces its own: steps of at most
    /// [`MAX_STEP_FRACTION`] of the spine, turns of at most [`MAX_TURN`],
    /// and contacts within [`MAX_SAG`] of the chord between stations.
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
        let max_sag = MAX_SAG * size;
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
