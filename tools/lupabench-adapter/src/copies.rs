//! Copies that patterns and mirrors make.
//!
//! A copy of a feature is that feature carried out again on the body so far
//! as if its sketches, axes and points had been moved. The adapter does not
//! draw them again: it keeps what each feature did, moves the finished tool
//! bodies and the points that name edges, and combines or blends those in
//! the history's order, copy by copy. Tools that are all cut out are cut out
//! at once.
//!
//! A copy of the body so far is moved whole and united with it.

use remus_math::context::OperationContext;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanOptions, compound_cut};
use remus_operations::copy::copy_and_transform_solid;
use remus_operations::mirror::mirror;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use crate::protocol::{Along, Axis, Copied, EdgeSelector, Feature, Operation, P3, Plane};
use crate::replay::{Refusal, State, carry_out, check, combine, emptied, vec};

/// How many tools are cut out at once. Remus takes more, but cannot be
/// stopped while it works on them.
const AT_ONCE: usize = 64;

/// A fillet's radius or a chamfer's distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Blend {
    /// A ball of this radius rolled along an edge.
    Fillet(f64),
    /// An edge cut back by this much on both faces.
    Chamfer(f64),
}

impl Blend {
    /// The type of the feature that makes it.
    pub(crate) const fn kind(self) -> &'static str {
        match self {
            Self::Fillet(_) => "fillet",
            Self::Chamfer(_) => "chamfer",
        }
    }
}

/// One thing that a feature did.
#[derive(Debug, Clone)]
pub enum Action {
    /// Combined a finished shape with the body so far.
    Combine {
        /// How.
        operation: Operation,
        /// The shape.
        tool: SolidId,
    },
    /// Blended edges of the body so far.
    Blend {
        /// How.
        blend: Blend,
        /// Which.
        edges: Vec<EdgeSelector>,
    },
}

/// Where a copy goes.
enum Placement {
    /// By a vector.
    Shift(Vec3),
    /// By an angle about the axis through a point.
    Turn {
        centre: Vec3,
        axis: Vec3,
        angle: f64,
    },
    /// To the other side of a plane.
    Reflect { origin: Vec3, normal: Vec3 },
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

impl Placement {
    fn point(&self, p: Vec3) -> Vec3 {
        match *self {
            Self::Shift(by) => p + by,
            Self::Turn {
                centre,
                axis,
                angle,
            } => {
                let (sin, cos) = angle.sin_cos();
                let v = p - centre;
                centre + v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos))
            }
            Self::Reflect { origin, normal } => p - normal * (2.0 * (p - origin).dot(normal)),
        }
    }

    /// The matrix of [`Self::point`].
    fn matrix(&self) -> Mat4 {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        if let Self::Shift(by) = *self {
            return Mat4::translation(by.x(), by.y(), by.z());
        }
        // A turn or a reflection moves each unit vector by a column of its
        // own, whatever its centre.
        let about = match *self {
            Self::Shift(by) => Self::Shift(by),
            Self::Turn { axis, angle, .. } => Self::Turn {
                centre: zero,
                axis,
                angle,
            },
            Self::Reflect { normal, .. } => Self::Reflect {
                origin: zero,
                normal,
            },
        };
        let [x, y, z] = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ]
        .map(|v| about.point(v));
        let t = self.point(zero);
        Mat4([
            [x.x(), y.x(), z.x(), t.x()],
            [x.y(), y.y(), z.y(), t.y()],
            [x.z(), y.z(), z.z(), t.z()],
            [0.0, 0.0, 0.0, 1.0],
        ])
    }

    fn solid(&self, topo: &mut Topology, solid: SolidId, stage: &str) -> Result<SolidId, Refusal> {
        match *self {
            Self::Reflect { origin, normal } => mirror(topo, solid, ORIGIN + origin, normal),
            Self::Shift(_) | Self::Turn { .. } => {
                copy_and_transform_solid(topo, solid, &self.matrix())
            }
        }
        .map_err(|e| Refusal::kernel(stage, e))
    }

    /// `action` as it is at this place.
    fn action(&self, topo: &mut Topology, action: &Action, stage: &str) -> Result<Action, Refusal> {
        Ok(match action {
            Action::Combine { operation, tool } => Action::Combine {
                operation: *operation,
                tool: self.solid(topo, *tool, stage)?,
            },
            Action::Blend { blend, edges } => Action::Blend {
                blend: *blend,
                edges: edges
                    .iter()
                    .map(|edge| match edge {
                        EdgeSelector::Through { point } => {
                            let p = self.point(vec(*point));
                            Ok(EdgeSelector::Through {
                                point: [p.x(), p.y(), p.z()],
                            })
                        }
                        // Such a selector looks at the whole body, and would
                        // name other edges for each copy.
                        _ => Err(Refusal::adapter(
                            stage,
                            "a copied blend must name its edges by the points they pass through",
                        )),
                    })
                    .collect::<Result<_, _>>()?,
            },
        })
    }
}

fn unit(direction: P3, stage: &str) -> Result<Vec3, Refusal> {
    let direction = vec(direction);
    if (direction.length() - 1.0).abs() > 1e-6 {
        return Err(Refusal::adapter(stage, "a direction of no unit length"));
    }
    direction
        .normalize()
        .map_err(|e| Refusal::adapter(stage, e))
}

/// The places of a linear pattern's copies, the first row fastest.
fn rows(along: &[Along]) -> Result<Vec<Placement>, Refusal> {
    let stage = "linear_pattern";
    let (first, second) = match *along {
        [first] => (first, None),
        [first, second] => (first, Some(second)),
        _ => return Err(Refusal::adapter(stage, "one or two directions are needed")),
    };
    let mut places = Vec::new();
    for j in 0..second.map_or(1, |row| row.count) {
        for i in 0..first.count {
            if (i, j) != (0, 0) {
                let across = second.map_or([0.0; 3], |row| row.step);
                places.push(Placement::Shift(
                    vec(first.step) * f64::from(i) + vec(across) * f64::from(j),
                ));
            }
        }
    }
    Ok(places)
}

fn turns(axis: &Axis, angle: f64, count: u32) -> Result<Vec<Placement>, Refusal> {
    let direction = unit(axis.direction, "circular_pattern")?;
    Ok((1..count)
        .map(|i| Placement::Turn {
            centre: vec(axis.origin),
            axis: direction,
            angle: angle * f64::from(i),
        })
        .collect())
}

fn reflection(plane: &Plane) -> Result<Vec<Placement>, Refusal> {
    Ok(vec![Placement::Reflect {
        origin: vec(plane.origin),
        normal: unit(plane.normal, "mirror")?,
    }])
}

/// The features so far, as a later one can copy them.
#[derive(Default)]
pub(crate) struct Features {
    /// Name and actions; none for a feature that cannot be copied.
    done: Vec<(String, Option<Vec<Action>>)>,
}

impl Features {
    /// Note what `feature` did.
    pub(crate) fn add(&mut self, feature: &Feature, actions: Vec<Action>) {
        self.done.push((feature.name().to_owned(), Some(actions)));
    }

    /// Note a feature that no other can copy: a shell, an edit or a copy of
    /// the whole body.
    pub(crate) fn add_uncopyable(&mut self, feature: &Feature) {
        self.done.push((feature.name().to_owned(), None));
    }

    /// What the features called `names` did, in the history's order.
    fn named(&self, names: &[String], stage: &str) -> Result<Vec<Action>, Refusal> {
        let refuse = |reason: String| Refusal::adapter(stage, reason);
        let mut found = Vec::new();
        for name in names {
            let mut with_it = (0..self.done.len()).filter(|&i| self.done[i].0 == *name);
            match (with_it.next(), with_it.next()) {
                (Some(index), None) => found.push(index),
                (None, _) => return Err(refuse(format!("no earlier feature is called {name:?}"))),
                (Some(_), Some(_)) => {
                    return Err(refuse(format!("several features are called {name:?}")));
                }
            }
        }
        found.sort_unstable();
        found.dedup();
        let mut actions = Vec::new();
        for index in found {
            let (name, did) = &self.done[index];
            let did = did
                .as_ref()
                .ok_or_else(|| refuse(format!("feature {name:?} cannot be copied")))?;
            actions.extend(did.iter().cloned());
        }
        if actions.is_empty() {
            return Err(refuse("nothing to copy".to_owned()));
        }
        Ok(actions)
    }

    /// Make the copies of a pattern or a mirror.
    pub(crate) fn copy(
        &mut self,
        topo: &mut Topology,
        context: &OperationContext,
        state: State,
        feature: &Feature,
    ) -> Result<State, Refusal> {
        let stage = feature.kind();
        let (of, places) = match feature {
            Feature::LinearPattern { of, along, .. } => (of, rows(along)?),
            Feature::CircularPattern {
                of,
                axis,
                angle,
                count,
                ..
            } => (of, turns(axis, *angle, *count)?),
            Feature::Mirror { of, plane, .. } => (of, reflection(plane)?),
            _ => return Err(Refusal::Unsupported(stage.to_owned())),
        };
        match of {
            Copied::Features { names } => {
                let originals = self.named(names, stage)?;
                let mut made = Vec::with_capacity(places.len() * originals.len());
                for place in &places {
                    check(context)?;
                    for action in &originals {
                        made.push(place.action(topo, action, stage)?);
                    }
                }
                let state = carry_out_all(topo, context, state, &made)?;
                self.add(feature, made);
                Ok(state)
            }
            Copied::Body => {
                let State::Body(body) = state else {
                    return Err(Refusal::adapter(stage, "there is no body to copy"));
                };
                let mut whole = body;
                for place in &places {
                    check(context)?;
                    let copy = place.solid(topo, body, stage)?;
                    whole = combine(topo, context, BooleanOp::Fuse, whole, copy, "boolean:fuse")?;
                }
                self.add_uncopyable(feature);
                Ok(State::Body(whole))
            }
        }
    }
}

/// Carry out the actions of all copies, in order.
fn carry_out_all(
    topo: &mut Topology,
    context: &OperationContext,
    mut state: State,
    actions: &[Action],
) -> Result<State, Refusal> {
    for some in actions.chunks(AT_ONCE) {
        let cuts: Vec<SolidId> = some
            .iter()
            .filter_map(|action| match action {
                Action::Combine {
                    operation: Operation::Cut,
                    tool,
                } => Some(*tool),
                Action::Combine { .. } | Action::Blend { .. } => None,
            })
            .collect();
        check(context)?;
        // One after another gives the same body, so that way is still open
        // when Remus cannot do it at once.
        if cuts.len() > 1
            && cuts.len() == some.len()
            && let State::Body(body) = state
            && let Ok(result) = compound_cut(topo, body, &cuts, BooleanOptions::default())
        {
            state = emptied(topo, result, "boolean:cut");
            continue;
        }
        for action in some {
            state = carry_out(topo, context, state, action)?;
        }
    }
    Ok(state)
}
