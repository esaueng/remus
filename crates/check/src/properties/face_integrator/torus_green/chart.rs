//! The loops of a torus face, lifted to the plane of its two angles.
//!
//! An edge used once each way adds nothing to a boundary integral and is left
//! out, so a chart's seams, and a bridge to a hole, fall away and leave the
//! loops they joined. The rest is cut wherever it comes back to a vertex.
//!
//! Every edge is taken in panels whose control hull lies in a ball about its
//! first point that misses the tube's centre circle, and, seen along the axis,
//! in one that misses the axis. `(x, y)` and `(ρ - R, z)` do not lengthen a
//! distance, so each angle turns by less than a quarter turn from that point:
//! the way round from one end of a panel to anything on it is the short one,
//! and no turn goes unseen.

use std::f64::consts::{PI, TAU};

use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::basis::find_span;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::Face;
use remus_topology::vertex::VertexId;

use crate::CheckError;
use crate::classify::boundary::bezier_trim::{Control, extract};
use crate::properties::face_integrator::cylinder_green::{EdgeSpan, knot_pieces, pieces};

/// Share of the distance to the axis and to the tube's centre circle a panel
/// may reach.
const BALL: f64 = 0.9;

/// Panels a face is cut into at most, and halvings of one.
const MAX_PANELS: usize = 1 << 13;
const MAX_HALVINGS: u32 = 40;

/// Largest gap two edges may leave at their vertex, relative to the tube's
/// radius.
const MAX_GAP: f64 = 1e-4;

/// Chords a panel's outline is drawn with.
const CHORDS: u32 = 4;

/// `angle` brought into `[-π, π)`.
pub(super) fn wrapped(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

/// A point's foot on the torus, from its offset to the torus's centre.
pub(super) struct Foot {
    pub(super) u: f64,
    pub(super) v: f64,
    /// Distance from the axis.
    pub(super) rho: f64,
    /// The point from the tube's centre: outward and along the axis.
    pub(super) out: f64,
    pub(super) height: f64,
    /// Distance from the tube's centre.
    pub(super) tube: f64,
}

impl Foot {
    pub(super) fn of(torus: &ToroidalSurface, d: Vec3) -> Self {
        let (x, y) = (d.dot(torus.x_axis()), d.dot(torus.y_axis()));
        let height = d.dot(torus.z_axis());
        let rho = x.hypot(y);
        let out = rho - torus.major_radius();
        Self {
            u: y.atan2(x),
            v: height.atan2(out),
            rho,
            out,
            height,
            tube: out.hypot(height),
        }
    }
}

/// One directed use of an edge.
pub(super) struct Run<'a> {
    pub(super) span: EdgeSpan<'a>,
    /// The stretch of the curve used, ascending.
    pub(super) trim: (f64, f64),
    /// `1` when the loop runs up the parameter, `-1` when it runs down.
    pub(super) sense: f64,
    nodes: [usize; 2],
}

impl Run<'_> {
    /// The stretch `lo..hi`, inside one knot span or a quarter turn, as a
    /// rational Bézier curve about `origin`.
    fn net(&self, origin: Point3, lo: f64, hi: f64) -> Option<Vec<Control>> {
        let (center, across, along) = match self.span.curve {
            EdgeCurve::NurbsCurve(curve) => {
                let span = find_span(
                    curve.control_points().len(),
                    curve.degree(),
                    f64::midpoint(lo, hi),
                    curve.knots(),
                );
                return extract(curve, origin, span, lo, hi).ok();
            }
            EdgeCurve::Circle(c) => (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()),
            EdgeCurve::Ellipse(e) => (
                e.center(),
                e.u_axis() * e.semi_major(),
                e.v_axis() * e.semi_minor(),
            ),
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
        };
        let center = center - origin;
        let cos = (0.5 * (hi - lo)).cos();
        let at = |t: f64, weight: f64| {
            let (s, c) = t.sin_cos();
            Control {
                point: center + (across * c + along * s) * weight.recip(),
                weight,
            }
        };
        Some(vec![
            at(lo, 1.0),
            at(f64::midpoint(lo, hi), cos),
            at(hi, 1.0),
        ])
    }

    /// Cuts of the trim inside which [`Self::net`] reads it.
    fn cuts(&self) -> Vec<(f64, f64)> {
        let (lo, hi) = self.trim;
        match self.span.curve {
            EdgeCurve::NurbsCurve(curve) => knot_pieces(curve.knots(), lo, hi, 1),
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let count = ((hi - lo) / (0.5 * PI)).ceil().clamp(1.0, 64.0) as usize;
                pieces(lo, hi, count).collect()
            }
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => Vec::new(),
        }
    }
}

/// A stretch of a run no angle turns far on.
pub(super) struct Panel {
    pub(super) run: usize,
    /// Its lifted ends the way the loop runs.
    from: (f64, f64),
    to: (f64, f64),
    /// The stretch about the torus's centre, by ascending parameter.
    pub(super) net: Vec<Control>,
    /// Names of its ends the way the parameter runs. Panels that meet share one.
    pub(super) nodes: [usize; 2],
}

impl Panel {
    /// The point a share `t` along the net, from the torus's centre, and its
    /// rate. Read there and not on the stored curve, so that a face far from
    /// the origin keeps the digits of its tangents.
    pub(super) fn at(&self, t: f64) -> Option<(Vec3, Vec3)> {
        let mut work = self.net.clone();
        for level in (2..work.len()).rev() {
            for j in 0..level {
                work[j] = work[j].blend(work[j + 1], 1.0 - t, t);
            }
        }
        let [a, b, ..] = work[..] else {
            return None;
        };
        let weight = (1.0 - t).mul_add(a.weight, t * b.weight);
        let rate = (self.net.len() - 1) as f64 * (a.weight / weight) * (b.weight / weight);
        Some((a.blend(b, 1.0 - t, t).point, (b.point - a.point) * rate))
    }

    /// The lift of a point of this panel from its angles.
    pub(super) fn lift(&self, u: f64, v: f64) -> (f64, f64) {
        (
            self.from.0 + wrapped(u - self.from.0),
            self.from.1 + wrapped(v - self.from.1),
        )
    }
}

/// The gap between two edges at their vertex, in lifted angles.
pub(super) struct Bridge {
    pub(super) from: (f64, f64),
    pub(super) to: (f64, f64),
}

/// A chord of a loop's lift, from and to, with how far the loop bows from it.
pub(super) type Stroke = ((f64, f64), (f64, f64), f64);

/// One simple loop.
pub(super) struct Loop<'a> {
    pub(super) runs: Vec<Run<'a>>,
    pub(super) panels: Vec<Panel>,
    pub(super) bridges: Vec<Bridge>,
    /// Turns round the axis and round the tube.
    pub(super) winding: (i32, i32),
    /// Whether it comes from the face's outer wire.
    pub(super) outer: bool,
    /// Its lift in chords.
    chords: Vec<Stroke>,
}

impl Loop<'_> {
    pub(super) fn winds(&self) -> bool {
        self.winding != (0, 0)
    }

    pub(super) fn outline(&self) -> &[Stroke] {
        &self.chords
    }

    /// The ranges of `u` and of `v - shear * u`.
    pub(super) fn extent(&self, shear: f64) -> ((f64, f64), (f64, f64)) {
        let none = (f64::INFINITY, f64::NEG_INFINITY);
        let add = |(low, high): (f64, f64), x: f64| (low.min(x), high.max(x));
        self.chords
            .iter()
            .flat_map(|(from, to, _)| [from, to])
            .fold((none, none), |(us, vs), &(u, v)| {
                (add(us, u), add(vs, shear.mul_add(-u, v)))
            })
    }

    /// Move the lift by whole turns.
    pub(super) fn shift(&mut self, du: f64, dv: f64) {
        let ends = self
            .panels
            .iter_mut()
            .flat_map(|panel| [&mut panel.from, &mut panel.to])
            .chain((self.bridges.iter_mut()).flat_map(|b| [&mut b.from, &mut b.to]))
            .chain((self.chords.iter_mut()).flat_map(|(a, b, _)| [a, b]));
        for end in ends {
            *end = (end.0 + du, end.1 + dv);
        }
    }
}

/// One directed use of an edge by a wire.
#[derive(Clone, Copy)]
struct Use {
    edge: EdgeId,
    forward: bool,
    from: VertexId,
    to: VertexId,
}

/// The loops of `face`, `None` where they cannot be read.
pub(super) fn loops<'a>(
    topo: &'a Topology,
    face: &Face,
    torus: &ToroidalSurface,
) -> Result<Option<Vec<Loop<'a>>>, CheckError> {
    let mut wires = Vec::with_capacity(1 + face.inner_wires().len());
    let mut directions: DetHashMap<EdgeId, [usize; 2]> = DetHashMap::default();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let mut uses = Vec::new();
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            uses.push(Use {
                edge: oriented.edge(),
                forward: oriented.is_forward(),
                from: oriented.oriented_start(edge),
                to: oriented.oriented_end(edge),
            });
            directions.entry(oriented.edge()).or_default()[usize::from(oriented.is_forward())] += 1;
        }
        wires.push(uses);
    }
    if directions.values().any(|&[back, on]| back > 1 || on > 1) {
        return Ok(None);
    }
    let mut lifter = Lifter {
        torus,
        panels: 0,
        named: 0,
    };
    let mut loops = Vec::new();
    for (index, mut uses) in wires.into_iter().enumerate() {
        uses.retain(|used| directions.get(&used.edge) != Some(&[1, 1]));
        let Some(cycles) = simple_cycles(&uses) else {
            return Ok(None);
        };
        for cycle in cycles {
            let Some(runs) = runs(topo, &cycle)? else {
                return Ok(None);
            };
            let Some(lifted) = lifter.lift(runs, index == 0) else {
                return Ok(None);
            };
            loops.push(lifted);
        }
    }
    Ok(Some(loops))
}

/// `uses` as cycles that visit no vertex twice, `None` where they leave one
/// open.
fn simple_cycles(uses: &[Use]) -> Option<Vec<Vec<Use>>> {
    let mut leaving: DetHashMap<VertexId, Vec<usize>> = DetHashMap::default();
    for (index, used) in uses.iter().enumerate().rev() {
        leaving.entry(used.from).or_default().push(index);
    }
    let mut taken = vec![false; uses.len()];
    let mut cycles = Vec::new();
    for first in 0..uses.len() {
        if taken[first] {
            continue;
        }
        let mut path = vec![first];
        let mut starts: DetHashMap<VertexId, usize> = DetHashMap::default();
        starts.insert(uses[first].from, 0);
        taken[first] = true;
        while let Some(&last) = path.last() {
            let at = uses[last].to;
            if let Some(&position) = starts.get(&at) {
                let cycle = path.split_off(position);
                for &index in &cycle {
                    starts.remove(&uses[index].from);
                }
                cycles.push(cycle.into_iter().map(|index| uses[index]).collect());
                continue;
            }
            // The wire's own next edge first.
            let next = if last + 1 < uses.len() { last + 1 } else { 0 };
            let next = if !taken[next] && uses[next].from == at {
                next
            } else {
                let there = leaving.get_mut(&at)?;
                while there.last().is_some_and(|&index| taken[index]) {
                    there.pop();
                }
                there.pop()?
            };
            taken[next] = true;
            starts.insert(at, path.len());
            path.push(next);
        }
    }
    Some(cycles)
}

fn runs<'a>(topo: &'a Topology, cycle: &[Use]) -> Result<Option<Vec<Run<'a>>>, CheckError> {
    let mut runs = Vec::with_capacity(cycle.len());
    for used in cycle {
        let edge = topo.edge(used.edge)?;
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(None);
        };
        if !(t0.is_finite() && t1.is_finite()) || t0.to_bits() == t1.to_bits() {
            return Ok(None);
        }
        let up = used.forward == (t0 <= t1);
        runs.push(Run {
            span: EdgeSpan {
                curve: edge.curve(),
                start: topo.vertex(edge.start())?.point(),
                end: topo.vertex(edge.end())?.point(),
            },
            trim: (t0.min(t1), t0.max(t1)),
            sense: if up { 1.0 } else { -1.0 },
            nodes: [used.from.index(), used.to.index()],
        });
    }
    Ok(Some(runs))
}

struct Lifter<'t> {
    torus: &'t ToroidalSurface,
    panels: usize,
    named: usize,
}

impl Lifter<'_> {
    /// A name no vertex has, for a cut inside an edge.
    fn name(&mut self) -> usize {
        self.named += 1;
        usize::MAX - self.named
    }

    fn lift<'a>(&mut self, runs: Vec<Run<'a>>, outer: bool) -> Option<Loop<'a>> {
        let mut panels: Vec<Panel> = Vec::new();
        let mut bridges = Vec::new();
        let mut chords = Vec::new();
        for (index, run) in runs.iter().enumerate() {
            let mut cuts = run.cuts();
            if run.sense < 0.0 {
                cuts.reverse();
            }
            let mut node = run.nodes[0];
            let count = cuts.len();
            for (which, cut) in cuts.into_iter().enumerate() {
                let last = if which + 1 == count {
                    run.nodes[1]
                } else {
                    self.name()
                };
                self.cut(index, run, cut, [node, last], 0, &mut panels, &mut bridges)?;
                node = last;
            }
        }
        // Close the loop on the lift of its first point.
        let (first, last) = (panels.first()?.from, panels.last()?.to);
        let end = (
            last.0 + wrapped(first.0 - last.0),
            last.1 + wrapped(first.1 - last.1),
        );
        self.close(last, end, &mut bridges)?;
        let turns = [end.0 - first.0, end.1 - first.1].map(|angle| angle / TAU);
        if turns
            .iter()
            .any(|turn| !((turn - turn.round()).abs() < 1e-9 && turn.abs() < 1e3))
        {
            return None;
        }
        #[allow(clippy::cast_possible_truncation)]
        let winding = (turns[0].round() as i32, turns[1].round() as i32);
        for panel in &panels {
            self.outline(runs[panel.run].sense > 0.0, panel, &mut chords)?;
        }
        chords.extend(bridges.iter().map(|bridge| (bridge.from, bridge.to, 0.0)));
        Some(Loop {
            runs,
            panels,
            bridges,
            winding,
            outer,
            chords,
        })
    }

    /// Add the panels of `lo..hi`, in the order the loop runs them.
    #[allow(clippy::too_many_arguments)]
    fn cut(
        &mut self,
        index: usize,
        run: &Run<'_>,
        (lo, hi): (f64, f64),
        nodes: [usize; 2],
        halved: u32,
        panels: &mut Vec<Panel>,
        bridges: &mut Vec<Bridge>,
    ) -> Option<()> {
        let net = run.net(self.torus.center(), lo, hi)?;
        let (first, last) = (net.first()?.point, net.last()?.point);
        let foot = Foot::of(self.torus, first);
        let axis = self.torus.z_axis();
        let turns = net.iter().any(|control| {
            let step = control.point - first;
            let across = step - axis * step.dot(axis);
            let inside = across.length() <= BALL * foot.rho && step.length() <= BALL * foot.tube;
            !inside
        });
        let up = run.sense > 0.0;
        if turns {
            let middle = f64::midpoint(lo, hi);
            if halved >= MAX_HALVINGS || !(lo < middle && middle < hi) {
                return None;
            }
            let halves = [(lo, middle), (middle, hi)];
            let name = self.name();
            let [near, far] = if up { [0, 1] } else { [1, 0] };
            self.cut(
                index,
                run,
                halves[near],
                [nodes[0], name],
                halved + 1,
                panels,
                bridges,
            )?;
            return self.cut(
                index,
                run,
                halves[far],
                [name, nodes[1]],
                halved + 1,
                panels,
                bridges,
            );
        }
        self.panels += 1;
        if self.panels > MAX_PANELS {
            return None;
        }
        let other = Foot::of(self.torus, last);
        let (begin, end) = if up { (foot, other) } else { (other, foot) };
        let from = match panels.last() {
            Some(previous) => {
                let at = previous.to;
                let from = (
                    at.0 + wrapped(begin.u - at.0),
                    at.1 + wrapped(begin.v - at.1),
                );
                self.close(at, from, bridges)?;
                from
            }
            None => (begin.u, begin.v),
        };
        panels.push(Panel {
            run: index,
            from,
            to: (
                from.0 + wrapped(end.u - from.0),
                from.1 + wrapped(end.v - from.1),
            ),
            net,
            nodes: if up { nodes } else { [nodes[1], nodes[0]] },
        });
        Some(())
    }

    /// Bridge the gap between two lifted points, `None` where it is no
    /// rounding of a vertex.
    fn close(&self, from: (f64, f64), to: (f64, f64), bridges: &mut Vec<Bridge>) -> Option<()> {
        let small = self.torus.minor_radius();
        let rho = small.mul_add(from.1.cos(), self.torus.major_radius());
        let gap = (rho * (to.0 - from.0)).hypot(small * (to.1 - from.1));
        if gap > 0.0 {
            bridges.push(Bridge { from, to });
        }
        (gap <= MAX_GAP * small).then_some(())
    }

    /// Draw a panel in chords, its net run `up` or down.
    fn outline(&self, up: bool, panel: &Panel, chords: &mut Vec<Stroke>) -> Option<()> {
        let at = |step: u32| {
            let share = f64::from(step) / f64::from(2 * CHORDS);
            let (point, _) = panel.at(if up { share } else { 1.0 - share })?;
            let foot = Foot::of(self.torus, point);
            Some(panel.lift(foot.u, foot.v))
        };
        let mut from = panel.from;
        for chord in 0..CHORDS {
            let to = if chord + 1 == CHORDS {
                panel.to
            } else {
                at(2 * chord + 2)?
            };
            let middle = at(2 * chord + 1)?;
            let along = (to.0 - from.0, to.1 - from.1);
            let aside = (middle.0 - from.0).mul_add(along.1, -(middle.1 - from.1) * along.0);
            let length = along.0.hypot(along.1);
            let bow = if length > 0.0 {
                aside.abs() / length
            } else {
                0.0
            };
            chords.push((from, to, bow));
            from = to;
        }
        Some(())
    }
}
