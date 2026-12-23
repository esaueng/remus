//! Points on the curves where a face of one body crosses a face of the other.

use std::collections::VecDeque;

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;

use super::body::{Body, FaceG, Trim};
use super::bounds::{Box3, Patch, angle, apart};
use super::pierce::{ALL_STEPS, PAIR_STEPS, PLAIN};
use super::{Scale, Stop, Work, stop};

type Chart = (f64, f64);

/// How often a pair of patches is halved.
const DEPTH: u32 = 90;

/// The most pairs of patches looked at of two faces, and how many of them are
/// told apart by their boxes in the time one step takes.
const MOST_PAIRS: usize = 1 << 12;
const BOXES_A_STEP: usize = 64;

/// A point on both faces, with the unit tangent of the curve through it.
#[derive(Clone, Copy, Debug)]
struct Node {
    point: Point3,
    tangent: Vec3,
    uv: [Chart; 2],
}

struct Pair<'a, 't> {
    faces: [&'a FaceG; 2],
    bodies: [&'a Body; 2],
    /// The faces' places in their bodies, and their trims.
    at: [usize; 2],
    trims: [&'a Trim<'t>; 2],
    scale: Scale,
    work: &'a Work<'a>,
}

impl Pair<'_, '_> {
    /// The crossing point in the plane through `target` square to `along`,
    /// from a start near it.
    fn settle(&self, start: [Chart; 2], target: Point3, along: Vec3) -> Option<Node> {
        let (mut uv, mut on) = (start, target);
        let mut last = f64::INFINITY;
        for _ in 0..40 {
            // A point of each surface, a unit normal and, where the chart
            // leads, the partials.
            let mut read = [(on, along, None); 2];
            for k in 0..2 {
                read[k] = if self.faces[k].is_spline() {
                    let (p, du, dv) = self.faces[k].first_order(uv[k].0, uv[k].1);
                    (p, du.cross(dv).normalize().ok()?, Some((du, dv)))
                } else {
                    let (p, n) = self.faces[k].foot(on)?;
                    (p, n, None)
                };
            }
            let [(p, n_p, _), (q, n_q, _)] = read;
            let line = n_p.cross(n_q);
            if line.length() < 1e-5 {
                return None;
            }
            let det = line.dot(along);
            if det.abs() < 1e-3 * line.length() {
                return None;
            }
            let to_p =
                (along.cross(n_p) * (q - p).dot(n_q) + line * along.dot(target - p)) * (1.0 / det);
            let next = p + to_p;
            let mut moved = 0.0;
            for (k, (from, normal, partials)) in read.into_iter().enumerate() {
                let step = next - from;
                moved += step.length();
                if let Some((du, dv)) = partials {
                    let n = du.cross(dv);
                    let square = n.length_squared();
                    uv[k].0 += step.cross(dv).dot(n) / square;
                    uv[k].1 += du.cross(step).dot(n) / square;
                } else {
                    // Off the tangent plane the foot moves on by itself.
                    moved += (step.dot(normal)).abs();
                }
            }
            on = next;
            if !moved.is_finite() {
                return None;
            }
            let noise = 1e-14 * (1.0 + (p - Point3::new(0.0, 0.0, 0.0)).length());
            if moved <= noise || (moved <= 1e4 * noise && moved >= 0.5 * last) {
                for k in 0..2 {
                    if !self.faces[k].is_spline() {
                        uv[k] = self.faces[k].chart(on)?;
                    }
                }
                return Some(Node {
                    point: on,
                    tangent: line * (det.signum() / line.length()),
                    uv,
                });
            }
            last = moved;
        }
        None
    }

    /// The node read inside the borders of both faces, over a closed face's
    /// seam at its other image; `None` past a border, where a surface goes on
    /// only along its tangents.
    fn inside(&self, mut node: Node) -> Option<Node> {
        for _ in 0..4 {
            let uv = [
                self.faces[0].within(node.uv[0])?,
                self.faces[1].within(node.uv[1])?,
            ];
            if uv == node.uv {
                return Some(node);
            }
            node = self.settle(uv, node.point, node.tangent)?;
        }
        None
    }

    /// Points on the crossing curves, at least one on each closed curve if
    /// the work allows. All of the faces is looked at coarsely before any of
    /// it closely, as a little work done in one place may find nothing.
    fn seeds(&self, near: &[[&Patch; 2]], found: &mut Vec<Node>) -> Result<(), Stop> {
        let mut open: VecDeque<(Patch, Patch, u32)> = VecDeque::new();
        for [p, q] in near {
            self.work.step()?;
            if let Some(halves) = self.look(p, q, DEPTH, found)? {
                open.extend(halves.map(|(p, q)| (p, q, DEPTH - 1)));
            }
        }
        while let Some((p, q, depth)) = open.pop_front() {
            self.work.step()?;
            if let Some(halves) = self.look(&p, &q, depth, found)? {
                open.extend(halves.map(|(p, q)| (p, q, depth - 1)));
            }
        }
        Ok(())
    }

    /// Looks for a crossing of two patches; what is left to be looked at
    /// closer if that settles nothing.
    fn look(
        &self,
        p: &Patch,
        q: &Patch,
        depth: u32,
        found: &mut Vec<Node>,
    ) -> Result<Option<[(Patch, Patch); 2]>, Stop> {
        let mut axes = [p.normal.axis, q.normal.axis, p.normal.axis];
        if let Ok(across) = p.normal.axis.cross(q.normal.axis).normalize() {
            axes[2] = across;
        }
        if apart(
            (&p.corners, p.fat),
            (&q.corners, q.fat),
            &axes,
            self.scale.apart,
        ) {
            return Ok(None);
        }
        let between = angle(p.normal.axis, q.normal.axis);
        let between = between.min(std::f64::consts::PI - between);
        // No tangent plane of one is a tangent plane of the other: no curve
        // closes within the two patches.
        if p.normal.is_bounded() && q.normal.is_bounded() && between > p.normal.half + q.normal.half
        {
            let center = |r: &Patch| (0.5 * (r.u.0 + r.u.1), 0.5 * (r.v.0 + r.v.1));
            let start = [center(p), center(q)];
            let [(a, ..), (b, ..)] =
                [0, 1].map(|k| self.faces[k].first_order(start[k].0, start[k].1));
            if let Ok(along) = p.normal.axis.cross(q.normal.axis).normalize()
                && let Some(node) = self.settle(start, a + (b - a) * 0.5, along)
                && self.faces[0].holds(p, node.uv[0], 1.0)
                && self.faces[1].holds(q, node.uv[1], 1.0)
                && let Some(node) = self.inside(node)
            {
                found.push(node);
                return Ok(None);
            }
        }
        // The rest of the faces' surfaces may touch, or run into one another.
        let off = |k: usize, r: &Patch| self.bodies[k].is_off(self.at[k], r, self.trims[k]);
        if depth.is_multiple_of(4) && (off(0, p) || off(1, q)) {
            return Ok(None);
        }
        if depth == 0 || p.size().max(q.size()) < self.scale.least {
            return stop("two faces touch");
        }
        Ok(Some(if p.size() >= q.size() {
            self.faces[0].halves(p).map(|half| (half, q.clone()))
        } else {
            self.faces[1].halves(q).map(|half| (p.clone(), half))
        }))
    }

    /// Whether the faces plainly cross at a node that lies on both, clear of
    /// their boundaries, and each runs on past the other by more than what
    /// coincides.
    fn is_plain(&self, node: &Node) -> bool {
        let [Some(a), Some(b)] = [0, 1].map(|k| {
            let normal = self.faces[k].outward_at(node.point, node.uv[k])?;
            normal.normalize().ok()
        }) else {
            return false;
        };
        let sine = a.cross(b).length();
        if sine.is_nan() || sine <= PLAIN {
            return false;
        }
        let run = self.scale.run(sine);
        [a, b].iter().enumerate().all(|(k, normal)| {
            let (body, face, near) = (self.bodies[k], self.at[k], self.scale.near);
            let across = normal.cross(node.tangent) * run;
            let aside = [node.point + across, node.point - across]
                .map(|x| self.faces[k].foot_by(x, node.uv[k]).map(|(p, _)| p));
            matches!(aside, [Some(x), Some(y)]
                if self.faces[1 - k].parts([x, y], node.uv[1 - k], 2.0 * near))
                && !body.beside_boundary(face, node.point, run)
                && matches!(
                    body.on_face(face, self.trims[k], node.point, node.uv[k], near),
                    Ok(true)
                )
        })
    }
}

/// The pairs of patches of two faces whose boxes come within `gap` of each
/// other, up to `most` of them, and how many boxes were compared for it, at
/// most `64 most`.
pub(super) fn near<'a>(
    faces: [&'a FaceG; 2],
    rounds: [&Box3; 2],
    gap: f64,
    most: usize,
) -> (Vec<[&'a Patch; 2]>, usize) {
    // Those that come near the other face, in the order they begin along x.
    let [ours, theirs] = [0, 1].map(|k| {
        let hull = |p: &'a Patch| (Box3::round(std::iter::once((&p.corners[..], p.fat))), p);
        let mut near: Vec<(Box3, &Patch)> = faces[k]
            .patches
            .iter()
            .map(hull)
            .filter(|(hull, _)| !hull.apart(rounds[1 - k], gap))
            .collect();
        near.compact_sort_by(|a, b| a.0.start().total_cmp(&b.0.start()));
        near
    });
    let (mut pairs, mut compared) = (Vec::new(), 0);
    let mut theirs = &theirs[..];
    for (round, p) in &ours {
        // What ends before this one ends before all that follow.
        let gone = |(other, _): &&(Box3, _)| other.end() + gap < round.start();
        theirs = &theirs[theirs.iter().take_while(gone).count()..];
        for (other, q) in theirs {
            if other.start() > round.end() + gap {
                break;
            }
            compared += 1;
            if !round.apart(other, gap) {
                pairs.push([*p, *q]);
            }
            if pairs.len() == most || compared == BOXES_A_STEP * most {
                return (pairs, compared);
            }
        }
    }
    (pairs, compared)
}

/// Points where a face of one body plainly crosses a face of the other, clear
/// of the boundaries of both. Pairs that touch or take too long are passed
/// over, so points may be missing, but none is wrong.
pub(super) fn evident(
    topo: &Topology,
    bodies: [&Body; 2],
    scale: Scale,
    work: &Work<'_>,
) -> Vec<Point3> {
    let [ours, theirs] = bodies.map(|body| {
        let read = |face: &FaceG| {
            let round = face.round();
            (round, Trim::new(topo, face.id))
        };
        body.faces.iter().map(read).collect::<Vec<_>>()
    });
    let mut all = Vec::new();
    for (i, (round, trim)) in ours.iter().enumerate() {
        for (j, (other, other_trim)) in theirs.iter().enumerate() {
            if round.apart(other, scale.apart) {
                continue;
            }
            if work.done.get() > ALL_STEPS {
                return all;
            }
            let faces = [&bodies[0].faces[i], &bodies[1].faces[j]];
            let (open, compared) = near(faces, [round, other], scale.apart, MOST_PAIRS);
            let steps = Work::limited(work.context, PAIR_STEPS + open.len() as u64);
            let pair = Pair {
                faces,
                bodies,
                at: [i, j],
                trims: [trim, other_trim],
                scale,
                work: &steps,
            };
            let mut found = Vec::new();
            // What was found before a pair is given up stands.
            pair.seeds(&open, &mut found).ok();
            let boxes = (compared / BOXES_A_STEP) as u64;
            work.done.set(work.done.get() + steps.done.get() + boxes);
            all.extend(found.iter().filter(|n| pair.is_plain(n)).map(|n| n.point));
        }
    }
    all
}
