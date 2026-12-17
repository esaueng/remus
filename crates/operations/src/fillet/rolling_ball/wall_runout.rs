//! A lone straight convex stripe that runs end-on into a cylindrical wall.
//!
//! A block's top edge that dead-ends in a round boss has, at its end vertex
//! `V`, the stripe's two planar supports and the boss wall, which rises past
//! the edge and faces back along it. The rolling ball stops where it meets
//! the wall, so the band is its cylinder cut by the wall's:
//!
//! - each contact line runs on to the wall, landing on the edge the wall
//!   shares with that support (a ruling, or a rim arc);
//! - the band's end boundary is the curve where the two cylinders cross. It
//!   has no conic form (the axes are skew), so it is carried as a cubic
//!   fitted through exact points until it stays within a tenth of the
//!   linear tolerance of both cylinders;
//! - the wall grows over the sliver the band uncovers: its loop trades the
//!   path `contact → V → contact` along its two edges for that end boundary.
//!
//! A bore's wall is the same cell met from within (a tongue reaching into a
//! round hole): the contact lines run on to the bore's farther crossing.
//!
//! The wall's own seam may end on the traded path — at `V` itself for a
//! primitive boss standing on the block's corner, or on the rim arc beside
//! it. A seam carries no geometry, so its foot slides along its ruling to
//! the end boundary, which is split there (a kink on the stripe's end).
//!
//! A boss whose seam is not on the block's wall comes out of the union as
//! two faces of one cylinder, the band above the block and the part beside
//! it, meeting along the block's top. Each then holds one of the two edges
//! at `V`. One of them grows over the sliver — the one without a seam, so
//! that a full-turn band keeps whole rims; the other keeps its region and
//! has its edge split at the contact, the piece from there to `V` becoming
//! a boundary between the two walls. A seam of that other wall ending on
//! the piece stays where it is. The rebuild leaves every wall restated
//! here, and each face its merge would group with one, out of its face
//! merge, so the two stay the two faces they were: merged, such a seam
//! would stop short inside the wall.
//!
//! Walls are restated edge by edge (`boolean::RewiredOuters`) rather
//! than as polygons: they keep every rim, ruling and seam they had, closed
//! ones included. Several stripes may end on one wall; each edits the loop
//! the last one left.
//!
//! Anything outside this cell returns `None` and the caller keeps its
//! previous handling.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::VertexId;

use super::HashMap;
use crate::boolean::{BoundaryCurveOverride, WireSpan};

/// The least `|cos|` between the stripe's direction and the wall's normal
/// for the two to cross cleanly: below it the end boundary grazes the wall
/// and its points are ill-conditioned.
const MIN_CROSSING: f64 = 0.05;

/// How far the fitted end boundary may stray from either cylinder, as a
/// fraction of the linear tolerance.
const END_FIT_TARGET: f64 = 0.1;

/// Places between every two fitted points where the fit is read.
const END_FIT_SAMPLES: u32 = 7;

/// One stripe's end on a wall.
#[derive(Clone, Copy, Debug)]
pub(super) struct WallRunout {
    /// The end contacts on the stripe's two supports, in the caller's order.
    pub(super) contacts: [Point3; 2],
    /// Where the wall's seam crosses the end boundary strictly between the
    /// contacts.
    pub(super) kink: Option<Point3>,
}

/// One stripe end to qualify.
pub(super) struct StripeEnd {
    pub(super) edge: EdgeId,
    pub(super) vertex: VertexId,
    /// The stripe's supports, both planar.
    pub(super) supports: [FaceId; 2],
    /// The rolling ball's centre on the vertex's own section.
    pub(super) centre: Point3,
    /// Its contacts there, on `supports[0]` and `supports[1]`.
    pub(super) section: [Point3; 2],
    pub(super) radius: f64,
}

/// One step of a wall's restated loop, `from → to` in loop order.
#[derive(Clone, Copy, Debug)]
enum Step {
    /// The span of a source edge between fractions `lo < hi` of its domain.
    Edge {
        edge: EdgeId,
        forward: bool,
        lo: f64,
        hi: f64,
        from: Point3,
        to: Point3,
    },
    /// A re-footed seam ruling.
    Ruling { from: Point3, to: Point3 },
    /// A piece of a stripe's end boundary.
    Cap { from: Point3, to: Point3 },
}

impl Step {
    const fn ends(&self) -> (Point3, Point3) {
        match *self {
            Self::Edge { from, to, .. } | Self::Ruling { from, to } | Self::Cap { from, to } => {
                (from, to)
            }
        }
    }

    /// The same span run the other way.
    const fn reversed(&self) -> Self {
        match *self {
            Self::Edge {
                edge,
                forward,
                lo,
                hi,
                from,
                to,
            } => Self::Edge {
                edge,
                forward: !forward,
                lo,
                hi,
                from: to,
                to: from,
            },
            Self::Ruling { from, to } => Self::Ruling { from: to, to: from },
            Self::Cap { from, to } => Self::Cap { from: to, to: from },
        }
    }
}

/// The walls stripes end on: each wall's restated loop, the curves of the
/// stripes' end boundaries, and the vertices the stripes' supports no
/// longer reach (other than the stripe-end vertices themselves).
#[derive(Default)]
pub(super) struct WallWires {
    wires: HashMap<usize, Vec<Step>>,
    curves: Vec<BoundaryCurveOverride>,
    dropped: Vec<Point3>,
}

/// A wall's restated outer loop, with the curves of its trimmed edges.
pub(super) type WallOuter = (Vec<WireSpan>, Vec<BoundaryCurveOverride>);

/// What one support's contact cuts out of a wall's loop.
struct Cut {
    /// Steps wholly between `V` and the contact, in order from `V`.
    removed: Vec<usize>,
    /// The step the contact lands inside, split there: the piece from `V`'s
    /// side to the contact (run towards the contact) and the piece kept.
    trimmed: Option<(usize, Step, Step)>,
    /// Vertices passed on the way from `V` to the contact.
    passed: Vec<Point3>,
    /// The contact; an existing vertex's own position when it lands on one.
    contact: Point3,
}

impl WallWires {
    /// Whether `point` is a vertex a stripe's end passed on its way to a
    /// wall: the support polygon that lists it must drop it.
    pub(super) fn dropped(&self, point: Point3, tol: Tolerance) -> bool {
        self.dropped
            .iter()
            .any(|&gone| (gone - point).length() <= tol.linear)
    }

    /// The end-boundary curves published so far; each is handed over once.
    pub(super) fn take_curves(&mut self) -> Vec<BoundaryCurveOverride> {
        std::mem::take(&mut self.curves)
    }

    /// The restated outer loop of wall `face`, with the curves of its
    /// trimmed edges, or `None` when no stripe ends on it.
    pub(super) fn wall_outer(
        &self,
        topo: &Topology,
        face: FaceId,
    ) -> Result<Option<WallOuter>, crate::OperationsError> {
        let Some(steps) = self.wires.get(&face.index()) else {
            return Ok(None);
        };
        let mut outer = Vec::with_capacity(steps.len());
        let mut curves = Vec::new();
        for step in steps {
            match *step {
                Step::Edge {
                    edge,
                    forward,
                    lo,
                    hi,
                    from,
                    to,
                } => {
                    if lo <= 0.0 && hi >= 1.0 {
                        outer.push(WireSpan::Source { edge, forward });
                        continue;
                    }
                    outer.push(WireSpan::Joined {
                        start: from,
                        end: to,
                    });
                    let source = topo.edge(edge)?;
                    if matches!(source.curve(), EdgeCurve::Line) {
                        continue;
                    }
                    let (t0, t1) =
                        crate::authoritative_edge_domain(source, "fillet wall runout boundary")?;
                    let (start, end) = if forward { (from, to) } else { (to, from) };
                    curves.push(BoundaryCurveOverride {
                        start,
                        end,
                        curve: source.curve().clone(),
                        trim: ((t1 - t0).mul_add(lo, t0), (t1 - t0).mul_add(hi, t0)),
                    });
                }
                Step::Ruling { from, to } | Step::Cap { from, to } => {
                    outer.push(WireSpan::Joined {
                        start: from,
                        end: to,
                    });
                }
            }
        }
        Ok(Some((outer, curves)))
    }

    /// The loop of wall `face` as the last stripe left it.
    fn steps(&self, topo: &Topology, face: FaceId) -> Result<Vec<Step>, crate::OperationsError> {
        if let Some(steps) = self.wires.get(&face.index()) {
            return Ok(steps.clone());
        }
        let mut steps = Vec::new();
        for oe in topo.wire(topo.face(face)?.outer_wire())?.edges() {
            let source = topo.edge(oe.edge())?;
            let start = topo.vertex(source.start())?.point();
            let end = topo.vertex(source.end())?.point();
            let (from, to) = if oe.is_forward() {
                (start, end)
            } else {
                (end, start)
            };
            steps.push(Step::Edge {
                edge: oe.edge(),
                forward: oe.is_forward(),
                lo: 0.0,
                hi: 1.0,
                from,
                to,
            });
        }
        Ok(steps)
    }

    /// Qualify `stripe`'s end as a runout onto a cylindrical wall and, if it
    /// is one, restate the wall's loop for it.
    #[allow(clippy::too_many_lines)]
    pub(super) fn qualify(
        &mut self,
        topo: &Topology,
        stripe: &StripeEnd,
        vertex_faces: &HashMap<usize, Vec<FaceId>>,
        edge_to_faces: &HashMap<usize, Vec<FaceId>>,
        tol: Tolerance,
    ) -> Result<Option<WallRunout>, crate::OperationsError> {
        let same = |a: Point3, b: Point3| (a - b).length() <= tol.linear;
        let edge = topo.edge(stripe.edge)?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(None);
        }
        let far_vertex = if edge.start() == stripe.vertex {
            edge.end()
        } else {
            edge.start()
        };
        let corner = topo.vertex(stripe.vertex)?.point();
        let Ok(outward) = (corner - topo.vertex(far_vertex)?.point()).normalize() else {
            return Ok(None);
        };

        // Besides the two supports, the vertex has one cylinder, as one face
        // or as two.
        let Some(corner_faces) = vertex_faces.get(&stripe.vertex.index()) else {
            return Ok(None);
        };
        let mut walls: Vec<FaceId> = corner_faces
            .iter()
            .copied()
            .filter(|face| !stripe.supports.contains(face))
            .collect();
        walls.compact_sort_by_key(|face| face.index());
        walls.dedup();
        if walls.is_empty() || walls.len() > 2 {
            return Ok(None);
        }
        let wall_face = topo.face(walls[0])?;
        let FaceSurface::Cylinder(cylinder) = wall_face.surface() else {
            return Ok(None);
        };
        let (origin, axis, wall_radius) = (cylinder.origin(), cylinder.axis(), cylinder.radius());
        let reversed = wall_face.is_reversed();
        let radial = |p: Point3| {
            let q = p - origin;
            q - axis * q.dot(axis)
        };
        for &other in &walls[1..] {
            let face = topo.face(other)?;
            let FaceSurface::Cylinder(twin) = face.surface() else {
                return Ok(None);
            };
            if face.is_reversed() != reversed
                || (twin.radius() - wall_radius).abs() > tol.linear
                || twin.axis().cross(axis).length() > tol.angular.max(1e-12)
                || radial(twin.origin()).length() > tol.linear
            {
                return Ok(None);
            }
        }
        // The corner must be on each wall's outer loop; holes are copied.
        for &wall in &walls {
            let on_outer = topo
                .wire(topo.face(wall)?.outer_wire())?
                .edges()
                .iter()
                .any(|oe| {
                    topo.edge(oe.edge())
                        .is_ok_and(|e| e.start() == stripe.vertex || e.end() == stripe.vertex)
                });
            if !on_outer {
                return Ok(None);
            }
        }
        // The wall's outward normal against the stripe's direction: at most
        // `-MIN_CROSSING` where the stripe runs cleanly into the wall.
        let facing = |p: Point3| {
            let cosine = radial(p).dot(outward) / wall_radius;
            if reversed { -cosine } else { cosine }
        };
        if facing(corner) > -MIN_CROSSING {
            return Ok(None);
        }

        // A point of the vertex's section carried along the stripe onto the
        // wall: where its line enters the wall's material.
        let across = outward - axis * outward.dot(axis);
        let across2 = across.dot(across);
        if across2 <= MIN_CROSSING * MIN_CROSSING {
            return Ok(None);
        }
        let slide = |p: Point3| -> Option<Point3> {
            let q = radial(p);
            let b = q.dot(across);
            let c = wall_radius.mul_add(-wall_radius, q.dot(q));
            let discriminant = b.mul_add(b, -(across2 * c));
            if discriminant <= 0.0 {
                return None;
            }
            let root = discriminant.sqrt();
            // The stripe meets a boss from outside (the nearer crossing) and
            // a bore from inside (the farther one).
            let t = if reversed {
                (-b + root) / across2
            } else {
                (-b - root) / across2
            };
            let landed = p + outward * t;
            (facing(landed) <= -MIN_CROSSING).then_some(landed)
        };

        // The band's section arc from contact 0 to contact 1.
        let from_centre = [
            stripe.section[0] - stripe.centre,
            stripe.section[1] - stripe.centre,
        ];
        let Ok(e1) = from_centre[0].normalize() else {
            return Ok(None);
        };
        let Ok(e2) = (from_centre[1] - e1 * from_centre[1].dot(e1)).normalize() else {
            return Ok(None);
        };
        let turn = from_centre[1].dot(e2).atan2(from_centre[1].dot(e1));
        let on_end = |fraction: f64| -> Option<Point3> {
            let (sin, cos) = (fraction * turn).sin_cos();
            slide(stripe.centre + (e1 * cos + e2 * sin) * stripe.radius)
        };
        let (Some(landed0), Some(landed1)) = (slide(stripe.section[0]), slide(stripe.section[1]))
        else {
            return Ok(None);
        };

        // Each contact's cut along the edges a wall shares with its support.
        let mut loops: Vec<Vec<Step>> = Vec::with_capacity(walls.len());
        for &wall in &walls {
            loops.push(self.steps(topo, wall)?);
        }
        let walk = |support: FaceId,
                    target: Point3|
         -> Result<Option<(usize, Cut)>, crate::OperationsError> {
            // Whether step `index` of wall `which` is an uncut edge shared
            // with this support that ends at `at`.
            let holds = |which: usize, step: &Step, at: Point3, cut: &Cut, index: usize| {
                let Step::Edge { edge, from, to, .. } = step else {
                    return false;
                };
                !cut.removed.contains(&index)
                    && (same(*from, at) || same(*to, at))
                    && edge_to_faces.get(&edge.index()).is_some_and(|faces| {
                        faces.contains(&support) && faces.contains(&walls[which])
                    })
            };
            let mut cut = Cut {
                removed: Vec::new(),
                trimmed: None,
                passed: Vec::new(),
                contact: target,
            };
            // The wall holding this support's edge at the corner.
            let mut owners = (0..walls.len()).filter(|&which| {
                loops[which]
                    .iter()
                    .enumerate()
                    .any(|(index, step)| holds(which, step, corner, &cut, index))
            });
            let (Some(which), None) = (owners.next(), owners.next()) else {
                return Ok(None);
            };
            let steps = &loops[which];
            let mut at = corner;
            for _ in 0..steps.len() {
                let mut leaving = steps
                    .iter()
                    .enumerate()
                    .filter(|(index, step)| holds(which, step, at, &cut, *index));
                let (Some((index, step)), None) = (leaving.next(), leaving.next()) else {
                    return Ok(None);
                };
                let Step::Edge {
                    edge,
                    forward,
                    lo,
                    hi,
                    from,
                    to,
                } = *step
                else {
                    return Ok(None);
                };
                if same(from, to) {
                    return Ok(None);
                }
                // Which end of the span is `at`: its low or its high fraction.
                let leaves = same(from, at);
                let at_low = leaves == forward;
                let beyond = if leaves { to } else { from };
                if same(target, beyond) {
                    cut.removed.push(index);
                    cut.contact = beyond;
                    return Ok(Some((which, cut)));
                }
                if let Some(fraction) = fraction_on_edge(topo, edge, target, tol)?
                    && fraction > lo
                    && fraction < hi
                    && !same(target, at)
                {
                    let (near, kept) = if at_low {
                        ((lo, fraction), (fraction, hi))
                    } else {
                        ((fraction, hi), (lo, fraction))
                    };
                    let piece = |(lo, hi): (f64, f64), from: Point3, to: Point3| Step::Edge {
                        edge,
                        forward,
                        lo,
                        hi,
                        from,
                        to,
                    };
                    // `near` runs `at → target`; `kept` keeps loop order.
                    let (near, kept) = if leaves {
                        (piece(near, at, target), piece(kept, target, to))
                    } else {
                        (
                            piece(near, target, at).reversed(),
                            piece(kept, from, target),
                        )
                    };
                    cut.trimmed = Some((index, near, kept));
                    return Ok(Some((which, cut)));
                }
                // The contact lies past this span's far end, which must be a
                // real vertex only this wall and this support stand on: a
                // split of the curve they share, such as the wall's own
                // seam ending there.
                let source = topo.edge(edge)?;
                let beyond_vertex = if at_low {
                    if hi < 1.0 {
                        return Ok(None);
                    }
                    source.end()
                } else {
                    if lo > 0.0 {
                        return Ok(None);
                    }
                    source.start()
                };
                let only_here = vertex_faces
                    .get(&beyond_vertex.index())
                    .is_some_and(|faces| {
                        faces
                            .iter()
                            .all(|face| *face == walls[which] || *face == support)
                    });
                if !only_here {
                    return Ok(None);
                }
                cut.removed.push(index);
                cut.passed.push(beyond);
                at = beyond;
            }
            Ok(None)
        };
        let (Some((wall0, cut0)), Some((wall1, cut1))) = (
            walk(stripe.supports[0], landed0)?,
            walk(stripe.supports[1], landed1)?,
        ) else {
            return Ok(None);
        };
        let contacts = [cut0.contact, cut1.contact];
        if same(contacts[0], contacts[1]) || (walls.len() == 2 && wall0 == wall1) {
            return Ok(None);
        }

        // With two walls, one grows over the sliver and the other only has its
        // edge split at its contact. A wall with a seam is a full-turn band:
        // it keeps its rims whole and the other grows. Failing that, the wall
        // holding a ruling at the corner grows.
        let has_seam = |which: usize| {
            loops[which].iter().enumerate().any(|(index, step)| {
                let Step::Edge { edge, .. } = step else {
                    return false;
                };
                loops[which][index + 1..]
                    .iter()
                    .any(|other| matches!(other, Step::Edge { edge: e, .. } if e == edge))
            })
        };
        let starts_on_ruling = |which: usize, cut: &Cut| -> Result<bool, crate::OperationsError> {
            let first = cut
                .removed
                .first()
                .copied()
                .or_else(|| cut.trimmed.as_ref().map(|(index, _, _)| *index));
            let Some(Step::Edge { edge, .. }) = first.map(|index| loops[which][index]) else {
                return Ok(false);
            };
            let source = topo.edge(edge)?;
            let span = topo.vertex(source.end())?.point() - topo.vertex(source.start())?.point();
            Ok(
                matches!(source.curve(), EdgeCurve::Line)
                    && span.cross(axis).length() <= tol.linear,
            )
        };
        // Whether the wall of support 1 (not support 0) is the one to grow.
        let second_grows = wall0 != wall1 && {
            let seams = (has_seam(wall0), has_seam(wall1));
            let rulings = (
                starts_on_ruling(wall0, &cut0)?,
                starts_on_ruling(wall1, &cut1)?,
            );
            if seams.0 != seams.1 {
                seams.0
            } else if rulings.0 != rulings.1 {
                rulings.1
            } else {
                walls[wall1].index() < walls[wall0].index()
            }
        };
        // The wall that grows with the cuts that take steps out of its loop
        // and, between two walls, the other wall with its cut.
        let (grow_wall, own_cuts, stay): (usize, Vec<&Cut>, Option<(usize, &Cut)>) =
            if wall0 == wall1 {
                (wall0, vec![&cut0, &cut1], None)
            } else if second_grows {
                (wall1, vec![&cut1], Some((wall0, &cut0)))
            } else {
                (wall0, vec![&cut0], Some((wall1, &cut1)))
            };
        let steps = &loops[grow_wall];

        // Every step of the growing wall standing on the traded path is cut
        // by a contact, or is the wall's seam ending there. Between two
        // walls the corner stays a vertex, so a seam ending on it stays put.
        let feet: Vec<Point3> = own_cuts
            .iter()
            .flat_map(|cut| cut.passed.iter().copied())
            .chain((wall0 == wall1).then_some(corner))
            .collect();
        let on_path = |p: Point3| feet.iter().any(|&foot| same(foot, p));
        let is_cut = |index: usize| {
            own_cuts.iter().any(|cut| {
                cut.removed.contains(&index)
                    || cut.trimmed.as_ref().is_some_and(|(at, _, _)| *at == index)
            })
        };
        let mut seam: Vec<usize> = Vec::new();
        for (index, step) in steps.iter().enumerate() {
            let (from, to) = step.ends();
            if is_cut(index) || !(on_path(from) || on_path(to)) {
                continue;
            }
            // A seam: a whole ruling the loop runs both ways.
            let Step::Edge { edge, lo, hi, .. } = *step else {
                return Ok(None);
            };
            let uses = steps
                .iter()
                .filter(|other| matches!(other, Step::Edge { edge: e, .. } if *e == edge))
                .count();
            if uses != 2
                || lo > 0.0
                || hi < 1.0
                || !matches!(topo.edge(edge)?.curve(), EdgeCurve::Line)
                || (on_path(from) && on_path(to))
            {
                return Ok(None);
            }
            seam.push(index);
        }
        if !(seam.is_empty() || seam.len() == 2) {
            return Ok(None);
        }

        // Where the seam's ruling crosses the end boundary.
        let mut nodes: Vec<(f64, Point3)> = vec![(0.0, contacts[0]), (1.0, contacts[1])];
        let mut refoot: Option<(Point3, Point3)> = None;
        let mut kink = None;
        if let Some(&first) = seam.first() {
            let (from, to) = steps[first].ends();
            let (foot, top) = if on_path(from) {
                (from, to)
            } else {
                (to, from)
            };
            let other = steps[seam[1]].ends();
            if !(same(other.0, top) && same(other.1, foot)
                || same(other.0, foot) && same(other.1, top))
            {
                return Ok(None);
            }
            let foot_radial = radial(foot);
            // Signed arc length round the wall from the seam's ruling.
            let offset = |p: Point3| {
                let r = radial(p);
                foot_radial.cross(r).dot(axis).atan2(foot_radial.dot(r)) * wall_radius
            };
            let (g0, g1) = (offset(contacts[0]), offset(contacts[1]));
            let crossing = if g0.abs() <= tol.linear {
                contacts[0]
            } else if g1.abs() <= tol.linear {
                contacts[1]
            } else if g0 * g1 < 0.0 {
                let (mut low, mut high) = (0.0_f64, 1.0_f64);
                for _ in 0..64 {
                    let middle = 0.5 * (low + high);
                    let Some(p) = on_end(middle) else {
                        return Ok(None);
                    };
                    if offset(p) * g0 > 0.0 {
                        low = middle;
                    } else {
                        high = middle;
                    }
                }
                let fraction = 0.5 * (low + high);
                let Some(p) = on_end(fraction) else {
                    return Ok(None);
                };
                if same(p, contacts[0]) {
                    contacts[0]
                } else if same(p, contacts[1]) {
                    contacts[1]
                } else {
                    nodes.insert(1, (fraction, p));
                    kink = Some(p);
                    p
                }
            } else {
                return Ok(None);
            };
            // The re-footed seam is still a ruling, and still has length.
            let ruling = crossing - top;
            if (ruling - axis * ruling.dot(axis)).length() > tol.linear || same(crossing, top) {
                return Ok(None);
            }
            refoot = Some((foot, crossing));
        }

        // The end boundary's pieces, fitted until they stay on both walls.
        let off_walls = |p: Point3| {
            let q = p - stripe.centre;
            let stripe_radial = (q - outward * q.dot(outward)).length();
            (stripe_radial - stripe.radius)
                .abs()
                .max((radial(p).length() - wall_radius).abs())
        };
        let mut pieces: Vec<BoundaryCurveOverride> = Vec::new();
        for pair in nodes.windows(2) {
            let Some(curve) = fit_end_boundary(&on_end, pair[0], pair[1], &off_walls, tol) else {
                log::debug!("fillet wall runout: the end boundary's fit did not settle");
                return Ok(None);
            };
            let trim = curve.domain();
            pieces.push(BoundaryCurveOverride {
                start: pair[0].1,
                end: pair[1].1,
                curve: EdgeCurve::NurbsCurve(curve),
                trim,
            });
        }

        // The path the growing wall takes in place of what was cut: the end
        // boundary and, between two walls, on along the other wall's edge
        // back to the corner.
        let mut detour: Vec<Step> = nodes
            .windows(2)
            .map(|pair| Step::Cap {
                from: pair[0].1,
                to: pair[1].1,
            })
            .collect();
        let mut restated: Vec<(usize, Vec<Step>)> = Vec::with_capacity(2);
        if let Some((stay_wall, stay_cut)) = stay {
            if second_grows {
                // The growing wall holds contact 1: run the end boundary
                // from there.
                detour.reverse();
                for step in &mut detour {
                    *step = step.reversed();
                }
            }
            // The other wall's edge from its contact back to the corner, and
            // that wall's loop with the edge split at the contact.
            let stay_steps = &loops[stay_wall];
            let mut back: Vec<Step> = Vec::new();
            if let Some((_, near, _)) = stay_cut.trimmed {
                back.push(near.reversed());
            }
            back.extend(
                stay_cut
                    .removed
                    .iter()
                    .rev()
                    .map(|&index| stay_steps[index]),
            );
            // Chain them head to tail from the contact.
            let mut at = stay_cut.contact;
            for step in &mut back {
                if !same(step.ends().0, at) {
                    *step = step.reversed();
                }
                if !same(step.ends().0, at) {
                    return Ok(None);
                }
                at = step.ends().1;
            }
            if !same(at, corner) {
                return Ok(None);
            }
            detour.extend(back);
            let mut split: Vec<Step> = Vec::with_capacity(stay_steps.len() + 1);
            for (index, step) in stay_steps.iter().enumerate() {
                match stay_cut.trimmed {
                    Some((at, near, kept)) if at == index => {
                        // Loop order: whichever piece starts where the
                        // source step did.
                        let near = if same(near.ends().0, step.ends().0)
                            || same(near.ends().1, step.ends().1)
                        {
                            near
                        } else {
                            near.reversed()
                        };
                        if same(near.ends().0, step.ends().0) {
                            split.extend([near, kept]);
                        } else {
                            split.extend([kept, near]);
                        }
                    }
                    _ => split.push(*step),
                }
            }
            restated.push((stay_wall, split));
        }

        // The growing wall's loop: cut steps go, the seam is re-footed, and
        // each gap left is closed along the detour.
        let mut kept: Vec<Step> = Vec::with_capacity(steps.len());
        for (index, step) in steps.iter().enumerate() {
            if own_cuts.iter().any(|cut| cut.removed.contains(&index)) {
                continue;
            }
            if let Some((_, _, trimmed)) = own_cuts
                .iter()
                .filter_map(|cut| cut.trimmed.as_ref())
                .find(|(at, _, _)| *at == index)
            {
                kept.push(*trimmed);
                continue;
            }
            if seam.contains(&index)
                && let Some((foot, crossing)) = refoot
            {
                let (from, to) = step.ends();
                kept.push(Step::Ruling {
                    from: if same(from, foot) { crossing } else { from },
                    to: if same(to, foot) { crossing } else { to },
                });
                continue;
            }
            kept.push(*step);
        }
        if kept.len() < 2 || detour.is_empty() {
            return Ok(None);
        }
        // Detour node `k` starts detour step `k`; the last node ends it.
        let node_at = |p: Point3| {
            detour
                .iter()
                .position(|step| same(step.ends().0, p))
                .or_else(|| same(detour[detour.len() - 1].ends().1, p).then_some(detour.len()))
        };
        let mut closed: Vec<Step> = Vec::with_capacity(kept.len() + detour.len());
        let mut used = vec![0_usize; detour.len()];
        for (index, step) in kept.iter().enumerate() {
            closed.push(*step);
            let end = step.ends().1;
            let start = kept[(index + 1) % kept.len()].ends().0;
            if same(end, start) {
                continue;
            }
            let (Some(a), Some(b)) = (node_at(end), node_at(start)) else {
                return Ok(None);
            };
            if a < b {
                for k in a..b {
                    used[k] += 1;
                    closed.push(detour[k]);
                }
            } else {
                for k in (b..a).rev() {
                    used[k] += 1;
                    closed.push(detour[k].reversed());
                }
            }
        }
        // The growing wall runs the whole detour exactly once.
        if used.iter().any(|&count| count != 1) {
            return Ok(None);
        }
        restated.push((grow_wall, closed));

        for (which, steps) in restated {
            self.wires.insert(walls[which].index(), steps);
        }
        self.curves.extend(pieces);
        self.dropped.extend(cut0.passed);
        self.dropped.extend(cut1.passed);
        Ok(Some(WallRunout { contacts, kink }))
    }
}

/// Where `point` lies on `edge`, as a fraction of its parameter domain, or
/// `None` when it is off the edge's curve or the curve is neither a line
/// nor a circle.
fn fraction_on_edge(
    topo: &Topology,
    edge: EdgeId,
    point: Point3,
    tol: Tolerance,
) -> Result<Option<f64>, crate::OperationsError> {
    let source = topo.edge(edge)?;
    let start = topo.vertex(source.start())?.point();
    let end = topo.vertex(source.end())?.point();
    Ok(match source.curve() {
        EdgeCurve::Line => {
            let span = end - start;
            let length2 = span.dot(span);
            if length2 <= tol.linear * tol.linear {
                return Ok(None);
            }
            let fraction = (point - start).dot(span) / length2;
            ((start + span * fraction - point).length() <= tol.linear).then_some(fraction)
        }
        EdgeCurve::Circle(circle) => {
            let (t0, t1) = crate::authoritative_edge_domain(source, "fillet wall runout")?;
            let t = circle.project(point);
            if (circle.evaluate(t) - point).length() > tol.linear {
                return Ok(None);
            }
            (-2..=2)
                .map(|turns| (f64::from(turns).mul_add(std::f64::consts::TAU, t) - t0) / (t1 - t0))
                .find(|fraction| (0.0..=1.0).contains(fraction))
        }
        EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => None,
    })
}

/// A cubic through exact points of the end boundary between two of its
/// nodes, refined until it stays within [`END_FIT_TARGET`] of the linear
/// tolerance of both cylinders. `None` when it does not settle.
///
/// The fit is exact at its points and strays between them, not always
/// furthest at the middle (the last spans of a steep end peak off-centre).
/// It is read at [`END_FIT_SAMPLES`] places between every two points and
/// held there to half the target, which leaves the other half for what the
/// samples straddle.
fn fit_end_boundary(
    on_end: &dyn Fn(f64) -> Option<Point3>,
    (from, start): (f64, Point3),
    (to, end): (f64, Point3),
    off_walls: &dyn Fn(Point3) -> f64,
    tol: Tolerance,
) -> Option<NurbsCurve> {
    for spans in [8_u32, 16, 32, 64, 128, 256, 512, 1024] {
        let mut points = Vec::with_capacity(spans as usize + 1);
        points.push(start);
        for k in 1..spans {
            let fraction = f64::from(k) / f64::from(spans);
            points.push(on_end((to - from).mul_add(fraction, from))?);
        }
        points.push(end);
        let curve = remus_math::nurbs::fitting::interpolate(&points, 3).ok()?;
        let (t0, t1) = curve.domain();
        let mut chord = Vec::with_capacity(points.len());
        chord.push(0.0);
        for pair in points.windows(2) {
            chord.push(chord[chord.len() - 1] + (pair[1] - pair[0]).length());
        }
        let total = chord[chord.len() - 1];
        if total <= tol.linear {
            return None;
        }
        let settled = chord.windows(2).all(|pair| {
            (1..=END_FIT_SAMPLES).all(|sample| {
                let fraction = f64::from(sample) / f64::from(END_FIT_SAMPLES + 1);
                let u = (pair[1] - pair[0]).mul_add(fraction, pair[0]) / total;
                off_walls(curve.evaluate((t1 - t0).mul_add(u, t0)))
                    <= 0.5 * END_FIT_TARGET * tol.linear
            })
        });
        if settled {
            return Some(curve);
        }
    }
    None
}
