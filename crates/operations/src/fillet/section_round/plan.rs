//! Which ball rounds a corner of a section, and where its round ends.
//!
//! The two sides of the section are walked outward from the corner. While
//! each contact stays on its side the round is the circle tangent to both.
//! Where a contact runs past the end of a side, what lies beyond decides:
//!
//! - a smooth end, with a side beyond that is straight or curves the other
//!   way than the round: the ball rolls onto it;
//! - a smooth end, with a side beyond that curves the same way: the ball
//!   keeps its place, as if the side ran on, and the round is trimmed where
//!   its circle crosses the side beyond (a convex round only: a concave
//!   one's ball would stand in that side, and [`super::clear`] refuses it);
//! - a sharp end that is itself being rounded: the ball bridges the side
//!   between the two corners and rests against the sides beyond it;
//! - a sharp end the ball can touch from where it stands (a ball inside the
//!   material a concave one, a ball outside it a convex one): it rides there;
//! - any other sharp end: the ball does not fit.

use remus_math::vec::Vec2;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;

use super::outline::{Piece, Rest, Trace, arc_from, centres, cross, touch};

/// Two sides meeting at less than this angle, and not smoothly, are left to
/// refuse: whether they are one face to the ball would be a guess.
pub(super) const LEAST_BEND: f64 = 1e-3;
/// The most sides one round may walk over, each way.
const MOST_SIDES: usize = 16;
/// How near half a turn, or nothing, a round's own arc may come.
const LEAST_ARC: f64 = 1e-6;

/// One side of the section: a face, walked away from the corner.
#[derive(Clone, Copy, Debug)]
pub(super) struct Side {
    pub(super) face: FaceId,
    pub(super) trace: Trace,
    /// The boundary it is entered over.
    pub(super) from: EdgeId,
    /// The boundary at its far end; `None` where the side ends some other
    /// way, and then no round may reach that end.
    pub(super) to: Option<EdgeId>,
    pub(super) piece: Piece,
}

/// How a face leaves one of its boundaries, whatever its far end.
#[derive(Clone, Copy, Debug)]
pub(super) struct Leaving {
    pub(super) face: FaceId,
    pub(super) trace: Trace,
    pub(super) at: Vec2,
    pub(super) way: Vec2,
}

/// The section of a body the planner walks.
pub(super) trait Section {
    /// The faces either side of `edge`.
    fn beside(&self, edge: EdgeId) -> Option<[FaceId; 2]>;
    fn leaving(&self, face: FaceId, over: EdgeId) -> Option<Leaving>;
    fn side(&self, face: FaceId, over: EdgeId) -> Option<Side>;
}

/// Where a round ends on one side.
#[derive(Clone, Copy, Debug)]
pub(super) struct End {
    /// Every side before this one is taken whole.
    pub(super) side: usize,
    /// Whether this one is too: the round ends at its far boundary.
    pub(super) whole: bool,
    pub(super) at: Vec2,
}

/// One round of the section.
#[derive(Debug)]
pub(super) struct Round {
    /// The edges it rounds: one, or the two either side of a face it bridges.
    pub(super) edges: Vec<EdgeId>,
    pub(super) convex: bool,
    pub(super) sides: [Vec<Side>; 2],
    pub(super) ends: [End; 2],
    /// The faces the ball rests against or, riding, whose end it rides.
    pub(super) supports: [FaceId; 2],
    /// Whether the ball is held by the end of a face rather than resting
    /// against two.
    pub(super) rides: bool,
    pub(super) centre: Vec2,
    /// From the end on the first side to the end on the second: an arc of the
    /// ball, or a chamfer's straight cut.
    pub(super) arc: Piece,
}

impl Round {
    /// The sides the round takes whole.
    pub(super) fn taken(&self) -> impl Iterator<Item = &Side> {
        self.sides.iter().zip(&self.ends).flat_map(|(sides, end)| {
            let whole = end.side + usize::from(end.whole);
            &sides[..whole]
        })
    }

    /// The side the round ends within, on each side where it does.
    pub(super) fn trimmed(&self) -> impl Iterator<Item = (&Side, &End)> {
        self.sides
            .iter()
            .zip(&self.ends)
            .filter(|(_, end)| !end.whole)
            .map(|(sides, end)| (&sides[end.side], end))
    }

    /// The boundary the round ends at, on each side where it takes the last
    /// side whole, with the side.
    pub(super) fn landings(&self) -> impl Iterator<Item = (&Side, EdgeId)> {
        self.sides
            .iter()
            .zip(&self.ends)
            .filter(|(_, end)| end.whole)
            .filter_map(|(sides, end)| {
                let side = &sides[end.side];
                Some((side, side.to?))
            })
    }

    /// The outline of what the round takes or fills.
    pub(super) fn outline(&self) -> Vec<Piece> {
        let taken = |which: usize| {
            let end = self.ends[which];
            self.sides[which][..=end.side]
                .iter()
                .enumerate()
                .map(move |(index, side)| {
                    if index == end.side && !end.whole {
                        side.piece.first(side.piece.walk(end.at))
                    } else {
                        side.piece
                    }
                })
                .collect::<Vec<_>>()
        };
        // The first side runs from the corner to the arc's start, the second
        // from the corner to its end: back along the first, then out along
        // the second, then back over the arc.
        let mut pieces: Vec<Piece> = taken(0).into_iter().rev().map(|p| p.reversed()).collect();
        pieces.extend(taken(1));
        pieces.push(self.arc.reversed());
        pieces
    }
}

/// What the ball rests against on one side.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Hold {
    Side(usize),
    /// The far corner of a side.
    Corner(usize),
}

pub(super) struct Planner<'a, S: Section> {
    pub(super) section: &'a S,
    /// Every edge the caller named.
    pub(super) named: &'a [EdgeId],
    pub(super) radius: f64,
    /// The modelling tolerance.
    pub(super) linear: f64,
}

impl<S: Section> Planner<'_, S> {
    /// Every round of the selection, or `None` when one does not fit, cannot
    /// be decided, or meets another.
    pub(super) fn rounds(&self) -> Option<Vec<Round>> {
        let mut rounds: Vec<Round> = Vec::new();
        for &edge in self.named {
            if rounds.iter().any(|round| round.edges.contains(&edge)) {
                continue;
            }
            let round = self.round(edge, None)?;
            // Two rounds, each on its own side of a narrow face, whose
            // contacts would cross on it: one ball bridges the face.
            let crossing = rounds
                .iter()
                .enumerate()
                .find_map(|(index, other)| Some((index, self.crossed(&round, other)?)));
            if let Some((index, face)) = crossing {
                rounds.swap_remove(index);
                rounds.push(self.round(edge, Some(face))?);
            } else {
                rounds.push(round);
            }
        }
        for (index, round) in rounds.iter().enumerate() {
            let own = |edge: &EdgeId| round.edges.contains(edge);
            if round
                .taken()
                .flat_map(|side| [Some(side.from), side.to])
                .flatten()
                .any(|edge| self.named.contains(&edge) && !own(&edge))
            {
                return None;
            }
            if rounds[..index]
                .iter()
                .any(|other| self.crossed(round, other).is_some())
            {
                return None;
            }
        }
        Some(rounds)
    }

    /// A face both rounds reach on which they do not stay clear of each
    /// other.
    pub(super) fn crossed(&self, a: &Round, b: &Round) -> Option<FaceId> {
        let reach = |round: &Round| -> Vec<(FaceId, EdgeId, f64, f64)> {
            round
                .taken()
                .map(|side| {
                    (
                        side.face,
                        side.from,
                        side.piece.length(),
                        side.piece.length(),
                    )
                })
                .chain(round.trimmed().map(|(side, end)| {
                    (
                        side.face,
                        side.from,
                        side.piece.walk(end.at),
                        side.piece.length(),
                    )
                }))
                .collect()
        };
        let other = reach(b);
        reach(a)
            .into_iter()
            .find_map(|(face, from, walked, length)| {
                other
                    .iter()
                    .any(|&(theirs, over, reached, _)| {
                        theirs == face && (over == from || walked + reached >= length - self.linear)
                    })
                    .then_some(face)
            })
    }

    /// The round of `edge`, bridging the face `over` when one is given.
    fn round(&self, edge: EdgeId, over: Option<FaceId>) -> Option<Round> {
        let faces = self.section.beside(edge)?;
        let mut sides = [Vec::new(), Vec::new()];
        for (sides, face) in sides.iter_mut().zip(faces) {
            sides.push(self.section.side(face, edge)?);
        }
        let corner = sides[0][0].piece.from();
        let convex = self.convex(&sides[0][0], &sides[1][0], corner)?;
        let mut edges = vec![edge];
        let mut holds = [Hold::Side(0), Hold::Side(0)];
        // Whether the ball keeps its place against a side it runs past.
        let mut kept = [false; 2];
        if let Some(over) = over {
            let which = faces.iter().position(|&face| face == over)?;
            self.bridge(&mut sides[which], 0, &mut edges)?;
            holds[which] = Hold::Side(1);
        }

        let (centre, touches) = 'settled: {
            for _ in 0..2 * MOST_SIDES {
                let (centre, touches) = self.ball(&sides, holds, convex)?;
                let mut moved = false;
                for which in 0..2 {
                    let Hold::Side(index) = holds[which] else {
                        continue;
                    };
                    let side = sides[which][index];
                    if kept[which]
                        || side.piece.walk(touches[which]) <= side.piece.length() + self.linear
                    {
                        continue;
                    }
                    if index + 1 >= MOST_SIDES {
                        return None;
                    }
                    let beyond = self.beyond(&side)?;
                    let end = side.piece.to();
                    if self.smooth(&side, &beyond)? {
                        let same = matches!(
                            beyond.trace,
                            Trace::Arc { convex: curved, .. } if curved == convex
                        );
                        sides[which].truncate(index + 1);
                        sides[which].push(self.section.side(beyond.face, side.to?)?);
                        if same {
                            kept[which] = true;
                        } else {
                            holds[which] = Hold::Side(index + 1);
                        }
                    } else if self.named.contains(&side.to?) {
                        self.bridge(&mut sides[which], index, &mut edges)?;
                        holds[which] = Hold::Side(index + 1);
                    } else {
                        // A ball inside the material can touch only a concave
                        // corner, one outside it only a convex one.
                        let bend = side.trace.out(end)?.dot(beyond.way);
                        if (bend < 0.0) == convex {
                            return None;
                        }
                        holds[which] = Hold::Corner(index);
                    }
                    moved = true;
                }
                if !moved {
                    break 'settled (centre, touches);
                }
            }
            return None;
        };

        // A bridged side lies wholly in what the ball leaves behind.
        for which in 0..2 {
            let resting = match holds[which] {
                Hold::Side(index) | Hold::Corner(index) => index,
            };
            if sides[which][..resting].iter().any(|side| {
                side.to.is_some_and(|to| edges.contains(&to))
                    && side.piece.distance(centre) < self.radius - self.linear
            }) {
                return None;
            }
        }
        self.finish(sides, holds, kept, edges, convex, (centre, touches))
    }

    /// Whether the material fills less than half the turn round `corner`.
    pub(super) fn convex(&self, a: &Side, b: &Side, corner: Vec2) -> Option<bool> {
        let out = a.trace.out(corner)?;
        let bend = out.dot(b.piece.leaves()?);
        if bend.abs() >= LEAST_BEND {
            return Some(bend < 0.0);
        }
        // Two sides leaving one way with the material between them, or the
        // air: a cusp, which only their curves tell apart. Halfway along the
        // shorter, and by more than the tolerance, or not at all.
        let folded =
            out.dot(b.trace.out(corner)?) < 0.0 && a.piece.leaves()?.dot(b.piece.leaves()?) > 0.0;
        folded.then_some(())?;
        let along = 0.5 * a.piece.length().min(b.piece.length());
        let apart = b.piece.first(along).to() - a.piece.first(along).to();
        let apart = apart.dot(out);
        (apart.abs() > 10.0 * self.linear).then_some(apart < 0.0)
    }

    /// Take the side at `index` for a face bridged between two named edges,
    /// and walk onto the next.
    fn bridge(&self, sides: &mut Vec<Side>, index: usize, edges: &mut Vec<EdgeId>) -> Option<()> {
        let side = *sides.get(index)?;
        let far = side.to?;
        if edges.contains(&far) || !self.named.contains(&far) {
            return None;
        }
        edges.push(far);
        let beyond = self.beyond(&side)?;
        sides.truncate(index + 1);
        sides.push(self.section.side(beyond.face, far)?);
        Some(())
    }

    /// How the face past the end of `side` leaves it.
    fn beyond(&self, side: &Side) -> Option<Leaving> {
        let far = side.to?;
        let [a, b] = self.section.beside(far)?;
        let next = if a == side.face { b } else { a };
        (next != side.face).then_some(())?;
        self.section.leaving(next, far)
    }

    /// Whether `side` runs smoothly into `beyond`; `None` where the bend is
    /// too slight to call a corner and too sharp to call smooth.
    fn smooth(&self, side: &Side, beyond: &Leaving) -> Option<bool> {
        let end = side.piece.to();
        let (own, next) = (side.trace.out(end)?, beyond.trace.out(end)?);
        let bend = cross(own, next).abs();
        let onward = own.dot(next) > 0.0 && side.piece.arrives()?.dot(beyond.way) > 0.0;
        if onward && bend * self.radius.max(1.0) <= self.linear {
            return Some(true);
        }
        (bend >= LEAST_BEND).then_some(false)
    }

    /// The ball that rests as `holds` says, and where it touches each side:
    /// the one nearest the corner, which must be nearer on both sides than
    /// any other.
    fn ball(
        &self,
        sides: &[Vec<Side>; 2],
        holds: [Hold; 2],
        convex: bool,
    ) -> Option<(Vec2, [Vec2; 2])> {
        let rest = |which: usize| match holds[which] {
            Hold::Side(index) => Rest::Side(sides[which][index].trace),
            Hold::Corner(index) => Rest::Corner(sides[which][index].piece.to()),
        };
        let rests = [rest(0), rest(1)];
        let mut found: Vec<(Vec2, [Vec2; 2], [f64; 2])> = Vec::new();
        for centre in centres(rests[0], rests[1], self.radius, convex) {
            let touches = [touch(rests[0], centre)?, touch(rests[1], centre)?];
            let walked = [0, 1].map(|which| match holds[which] {
                Hold::Side(index) => sides[which][index].piece.walk(touches[which]),
                Hold::Corner(_) => 0.0,
            });
            if walked
                .iter()
                .any(|&walk| walk.is_nan() || walk < -self.linear)
            {
                continue;
            }
            let rides = (0..2).all(|which| match holds[which] {
                Hold::Side(_) => true,
                Hold::Corner(index) => self.rides(&sides[which][index], centre).unwrap_or(false),
            });
            if rides && self.arc(sides, holds, centre, touches).is_some() {
                found.push((centre, touches, walked));
            }
        }
        let best = found.iter().position(|(_, _, walked)| {
            found
                .iter()
                .all(|(_, _, other)| walked[0] <= other[0] && walked[1] <= other[1])
        })?;
        let (centre, touches, _) = found[best];
        Some((centre, touches))
    }

    /// Whether a ball about `centre` through the far corner of `side` stays
    /// off both sides that meet there.
    fn rides(&self, side: &Side, centre: Vec2) -> Option<bool> {
        let toward = (side.piece.to() - centre) * (1.0 / self.radius);
        let beyond = self.beyond(side)?;
        let slack = self.linear / self.radius;
        Some(toward.dot(side.piece.arrives()?) <= slack && toward.dot(beyond.way) >= -slack)
    }

    /// The round's circle between the two touches, over the side the corner
    /// is on.
    fn arc(
        &self,
        sides: &[Vec<Side>; 2],
        holds: [Hold; 2],
        centre: Vec2,
        touches: [Vec2; 2],
    ) -> Option<Piece> {
        // The circle leaves a side it touches back toward the corner.
        let back = |which: usize| -> Option<Vec2> {
            let Hold::Side(index) = holds[which] else {
                return None;
            };
            let out = sides[which][index].trace.out(touches[which])?;
            let along = Vec2::new(-out.y(), out.x());
            let near = sides[which][index].piece;
            // The way the side is walked, at its own start.
            let walked = near.leaves()?;
            let there = sides[which][index].trace.out(near.from())?;
            let same = walked.dot(Vec2::new(-there.y(), there.x())) > 0.0;
            Some(if same { -along } else { along })
        };
        let arc = match (back(0), back(1)) {
            (Some(way), _) => arc_from(centre, self.radius, touches[0], touches[1], way),
            (None, Some(way)) => {
                arc_from(centre, self.radius, touches[1], touches[0], way).reversed()
            }
            (None, None) => return None,
        };
        // Both sides must agree on the way round.
        if let (Some(_), Some(way)) = (back(0), back(1))
            && arc.arrives()?.dot(way) > 0.0
        {
            return None;
        }
        let Piece::Arc { sweep, .. } = arc else {
            return None;
        };
        (sweep.abs() > LEAST_ARC && sweep.abs() < std::f64::consts::PI - LEAST_ARC).then_some(arc)
    }

    #[allow(clippy::too_many_arguments)]
    fn finish(
        &self,
        mut sides: [Vec<Side>; 2],
        holds: [Hold; 2],
        kept: [bool; 2],
        edges: Vec<EdgeId>,
        convex: bool,
        (centre, touches): (Vec2, [Vec2; 2]),
    ) -> Option<Round> {
        let full = self.arc(&sides, holds, centre, touches)?;
        let rides = holds.iter().any(|hold| matches!(hold, Hold::Corner(_)));
        let mut ends = Vec::with_capacity(2);
        let mut supports = Vec::with_capacity(2);
        for which in 0..2 {
            let (index, at) = match holds[which] {
                Hold::Corner(index) => {
                    let side = sides[which][index];
                    supports.push(side.face);
                    ends.push(End {
                        side: index,
                        whole: true,
                        at: side.piece.to(),
                    });
                    continue;
                }
                Hold::Side(index) => (index, touches[which]),
            };
            supports.push(sides[which][index].face);
            let (index, at) = if kept[which] {
                // Trimmed where the circle crosses the side beyond, once.
                let beyond = sides[which].get(index + 1)?;
                let crossings = full.crossings(&beyond.piece, 0.0);
                let [at] = crossings[..] else {
                    return None;
                };
                (index + 1, at)
            } else {
                (index, at)
            };
            let side = &sides[which][index];
            let walked = side.piece.walk(at);
            let length = side.piece.length();
            ends.push(if walked >= length - self.linear {
                side.to?;
                End {
                    side: index,
                    whole: true,
                    at: side.piece.to(),
                }
            } else if walked <= self.linear {
                End {
                    side: index.checked_sub(1)?,
                    whole: true,
                    at: side.piece.from(),
                }
            } else {
                End {
                    side: index,
                    whole: false,
                    at,
                }
            });
        }
        let ends = [ends[0], ends[1]];
        for (sides, end) in sides.iter_mut().zip(ends) {
            sides.truncate(end.side + 1);
        }
        let way = full.leaves()?;
        let arc = arc_from(centre, self.radius, ends[0].at, ends[1].at, way);
        let Piece::Arc { sweep, .. } = arc else {
            return None;
        };
        if !(sweep.abs() > LEAST_ARC && sweep.abs() < std::f64::consts::PI - LEAST_ARC) {
            return None;
        }
        // No face may be walked from both sides, and the arc meets what the
        // round takes only at its own ends.
        let faces = |which: usize| sides[which].iter().map(|side: &Side| side.face);
        if faces(0).any(|face| faces(1).any(|other| other == face)) {
            return None;
        }
        let met = [arc.from(), arc.to()];
        if sides
            .iter()
            .flatten()
            .any(|side| arc.recrosses(&side.piece, &met, 0.1 * self.linear))
        {
            return None;
        }
        let supports = [supports[0], supports[1]];
        Some(Round {
            edges,
            convex,
            sides,
            ends,
            supports,
            rides,
            centre,
            arc,
        })
    }
}
