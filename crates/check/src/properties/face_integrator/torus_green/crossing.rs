//! Whether the loops of a torus face cross.
//!
//! The boundary integral adds each loop up on its own: where two holes
//! overlap it takes their common part away twice, and the sampled guard
//! misses an overlap smaller than its own error. Every panel is covered by
//! its chord, widened by a bound on how far its control hull bends away from
//! it. Where two widened chords overlap the wider is halved: that says the
//! pair is not decided yet, not that it touches.
//!
//! Loops that come within [`CONTACT`] of each other are taken for crossing,
//! and so is a pair the work limit leaves open: the sampled path reads such a
//! face as before. Panels that meet at a vertex are let off within [`JOINT`]
//! of it.

use remus_geometry::extrema::segment_segment_distance;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};

use super::chart::Loop;
use crate::classify::boundary::bezier_trim::{Control, bisect_controls};

/// Distance, relative to the tube's radius, within which loops are taken to
/// touch, besides what they stand off the torus.
const CONTACT: f64 = 1e-12;

/// Distance from a common vertex, relative to the tube's radius, within which
/// two panels may touch.
const JOINT: f64 = 1e-6;

/// Pairs of pieces compared for one face, and halvings of a piece.
const MAX_PAIRS: usize = 1 << 17;
const MAX_HALVINGS: u32 = 60;

struct Piece {
    net: Vec<Control>,
    nodes: [Option<usize>; 2],
    ends: [Vec3; 2],
    slack: f64,
    halved: u32,
}

fn larger(a: f64, b: f64) -> f64 {
    if a > b || a.is_nan() { a } else { b }
}

/// Distance of `p` from the segment between `a` and `b`.
fn beside(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let along = b - a;
    let square = along.dot(along);
    let t = if square > 0.0 {
        ((p - a).dot(along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + along * t)).length()
}

impl Piece {
    fn new(net: Vec<Control>, nodes: [Option<usize>; 2], halved: u32) -> Option<Self> {
        let ends = [net.first()?.point, net.last()?.point];
        // The points within some distance of a segment form a convex set, so
        // the curve comes no farther from it than its control points.
        let slack = net.iter().fold(0.0, |most, control| {
            larger(most, beside(control.point, ends[0], ends[1]))
        });
        Some(Self {
            net,
            nodes,
            ends,
            slack,
            halved,
        })
    }

    fn halves(&self) -> Option<[Self; 2]> {
        if self.halved >= MAX_HALVINGS {
            return None;
        }
        let (left, mut right) = bisect_controls(&self.net)?;
        right.reverse();
        Some([
            Self::new(left, [self.nodes[0], None], self.halved + 1)?,
            Self::new(right, [None, self.nodes[1]], self.halved + 1)?,
        ])
    }

    /// Whether every step of the control polygon runs on along the chord. The
    /// tangent is then a positive sum of such steps, so the piece cannot come
    /// back to itself.
    fn runs_on(&self) -> bool {
        let along = self.ends[1] - self.ends[0];
        self.net
            .windows(2)
            .all(|pair| (pair[1].point - pair[0].point).dot(along) > 0.0)
    }

    fn reach(&self) -> f64 {
        (self.ends[1] - self.ends[0]).length() + 2.0 * self.slack
    }

    fn joins(&self, other: &Self) -> bool {
        self.nodes
            .iter()
            .flatten()
            .any(|node| other.nodes.contains(&Some(*node)))
    }

    /// Whether two pieces that join at one end run on through it along one
    /// direction, as [`Self::runs_on`] has it for each: they then meet there
    /// alone.
    fn runs_on_into(&self, other: &Self) -> bool {
        let joints: Vec<_> = (0..2)
            .flat_map(|i| (0..2).map(move |j| (i, j)))
            .filter(|&(i, j)| self.nodes[i].is_some() && self.nodes[i] == other.nodes[j])
            .collect();
        let [(i, j)] = joints[..] else {
            return false;
        };
        let along = other.ends[1 - j] - self.ends[1 - i];
        let steps = |piece: &Self, sense: f64| {
            piece
                .net
                .windows(2)
                .all(|pair| (pair[1].point - pair[0].point).dot(along) * sense > 0.0)
        };
        steps(self, if i == 1 { 1.0 } else { -1.0 })
            && steps(other, if j == 0 { 1.0 } else { -1.0 })
    }
}

/// A ball that holds a chain of pieces.
fn ball(chain: &[Piece]) -> (Vec3, f64) {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let sum = chain
        .iter()
        .fold(zero, |sum, piece| sum + piece.ends[0] + piece.ends[1]);
    let centre = sum * (2.0 * chain.len() as f64).recip();
    let radius = chain.iter().fold(0.0, |radius, piece| {
        let [a, b] = piece.ends.map(|p| (p - centre).length());
        larger(radius, larger(a, b) + piece.slack)
    });
    (centre, radius)
}

struct Search {
    contact: f64,
    joint: f64,
    left: usize,
}

impl Search {
    /// Whether two pieces may touch.
    fn pieces_meet(&mut self, a: &Piece, b: &Piece) -> bool {
        if self.left == 0 {
            return true;
        }
        self.left -= 1;
        let at = |n: Vec3| Point3::new(n.x(), n.y(), n.z());
        let ([p, q], [r, s]) = (a.ends.map(at), b.ends.map(at));
        let slack = a.slack + b.slack;
        let apart = segment_segment_distance(p, q, r, s).0 - slack;
        if apart > self.contact {
            return false;
        }
        let joined = a.joins(b);
        if joined && (a.reach().max(b.reach()) <= self.joint || a.runs_on_into(b)) {
            return false;
        }
        if !joined && slack <= self.contact && apart <= self.contact {
            return true;
        }
        let (split, whole) = if a.reach() >= b.reach() {
            (a, b)
        } else {
            (b, a)
        };
        split
            .halves()
            .is_none_or(|halves| halves.iter().any(|half| self.pieces_meet(half, whole)))
    }

    #[allow(clippy::integer_division)]
    fn chains_meet(&mut self, a: &[Piece], b: &[Piece]) -> bool {
        if let ([a], [b]) = (a, b) {
            return self.pieces_meet(a, b);
        }
        if a.is_empty() || b.is_empty() {
            return false;
        }
        if self.left == 0 {
            return true;
        }
        self.left -= 1;
        let ((p, r), (q, s)) = (ball(a), ball(b));
        if (p - q).length() - (r + s) > self.contact {
            return false;
        }
        let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
        let (first, second) = long.split_at(long.len() / 2);
        self.chains_meet(first, short) || self.chains_meet(second, short)
    }

    /// Whether a chain may touch itself other than where its pieces join.
    #[allow(clippy::integer_division)]
    fn chain_meets_itself(&mut self, chain: &[Piece]) -> bool {
        match chain {
            [] => false,
            [piece] => {
                !piece.runs_on()
                    && piece.reach() > self.joint
                    && piece.halves().is_none_or(|[mut left, mut right]| {
                        // Named so that the two are let off where they join.
                        left.nodes[1] = Some(usize::MAX);
                        right.nodes[0] = Some(usize::MAX);
                        self.pieces_meet(&left, &right)
                            || self.chain_meets_itself(&[left])
                            || self.chain_meets_itself(&[right])
                    })
            }
            _ => {
                let (first, second) = chain.split_at(chain.len() / 2);
                self.chain_meets_itself(first)
                    || self.chain_meets_itself(second)
                    || self.chains_meet(first, second)
            }
        }
    }
}

/// Whether two of `loops`, whose points stand up to `offset` off the torus,
/// may cross or touch, or one of them itself.
pub(super) fn any(torus: &ToroidalSurface, loops: &[Loop<'_>], offset: f64) -> bool {
    let small = torus.minor_radius();
    let chains: Option<Vec<Vec<Piece>>> = loops
        .iter()
        .map(|this| {
            this.panels
                .iter()
                .map(|panel| Piece::new(panel.net.clone(), panel.nodes.map(Some), 0))
                .collect()
        })
        .collect();
    let Some(chains) = chains else {
        return true;
    };
    let contact = CONTACT.mul_add(small, 4.0 * offset);
    let mut search = Search {
        contact,
        joint: (JOINT * small).max((1e3 * contact).min(1e-2 * small)),
        left: MAX_PAIRS,
    };
    chains.iter().enumerate().any(|(index, chain)| {
        search.chain_meets_itself(chain)
            || chains[index + 1..]
                .iter()
                .any(|other| search.chains_meet(chain, other))
    })
}
