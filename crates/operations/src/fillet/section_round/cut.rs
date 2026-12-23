//! Where a chamfer cuts a corner of a section, and that it does so once.
//!
//! The cut is the straight line between the points of the two sides that lie
//! the asked distances from the corner, measured straight, as a chamfer is
//! everywhere else: on a curved side the distance is its chord's, not its
//! arc's. Swept along a straight edge it is a plane; turned about an axis a
//! cone, a cylinder, or a plane square to the axis.

use remus_topology::edge::EdgeId;

use super::outline::Piece;
use super::plan::{End, LEAST_BEND, Planner, Round, Section, Side};

impl<S: Section> Planner<'_, S> {
    /// Every cut of the selection, `spans[k]` along side `k` of each edge, or
    /// `None` when one does not fit, cannot be decided, or meets another.
    pub(super) fn cuts(&self, spans: [f64; 2]) -> Option<Vec<Round>> {
        let mut cuts: Vec<Round> = Vec::new();
        for &edge in self.named {
            if cuts.iter().any(|cut| cut.edges.contains(&edge)) {
                continue;
            }
            let cut = self.cut(edge, spans)?;
            if cuts.iter().any(|other| self.crossed(&cut, other).is_some()) {
                return None;
            }
            cuts.push(cut);
        }
        Some(cuts)
    }

    fn cut(&self, edge: EdgeId, spans: [f64; 2]) -> Option<Round> {
        let faces = self.section.beside(edge)?;
        let sides = [
            self.section.side(faces[0], edge)?,
            self.section.side(faces[1], edge)?,
        ];
        let corner = sides[0].piece.from();
        let convex = self.convex(&sides[0], &sides[1], corner)?;
        let end = |side: &Side, span: f64| -> Option<End> {
            let walked = side.piece.reach(span)?;
            // A side cut away whole would end the cut on another face.
            (walked < side.piece.length() - self.linear).then_some(())?;
            Some(End {
                side: 0,
                whole: false,
                at: side.piece.first(walked).to(),
            })
        };
        let ends = [end(&sides[0], spans[0])?, end(&sides[1], spans[1])?];
        let line = Piece::Segment {
            from: ends[0].at,
            to: ends[1].at,
        };
        // The cut leaves each side into the material it takes, or into the
        // air it fills, and meets neither again.
        for (side, end, way) in [
            (&sides[0], &ends[0], line.leaves()?),
            (&sides[1], &ends[1], line.reversed().leaves()?),
        ] {
            let rise = side.trace.out(end.at)?.dot(way);
            (if convex { -rise } else { rise } >= LEAST_BEND).then_some(())?;
        }
        let met = [ends[0].at, ends[1].at];
        if sides
            .iter()
            .any(|side| line.recrosses(&side.piece, &met, 0.1 * self.linear))
        {
            return None;
        }
        Some(Round {
            edges: vec![edge],
            convex,
            sides: sides.map(|side| vec![side]),
            ends,
            supports: faces,
            rides: false,
            centre: line.at(0.5),
            arc: line,
        })
    }
}
