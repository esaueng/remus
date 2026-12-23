//! Where two edges that bound one face run across each other.

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;

use super::NEAR;
use super::body::{Body, EdgeG};
use super::bounds::{Box3, Piece, angle, apart};
use super::pierce::{ALL_STEPS, PLAIN};

/// The most steps two pieces of edges may take.
const PIECE_STEPS: u32 = 256;

/// The first point found where two edges of one face that share no end plainly
/// cross, `clear` of their ends: the boundary of a face never does. Edges that
/// touch or run along each other are passed over.
pub(super) fn crossed(body: &Body, clear: f64) -> Option<Point3> {
    let mut all = 0;
    for face in &body.faces {
        let mut used: Vec<usize> = face.wires.iter().flatten().map(|&(edge, _)| edge).collect();
        used.compact_sort_unstable();
        used.dedup();
        // A seam may run through the holes of its own face.
        used.retain(|&edge| !body.edges[edge].is_seam());
        let mut pieces: Vec<(Box3, usize, &Piece)> = used
            .iter()
            .flat_map(|&edge| body.edges[edge].pieces.iter().map(move |p| (edge, p)))
            .map(|(edge, p)| (Box3::round(std::iter::once((&p.ends[..], p.fat))), edge, p))
            .collect();
        pieces.compact_sort_by(|a, b| a.0.start().total_cmp(&b.0.start()));
        // Those that may still reach the next one.
        let mut open: Vec<(Box3, usize, &Piece)> = Vec::new();
        for (round, edge, piece) in pieces {
            open.retain(|(other, ..)| other.end() + NEAR >= round.start());
            for (other, beside, near) in &open {
                if *beside == edge || other.apart(&round, NEAR) {
                    continue;
                }
                let [a, b] = [&body.edges[edge], &body.edges[*beside]];
                if a.joins(b) {
                    continue;
                }
                let mut left = PIECE_STEPS;
                let at = cross([a, b], [piece, near], &mut left).filter(|&at| {
                    let mut ends = a.points.iter().chain(&b.points);
                    ends.all(|&end| (end - at).length() > clear)
                });
                all += u64::from(PIECE_STEPS - left);
                if at.is_some() || all > ALL_STEPS {
                    return at;
                }
            }
            open.push((round, edge, piece));
        }
    }
    None
}

/// Where two pieces plainly cross.
fn cross(edges: [&EdgeG; 2], [p, q]: [&Piece; 2], left: &mut u32) -> Option<Point3> {
    *left = left.checked_sub(1)?;
    let mut axes = [p.tangent.axis; 3];
    axes[1] = q.tangent.axis;
    if let Ok(across) = p.tangent.axis.cross(q.tangent.axis).normalize() {
        axes[2] = across;
    }
    if apart((&p.ends, p.fat), (&q.ends, q.fat), &axes, NEAR) {
        return None;
    }
    let between = angle(p.tangent.axis, q.tangent.axis);
    let between = between.min(std::f64::consts::PI - between);
    if p.tangent.is_bounded()
        && q.tangent.is_bounded()
        && between > p.tangent.half + q.tangent.half
        && let Some(at) = settle(edges, [p, q])
    {
        return Some(at);
    }
    if p.size().max(q.size()) < 10.0 * NEAR {
        return None;
    }
    if p.size() >= q.size() {
        let halves = edges[0].halves(p);
        halves.iter().find_map(|half| cross(edges, [half, q], left))
    } else {
        let halves = edges[1].halves(q);
        halves.iter().find_map(|half| cross(edges, [p, half], left))
    }
}

/// The point two pieces share, from their middles.
fn settle(edges: [&EdgeG; 2], pieces: [&Piece; 2]) -> Option<Point3> {
    let mut at = pieces.map(|p| f64::midpoint(p.s0, p.s1));
    for _ in 0..30 {
        let [a, b] = [0, 1].map(|k| edges[k].point(at[k]));
        let [u, v] = [0, 1].map(|k| edges[k].tangent(at[k]));
        let gap = b - a;
        let (uu, uv, vv) = (u.dot(u), u.dot(v), v.dot(v));
        let det = uu.mul_add(vv, -(uv * uv));
        if !det.is_finite() || det <= PLAIN * PLAIN * uu * vv {
            return None;
        }
        let steps = [
            (gap.dot(u) * vv - gap.dot(v) * uv) / det,
            (gap.dot(u) * uv - gap.dot(v) * uu) / det,
        ];
        for k in 0..2 {
            at[k] += steps[k];
            if !(pieces[k].s0..=pieces[k].s1).contains(&at[k]) {
                return None;
            }
        }
        if steps[0].abs() * uu.sqrt() + steps[1].abs() * vv.sqrt() < 0.01 * NEAR {
            return (gap.length() <= NEAR).then_some(a);
        }
    }
    None
}
