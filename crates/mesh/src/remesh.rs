//! The remeshing loop: split long edges, merge short ones, swap diagonals and
//! smooth, always on the exact geometry.
//!
//! The loop is the isotropic remeshing of Botsch and Kobbelt ("A remeshing
//! approach to multiresolution modeling", SGP 2004) with lengths measured in
//! the size field, swaps that improve the worse triangle instead of node
//! valence, and smoothing towards equilateral triangles. Edges of the solid
//! are divided first: each gets a planned number of equal steps in the size
//! field, and the surface follows.

use remus_math::compact_sort::CompactSort;

use crate::carrier::EdgeCarrier;
use crate::demand::{FINEST, MAX_TURN, edge_demands, face_demands, strip_demands, wall_demands};
use crate::seed::Seed;
use crate::size::{SizeDemand, SizeField};
use crate::work::{Kind, LONG, SHORT, Work};
use crate::{MeshError, MeshOptions};

/// How often the size field is measured on the current mesh and the mesh
/// adapted to it.
const ROUNDS: usize = 4;
/// Quality a merge may leave behind when it was better before.
const MERGE_FLOOR: f64 = 0.4;

/// Turn a starting triangulation into a sized surface mesh. `extra` demands
/// hold besides those the solid makes.
///
/// # Errors
/// Refuses when a node cannot be placed on its surface or the sizes ask for
/// too many triangles.
pub fn remesh<'a>(
    seed: Seed<'a>,
    options: &MeshOptions,
    extra: &[SizeDemand],
) -> Result<Work<'a>, MeshError> {
    let mut fixed_demands = extra.to_vec();
    for chain in &seed.chains {
        fixed_demands.extend(edge_demands(&chain.carrier, options));
    }
    let field = SizeField::new(options.max_size, options.growth, fixed_demands.clone());
    let mut work = Work::new(seed, field).map_err(|face| MeshError::Projection { face })?;

    let mut measured: Vec<SizeDemand> = Vec::new();
    for round in 0..ROUNDS {
        face_demands(&work, options, &mut measured);
        if round > 0 {
            wall_demands(&work, options, &mut measured);
            strip_demands(&work, options, &mut measured);
        }
        let mut demands = fixed_demands.clone();
        demands.extend_from_slice(&measured);
        let base = SizeField::new(options.max_size, options.growth, demands.clone());
        short_edge_demands(&work, &base, options, &mut demands);
        let field = SizeField::new(options.max_size, options.growth, demands);
        measured = field.demands().to_vec();
        measured.retain(|d| !redundant(&field, d));
        work.set_field(field);
        let last = round + 1 == ROUNDS;
        let passes = if last { 8 } else { 4 };
        adapt(&mut work, options, passes)?;
        if last {
            polish(&mut work);
        }
    }
    Ok(work)
}

/// A demand that the rest of the field already covers with room to spare.
fn redundant(field: &SizeField, d: &SizeDemand) -> bool {
    field.at(d.at) < 0.98 * d.size
}

/// Edges of the solid shorter than the field around them need elements of
/// their own length.
fn short_edge_demands(
    work: &Work<'_>,
    field: &SizeField,
    options: &MeshOptions,
    out: &mut Vec<SizeDemand>,
) {
    for chain in &work.chains {
        let length = chain.carrier.length();
        let closed = chain.nodes[0] == chain.nodes[chain.nodes.len() - 1];
        let steps = least_steps(closed, &chain.carrier);
        let size = (length / steps as f64).max(FINEST * options.min_size);
        let mid = chain.carrier.at(0.5 * length);
        if size < field.at(mid) {
            for f in [0.0, 0.5, 1.0] {
                out.push(SizeDemand {
                    at: chain.carrier.at(f * length),
                    size,
                    reach: 0.5 * size,
                });
            }
        }
    }
}

/// Fewest mesh edges that still follow an edge of the solid.
fn least_steps(closed: bool, carrier: &EdgeCarrier) -> usize {
    let bend = (carrier.turning() / MAX_TURN - 1e-6).ceil().max(1.0) as usize;
    if closed { bend.max(3) } else { bend }
}

/// Planned arc lengths of the nodes on one chain.
#[allow(clippy::while_float)] // Both sides grow to a known end.
fn plan(work: &Work<'_>, c: usize, twin: bool) -> Vec<f64> {
    let chain = &work.chains[c];
    let carrier = &chain.carrier;
    let length = carrier.length();
    let closed = chain.nodes[0] == chain.nodes[chain.nodes.len() - 1];
    // Cumulative number of wanted elements along the edge.
    let mut table = vec![(0.0_f64, 0.0_f64)];
    let (mut s, mut count) = (0.0_f64, 0.0_f64);
    let mut h = work.field.at(carrier.at(0.0));
    while s < length {
        let step = (0.25 * h).min(length - s).max(length * 1e-6);
        let next = (s + step).min(length);
        let h1 = work.field.at(carrier.at(next));
        count += (next - s) / (0.5 * (h + h1));
        table.push((next, count));
        s = next;
        h = h1;
    }
    let least = least_steps(closed, carrier).max(if twin { 2 } else { 1 });
    let steps = ((count - 0.1).ceil().max(1.0) as usize).max(least);
    let mut out = Vec::with_capacity(steps + 1);
    out.push(0.0);
    let mut i = 1;
    for k in 1..steps {
        let goal = count * k as f64 / steps as f64;
        while i + 1 < table.len() && table[i].1 < goal {
            i += 1;
        }
        let ((s0, c0), (s1, c1)) = (table[i - 1], table[i]);
        let f = if c1 > c0 {
            (goal - c0) / (c1 - c0)
        } else {
            0.5
        };
        out.push((s1 - s0) * f.clamp(0.0, 1.0) + s0);
    }
    out.push(length);
    out
}

/// One adaptation of the mesh to the field in force.
fn adapt(work: &mut Work<'_>, options: &MeshOptions, passes: usize) -> Result<(), MeshError> {
    let mut ends: Vec<[u32; 2]> = work
        .chains
        .iter()
        .map(|c| {
            let (a, b) = (c.nodes[0], c.nodes[c.nodes.len() - 1]);
            [a.min(b), a.max(b)]
        })
        .collect();
    let pairs = ends.clone();
    ends.compact_sort_by(Ord::cmp);
    let plans: Vec<Vec<f64>> = (0..work.chains.len())
        .map(|c| {
            let at = ends.partition_point(|e| *e < pairs[c]);
            let twin = ends.get(at + 1) == Some(&pairs[c]);
            plan(work, c, twin)
        })
        .collect();

    for pass in 0..passes {
        for (c, plan) in plans.iter().enumerate() {
            fit_chain(work, c, plan);
        }
        flips(work);
        split_long(work, options)?;
        merge_short(work);
        flips(work);
        for _ in 0..if pass + 1 == passes { 4 } else { 2 } {
            for (c, plan) in plans.iter().enumerate() {
                slide_chain(work, c, plan);
            }
            smooth(work);
            flips(work);
        }
    }
    Ok(())
}

/// Bring the number of nodes on a chain to the plan.
fn fit_chain(work: &mut Work<'_>, c: usize, plan: &[f64]) {
    let length = work.chains[c].carrier.length();
    while work.chains[c].nodes.len() < plan.len() {
        // Split where the plan has the most nodes too many for the mesh.
        let run = &work.chains[c];
        let mut worst = (0.0_f64, 0_usize);
        for i in 0..run.s.len() - 1 {
            let load = rank(plan, run.s[i + 1]) - rank(plan, run.s[i]);
            if load > worst.0 {
                worst = (load, i);
            }
        }
        let (a, b) = (run.nodes[worst.1], run.nodes[worst.1 + 1]);
        if length <= 0.0 || work.split(a, b).is_none() {
            break;
        }
    }
    let mut barred = 0;
    while work.chains[c].nodes.len() > plan.len() {
        // Merge the node whose neighbours are closest together in the plan.
        let run = &work.chains[c];
        let mut order: Vec<(f64, usize)> = (1..run.s.len() - 1)
            .map(|i| (rank(plan, run.s[i + 1]) - rank(plan, run.s[i - 1]), i))
            .collect();
        order.compact_sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut done = false;
        for &(_, i) in &order {
            let run = &work.chains[c];
            let (before, v, after) = (run.nodes[i - 1], run.nodes[i], run.nodes[i + 1]);
            let (near, far) = if run.s[i] - run.s[i - 1] <= run.s[i + 1] - run.s[i] {
                (before, after)
            } else {
                (after, before)
            };
            if work.merge_into(v, near, MERGE_FLOOR) || work.merge_into(v, far, MERGE_FLOOR) {
                done = true;
                break;
            }
        }
        if !done {
            // Swaps can free a node whose triangles were all flat.
            barred += 1;
            if barred > 2 || flips(work) == 0 {
                break;
            }
        }
    }
}

/// Position of arc length `s` in plan steps, linear between planned nodes.
fn rank(plan: &[f64], s: f64) -> f64 {
    let i = plan.partition_point(|&x| x <= s).clamp(1, plan.len() - 1);
    let (a, b) = (plan[i - 1], plan[i]);
    let f = if b > a { (s - a) / (b - a) } else { 0.0 };
    (i - 1) as f64 + f
}

/// Move the nodes of a chain to their planned places.
fn slide_chain(work: &mut Work<'_>, c: usize, plan: &[f64]) {
    let n = work.chains[c].nodes.len();
    let steps = (plan.len() - 1) as f64;
    for i in 1..n - 1 {
        let goal = if n == plan.len() {
            plan[i]
        } else {
            // Not yet the planned number: spread them evenly over the plan.
            let r = i as f64 * steps / (n - 1) as f64;
            let k = (r.floor() as usize).min(plan.len() - 2);
            (plan[k + 1] - plan[k]) * (r - k as f64) + plan[k]
        };
        work.slide(c as u32, i, goal);
    }
}

fn split_long(work: &mut Work<'_>, options: &MeshOptions) -> Result<(), MeshError> {
    for _ in 0..12 {
        let mut long: Vec<(f64, u32, u32)> = work
            .edges()
            .into_iter()
            .filter(|&(a, b)| work.chain_of(a, b).is_none())
            .map(|(a, b)| (work.metric(a, b), a, b))
            .filter(|e| e.0 > LONG)
            .collect();
        if long.is_empty() {
            break;
        }
        long.compact_sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        // Splitting only the longest part of the list keeps neighbouring
        // edges from being split for the same reason twice.
        let bar = long[0].0 * 0.6;
        let mut done = 0;
        for &(length, a, b) in &long {
            if length < bar {
                break;
            }
            if work.split(a, b).is_some() {
                done += 1;
            }
            if work.live() > options.max_triangles {
                return Err(MeshError::TooManyTriangles {
                    limit: options.max_triangles,
                });
            }
        }
        flips(work);
        if done == 0 {
            break;
        }
    }
    Ok(())
}

fn merge_short(work: &mut Work<'_>) {
    for _ in 0..6 {
        let mut short: Vec<(f64, u32, u32)> = work
            .edges()
            .into_iter()
            .filter(|&(a, b)| work.chain_of(a, b).is_none())
            .map(|(a, b)| (work.metric(a, b), a, b))
            .filter(|e| e.0 < SHORT)
            .collect();
        short.compact_sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        let mut done = 0;
        for &(_, a, b) in &short {
            if work.kind[a as usize] != Kind::Dead
                && work.kind[b as usize] != Kind::Dead
                && work.metric(a, b) < SHORT
                && work.collapse(a, b, MERGE_FLOOR)
            {
                done += 1;
            }
        }
        if done == 0 {
            break;
        }
    }
}

/// Swap diagonals until none improves. Returns how many were swapped.
fn flips(work: &mut Work<'_>) -> usize {
    let mut total = 0;
    for _ in 0..30 {
        let edges = work.take_changed();
        let mut done = 0;
        for (a, b) in edges {
            if work.chain_of(a, b).is_none() && work.flip(a, b) {
                done += 1;
            }
        }
        total += done;
        if done == 0 {
            break;
        }
    }
    total
}

fn smooth(work: &mut Work<'_>) -> f64 {
    let mut moved = 0.0_f64;
    for v in 0..work.pos.len() {
        if work.kind[v] == Kind::Face && work.take_restless(v) {
            moved = moved.max(work.smooth_face(v as u32));
        }
    }
    moved
}

/// Work on the worst triangles only: merge or split around them, then swap
/// and smooth.
fn polish(work: &mut Work<'_>) {
    for _ in 0..6 {
        let mut bad: Vec<(f64, u32)> = (0..work.tris.len())
            .filter(|&t| work.is_live(t))
            .map(|t| (work.quality(t as u32), t as u32))
            .filter(|q| q.0 < 0.6)
            .collect();
        bad.compact_sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for &(_, t) in &bad {
            if !work.is_live(t as usize) || work.quality(t) >= 0.6 {
                continue;
            }
            let tri = work.tris[t as usize];
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                if work.chain_of(a, b).is_none() && work.improve_by_merge(a, b) {
                    break;
                }
            }
        }
        flips(work);
        for _ in 0..3 {
            smooth(work);
        }
        flips(work);
    }
}
