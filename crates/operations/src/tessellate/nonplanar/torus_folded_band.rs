//! A torus band whose rims fold back over the tube angle they wrap.
//!
//! Where a box corner's edge passes through the tube, one rim of the band the
//! box keeps runs along one face's section and back along another's: as the
//! wire runs, its tube angle `v` turns back for a stretch. The notch mesher
//! sorts each rim by `v` and sweeps rows across the band, so on such a rim it
//! joins samples the wire does not join and leaves the box faces' boundary
//! open. Here the band is cut open along a slit from a sample of one rim to a
//! sample of the other, and the disc that leaves is triangulated in the
//! torus's `(v, u)` chart lifted over one turn of `v`, the rims' own samples
//! (shared with the neighbouring faces) its boundary in wire order, the slit's
//! samples used on both of its sides.

use std::f64::consts::{PI, TAU};

use remus_math::cdt::Cdt;
use remus_math::compact_sort::CompactSort;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::Point2;

use remus_math::det_hash::DetHashMap;
use remus_topology::Topology;
use remus_topology::face::Face;
use remus_topology::wire::WireId;

use super::super::{MERGE_GRID, PointMergeMap, TriangleMesh, point_merge_key};
use super::{
    orient_triangle_run, point_in_polygon_2d, segments_for_chord_deviation_a,
    validate_interior_grid_size,
};

/// The shared samples of `wire`, in the order it runs them, closed without
/// repeating its first sample; `None` when an edge has none.
pub(super) fn wire_samples(
    topo: &Topology,
    wire: WireId,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
) -> Result<Option<Vec<u32>>, crate::OperationsError> {
    let mut gids: Vec<u32> = Vec::new();
    for oe in topo.wire(wire)?.edges() {
        let Some(chain) = edge_global_indices.get(&oe.edge().index()) else {
            return Ok(None);
        };
        if oe.is_forward() {
            gids.extend(chain.iter().copied());
        } else {
            gids.extend(chain.iter().rev().copied());
        }
    }
    gids.dedup();
    if gids.len() > 1 && gids.first() == gids.last() {
        gids.pop();
    }
    Ok(Some(gids))
}

/// Mesh `face` as a band whose rims wrap the tube once, opposite ways, when
/// either rim folds back over the tube angle (see the module); `false`, with
/// `merged` unchanged, for any other face and when the mesher declines, so the
/// caller keeps its own path.
#[allow(clippy::too_many_arguments)]
pub(super) fn tessellate_folded_torus_band(
    topo: &Topology,
    face: &Face,
    torus: &ToroidalSurface,
    deflection: f64,
    angular_tol: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let [inner] = face.inner_wires() else {
        return Ok(false);
    };
    let (Some(outer), Some(inner)) = (
        wire_samples(topo, face.outer_wire(), edge_global_indices)?,
        wire_samples(topo, *inner, edge_global_indices)?,
    ) else {
        return Ok(false);
    };
    let folds = |rim: &[u32]| {
        let uv: Vec<_> = rim
            .iter()
            .map(|&g| torus.project_point(merged.positions[g as usize]))
            .collect();
        rim_folds(&uv)
    };
    if outer.len() < 3 || inner.len() < 3 || !(folds(&outer) || folds(&inner)) {
        return Ok(false);
    }
    let start = merged.indices.len();
    if !tessellate_torus_folded_band(
        torus,
        [&outer, &inner],
        deflection,
        angular_tol,
        merged,
        point_to_global,
    )? {
        return Ok(false);
    }
    let (t1, t2) = (torus.clone(), torus.clone());
    orient_triangle_run(
        merged,
        start,
        &move |p| t1.project_point(p),
        &move |u, v| t2.normal(u, v),
    );
    Ok(true)
}

/// The signed turn from angle `a` to angle `b`, in `[-π, π)`.
fn turn(a: f64, b: f64) -> f64 {
    (b - a + PI).rem_euclid(TAU) - PI
}

/// One rim lifted continuously into the chart: `(v, u)` per sample, in wire
/// order, starting at the first sample's projection.
fn lift(uv: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(uv.len());
    let (mut v, mut u) = (uv[0].1, uv[0].0);
    out.push((v, u));
    for pair in uv.windows(2) {
        v += turn(pair[0].1, pair[1].1);
        u += turn(pair[0].0, pair[1].0);
        out.push((v, u));
    }
    out
}

/// A rim chord in the chart, with its two samples' indices.
type Chord = ((f64, f64), (f64, f64), usize, usize);

/// Whether a rim's tube angle turns back against its winding anywhere.
fn rim_folds(uv: &[(f64, f64)]) -> bool {
    let steps: Vec<f64> = uv
        .windows(2)
        .map(|pair| turn(pair[0].1, pair[1].1))
        .chain(uv.last().zip(uv.first()).map(|(l, f)| turn(l.1, f.1)))
        .collect();
    let winding: f64 = steps.iter().sum();
    (winding.abs() - TAU).abs() <= 1e-6 && steps.iter().any(|step| step * winding < 0.0)
}

/// Whether segments `p0 p1` and `q0 q1` cross or touch, ends shared with the
/// other segment excepted by the caller.
fn segments_meet(p0: (f64, f64), p1: (f64, f64), q0: (f64, f64), q1: (f64, f64)) -> bool {
    let orient = |a: (f64, f64), b: (f64, f64), c: (f64, f64)| {
        (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
    };
    let (d1, d2) = (orient(q0, q1, p0), orient(q0, q1, p1));
    let (d3, d4) = (orient(p0, p1, q0), orient(p0, p1, q1));
    d1 * d2 <= 0.0 && d3 * d4 <= 0.0
}

/// Shift the inner rim by the unique whole turn of `u` that encloses the
/// material. The wires keep material on the left in `(u, v)`, regardless of
/// the face reversal applied to the final triangles. In `(v, u)` the disc
/// therefore has negative signed area. Its magnitude is ∮ u dv: the two slit
/// integrals cancel, and shifting the second rim by `du` subtracts
/// `period * du`. The complement differs by one full chart area.
fn material_shift(outer: &[(f64, f64)], inner: &[(f64, f64)], period: f64) -> Option<f64> {
    let integral = |rim: &[(f64, f64)], winding: f64| {
        let end = (rim[0].0 + winding, rim[0].1);
        rim.iter()
            .zip(rim.iter().skip(1).chain([&end]))
            .map(|(a, b)| (b.0 - a.0) * (a.1 + b.1) * 0.5)
            .sum::<f64>()
    };
    let area = integral(outer, period) + integral(inner, -period);
    let full = TAU * TAU;
    let shift = period * (area / full).floor();
    let enclosed = area - period * shift;
    (enclosed > 0.0 && enclosed < full).then_some(shift)
}

/// Bisect each interior diagonal between shared rim vertices. Adjacent faces
/// can otherwise generate the very same chord, giving it four triangle uses.
/// Rotating the triangle puts the first split on AB. Its midpoint divides the
/// triangle into two, each with at most one remaining edge to split.
fn split_diagonals(out: &mut Vec<[u32; 3]>, tri: [u32; 3], mids: [Option<u32>; 3]) {
    let Some((k, m)) = mids
        .iter()
        .enumerate()
        .find_map(|(k, &mid)| mid.map(|m| (k, m)))
    else {
        out.push(tri);
        return;
    };
    let [a, b, c] = [tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]];
    for (x, y, mid) in [(b, c, mids[(k + 1) % 3]), (c, a, mids[(k + 2) % 3])] {
        if let Some(n) = mid {
            out.extend([[m, x, n], [m, n, y]]);
        } else {
            out.push([m, x, y]);
        }
    }
}

/// Mesh the band bounded by `rims` (the outer wire's, then the inner wire's
/// shared samples, each in wire order, closed without repeating its first
/// sample), pushing its triangles onto `merged` wound coherently. `false`,
/// with `merged` unchanged, when the rims do not bound one band winding the
/// tube once, no slit is found, or the triangulation does not use every rim
/// chord exactly once and every other edge twice.
#[allow(
    clippy::too_many_lines,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
fn tessellate_torus_folded_band(
    torus: &ToroidalSurface,
    rims: [&[u32]; 2],
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    if rims.iter().any(|rim| rim.len() < 3) {
        return Ok(false);
    }
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    let uv: Vec<Vec<(f64, f64)>> = rims
        .iter()
        .map(|rim| {
            rim.iter()
                .map(|&g| torus.project_point(merged.positions[g as usize]))
                .collect()
        })
        .collect();
    let lifted: Vec<Vec<(f64, f64)>> = uv.iter().map(|rim| lift(rim)).collect();
    // Turns of each rim (closing step included): round the tube once, the
    // two opposite ways, and not round the ring.
    let windings: Vec<(f64, f64)> = uv
        .iter()
        .zip(&lifted)
        .map(|(rim, l)| {
            let (last, first) = (rim[rim.len() - 1], rim[0]);
            let end = l[l.len() - 1];
            (
                end.0 + turn(last.1, first.1) - l[0].0,
                end.1 + turn(last.0, first.0) - l[0].1,
            )
        })
        .collect();
    if windings
        .iter()
        .any(|w| (w.0.abs() - TAU).abs() > 1e-6 || w.1.abs() > 1e-6)
        || windings[0].0 * windings[1].0 > 0.0
    {
        return Ok(false);
    }
    let period = windings[0].0.signum() * TAU;
    let Some(du) = material_shift(&lifted[0], &lifted[1], period) else {
        return Ok(false);
    };
    // Chart lengths: `v` on the tube's radius, `u` on the ring's.
    let chart = |(v, u): (f64, f64)| (v * minor, u * major);
    // Every rim chord, lifted and repeated one period of `v` either way, for
    // the slit's clearance test.
    let mut chords = Vec::new();
    // Chords are named by their samples' indices, the outer rim's first,
    // then the inner rim's after them.
    let first_index = [0, lifted[0].len()];
    let push_rim =
        |chords: &mut Vec<Chord>, which: usize, rim: &[(f64, f64)], shift: (f64, f64)| {
            let n = rim.len();
            let offset = first_index[which];
            for k in [-1.0, 0.0, 1.0] {
                for i in 0..n {
                    let (a, b) = (rim[i], rim[(i + 1) % n]);
                    let b = if i + 1 == n {
                        (b.0 + period * if which == 0 { 1.0 } else { -1.0 }, b.1)
                    } else {
                        b
                    };
                    let at = |p: (f64, f64)| chart((p.0 + shift.0 + k * period, p.1 + shift.1));
                    chords.push((at(a), at(b), offset + i, offset + (i + 1) % n));
                }
            }
        };
    push_rim(&mut chords, 0, &lifted[0], (0.0, 0.0));
    // The material lies left of each rim in the right-handed `(u, v)` chart:
    // from a sample of the outer rim stepping `+v`, toward `-u`.
    let n0 = lifted[0].len();
    let local_step = |i: usize| {
        let prev = uv[0][(i + n0 - 1) % n0];
        let next = uv[0][(i + 1) % n0];
        turn(prev.1, next.1)
    };
    // A slit from outer sample `i` to inner sample `j`, with the inner rim's
    // lift `(Δv, Δu)` that puts `j` across the band from `i`.
    let mut slit = None;
    let n1 = lifted[1].len();
    'search: for i in (0..n0).step_by((n0 / 64).max(1)) {
        let step = local_step(i);
        if step * period <= 0.0 || rim_folds_near(&uv[0], i) {
            continue;
        }
        let a = lifted[0][i];
        // Inner samples by their chart distance from `a`, the inner rim moved
        // whole periods to lie across the band on `a`'s material side.
        let mut candidates: Vec<(f64, usize, (f64, f64))> = (0..n1)
            .map(|j| {
                let b = lifted[1][j];
                let dv = ((a.0 - b.0) / TAU).round() * TAU;
                let moved = (b.0 + dv, b.1 + du);
                let (pa, pb) = (chart(a), chart(moved));
                ((pa.0 - pb.0).hypot(pa.1 - pb.1), j, (dv, du))
            })
            .collect();
        candidates.compact_sort_by(|x, y| x.0.total_cmp(&y.0));
        for &(_, j, shift) in candidates.iter().take(8) {
            let mut all = chords.clone();
            push_rim(&mut all, 1, &lifted[1], shift);
            let (pa, pb) = (
                chart(a),
                chart((lifted[1][j].0 + shift.0, lifted[1][j].1 + shift.1)),
            );
            let blocked = all.iter().any(|&(q0, q1, s, e)| {
                let touches_a = s == i || e == i;
                let touches_b = s == n0 + j || e == n0 + j;
                !(touches_a || touches_b) && segments_meet(pa, pb, q0, q1)
            });
            if !blocked {
                slit = Some((i, j, shift));
                break 'search;
            }
        }
    }
    let Some((i, j, shift)) = slit else {
        return Ok(false);
    };
    let inner_at = |k: usize, extra: f64| {
        let p = lifted[1][k];
        (p.0 + shift.0 + extra, p.1 + shift.1)
    };
    // The slit's own samples, shared by its two sides.
    let (a, b) = (lifted[0][i], inner_at(j, 0.0));
    let n_v = segments_for_chord_deviation_a(minor, TAU, deflection, angular_tol, true).max(8);
    let n_u =
        segments_for_chord_deviation_a(major + minor, TAU, deflection, angular_tol, true).max(8);
    let (step_v, step_u) = (TAU / n_v as f64, TAU / n_u as f64);
    let slit_steps = (((b.0 - a.0) / step_v)
        .abs()
        .max(((b.1 - a.1) / step_u).abs())
        .ceil() as usize)
        .max(2);
    // Keep at least one sample inside the slit so it is never a direct
    // rim-to-rim chord, even at a coarse deflection.
    super::validate_interior_point_count(slit_steps - 1)?;
    let slit_points: Vec<(f64, f64)> = (1..slit_steps)
        .map(|k| {
            let t = k as f64 / slit_steps as f64;
            (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t)
        })
        .collect();
    let mut slit_gids = Vec::with_capacity(slit_points.len());
    let positions_save = merged.positions.len();
    let indices_save = merged.indices.len();
    let surface_vertex = |u, v, merged: &mut TriangleMesh, point_to_global: &mut PointMergeMap| {
        let p = torus.evaluate(u, v);
        let key = point_merge_key(p, MERGE_GRID);
        *point_to_global.entry(key).or_insert_with(|| {
            let id = merged.positions.len() as u32;
            merged.positions.push(p);
            merged.normals.push(torus.normal(u, v));
            id
        })
    };
    for &(v, u) in &slit_points {
        slit_gids.push(surface_vertex(u, v, merged, point_to_global));
    }
    // The disc's boundary: the outer rim from `i` round to `i` a period on,
    // the slit across, the inner rim round from `j` a period on back to `j`,
    // the slit back.
    let mut polygon: Vec<((f64, f64), u32)> = Vec::new();
    for k in 0..=n0 {
        let index = (i + k) % n0;
        let mut p = lifted[0][index];
        if i + k >= n0 {
            p.0 += period;
        }
        polygon.push((p, rims[0][index]));
    }
    for (&p, &g) in slit_points.iter().zip(&slit_gids) {
        polygon.push(((p.0 + period, p.1), g));
    }
    for k in 0..=n1 {
        let index = (j + k) % n1;
        // The inner rim winds the other way: one period on at `j`, back to
        // `j` itself after a whole turn.
        let extra = if j + k >= n1 { 0.0 } else { period };
        polygon.push((inner_at(index, extra), rims[1][index]));
    }
    for (&p, &g) in slit_points.iter().zip(&slit_gids).rev() {
        polygon.push((p, g));
    }
    let chart_polygon: Vec<(f64, f64)> = polygon.iter().map(|&(p, _)| chart(p)).collect();
    let (mut lo, mut hi) = (
        (f64::INFINITY, f64::INFINITY),
        (f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for &(x, y) in &chart_polygon {
        lo = (lo.0.min(x), lo.1.min(y));
        hi = (hi.0.max(x), hi.1.max(y));
    }
    let restore = |merged: &mut TriangleMesh, point_to_global: &mut PointMergeMap| {
        merged.positions.truncate(positions_save);
        merged.normals.truncate(positions_save);
        merged.indices.truncate(indices_save);
        point_to_global.retain(|_, id| (*id as usize) < positions_save);
    };
    let margin = 0.05 * (hi.0 - lo.0).max(hi.1 - lo.1);
    let mut cdt = Cdt::with_capacity(
        (
            Point2::new(lo.0 - margin, lo.1 - margin),
            Point2::new(hi.0 + margin, hi.1 + margin),
        ),
        chart_polygon.len(),
    );
    let points: Vec<Point2> = chart_polygon
        .iter()
        .map(|&(x, y)| Point2::new(x, y))
        .collect();
    let Ok(ids) = cdt.insert_points_hilbert(&points) else {
        restore(merged, point_to_global);
        return Ok(false);
    };
    let mut to_gid: Vec<Option<u32>> = vec![None; ids.iter().copied().max().unwrap_or(0) + 1];
    for (&id, &(_, g)) in ids.iter().zip(&polygon) {
        if to_gid[id].replace(g).is_some() {
            restore(merged, point_to_global);
            return Ok(false);
        }
    }
    let boundary: Vec<(usize, usize)> = (0..ids.len())
        .map(|k| (ids[k], ids[(k + 1) % ids.len()]))
        .collect();
    for &(p, q) in &boundary {
        if cdt.insert_constraint(p, q).is_err() {
            restore(merged, point_to_global);
            return Ok(false);
        }
    }
    // Interior samples on the chart's grid, a quarter cell clear of every
    // boundary chord so none splits one.
    let (cell_v, cell_u) = (step_v * minor, step_u * major);
    let clearance = 0.25 * cell_v.min(cell_u);
    let (count_v, count_u) = (
        ((hi.0 - lo.0) / cell_v).ceil() as usize,
        ((hi.1 - lo.1) / cell_u).ceil() as usize,
    );
    if let Err(error) = validate_interior_grid_size(count_v, count_u) {
        restore(merged, point_to_global);
        return Err(error);
    }
    let near_boundary = |p: (f64, f64)| {
        (0..chart_polygon.len()).any(|k| {
            let (s, e) = (
                chart_polygon[k],
                chart_polygon[(k + 1) % chart_polygon.len()],
            );
            let d = (e.0 - s.0, e.1 - s.1);
            let len_sq = d.0 * d.0 + d.1 * d.1;
            let t = if len_sq > 0.0 {
                (((p.0 - s.0) * d.0 + (p.1 - s.1) * d.1) / len_sq).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let (x, y) = (s.0 + d.0 * t - p.0, s.1 + d.1 * t - p.1);
            x * x + y * y <= clearance * clearance
        })
    };
    let mut interior = Vec::new();
    for iv in 1..count_v {
        for iu in 1..count_u {
            let p = (lo.0 + iv as f64 * cell_v, lo.1 + iu as f64 * cell_u);
            if point_in_polygon_2d(&chart_polygon, Point2::new(p.0, p.1)) && !near_boundary(p) {
                interior.push(Point2::new(p.0, p.1));
            }
        }
    }
    if !interior.is_empty() && cdt.insert_points_hilbert(&interior).is_err() {
        restore(merged, point_to_global);
        return Ok(false);
    }
    cdt.remove_exterior(&boundary);
    let vertices = cdt.vertices().to_vec();
    let gid_of = |k: usize, merged: &mut TriangleMesh, point_to_global: &mut PointMergeMap| {
        if let Some(Some(g)) = to_gid.get(k) {
            return *g;
        }
        let (v, u) = (vertices[k].x() / minor, vertices[k].y() / major);
        surface_vertex(u, v, merged, point_to_global)
    };
    let mut rim_chords = std::collections::BTreeSet::new();
    for rim in rims {
        for k in 0..rim.len() {
            let (p, q) = (rim[k], rim[(k + 1) % rim.len()]);
            rim_chords.insert((p.min(q), p.max(q)));
        }
    }
    let mut triangles = Vec::new();
    for (p, q, r) in cdt.triangles() {
        let tri = [
            gid_of(p, merged, point_to_global),
            gid_of(q, merged, point_to_global),
            gid_of(r, merged, point_to_global),
        ];
        // Evaluate the midpoint in the same lift as its triangle. The two
        // triangles evaluate the same sum and use the same merge key.
        let ids = [p, q, r];
        let mids = [0, 1, 2].map(|i| {
            let j = (i + 1) % 3;
            let (a, b) = (tri[i], tri[j]);
            // Only vertices from the shared pool can be reused by a wall.
            if a as usize >= positions_save
                || b as usize >= positions_save
                || rim_chords.contains(&(a.min(b), a.max(b)))
            {
                return None;
            }
            let (s, t) = (vertices[ids[i]], vertices[ids[j]]);
            let (u, v) = (
                (s.y() + t.y()) / (2.0 * major),
                (s.x() + t.x()) / (2.0 * minor),
            );
            Some(surface_vertex(u, v, merged, point_to_global))
        });
        // A midpoint snapped onto the shared pool would not separate the
        // diagonal. Decline instead of accepting a coincident edge.
        if mids
            .iter()
            .flatten()
            .any(|&m| (m as usize) < positions_save)
        {
            restore(merged, point_to_global);
            return Ok(false);
        }
        // At most one new vertex per interior chord, linear in the rim
        // samples. Charge those vertices and the slit to the same budget.
        let added = merged.positions.len() - positions_save;
        if let Err(error) = super::validate_interior_point_count(added) {
            restore(merged, point_to_global);
            return Err(error);
        }
        split_diagonals(&mut triangles, tri, mids);
    }
    // Every rim chord bounds exactly one triangle, every other edge two (the
    // slit's included): the band closes on its neighbours and on itself.
    let mut uses: std::collections::BTreeMap<(u32, u32), usize> = std::collections::BTreeMap::new();
    for t in &triangles {
        for k in 0..3 {
            let (p, q) = (t[k], t[(k + 1) % 3]);
            if p == q {
                restore(merged, point_to_global);
                return Ok(false);
            }
            *uses.entry((p.min(q), p.max(q))).or_default() += 1;
        }
    }
    let sound = rim_chords.iter().all(|edge| uses.get(edge) == Some(&1))
        && uses
            .iter()
            .all(|(edge, &n)| n == if rim_chords.contains(edge) { 1 } else { 2 });
    if !sound {
        restore(merged, point_to_global);
        return Ok(false);
    }
    for t in triangles {
        merged.indices.extend_from_slice(&t);
    }
    Ok(true)
}

/// Whether the outer rim's tube angle turns back within a few samples of `i`,
/// where a slit would leave from beside a fold.
fn rim_folds_near(uv: &[(f64, f64)], i: usize) -> bool {
    let n = uv.len();
    let steps: Vec<f64> = (0..6)
        .map(|k| {
            let at = (i + n + k - 3) % n;
            turn(uv[at].1, uv[(at + 1) % n].1)
        })
        .collect();
    steps.windows(2).any(|pair| pair[0] * pair[1] <= 0.0)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use remus_math::vec::Point3;

    /// Leant rims of constant separation. Reversing both walks takes the
    /// complementary side. Moving either start through the tube seam or
    /// interchanging the walks changes neither the area nor the side.
    #[test]
    fn tilted_rims_select_the_material_by_winding() {
        let (major, minor, width) = (5.0, 1.0, 5.5);
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();
        for shift in [0, 17, 43] {
            for reverse in [false, true] {
                for swap in [false, true] {
                    let mut mesh = TriangleMesh::default();
                    let mut map = PointMergeMap::default();
                    let mut rims = [Vec::new(), Vec::new()];
                    for (rim, offset) in rims.iter_mut().zip([0.0, -width]) {
                        for i in 0..64_u32 {
                            let v = TAU * f64::from(i) / 64.0;
                            let u = offset + 0.5 * v.cos();
                            let p = torus.evaluate(u, v);
                            let gid = u32::try_from(mesh.positions.len()).unwrap();
                            map.insert(point_merge_key(p, MERGE_GRID), gid);
                            mesh.positions.push(p);
                            mesh.normals.push(torus.normal(u, v));
                            rim.push(gid);
                        }
                    }
                    rims[0].rotate_left(shift);
                    rims[1].rotate_left(63 - shift);
                    rims[usize::from(!reverse)].reverse();
                    if swap {
                        rims.swap(0, 1);
                    }
                    assert!(
                        tessellate_torus_folded_band(
                            &torus,
                            [&rims[0], &rims[1]],
                            0.01,
                            0.0,
                            &mut mesh,
                            &mut map
                        )
                        .unwrap()
                    );
                    // The area element r(R + r cos v) integrates to 2πRr
                    // per unit of u, independent of the rims' common lean.
                    let want = TAU * major * minor * if reverse { TAU - width } else { width };
                    let area: f64 = mesh
                        .indices
                        .chunks_exact(3)
                        .map(|t| {
                            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
                            (b - a).cross(c - a).length() * 0.5
                        })
                        .sum();
                    assert!(
                        (area - want).abs() < 0.02 * want,
                        "{shift} {reverse} {swap}: {area} for {want}"
                    );
                }
            }
        }
    }
}
