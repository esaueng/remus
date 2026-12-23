//! A NURBS carrier meshed on a grid whose every cell is certified to lie
//! within a given distance of the two triangles standing for it.
//!
//! The overlap veto reads a face's mesh as standing within the deflection of
//! the face. The adaptive NURBS quadtree caps its depth whatever the
//! deflection, so on a many-turn coil its chords sag far past it. Here the
//! carrier is cut into its rational Bézier patches, and each patch into a
//! grid of sub-patches (by de Casteljau in homogeneous coordinates) fine
//! enough that a bound, not a sample, holds every sub-patch within the
//! deflection of its triangles.
//!
//! The bound. A sub-patch with control points `P_ij` and positive weights is
//! a convex combination `S = Σ λ_ij P_ij` of them at every point. Let
//! `Q_ij` be the bilinear interpolant of its four corners at `(i/p, j/q)`:
//! each `Q_ij` lies in the tetrahedron of the corners, so `Σ λ_ij Q_ij` does,
//! and `|S − Σ λ_ij Q_ij| ≤ max |P_ij − Q_ij|`. With corners `A = C00`,
//! `B = C10`, `C = C11`, `D = C01` and twist `t = A + C − B − D`, a point
//! `αA + βB + γC + δD` of the tetrahedron is `δ|t|` from the point
//! `(α + δ)A + (β − δ)B + (γ + δ)C` of triangle `ABC` when `β ≥ δ`, else
//! `β|t|` from `(α + β)A + (γ + β)C + (δ − β)D` of triangle `ACD`: within
//! `|t| / 2` of the two. So every point of the sub-patch lies within
//! `max |P_ij − Q_ij| + |t| / 2` of its triangles. The arithmetic that cuts
//! the patches and reads the bound is charged an estimated rounding
//! allowance (not a proof), scaled by the patch's coordinates and the spread
//! of its weights.

use remus_math::nurbs::decompose::surface_to_bezier_patches;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};

use super::TriangleMesh;

/// Triangles a grid may hold when its caller holds no allowance: past it the
/// caller meshes the face another way.
const UNHELD_TRIANGLES: usize = 1 << 20;

/// Refinement rounds a grid may take: past them it is declined. Every failing
/// span is cut at least half as finely again each round, so a span's cuts pass
/// [`UNHELD_TRIANGLES`] within 35 rounds of its own; the square-root estimate
/// ([`refined`]) usually settles a grid in two or three.
const MAX_ROUNDS: u32 = 24;

/// Homogeneous control point `(w x, w y, w z, w)`.
type Hom = [f64; 4];

/// One Bézier patch: its homogeneous net (rows along `u`) and the rounding
/// its cells are charged.
struct Patch {
    net: Vec<Vec<Hom>>,
    rounding: f64,
}

#[cfg(test)]
thread_local! {
    /// Read no grid, so tests can reach a caller's path for a declined grid.
    pub(crate) static FORCE_DECLINE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// `surface` meshed on a grid every cell of which lies within `deflection`
/// of its two triangles (see the module docs), oriented as `∂u × ∂v`.
///
/// `Ok(None)` when no such grid is read: a weight that is not positive, a
/// coordinate that is not finite, a decomposition that fails, a rounding
/// allowance past half the deflection (the cells' bounds are held to the
/// deflection less it, which no subdivision shrinks), a bound that is not
/// finite, more than [`MAX_ROUNDS`] rounds of refinement, or, outside an
/// allowance, a grid past [`UNHELD_TRIANGLES`]. So at most [`MAX_ROUNDS`]
/// grids are read, each of at most half the cap in cells.
///
/// # Errors
///
/// A grid past the triangle allowance its caller holds
/// ([`super::with_triangle_allowance`]), or past [`UNHELD_TRIANGLES`]
/// within one, is declined before it is made, the allowance marked so.
pub(super) fn certified_grid(
    surface: &NurbsSurface,
    deflection: f64,
) -> Result<Option<TriangleMesh>, crate::OperationsError> {
    certified_grid_counted(surface, deflection, &mut 0)
}

/// [`certified_grid`], counting the grids it reads in `rounds`.
fn certified_grid_counted(
    surface: &NurbsSurface,
    deflection: f64,
    rounds: &mut u32,
) -> Result<Option<TriangleMesh>, crate::OperationsError> {
    #[cfg(test)]
    if FORCE_DECLINE.get() {
        return Ok(None);
    }
    let Some((patches, nu, nv)) = patches(surface) else {
        return Ok(None);
    };
    if !(deflection.is_finite()
        && deflection > 0.0
        && patches.iter().all(|p| p.rounding <= 0.5 * deflection))
    {
        return Ok(None);
    }
    let held = super::planar::held_triangle_allowance();
    let cap = held.map_or(UNHELD_TRIANGLES, |left| left.min(UNHELD_TRIANGLES));
    // Sub-patches per Bézier span, along u and along v.
    let mut cuts = (vec![1_usize; nu], vec![1_usize; nv]);
    loop {
        let total = |n: &[usize]| n.iter().fold(0_usize, |s, &k| s.saturating_add(k));
        let (rows, columns) = (total(&cuts.0), total(&cuts.1));
        let triangles = rows.saturating_mul(columns).saturating_mul(2);
        if triangles > cap {
            if held.is_some() {
                super::planar::decline_triangle_allowance();
                return Err(super::planar::past_triangle_allowance(
                    "a certified carrier grid",
                    triangles,
                ));
            }
            return Ok(None);
        }
        if *rounds == MAX_ROUNDS {
            return Ok(None);
        }
        *rounds += 1;
        // The most a failing cell of each span passes the deflection by.
        let mut grow = (vec![0.0_f64; nu], vec![0.0_f64; nv]);
        let mut nodes = vec![None; (rows + 1) * (columns + 1)];
        let mut row0 = 0;
        for ku in 0..nu {
            let mut column0 = 0;
            for kv in 0..nv {
                let patch = &patches[ku * nv + kv];
                for a in 0..cuts.0[ku] {
                    let (a0, a1) = fractions(a, cuts.0[ku]);
                    // The patch's columns cut to this row of cells.
                    let strip: Vec<Vec<Hom>> = transpose(&patch.net)
                        .iter()
                        .map(|column| segment(column, a0, a1))
                        .collect();
                    let strip = transpose(&strip);
                    for b in 0..cuts.1[kv] {
                        let (b0, b1) = fractions(b, cuts.1[kv]);
                        let cell: Vec<Vec<[f64; 3]>> = strip
                            .iter()
                            .map(|row| segment(row, b0, b1).iter().map(project).collect())
                            .collect();
                        let (bound, along_u, along_v) = cell_bound(&cell);
                        // The cell passes when `bound + rounding ≤ deflection`.
                        let over = bound / (deflection - patch.rounding);
                        if !over.is_finite() {
                            return Ok(None);
                        }
                        if over > 1.0 {
                            let span = if along_u >= along_v {
                                &mut grow.0[ku]
                            } else {
                                &mut grow.1[kv]
                            };
                            *span = span.max(over);
                        }
                        let (pu, pv) = (cell.len() - 1, cell[0].len() - 1);
                        let corners = [cell[0][0], cell[pu][0], cell[0][pv], cell[pu][pv]];
                        let normal =
                            cross(sub(corners[3], corners[0]), sub(corners[2], corners[1]));
                        let (i, j) = (row0 + a, column0 + b);
                        for (di, dj, corner) in [
                            (0, 0, corners[0]),
                            (1, 0, corners[1]),
                            (0, 1, corners[2]),
                            (1, 1, corners[3]),
                        ] {
                            let slot = &mut nodes[(i + di) * (columns + 1) + j + dj];
                            if slot.is_none() {
                                *slot = Some((corner, normal));
                            }
                        }
                    }
                }
                column0 += cuts.1[kv];
            }
            row0 += cuts.0[ku];
        }
        if grow.0.iter().chain(&grow.1).any(|&g| g > 0.0) {
            for (n, &over) in cuts.0.iter_mut().zip(&grow.0) {
                *n = refined(*n, over);
            }
            for (n, &over) in cuts.1.iter_mut().zip(&grow.1) {
                *n = refined(*n, over);
            }
            continue;
        }
        if !super::planar::take_triangle_allowance(triangles) {
            return Err(super::planar::past_triangle_allowance(
                "a certified carrier grid",
                triangles,
            ));
        }
        return Ok(Some(emit(&nodes, rows, columns)));
    }
}

/// The Bézier patches of `surface` with their grid's size, or `None` when a
/// weight is not positive, a coordinate is not finite or the patches do not
/// form a grid.
fn patches(surface: &NurbsSurface) -> Option<(Vec<Patch>, usize, usize)> {
    let pieces = surface_to_bezier_patches(surface).ok()?;
    let first = pieces.first()?;
    let nv = pieces
        .iter()
        .take_while(|p| p.u_range == first.u_range)
        .count();
    if pieces.len() % nv != 0 {
        return None;
    }
    let nu = pieces.len() / nv;
    let mut out = Vec::with_capacity(pieces.len());
    for (k, piece) in pieces.iter().enumerate() {
        if piece.u_range != pieces[k - k % nv].u_range || piece.v_range != pieces[k % nv].v_range {
            return None;
        }
        let s = &piece.surface;
        let (mut magnitude, mut low, mut high) = (0.0_f64, f64::INFINITY, 0.0_f64);
        let mut net = Vec::with_capacity(s.control_points().len());
        for (points, weights) in s.control_points().iter().zip(s.weights()) {
            let mut row = Vec::with_capacity(points.len());
            for (p, &w) in points.iter().zip(weights) {
                let (x, y, z) = (p.x(), p.y(), p.z());
                if !(w.is_normal() && w > 0.0 && x.is_finite() && y.is_finite() && z.is_finite()) {
                    return None;
                }
                magnitude = magnitude.max(x.abs()).max(y.abs()).max(z.abs());
                low = low.min(w);
                high = high.max(w);
                row.push([w * x, w * y, w * z, w]);
            }
            net.push(row);
        }
        let degrees = (s.degree_u() + s.degree_v() + 2) as f64;
        let rounding = 256.0 * degrees * f64::EPSILON * magnitude * (high / low);
        out.push(Patch { net, rounding });
    }
    Some((out, nu, nv))
}

/// The cuts a span of `n` takes next when its cells pass their bound by
/// `over` (`0` when none does): a cell's bound falls about as the square of its
/// width, and the span is cut at least half as finely again, so refinement
/// grows geometrically. Held to [`UNHELD_TRIANGLES`], past every cap, so the
/// grid's sizes never overflow.
fn refined(n: usize, over: f64) -> usize {
    if over <= 0.0 {
        return n;
    }
    let next = (n as f64 * over.sqrt().max(1.5)).ceil();
    if next < UNHELD_TRIANGLES as f64 {
        next as usize
    } else {
        UNHELD_TRIANGLES
    }
}

/// The ends of the `k`-th of `n` equal parts of `[0, 1]`.
fn fractions(k: usize, n: usize) -> (f64, f64) {
    (k as f64 / n as f64, (k + 1) as f64 / n as f64)
}

fn transpose(net: &[Vec<Hom>]) -> Vec<Vec<Hom>> {
    (0..net[0].len())
        .map(|j| net.iter().map(|row| row[j]).collect())
        .collect()
}

/// The control points of the Bézier curve `curve` over `[a, b]` of `[0, 1]`.
fn segment(curve: &[Hom], a: f64, b: f64) -> Vec<Hom> {
    let mut out = curve.to_vec();
    if b < 1.0 {
        split(&mut out, b, true);
    }
    if a > 0.0 {
        split(&mut out, a / b, false);
    }
    out
}

/// Replace `curve` by its part before (`keep_left`) or after `t`.
fn split(curve: &mut [Hom], t: f64, keep_left: bool) {
    let n = curve.len();
    let mut work = curve.to_vec();
    for level in 1..n {
        for i in 0..n - level {
            for c in 0..4 {
                work[i][c] += t * (work[i + 1][c] - work[i][c]);
            }
        }
        if keep_left {
            curve[level] = work[0];
        } else {
            curve[n - 1 - level] = work[n - 1 - level];
        }
    }
}

fn project(h: &Hom) -> [f64; 3] {
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn length(a: [f64; 3]) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}

/// `a + s (b − a)`.
fn lerp(a: [f64; 3], b: [f64; 3], s: f64) -> [f64; 3] {
    [
        a[0] + s * (b[0] - a[0]),
        a[1] + s * (b[1] - a[1]),
        a[2] + s * (b[2] - a[2]),
    ]
}

/// How far a sub-patch with Euclidean control points `cell` (rows along `u`)
/// may stand from its two triangles (see the module docs), and how far its
/// rows and columns depart from straight lines (to choose the direction to
/// cut it). Not finite when a coordinate is not.
fn cell_bound(cell: &[Vec<[f64; 3]>]) -> (f64, f64, f64) {
    let (pu, pv) = (cell.len() - 1, cell[0].len() - 1);
    let (c00, c10, c01, c11) = (cell[0][0], cell[pu][0], cell[0][pv], cell[pu][pv]);
    let twist = length(sub(sub(c00, c10), sub(c01, c11)));
    let (mut off, mut along_u, mut along_v) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (i, row) in cell.iter().enumerate() {
        let s = i as f64 / pu as f64;
        let (start, end) = (lerp(c00, c10, s), lerp(c01, c11, s));
        for (j, &p) in row.iter().enumerate() {
            let r = j as f64 / pv as f64;
            off = off.max(length(sub(p, lerp(start, end, r))));
            along_u = along_u.max(length(sub(p, lerp(cell[0][j], cell[pu][j], s))));
            along_v = along_v.max(length(sub(p, lerp(row[0], row[pv], r))));
        }
    }
    (off + 0.5 * twist, along_u, along_v)
}

/// The grid's mesh: two triangles a cell, split along its `C00`–`C11`
/// diagonal as the bound reads them.
fn emit(nodes: &[Option<([f64; 3], [f64; 3])>], rows: usize, columns: usize) -> TriangleMesh {
    let mut mesh = TriangleMesh::default();
    for node in nodes {
        let ([x, y, z], n) = node.unwrap_or(([0.0; 3], [0.0; 3]));
        mesh.positions.push(Point3::new(x, y, z));
        mesh.normals.push(
            Vec3::new(n[0], n[1], n[2])
                .normalize()
                .unwrap_or_else(|_| Vec3::new(0.0, 0.0, 1.0)),
        );
    }
    let at = |i: usize, j: usize| u32::try_from(i * (columns + 1) + j).unwrap_or(u32::MAX);
    for i in 0..rows {
        for j in 0..columns {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            mesh.indices.extend_from_slice(&[a, b, c, a, c, d]);
        }
    }
    mesh
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;

    /// A quarter turn of a radius-3 cylinder, `[0, 2]` along its axis, as a
    /// rational quadratic in `u` and linear in `v`.
    fn quarter_cylinder() -> NurbsSurface {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let ring = |z: f64| {
            vec![
                Point3::new(3.0, 0.0, z),
                Point3::new(3.0, 3.0, z),
                Point3::new(0.0, 3.0, z),
            ]
        };
        let (low, high) = (ring(0.0), ring(2.0));
        NurbsSurface::new(
            2,
            1,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            (0..3).map(|i| vec![low[i], high[i]]).collect(),
            vec![vec![1.0, 1.0], vec![w, w], vec![1.0, 1.0]],
        )
        .unwrap()
    }

    /// Every triangle's chord stands within the deflection of the cylinder
    /// (its chord sag `3 (1 − cos(θ / 2))`, read off its vertices' angles),
    /// and the cells are no finer than twice what that sag needs.
    #[test]
    fn cylinder_chords_stay_within_the_deflection() {
        let s = quarter_cylinder();
        for deflection in [0.1, 1e-2, 1e-3, 1e-4] {
            let mesh = certified_grid(&s, deflection).unwrap().unwrap();
            let mut widest = 0.0_f64;
            for tri in mesh.indices.chunks_exact(3) {
                let angle = |k: usize| {
                    let p = mesh.positions[tri[k] as usize];
                    p.y().atan2(p.x())
                };
                let span = (angle(0) - angle(1))
                    .abs()
                    .max((angle(1) - angle(2)).abs())
                    .max((angle(0) - angle(2)).abs());
                widest = widest.max(span);
            }
            let sag = 3.0 * (1.0 - (widest / 2.0).cos());
            assert!(sag <= deflection, "{sag} past {deflection}");
            // A chord twice as wide would sag about four times as far.
            let twice = 3.0 * (1.0 - widest.cos());
            assert!(twice > deflection / 4.0, "{deflection}: cells too fine");
        }
    }

    /// Outside an allowance a grid past its cap is not made; inside one it
    /// is declined, marked so.
    #[test]
    fn grids_past_the_allowance_are_declined() {
        let s = quarter_cylinder();
        let (made, declined) = crate::tessellate::with_triangle_allowance(8, || {
            certified_grid(&s, 1e-4).map(|m| m.is_some())
        });
        assert!(made.is_err() && declined);
        let (made, declined) = crate::tessellate::with_triangle_allowance(1 << 12, || {
            certified_grid(&s, 1e-2).unwrap().unwrap().indices.len() / 3
        });
        assert!(made > 0 && made <= 1 << 12 && !declined);
    }

    /// A weight too small to read (subnormal) leaves the face to another
    /// mesher.
    #[test]
    fn subnormal_weights_are_not_read() {
        let s = quarter_cylinder();
        let mut weights = s.weights().to_vec();
        weights[1][0] = f64::MIN_POSITIVE / 2.0;
        let bad = NurbsSurface::new(
            2,
            1,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            s.control_points().to_vec(),
            weights,
        )
        .unwrap();
        assert!(certified_grid(&bad, 1e-2).unwrap().is_none());
    }

    /// `s` moved by `offset` along every axis.
    fn moved(s: &NurbsSurface, offset: f64) -> NurbsSurface {
        let points = s
            .control_points()
            .iter()
            .map(|row| {
                row.iter()
                    .map(|p| Point3::new(p.x() + offset, p.y() + offset, p.z() + offset))
                    .collect()
            })
            .collect();
        NurbsSurface::new(
            2,
            1,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            points,
            s.weights().to_vec(),
        )
        .unwrap()
    }

    /// Cells that pass their bound by more than a `usize` can count are cut
    /// no further than the cap, so the grid's sizes never overflow: a weight
    /// of `1e-100` beside `1` (its rounding allowance past any deflection), a
    /// deflection of `1e-40`, and a grid past the cap inside an allowance
    /// larger than it are declined, never a panic.
    #[test]
    fn huge_refinements_decline_without_overflow() {
        assert_eq!(refined(3, 1e300), UNHELD_TRIANGLES);
        assert_eq!(refined(3, f64::INFINITY), UNHELD_TRIANGLES);
        assert_eq!(refined(UNHELD_TRIANGLES, 4.0), UNHELD_TRIANGLES);
        // At least half as fine again, or as the bound's square root asks.
        assert_eq!(refined(4, 1.01), 6);
        assert_eq!(refined(4, 9.0), 12);
        assert_eq!(refined(4, 0.0), 4);
        let s = quarter_cylinder();
        let mut weights = s.weights().to_vec();
        weights[1][1] = 1e-100;
        let tiny = NurbsSurface::new(
            2,
            1,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            s.control_points().to_vec(),
            weights,
        )
        .unwrap();
        // Only the plain cylinder at `1e-2` is read.
        for (surface, deflection, read) in [
            (&tiny, 1e-2, false),
            (&tiny, 1e-40, false),
            (&s, 1e-2, true),
            (&s, 1e-40, false),
        ] {
            let mut rounds = 0;
            let grid = certified_grid_counted(surface, deflection, &mut rounds).unwrap();
            assert_eq!(grid.is_some(), read, "{deflection}");
            assert!(rounds <= 3, "{rounds} rounds at {deflection}");
            let (grid, declined) = crate::tessellate::with_triangle_allowance(usize::MAX, || {
                certified_grid(surface, deflection)
            });
            assert_eq!(grid.unwrap().is_some(), read);
            assert!(!declined);
        }
        // Past the cap within a larger allowance: declined, marked so.
        let deflection = 2.5 * patches(&s).unwrap().0[0].rounding;
        let mut rounds = 0;
        let (grid, declined) = crate::tessellate::with_triangle_allowance(usize::MAX, || {
            certified_grid_counted(&s, deflection, &mut rounds)
        });
        assert!(
            grid.is_err() && declined,
            "{:?} {declined} {rounds}",
            grid.as_ref().map(Option::is_some)
        );
        assert!(rounds <= 2, "{rounds} rounds");
    }

    /// A rounding allowance no subdivision shrinks: past half the deflection
    /// the grid is declined before any cell is read; just under it, the
    /// cells are held to the deflection less it and the grid is read in a
    /// few rounds (where reading the bound against the whole deflection grew
    /// the cuts one at a time for billions of cells).
    #[test]
    fn rounding_near_the_deflection_ends_at_once() {
        let s = moved(&quarter_cylinder(), 1e12);
        let rounding = patches(&s).unwrap().0[0].rounding;
        assert!(rounding > 0.1, "{rounding}");
        for deflection in [rounding, rounding * 1.001, rounding * 1.999] {
            let mut rounds = 0;
            assert!(
                certified_grid_counted(&s, deflection, &mut rounds)
                    .unwrap()
                    .is_none()
            );
            assert_eq!(rounds, 0, "{deflection}");
        }
        let mut rounds = 0;
        let mesh = certified_grid_counted(&s, rounding * 2.001, &mut rounds)
            .unwrap()
            .unwrap();
        assert!(rounds <= 4, "{rounds} rounds");
        assert!(mesh.indices.len() / 3 <= 1 << 12, "{}", mesh.indices.len());
    }
}
