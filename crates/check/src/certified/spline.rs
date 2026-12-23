//! Certified chart places of points on a NURBS patch.
//!
//! A point near the patch has one place in any chart box over which the
//! patch's derivative, seen through a left inverse at the box's centre,
//! stays close to the identity. That bounds how far apart in the chart two
//! near points are, so the part of an edge within a small ball lies in a
//! small chart box about the place of its centre.

use super::off::{ARCS, Arc, quotient};
use super::shape::{self, Net, Span, Vec2, ZERO, least, most, unit, vector};
use remus_math::nurbs::NurbsSurface;
use remus_math::nurbs::decompose::surface_to_bezier_patches;
use remus_math::vec::{Point3, Vec3};

/// Half width of a chart box nothing is certain of.
pub(super) const OPEN: f64 = 1e30;

#[derive(Debug)]
struct Cell {
    lo: Vec2,
    hi: Vec2,
    net: Net,
}

/// A point of the patch and its derivatives along the chart.
struct Jet {
    p: Vec3,
    d: [Vec3; 2],
}

/// Control points along one direction of a cell, at most.
const WIDEST: usize = 16;

/// The Bernstein polynomials of `count − 1` at `s`, and their derivatives.
fn basis(count: usize, s: f64) -> [[f64; WIDEST]; 2] {
    let (mut out, mut slopes) = ([0.0; WIDEST], [0.0; WIDEST]);
    out[0] = 1.0;
    for k in 1..count {
        if k + 1 == count {
            #[allow(clippy::cast_precision_loss)]
            let degree = k as f64;
            for i in 0..count {
                let low = if i > 0 { out[i - 1] } else { 0.0 };
                slopes[i] = degree * (low - if i < k { out[i] } else { 0.0 });
            }
        }
        for i in (0..=k).rev() {
            let low = if i > 0 { out[i - 1] * s } else { 0.0 };
            out[i] = if i < k { out[i] * (1.0 - s) } else { 0.0 } + low;
        }
    }
    [out, slopes]
}

impl Cell {
    fn jet(&self, q: Vec2) -> Jet {
        let width = [0, 1].map(|k: usize| self.hi[k] - self.lo[k]);
        let share = [0, 1].map(|k: usize| (q[k] - self.lo[k]) / width[k]);
        let (rows, cols) = self.net.shape();
        let ([b, db], [c, dc]) = (basis(rows, share[0]), basis(cols, share[1]));
        // The weighted point, then its derivatives.
        let mut sums = [(ZERO, 0.0); 3];
        for (i, row) in self.net.weighted().chunks_exact(cols).enumerate() {
            let (mut on, mut across) = ((ZERO, 0.0), (ZERO, 0.0));
            for (j, &(v, w)) in row.iter().enumerate() {
                on = (on.0 + v * c[j], on.1 + w * c[j]);
                across = (across.0 + v * dc[j], across.1 + w * dc[j]);
            }
            for (sum, (part, f)) in sums
                .iter_mut()
                .zip([(on, b[i]), (on, db[i]), (across, b[i])])
            {
                *sum = (sum.0 + part.0 * f, sum.1 + part.1 * f);
            }
        }
        let [(v, w), along @ ..] = sums;
        let p = v * (1.0 / w);
        let d = [0, 1].map(|k: usize| (along[k].0 - p * along[k].1) * (1.0 / (w * width[k])));
        Jet { p, d }
    }
}

#[derive(Debug)]
pub struct Chart {
    /// In rows along `v`, one after the other along `u`.
    cells: Vec<Cell>,
    /// Where the cells start in either direction.
    starts: [Vec<f64>; 2],
    lo: Vec2,
    hi: Vec2,
    /// Places along each boundary edge, by parameter.
    feet: Vec<Vec<(f64, Vec2)>>,
    /// Places of the boundary's vertices: one for all edges that meet there.
    corners: Vec<(Vec3, Vec2)>,
    size: f64,
    flat: Option<Flat>,
    /// How far each pair of opposite sides is apart: nothing at a seam.
    gaps: [f64; 2],
}

/// A patch that fills a plane convex polygon.
#[derive(Debug)]
struct Flat {
    normal: Vec3,
    corners: Vec<Vec3>,
    /// How far any point of the polygon may be from the patch.
    loose: f64,
}

impl Flat {
    /// Poles of positive weight in one plane, with those of each side on the
    /// line between its ends: the patch's outline is the polygon of its
    /// corners. It winds round every point within once, so the patch, which
    /// fills its outline, passes through them all.
    fn new(s: &NurbsSurface) -> Option<Self> {
        let net = s.control_points();
        let (first, last) = (net.first()?, net.last()?);
        let ends = |row: &[Point3]| Some([vector(*row.first()?), vector(*row.last()?)]);
        let ([a, b], [d, c]) = (ends(first)?, ends(last)?);
        let round = [a, b, c, d];
        let size = most(round.map(|p| (p - a).length()));
        let mut corners: Vec<Vec3> = Vec::new();
        for (k, &p) in round.iter().enumerate() {
            // A side run together to a point is one corner.
            if (p - round[(k + 1) % 4]).length() > 1e-9 * size {
                corners.push(p);
            }
        }
        if corners.len() < 3
            || s.weights()
                .iter()
                .flatten()
                .any(|&w| w.is_nan() || w <= 0.0)
        {
            return None;
        }
        let normal = unit((c - a).cross(d - b))?;
        let n = corners.len();
        let convex = (0..n).all(|k| {
            let [p, q, r] = [0, 1, 2].map(|i| corners[(k + i) % n]);
            (q - p).cross(r - q).dot(normal) > 1e-9 * (q - p).length() * (r - q).length()
        });
        if !convex {
            return None;
        }
        let height = |p: Vec3| (p - corners[0]).dot(normal).abs();
        // How far the outline strays from the polygon.
        let mut bent = most(round.map(|p| least(corners.iter().map(|&q| (p - q).length()))));
        for (row, from, to) in [(first, a, b), (last, d, c)] {
            bent = most([bent, most(row.iter().map(|&p| beside(vector(p), from, to)))]);
        }
        for (col, from, to) in [(0, a, d), (first.len() - 1, b, c)] {
            let side = net.iter().map(|row| beside(vector(row[col]), from, to));
            bent = most([bent, most(side)]);
        }
        let loose = 2.0 * bent + most(net.iter().flatten().map(|&p| height(vector(p))));
        Some(Self {
            normal,
            corners,
            loose,
        })
    }

    /// A bound of how far any point of an arc is from the patch. Both the
    /// height over a plane and the distance from a convex polygon are the
    /// most at control points.
    fn standoff(&self, arc: &Arc) -> f64 {
        let n = self.corners.len();
        let off = |p: Vec3| {
            let height = (p - self.corners[0]).dot(self.normal);
            let p = p - self.normal * height;
            let sides = (0..n).map(|k| (self.corners[k], self.corners[(k + 1) % n]));
            let within = sides
                .clone()
                .all(|(a, b)| (b - a).cross(p - a).dot(self.normal) >= 0.0);
            let out = if within {
                0.0
            } else {
                least(sides.map(|(a, b)| beside(p, a, b)))
            };
            height.abs() + out
        };
        self.loose + most(arc.points().map(off))
    }
}

/// How far a point is from the segment between two others.
fn beside(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let along = b - a;
    let run = along.dot(along);
    let f = if run > 0.0 {
        ((p - a).dot(along) / run).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - a - along * f).length()
}

/// A standoff not worth cutting an edge further for.
const CLOSE: f64 = 1e-7;
/// Halvings of one arc.
const DEEP: usize = 40;

/// The share of the product of two Bernstein polynomials' coefficients `i`
/// and `j` in coefficient `i + j` of their product.
fn blend(n: usize, i: usize, m: usize, j: usize) -> f64 {
    choose(n, i) * choose(m, j) / choose(n + m, i + j)
}

#[allow(clippy::cast_precision_loss)]
fn choose(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// The Bernstein coefficients of a Bézier curve, whose control points are
/// themselves polynomials of one degree, along a cubic run of its parameter.
fn walk(mut net: Vec<Vec<(Vec3, f64)>>, path: &[f64; 4]) -> Vec<(Vec3, f64)> {
    while net.len() > 1 {
        let n = net[0].len() - 1;
        net = net
            .windows(2)
            .map(|pair| {
                let mut out = vec![(Vec3::new(0.0, 0.0, 0.0), 0.0); n + 4];
                for (i, (p, q)) in pair[0].iter().zip(&pair[1]).enumerate() {
                    for (j, &x) in path.iter().enumerate() {
                        let share = blend(n, i, 3, j);
                        let to = &mut out[i + j];
                        to.0 += (p.0 * (1.0 - x) + q.0 * x) * share;
                        to.1 += (p.1 * (1.0 - x) + q.1 * x) * share;
                    }
                }
                out
            })
            .collect();
    }
    net.pop().unwrap_or_default()
}

/// The homogeneous net over part of its cell.
fn part(net: &Net, s: Vec2, t: Vec2) -> Vec<(Vec3, f64)> {
    let (rows, cols) = net.shape();
    let mut points = net.weighted().to_vec();
    for (along_u, [lo, hi]) in [(true, s), (false, t)] {
        let (lines, count) = if along_u { (cols, rows) } else { (rows, cols) };
        for l in 0..lines {
            let index = |k: usize| if along_u { k * cols + l } else { l * cols + k };
            let row: Vec<_> = (0..count).map(|k| points[index(k)]).collect();
            for k in 0..count {
                let mut line = row.clone();
                for step in 0..count - 1 {
                    let f = if step < k { hi } else { lo };
                    for i in 0..count - 1 - step {
                        let ((p, v), (q, w)) = (line[i], line[i + 1]);
                        line[i] = (p * (1.0 - f) + q * f, v * (1.0 - f) + w * f);
                    }
                }
                points[index(k)] = line[0];
            }
        }
    }
    points
}

/// How far the control points of the two sides across the way `k` are apart,
/// with the cells row by row, `across` in a row.
fn gap(cells: &[Cell], across: usize, k: usize) -> f64 {
    let rows = cells.len() / across;
    let side = |far: bool| {
        let count = if k == 0 { across } else { rows };
        (0..count).flat_map(move |n| {
            let cell = match (k, far) {
                (0, false) => n,
                (0, true) => (rows - 1) * across + n,
                (_, false) => n * across,
                (_, true) => n * across + across - 1,
            };
            let net = &cells[cell].net;
            let (r, c) = net.shape();
            (0..if k == 0 { c } else { r }).map(move |m| {
                let (p, w) = net.weighted()[match (k, far) {
                    (0, false) => m,
                    (0, true) => (r - 1) * c + m,
                    (_, false) => m * c,
                    (_, true) => m * c + c - 1,
                }];
                p * (1.0 / w)
            })
        })
    };
    most(side(false).zip(side(true)).map(|(p, q)| (p - q).length()))
}

impl Chart {
    /// `None` for a patch that closes on itself or runs together on a side:
    /// its chart cuts a loop apart.
    pub(super) fn new(
        s: &NurbsSurface,
        sides: &[remus_math::nurbs::NurbsCurve; 4],
    ) -> Option<Self> {
        let points = |k: usize| sides[k].control_points();
        let size = points(0)
            .iter()
            .chain(points(1))
            .chain(points(2))
            .chain(points(3))
            .map(|&p| (p - points(0)[0]).length());
        let size = most(size);
        for (k, side) in sides.iter().enumerate() {
            let first = side.control_points()[0];
            let spread = most(side.control_points().iter().map(|&p| (p - first).length()));
            let pairs = points(k).iter().zip(points(k ^ 1));
            let gap = most(pairs.map(|(&p, &q)| (p - q).length()));
            if spread <= 1e-6 * size || gap <= 1e-6 * size {
                return None;
            }
        }
        Self::over(s)
    }

    /// The chart of any patch, cut where it closes: good to find points on
    /// the patch, not to tell what a loop encloses.
    pub(super) fn over(s: &NurbsSurface) -> Option<Self> {
        let mut cells = Vec::new();
        for patch in surface_to_bezier_patches(s).ok()? {
            cells.push(Cell {
                lo: [patch.u_range.0, patch.v_range.0],
                hi: [patch.u_range.1, patch.v_range.1],
                net: Net::new(patch.surface.control_points(), patch.surface.weights())?,
            });
        }
        let row = cells.iter().take_while(|c| c.lo[0] <= cells[0].lo[0]);
        let across: Vec<f64> = row.map(|c| c.lo[1]).collect();
        let along: Vec<f64> = cells
            .iter()
            .step_by(across.len().max(1))
            .map(|c| c.lo[0])
            .collect();
        let starts = [along, across];
        #[allow(clippy::float_cmp)] // The same stored knots.
        let ordered = cells.len() == starts[0].len() * starts[1].len()
            && cells.iter().enumerate().all(|(n, c)| {
                let (rows, cols) = c.net.shape();
                c.lo == [
                    starts[0][n / starts[1].len()],
                    starts[1][n % starts[1].len()],
                ] && rows.max(cols) <= WIDEST
            });
        if !ordered {
            return None;
        }
        let gaps = [0, 1].map(|k| gap(&cells, starts[1].len(), k));
        Some(Self {
            cells,
            starts,
            lo: [s.domain_u().0, s.domain_v().0],
            hi: [s.domain_u().1, s.domain_v().1],
            feet: Vec::new(),
            corners: Vec::new(),
            flat: Flat::new(s),
            gaps,
            size: most(
                s.control_points()
                    .iter()
                    .flatten()
                    .map(|&p| vector(p).length()),
            ),
        })
    }

    /// The patch at a chart place.
    fn jet(&self, q: Vec2) -> Jet {
        let [i, j] = [0, 1].map(|k: usize| {
            let after = self.starts[k].partition_point(|&s| s <= q[k]);
            after.saturating_sub(1)
        });
        self.cells[i * self.starts[1].len() + j].jet(q)
    }

    /// The place of the surface's point nearest `p` by descent from `seed`,
    /// and its distance.
    fn foot(&self, p: Vec3, seed: Vec2) -> (Vec2, f64) {
        let mut q = seed;
        let mut jet = self.jet(q);
        let mut best = (jet.p - p).length();
        for _ in 0..40 {
            let off = jet.p - p;
            let [a, b] = jet.d;
            let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
            let det = aa * bb - ab * ab;
            if det <= 1e-24 * aa * bb || !det.is_normal() {
                break;
            }
            let (fa, fb) = (off.dot(a), off.dot(b));
            let step = [(bb * fa - ab * fb) / det, (aa * fb - ab * fa) / det];
            let mut scale = 1.0;
            let mut moved = false;
            for _ in 0..12 {
                let next =
                    [0, 1].map(|k: usize| (q[k] - scale * step[k]).clamp(self.lo[k], self.hi[k]));
                let there = self.jet(next);
                let d = (there.p - p).length();
                if d < best {
                    (q, jet, best, moved) = (next, there, d, true);
                    break;
                }
                scale *= 0.25;
            }
            if !moved {
                break;
            }
        }
        (q, best)
    }

    /// The same, also past a seam. There the descent stops at the side it came
    /// from, and it starts anew from that place on the opposite side.
    fn foot_over_seams(&self, p: Vec3, seed: Vec2, most: f64) -> (Vec2, f64) {
        let (mut q, mut off) = self.foot(p, seed);
        let little = 1e-3 * most;
        for k in 0..2 {
            #[allow(clippy::float_cmp)] // Clamped to it.
            let other = match q[k] {
                x if x == self.lo[k] => self.hi[k],
                x if x == self.hi[k] => self.lo[k],
                _ => continue,
            };
            if self.gaps[k] <= most && off > little {
                let mut across = q;
                across[k] = other;
                let found = self.foot(p, across);
                // A place along the seam stays on the side it is on.
                if found.1 < off - little {
                    (q, off) = found;
                }
            }
        }
        (q, off)
    }

    /// Follow a boundary edge along the patch from one end to the other. The
    /// farthest its points stand off the patch, or `None` when it cannot be
    /// followed.
    pub(super) fn follow(
        &mut self,
        points: impl Iterator<Item = (f64, Vec3)>,
        most: f64,
    ) -> Option<f64> {
        let mut feet: Vec<(f64, Vec2)> = Vec::new();
        let mut worst = 0.0_f64;
        for (t, p) in points {
            let found = feet
                .last()
                .map(|&(_, seed)| self.foot(p, seed))
                .filter(|&(_, off)| off <= most);
            let (q, off) = match found {
                Some(found) => found,
                None => self.search(p, most)?,
            };
            worst = worst.max(off);
            feet.push((t, q));
        }
        self.feet.push(feet);
        Some(worst)
    }

    /// A bound of how far any point of a curve, given as arcs, stands off the
    /// patch, or infinity where none below `most` is proven. Each arc is
    /// compared with the image of a cubic chart curve through four of its
    /// feet, at one pace, as polynomials: nothing between the feet is missed.
    /// No such curve crosses a seam of the patch or leaves a side that runs
    /// together to a point; there the arcs are cut until they are no longer
    /// than what they may stand off.
    pub(super) fn standoff(&self, arcs: Vec<Arc>, most: f64) -> f64 {
        let round = 256.0 * f64::EPSILON * self.size;
        if let Some(flat) = &self.flat {
            let off = shape::most(arcs.iter().map(|arc| flat.standoff(arc))) + round;
            if off <= most {
                return off;
            }
        }
        let mut stack: Vec<_> = arcs.into_iter().rev().map(|arc| (arc, 0)).collect();
        let mut last: Option<Vec2> = None;
        let (mut worst, mut count) = (0.0_f64, 0);
        while let Some((arc, depth)) = stack.pop() {
            count += 1;
            let mut feet = [[0.0; 2]; 4];
            let (mut near, mut first) = (0.0_f64, None);
            for (f, foot) in [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].into_iter().zip(&mut feet) {
                let p = arc.at(f);
                let found = last
                    .map(|seed| self.foot_over_seams(p, seed, most))
                    .filter(|&(_, off)| off <= most)
                    .or_else(|| self.search(p, most));
                let Some((q, off)) = found else {
                    return f64::INFINITY;
                };
                (*foot, last, near) = (q, Some(q), near.max(off));
                first.get_or_insert((p, off));
            }
            let short = first.map_or(f64::INFINITY, |(p, off)| {
                off + shape::most(arc.points().map(|q| (q - p).length()))
            });
            let off = self.apart(&arc, feet).min(short);
            if off <= CLOSE.min(most) || (off <= most && off <= 4.0 * near) {
                worst = worst.max(off);
                continue;
            }
            if near > most || depth >= DEEP || count > ARCS {
                return f64::INFINITY;
            }
            let [first, second] = arc.cut(0.5);
            stack.extend([(second, depth + 1), (first, depth + 1)]);
            last = Some(feet[0]);
        }
        worst + round
    }

    /// The most an arc and the image of the cubic chart curve through `feet`
    /// differ at one share of both.
    fn apart(&self, arc: &Arc, feet: [Vec2; 4]) -> f64 {
        let mid = [0, 1].map(|k: usize| feet[1][k].midpoint(feet[2][k]));
        let holds = |cell: &&Cell| (0..2).all(|k| (cell.lo[k]..=cell.hi[k]).contains(&mid[k]));
        let Some(cell) = self.cells.iter().find(holds) else {
            return f64::INFINITY;
        };
        // Kept inside the cell, where its net is the patch.
        let path = [0, 1].map(|k: usize| {
            let [a, b, c, d] = feet.map(|q| (q[k] - cell.lo[k]) / (cell.hi[k] - cell.lo[k]));
            let first = (18.0 * b - 9.0 * c - 5.0 * a + 2.0 * d) / 6.0;
            let second = (18.0 * c - 9.0 * b - 5.0 * d + 2.0 * a) / 6.0;
            [a, first, second, d].map(|x| x.clamp(0.0, 1.0))
        });
        let (rows, cols) = cell.net.shape();
        let mut column = Vec::with_capacity(rows);
        for i in 0..rows {
            let row = (0..cols)
                .map(|j| vec![cell.net.weighted()[i * cols + j]])
                .collect();
            column.push(walk(row, &path[1]));
        }
        let image = walk(column, &path[0]);
        let lightest = |net: &[(Vec3, f64)]| least(net.iter().map(|n| n.1));
        let (light, thin) = (lightest(&arc.net), lightest(&image));
        if light <= 0.0 || thin <= 0.0 {
            return f64::INFINITY;
        }
        let zero = (Vec3::new(0.0, 0.0, 0.0), 0.0);
        // Each gap, and what rounding may have taken from it.
        let mut gaps = vec![zero; arc.net.len() + image.len() - 1];
        #[allow(clippy::cast_precision_loss)]
        let grain = f64::EPSILON * (16 + 4 * gaps.len()) as f64;
        for (i, (p, w)) in arc.net.iter().enumerate() {
            for (j, (q, v)) in image.iter().enumerate() {
                let share = blend(arc.net.len() - 1, i, image.len() - 1, j);
                gaps[i + j].0 += (*p * *v - *q * *w) * share;
                gaps[i + j].1 += grain * share * (p.length() * v + q.length() * w);
            }
        }
        quotient(most(gaps.iter().map(|g| g.0.length() + g.1)), light * thin)
    }

    /// Place the stored vertices of the edge followed last.
    pub(super) fn meet(&mut self, ends: [Vec3; 2], most: f64) -> Option<()> {
        let feet = self.feet.last()?;
        let seeds = [feet.first()?.1, feet.last()?.1];
        for (p, seed) in ends.into_iter().zip(seeds) {
            let (q, off) = self.foot(p, seed);
            if off > most {
                return None;
            }
            // The edges that meet at a vertex must meet in the chart too.
            match self.corners.iter().find(|c| c.0 == p) {
                Some(&(_, known)) => {
                    let gap = (self.jet(known).p - self.jet(q).p).length();
                    let far =
                        (0..2).any(|k| (known[k] - q[k]).abs() > 1e-3 * (self.hi[k] - self.lo[k]));
                    if gap > most || far {
                        return None;
                    }
                }
                None => self.corners.push((p, q)),
            }
        }
        Some(())
    }

    /// The place of a stored vertex of the boundary.
    pub(super) fn corner(&self, p: Vec3) -> Vec2 {
        self.corners
            .iter()
            .find(|c| c.0 == p)
            .map_or([f64::NAN; 2], |c| c.1)
    }

    fn search(&self, p: Vec3, most: f64) -> Option<(Vec2, f64)> {
        const GRID: u32 = 6;
        #[cfg(test)]
        tests::SEARCHES.with(|n| n.set(n.get() + 1));
        let mut best: Option<(Vec2, f64)> = None;
        for cell in &self.cells {
            let mut near = (f64::INFINITY, cell.lo);
            for i in 0..=GRID {
                for j in 0..=GRID {
                    let f = [i, j].map(|k| f64::from(k) / f64::from(GRID));
                    let q = [0, 1].map(|k: usize| cell.lo[k] + (cell.hi[k] - cell.lo[k]) * f[k]);
                    let d = (self.jet(q).p - p).length();
                    if d < near.0 {
                        near = (d, q);
                    }
                }
            }
            let found = self.foot(p, near.1);
            if found.1 <= 1e-3 * most {
                return Some(found);
            }
            if best.is_none_or(|b| found.1 < b.1) {
                best = Some(found);
            }
        }
        best.filter(|b| b.1 <= most)
            .or_else(|| self.beside_sides(p, most))
    }

    /// The same for a point close by a side that runs together to a point.
    /// The descent cannot start there, so it starts from places ever nearer
    /// to the side.
    fn beside_sides(&self, p: Vec3, most: f64) -> Option<(Vec2, f64)> {
        const ACROSS: u32 = 6;
        const NEARER: i32 = 24;
        let mut near = (f64::INFINITY, self.lo);
        for cell in &self.cells {
            for k in 0..2 {
                for far in [false, true] {
                    let end = if far { cell.hi[k] } else { cell.lo[k] };
                    #[allow(clippy::float_cmp)] // The same stored knots.
                    if end != if far { self.hi[k] } else { self.lo[k] } {
                        continue;
                    }
                    for step in 1..=NEARER {
                        let share = 0.25_f64.powi(step);
                        for i in 0..=ACROSS {
                            let mut f = [f64::from(i) / f64::from(ACROSS); 2];
                            f[k] = if far { 1.0 - share } else { share };
                            let q = [0, 1]
                                .map(|k: usize| cell.lo[k] + (cell.hi[k] - cell.lo[k]) * f[k]);
                            let d = (self.jet(q).p - p).length();
                            if d < near.0 {
                                near = (d, q);
                            }
                        }
                    }
                }
            }
        }
        Some(self.foot(p, near.1)).filter(|found| found.1 <= most)
    }

    /// The place of the point at `t` of a boundary edge.
    pub(super) fn place(&self, curve: usize, t: f64, p: Vec3) -> Vec2 {
        let feet = &self.feet[curve];
        let k = feet.partition_point(|f| f.0 < t);
        let near = [k.saturating_sub(1), k.min(feet.len() - 1)]
            .into_iter()
            .min_by(|&a, &b| (feet[a].0 - t).abs().total_cmp(&(feet[b].0 - t).abs()))
            .unwrap_or(0);
        self.foot(p, feet[near].1).0
    }

    /// Half widths of a chart box about `q` that holds the places of every
    /// point within `reach` of the surface's point there, joined to it
    /// within that ball.
    pub(super) fn around(&self, q: Vec2, reach: f64) -> Vec2 {
        let jet = self.jet(q);
        // A first guess of the box from the derivative at its centre.
        let (a, b) = (jet.d[0], jet.d[1]);
        let area = a.cross(b).length();
        if area <= 1e-9 * a.length() * b.length() || area <= 0.0 {
            return [OPEN; 2];
        }
        let guess = [reach * b.length() / area, reach * a.length() / area];
        for grow in [2.0, 6.0] {
            let h = guess.map(|g| g * grow);
            if let Some(found) = self.within(q, h, jet.p, reach)
                && found[0] <= h[0]
                && found[1] <= h[1]
            {
                return found;
            }
        }
        [OPEN; 2]
    }

    /// The bound of [`Chart::around`] proven over the box `(q, h)`.
    fn within(&self, q: Vec2, h: Vec2, p: Vec3, reach: f64) -> Option<Vec2> {
        // The weighted derivative of every part of the box, per chart unit.
        let mut columns: Vec<(usize, Vec3)> = Vec::new();
        let mut heavy = 0.0_f64;
        let mut means = [Vec3::new(0.0, 0.0, 0.0); 2];
        let mut counts = [0.0_f64; 2];
        let round = 64.0 * f64::EPSILON * self.size;
        let mut slack = [0.0_f64; 2];
        for cell in &self.cells {
            let mut range = [[0.0; 2]; 2];
            let mut meets = true;
            for k in 0..2 {
                let width = cell.hi[k] - cell.lo[k];
                let (lo, hi) = (q[k] - h[k], q[k] + h[k]);
                meets &= lo <= cell.hi[k] && hi >= cell.lo[k];
                range[k] = [lo, hi].map(|x| ((x - cell.lo[k]) / width).clamp(0.0, 1.0));
            }
            if !meets {
                continue;
            }
            let points = part(&cell.net, range[0], range[1]);
            let (rows, cols) = cell.net.shape();
            let at = |i: usize, j: usize| {
                let (v, w) = points[i * cols + j];
                (v - p * w, w)
            };
            for i in 0..rows {
                for j in 0..cols {
                    let (v, w) = at(i, j);
                    heavy = most([heavy, w]);
                    for (c, k, l, count) in [(0, i + 1, j, rows - 1), (1, i, j + 1, cols - 1)] {
                        if k >= rows || l >= cols {
                            continue;
                        }
                        let width = (range[c][1] - range[c][0]) * (cell.hi[c] - cell.lo[c]);
                        if width <= 0.0 {
                            continue;
                        }
                        #[allow(clippy::cast_precision_loss)]
                        let pace = count as f64 / width;
                        let d = (at(k, l).0 - v) * pace;
                        slack[c] = most([slack[c], 2.0 * round * w.max(at(k, l).1) * pace]);
                        means[c] += d;
                        counts[c] += 1.0;
                        columns.push((c, d));
                    }
                }
            }
        }
        if counts[0] == 0.0 || counts[1] == 0.0 {
            return None;
        }
        let [a, b] = [means[0] * (1.0 / counts[0]), means[1] * (1.0 / counts[1])];
        let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
        let det = aa * bb - ab * ab;
        if det <= 1e-18 * aa * bb || !det.is_normal() {
            return None;
        }
        // The left inverse, in units of the box so both directions weigh
        // alike.
        let rows = [
            (a * bb - b * ab) * (1.0 / (det * h[0])),
            (b * aa - a * ab) * (1.0 / (det * h[1])),
        ];
        let mut stray = [[0.0_f64; 2]; 2];
        for (c, d) in columns {
            for r in 0..2 {
                let want = if r == c { h[c] / h[r] } else { 0.0 };
                let off = (rows[r].dot(d) * h[c] - want).abs() + rows[r].length() * slack[c] * h[c];
                stray[r][c] = most([stray[r][c], off]);
            }
        }
        let rho = most(stray.map(|row| row[0] + row[1]));
        if rho > 0.7 {
            return None;
        }
        let far = heavy * (reach + round) / (1.0 - rho);
        let wide = most(rows.map(|row| row.length() * far));
        Some(h.map(|h| most([wide * h])))
    }

    /// The chart box of part of a boundary edge: a centre and half widths.
    pub(super) fn patch(&self, curve: usize, t: f64, span: &Span, loose: f64) -> (Vec2, Vec2) {
        let q = self.place(curve, t, span.c);
        let off = (self.jet(q).p - span.c).length();
        (q, self.around(q, span.reach() + off + loose))
    }
}

#[cfg(test)]
mod tests;
