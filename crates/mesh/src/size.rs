//! The element size field.
//!
//! The field is the lower envelope of cones over sampled demands:
//! `h(x) = min(h_max, min_i(h_i + g * max(0, |x - x_i| - r_i)))`. It changes
//! by at most `g` per unit of distance everywhere, on the surface and inside
//! the solid, whatever the demands are. This is the gradient-limited size
//! function of Persson ("Mesh size functions for implicit geometries and
//! PDE-based gradient limiting", Engineering with Computers 22, 2006) in
//! closed form for Euclidean distance.

use remus_math::vec::Point3;

use crate::carrier::distance;

/// One demand: size `size` within `reach` of `at`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SizeDemand {
    /// Where the demand was measured.
    pub at: Point3,
    /// The edge length wanted there.
    pub size: f64,
    /// Radius of the ball in which the size is held before it may grow.
    pub reach: f64,
}

/// A graded size field over space.
#[derive(Debug, Clone)]
pub struct SizeField {
    max_size: f64,
    growth: f64,
    demands: Vec<SizeDemand>,
    nodes: Vec<Node>,
}

/// A box around a contiguous range of demands, in a balanced binary tree.
#[derive(Debug, Clone, Copy)]
struct Node {
    min: [f64; 3],
    max: [f64; 3],
    /// Smallest `size - growth * reach` in the range.
    floor: f64,
    first: u32,
    count: u32,
    /// Index of the right child; the left child follows its parent. Zero for
    /// a leaf.
    right: u32,
}

const LEAF: usize = 8;

impl SizeField {
    /// Build a field from demands. Demands at or above `max_size` are dropped.
    #[must_use]
    pub fn new(max_size: f64, growth: f64, demands: Vec<SizeDemand>) -> Self {
        let mut demands = demands;
        demands.retain(|d| d.size < max_size && d.size > 0.0);
        let mut field = Self {
            max_size,
            growth,
            demands,
            nodes: Vec::new(),
        };
        if !field.demands.is_empty() {
            field.build(0, field.demands.len());
        }
        field
    }

    /// The largest size.
    #[must_use]
    pub const fn max_size(&self) -> f64 {
        self.max_size
    }

    /// The demands the field is built from.
    #[must_use]
    pub fn demands(&self) -> &[SizeDemand] {
        &self.demands
    }

    fn build(&mut self, first: usize, count: usize) -> usize {
        let slice = &mut self.demands[first..first + count];
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        let mut floor = f64::INFINITY;
        for d in slice.iter() {
            for axis in 0..3 {
                min[axis] = min[axis].min(d.at.0[axis]);
                max[axis] = max[axis].max(d.at.0[axis]);
            }
            floor = floor.min(d.size - self.growth * d.reach);
        }
        let index = self.nodes.len();
        self.nodes.push(Node {
            min,
            max,
            floor,
            first: first as u32,
            count: count as u32,
            right: 0,
        });
        if count > LEAF {
            let axis = (0..3)
                .max_by(|&a, &b| (max[a] - min[a]).total_cmp(&(max[b] - min[b])))
                .unwrap_or(0);
            let half = count / 2;
            // Ties are broken by the other coordinates and the size, so equal
            // keys are interchangeable and the tree does not depend on order.
            slice.select_nth_unstable_by(half, |a, b| {
                a.at.0[axis]
                    .total_cmp(&b.at.0[axis])
                    .then(a.at.0[(axis + 1) % 3].total_cmp(&b.at.0[(axis + 1) % 3]))
                    .then(a.at.0[(axis + 2) % 3].total_cmp(&b.at.0[(axis + 2) % 3]))
                    .then(a.size.total_cmp(&b.size))
                    .then(a.reach.total_cmp(&b.reach))
            });
            self.build(first, half);
            let right = self.build(first + half, count - half);
            self.nodes[index].right = right as u32;
        }
        index
    }

    /// The size at `p`.
    #[must_use]
    pub fn at(&self, p: Point3) -> f64 {
        let mut best = self.max_size;
        if self.nodes.is_empty() {
            return best;
        }
        let mut stack = [0_u32; 64];
        let mut top = 1;
        while top > 0 {
            top -= 1;
            let node = &self.nodes[stack[top] as usize];
            if self.bound(node, p) >= best {
                continue;
            }
            if node.right == 0 {
                let range = node.first as usize..(node.first + node.count) as usize;
                for d in &self.demands[range] {
                    let away = (distance(d.at, p) - d.reach).max(0.0);
                    best = best.min(self.growth.mul_add(away, d.size));
                }
            } else {
                let left = stack[top] + 1;
                let right = node.right;
                let (bl, br) = (
                    self.bound(&self.nodes[left as usize], p),
                    self.bound(&self.nodes[right as usize], p),
                );
                // Nearer child on top of the stack.
                let (far, near) = if bl <= br {
                    (right, left)
                } else {
                    (left, right)
                };
                stack[top] = far;
                stack[top + 1] = near;
                top += 2;
            }
        }
        best
    }

    /// A value no demand in `node` can go below at `p`.
    fn bound(&self, node: &Node, p: Point3) -> f64 {
        let mut d2 = 0.0;
        for axis in 0..3 {
            let gap = (node.min[axis] - p.0[axis])
                .max(p.0[axis] - node.max[axis])
                .max(0.0);
            d2 += gap * gap;
        }
        self.growth.mul_add(d2.sqrt(), node.floor)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn brute(demands: &[SizeDemand], max: f64, growth: f64, p: Point3) -> f64 {
        demands.iter().fold(max, |h, d| {
            h.min(d.size + growth * (distance(d.at, p) - d.reach).max(0.0))
        })
    }

    #[test]
    fn matches_the_definition_and_never_grows_too_fast() {
        // A fixed quasi-random cloud; no two coordinates repeat.
        let mut demands = Vec::new();
        for i in 0..500_u32 {
            let f = f64::from(i);
            let frac = |x: f64| x - x.floor();
            demands.push(SizeDemand {
                at: Point3::new(
                    100.0 * frac(f * 0.754_877_666),
                    80.0 * frac(f * 0.569_840_291),
                    30.0 * frac(f * 0.324_717_957),
                ),
                size: 0.3 + 6.0 * frac(f * 0.618_033_989),
                reach: 2.0 * frac(f * 0.414_213_562),
            });
        }
        let field = SizeField::new(5.0, 0.3, demands.clone());
        let mut last: Option<(Point3, f64)> = None;
        for i in 0..2000_u32 {
            let f = f64::from(i) * 0.05;
            let p = Point3::new(f, 40.0 + 30.0 * (f * 0.3).sin(), 15.0 + 10.0 * f.cos());
            let h = field.at(p);
            assert!((h - brute(&demands, 5.0, 0.3, p)).abs() < 1e-12);
            if let Some((q, hq)) = last {
                assert!((h - hq).abs() <= 0.3 * distance(p, q) + 1e-12);
            }
            last = Some((p, h));
        }
    }

    #[test]
    fn an_empty_field_is_the_maximum_size() {
        let field = SizeField::new(4.0, 0.3, Vec::new());
        assert!((field.at(Point3::new(1.0, 2.0, 3.0)) - 4.0).abs() < 1e-15);
    }
}
