//! Bodies whose sphere faces carry many arcs: a ball against a stack of
//! boxes, and clusters of balls.
//!
//! A sphere face used to be measured on 128 chords per edge. Past about 32
//! arcs it was refused, so the body had no volume; below that a hole round
//! the pole, or one the boolean stored the other way round, was left out and
//! the volume was wrong. Such faces are read on their own boundary now.
//!
//! The oracle is independent of the kernel: boxes along the axes meet in
//! boxes, and a horizontal slice of the ball inside one is a disc clipped to
//! a rectangle.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_surface_area, solid_volume};
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

/// `SplitMix64`, so every scene reproduces from its seed.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        #[allow(clippy::cast_precision_loss)]
        let unit = ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64;
        unit
    }

    fn int(&mut self, low: i32, high: i32) -> f64 {
        f64::from(low) + (self.next() * f64::from(high - low + 1)).floor()
    }
}

type Box3 = ([f64; 3], [f64; 3]);

struct Ball {
    centre: [f64; 3],
    radius: f64,
}

impl Ball {
    fn volume(&self) -> f64 {
        4.0 / 3.0 * std::f64::consts::PI * self.radius.powi(3)
    }

    /// Volume of the ball inside the union of `boxes`, by inclusion and
    /// exclusion of their common boxes.
    fn inside(&self, boxes: &[Box3]) -> f64 {
        self.inside_with(boxes, None)
    }

    fn inside_with(&self, boxes: &[Box3], common: Option<Box3>) -> f64 {
        boxes
            .iter()
            .enumerate()
            .map(|(i, &(size, at))| {
                let (other, from) = common.unwrap_or((size, at));
                let low = [0, 1, 2].map(|k| at[k].max(from[k]));
                let size = [0, 1, 2].map(|k| (at[k] + size[k]).min(from[k] + other[k]) - low[k]);
                if size.iter().any(|d| *d <= 0.0) {
                    return 0.0;
                }
                let both = (size, low);
                self.inside_box(&both) - self.inside_with(&boxes[i + 1..], Some(both))
            })
            .sum()
    }

    fn inside_box(&self, (size, at): &Box3) -> f64 {
        let r = self.radius;
        // The rectangle about the disc's centre.
        let [x, y] = [0, 1].map(|k| {
            let low = at[k] - self.centre[k];
            [low, low + size[k]]
        });
        let low = (at[2] - self.centre[2]).max(-r);
        let high = (at[2] + size[2] - self.centre[2]).min(r);
        if low >= high {
            return 0.0;
        }
        // The slice changes form where the disc reaches a side or a corner.
        let mut breaks = vec![low, high];
        let mut reach: Vec<f64> = x.iter().chain(&y).map(|d| d.abs()).collect();
        reach.extend(x.iter().flat_map(|x| y.iter().map(|y| x.hypot(*y))));
        for d in reach {
            if d < r {
                let z = (r * r - d * d).sqrt();
                breaks.extend([-z, z].into_iter().filter(|z| *z > low && *z < high));
            }
        }
        breaks.compact_sort_by(f64::total_cmp);
        breaks
            .windows(2)
            .map(|w| {
                // Double-exponential: the ends may hold square roots.
                let half = 0.5 * (w[1] - w[0]);
                let step = 1.0 / 32.0;
                (-128..=128)
                    .map(|k| {
                        let t = f64::from(k) * step;
                        let s = std::f64::consts::FRAC_PI_2 * t.sinh();
                        let rate = std::f64::consts::FRAC_PI_2 * t.cosh() / s.cosh().powi(2);
                        // The distance from the nearer end, without rounding.
                        let gap = half * (-s.abs()).exp() / s.cosh();
                        let z = if t < 0.0 { w[0] + gap } else { w[1] - gap };
                        let rho = ((r - z) * (r + z)).max(0.0).sqrt();
                        clipped_disc(rho, x, y) * rate * step * half
                    })
                    .sum::<f64>()
            })
            .sum()
    }
}

/// Area of a disc of radius `r` about the origin inside `x` by `y`.
fn clipped_disc(r: f64, x: [f64; 2], y: [f64; 2]) -> f64 {
    if r <= 0.0 {
        return 0.0;
    }
    // ∫ of the half chord from the axis to `t`, for `|t| ≤ r`.
    let chord = |t: f64| 0.5 * (t * ((r - t) * (r + t)).max(0.0).sqrt() + r * r * (t / r).asin());
    let (from, to) = (x[0].clamp(-r, r), x[1].clamp(-r, r));
    let mut cuts = vec![from, to];
    for d in y {
        if d.abs() < r {
            let t = ((r - d) * (r + d)).sqrt();
            cuts.extend([-t, t].into_iter().filter(|t| *t > from && *t < to));
        }
    }
    cuts.compact_sort_by(f64::total_cmp);
    cuts.windows(2)
        .map(|w| {
            let middle = 0.5 * (w[0] + w[1]);
            let half = ((r - middle) * (r + middle)).max(0.0).sqrt();
            if y[0].max(-half) >= y[1].min(half) {
                return 0.0;
            }
            let arc = chord(w[1]) - chord(w[0]);
            let top = if y[1] < half {
                y[1] * (w[1] - w[0])
            } else {
                arc
            };
            let bottom = if y[0] > -half {
                y[0] * (w[1] - w[0])
            } else {
                -arc
            };
            top - bottom
        })
        .sum()
}

fn placed(topo: &mut Topology, solid: SolidId, at: [f64; 3]) -> SolidId {
    transform_solid(topo, solid, &Mat4::translation(at[0], at[1], at[2])).unwrap();
    solid
}

fn block(topo: &mut Topology, (size, at): &Box3) -> SolidId {
    let solid = make_box(topo, size[0], size[1], size[2]).unwrap();
    placed(topo, solid, *at)
}

/// The union of `boxes`, fused in order.
fn stacked(topo: &mut Topology, boxes: &[Box3]) -> Option<SolidId> {
    let mut stack = block(topo, &boxes[0]);
    for next in &boxes[1..] {
        let next = block(topo, next);
        stack = boolean(topo, BooleanOp::Fuse, stack, next).ok()?;
    }
    Some(stack)
}

/// Four to ten boxes, each reaching past the foot of the next, and a ball
/// somewhere among them.
fn scene(seed: u64) -> (Vec<Box3>, Ball) {
    let mut rng = Rng(seed * 7919 + 13);
    let count = 4 + u32::try_from(seed % 7).unwrap();
    let boxes = (0..count)
        .map(|k| {
            let size = [rng.int(2, 5), rng.int(2, 5), rng.int(1, 3)];
            (size, [rng.int(0, 3), rng.int(0, 3), f64::from(k) * 1.5])
        })
        .collect();
    let radius = 1.5 + 2.5 * rng.next();
    let centre = [
        1.0 + 4.0 * rng.next(),
        1.0 + 4.0 * rng.next(),
        1.0 + f64::from(count) * 1.5 * rng.next(),
    ];
    (boxes, Ball { centre, radius })
}

/// Volume and surface area, the volume the same by both routes that read it.
fn measured(topo: &Topology, solid: SolidId) -> (f64, f64) {
    let volume = mass_properties(topo, solid).expect("mass properties").mass;
    let again = solid_volume(topo, solid, 0.01).expect("volume");
    // `solid_volume` meshes a lens of two whole caps.
    let lens = solid_faces(topo, solid).unwrap().len() == 2;
    let allowed = if lens { 1e-3 } else { 1e-9 };
    assert!(
        (again - volume).abs() < allowed * volume,
        "{again} {volume}"
    );
    let area = solid_surface_area(topo, solid, 0.01).expect("surface area");
    (volume, area)
}

const OPERATIONS: [BooleanOp; 3] = [BooleanOp::Fuse, BooleanOp::Intersect, BooleanOp::Cut];

/// Fuse, intersect and cut the ball of `seed` with its stack. Every result
/// the boolean accepts must measure right; the count of them is returned.
fn against_a_stack(seed: u64) -> usize {
    let (boxes, ball) = scene(seed);
    let mut topo = Topology::new();
    let Some(stack) = stacked(&mut topo, &boxes) else {
        return 0;
    };
    let all = mass_properties(&topo, stack).unwrap().mass;
    let common = ball.inside(&boxes);
    let solid = make_sphere(&mut topo, ball.radius, 32 >> (1 - seed % 2)).unwrap();
    let solid = placed(&mut topo, solid, ball.centre);
    let expected = [ball.volume() + all - common, common, ball.volume() - common];
    let mut accepted = 0;
    for (operation, expected) in OPERATIONS.into_iter().zip(expected) {
        let Ok(result) = boolean(&mut topo, operation, solid, stack) else {
            continue;
        };
        let (volume, _) = measured(&topo, result);
        assert!(
            (volume - expected).abs() < 1e-10 * (ball.volume() + all),
            "seed {seed} {operation:?}: {volume} against {expected}"
        );
        accepted += 1;
    }
    accepted
}

#[test]
fn a_ball_and_a_stack_of_boxes_one_way_round() {
    // The boolean stores a hole of these balls run the wrong way.
    for seed in [13, 25, 43] {
        assert!(against_a_stack(seed) > 0, "seed {seed}");
    }
}

#[test]
fn balls_among_stacks_of_boxes() {
    let accepted: usize = (0..25).map(against_a_stack).sum();
    assert!(accepted >= 9, "{accepted}");
}

#[test]
fn balls_among_more_stacks_of_boxes() {
    let accepted: usize = (25..50).map(against_a_stack).sum();
    assert!(accepted >= 8, "{accepted}");
}

#[test]
fn clusters_of_balls_add_up() {
    let mut checked = 0;
    for seed in 0..12u64 {
        let mut rng = Rng(seed * 104_729 + 7);
        let mut topo = Topology::new();
        let mut body = make_sphere(&mut topo, 2.0, 16).unwrap();
        for step in 0..5 {
            let radius = 0.8 + 0.8 * rng.next();
            let ball = make_sphere(&mut topo, radius, 16).unwrap();
            let (z, turn) = (2.0 * rng.next() - 1.0, std::f64::consts::TAU * rng.next());
            let s = 2.0 * ((1.0 - z) * (1.0 + z)).sqrt();
            let ball = placed(&mut topo, ball, [s * turn.cos(), s * turn.sin(), 2.0 * z]);
            let results = OPERATIONS.map(|operation| boolean(&mut topo, operation, body, ball));
            if let [Ok(both), Ok(common), Ok(less)] = results {
                let [
                    (a, area_a),
                    (b, area_b),
                    (both, area),
                    (common, area_common),
                    (less, _),
                ] = [body, ball, both, common, less].map(|solid| measured(&topo, solid));
                assert!(
                    (both + common - a - b).abs() < 1e-10 * both,
                    "{seed}.{step}"
                );
                assert!((less + common - a).abs() < 1e-10 * a, "{seed}.{step}");
                let areas = area + area_common - area_a - area_b;
                assert!(areas.abs() < 1e-10 * area, "{seed}.{step}");
                checked += 1;
            }
            let operation = [BooleanOp::Cut, BooleanOp::Fuse][step % 2];
            match boolean(&mut topo, operation, body, ball) {
                Ok(next) => body = next,
                Err(_) => break,
            }
        }
    }
    assert!(checked >= 10, "{checked}");
}
