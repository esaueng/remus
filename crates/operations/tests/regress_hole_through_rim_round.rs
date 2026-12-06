//! Cutting a hole through the round on a post's top rim, exact only.
//!
//! A cylindrical post whose top rim is rounded has a cap disc, a wall and,
//! between them, a band of torus running the full turn between two rim
//! circles. A vertical hole whose disc straddles the cap's outline cuts the
//! cap, the round and (when it reaches past the post) the wall. The app hit
//! this after resizing a rounded ⌀36 post to ⌀35: an exact-only ⌀6 hole on
//! the cap's edge refused with `exact_only_unattainable`. The resize was not
//! at fault; the same refusal followed from a freshly built post.
//!
//! Two defects, each enough to refuse:
//!
//! - The hole's wall meets the round in two open arcs that end on the
//!   round's rims. The marcher only landed such exits on a whole tube, so on
//!   the partial band each arc stopped a step short of its rim, about 0.1
//!   off, and the round's chart had two dangling ends.
//! - The hole's circle on the cap plane is split where it crosses either
//!   face's boundary, the hole's own seam line included. Arcs were kept by
//!   testing their midpoint against the cap's bounding box, so when the seam
//!   landed in the box's corner outside the disc a sliver arc beyond the cap
//!   survived as a stray section edge. A cap that is one whole circle is
//!   now read in closed form instead (`phase_ff/disc_cap.rs`).
//!
//! The oracle is independent of the kernel: the removed volume is the
//! integral of the post's height over the hole's disc, in closed form for the
//! post and by quadrature for the hole.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;

/// Relative volume agreement with the oracle. The exact face integrals
/// agree far closer; this only has to tell a right body from a wrong one.
const VOLUME_REL: f64 = 1e-6;

/// A post of `radius` and `height` on z = 0 with its top rim rounded
/// `round`; `round == 0` leaves it sharp.
#[derive(Clone, Copy, Debug)]
struct Post {
    radius: f64,
    height: f64,
    round: f64,
}

impl Post {
    fn build(self, topo: &mut Topology) -> SolidId {
        let post = make_cylinder(topo, self.radius, self.height).unwrap();
        if self.round == 0.0 {
            return post;
        }
        let rim: Vec<EdgeId> = solid_edges(topo, post)
            .unwrap()
            .into_iter()
            .filter(|&e| {
                let edge = topo.edge(e).unwrap();
                let z = topo.vertex(edge.start()).unwrap().point().z();
                matches!(edge.curve(), EdgeCurve::Circle(_)) && (z - self.height).abs() < 1e-9
            })
            .collect();
        assert_eq!(rim.len(), 1, "{self:?}: one top rim circle");
        fillet_cascade(topo, post, &rim, self.round).unwrap().solid
    }

    /// The post's top at distance `rho` from its axis; zero off the post.
    fn top(self, rho: f64) -> f64 {
        let flat = self.radius - self.round;
        if rho <= flat {
            self.height
        } else if rho <= self.radius {
            let off = rho - flat;
            self.height - self.round + (self.round * self.round - off * off).max(0.0).sqrt()
        } else {
            0.0
        }
    }

    /// Closed form: the cylinder less the ring the round removed, a
    /// corner of side `round` less its quarter disc, swept about the axis
    /// (Pappus).
    fn volume(self) -> f64 {
        let f = self.round;
        let area = f * f * (1.0 - PI / 4.0);
        let centroid = self.radius - f + 2.0 * f / (3.0 * (4.0 - PI));
        PI * self.radius * self.radius * self.height - 2.0 * PI * centroid * area
    }
}

/// A vertical hole of `radius` through the whole post, centred `offset`
/// from the post's axis along -x, with its seam turned `seam` about its own
/// axis (0 puts it on +x).
#[derive(Clone, Copy, Debug)]
struct Hole {
    offset: f64,
    radius: f64,
    seam: f64,
}

impl Hole {
    fn build(self, topo: &mut Topology, post: Post) -> SolidId {
        let tool = make_cylinder(topo, self.radius, post.height + 2.66).unwrap();
        transform_solid(topo, tool, &Mat4::rotation_z(self.seam)).unwrap();
        transform_solid(topo, tool, &Mat4::translation(-self.offset, 0.0, -1.33)).unwrap();
        tool
    }

    /// The post's volume under the hole's disc: the integral over the
    /// post's radius of its top times the length of that circle inside the
    /// disc. Each piece between breaks in the integrand is mapped through
    /// `(1 - cos θ) / 2`, which smooths the square-root ends the round and
    /// the circle-in-disc angle both have, so Simpson converges fast.
    fn removed(self, post: Post) -> f64 {
        let (d, a) = (self.offset, self.radius);
        assert!(d >= a, "the oracle assumes the hole misses the post's axis");
        let angle_inside = |rho: f64| {
            let c = ((rho * rho + d * d - a * a) / (2.0 * rho * d)).clamp(-1.0, 1.0);
            2.0 * c.acos()
        };
        let integrand = |rho: f64| post.top(rho) * rho * angle_inside(rho);
        let (lo, hi) = (d - a, (d + a).min(post.radius));
        // Where the round starts, if the hole's span of radii reaches it.
        let flat = post.radius - post.round;
        let breaks = if flat > lo && flat < hi {
            vec![lo, flat, hi]
        } else {
            vec![lo, hi]
        };
        breaks
            .windows(2)
            .map(|w| {
                let (p, q) = (w[0], w[1]);
                simpson(PI, 20_000, |t| {
                    let rho = p + (q - p) * (1.0 - t.cos()) / 2.0;
                    integrand(rho) * (q - p) / 2.0 * t.sin()
                })
            })
            .sum()
    }
}

/// Composite Simpson over `[0, span]` with `n` (even) panels.
fn simpson(span: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = span / n as f64;
    let inner: f64 = (1..n)
        .map(|i| f(i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(0.0) + f(span) + inner) * h / 3.0
}

/// Cut `hole` from `post` exact only; check the result is exact, valid and
/// holds the oracle's volume.
fn cut_exactly(label: &str, post: Post, hole: Hole) {
    let mut topo = Topology::new();
    let body = post.build(&mut topo);
    let body_volume = solid_volume(&topo, body, 1e-3).unwrap();
    assert!(
        (body_volume - post.volume()).abs() <= VOLUME_REL * post.volume(),
        "{label}: post measures {body_volume}, closed form {}",
        post.volume()
    );
    let tool = hole.build(&mut topo, post);
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let result = boolean_with_context(&mut topo, BooleanOp::Cut, body, tool, &context)
        .unwrap_or_else(|e| panic!("{label}: exact-only cut refused: {e}"));
    assert!(matches!(result.quality, BooleanQuality::Exact), "{label}");
    let validation = validate_solid(&topo, result.solid).unwrap();
    assert!(validation.is_valid(), "{label}: {:?}", validation.issues);
    let expected = post.volume() - hole.removed(post);
    let measured = solid_volume(&topo, result.solid, 1e-3).unwrap();
    assert!(
        (measured - expected).abs() <= VOLUME_REL * expected,
        "{label}: cut measures {measured}, oracle {expected}"
    );
}

const SMALL_ROUNDED: Post = Post {
    radius: 10.0,
    height: 20.0,
    round: 2.0,
};

/// The smallest repro: a ⌀6 hole centred on the cap's outline, so its wall
/// cuts the round from rim to rim and its disc runs past the post.
#[test]
fn hole_on_the_cap_outline_cuts_the_round_exactly() {
    let hole = Hole {
        offset: 8.0,
        radius: 3.0,
        seam: 0.0,
    };
    cut_exactly("seam inside the post", SMALL_ROUNDED, hole);
}

/// The hole's seam at (-8, 3), past the cap's disc but inside its bounding
/// box: the circle's sliver beyond the seam must not be kept on the cap.
#[test]
fn hole_seam_in_the_cap_box_corner_keeps_no_sliver() {
    let hole = Hole {
        offset: 8.0,
        radius: 3.0,
        seam: FRAC_PI_2,
    };
    cut_exactly("seam in the box corner", SMALL_ROUNDED, hole);
}

/// The app's part after the resize: a ⌀35 post 66.5 tall with an R5 rim
/// round, and a ⌀6 hole on the cap's outline with its seam turned to +y,
/// where it lies outside the cap but inside the cap's bounding box.
#[test]
fn resized_post_hole_on_the_cap_outline_cuts_exactly() {
    let post = Post {
        radius: 17.5,
        height: 66.5,
        round: 5.0,
    };
    let hole = Hole {
        offset: 12.5,
        radius: 3.0,
        seam: FRAC_PI_2,
    };
    cut_exactly("resized app post", post, hole);
}

/// General position: the hole lies wholly on the flat cap.
#[test]
fn hole_inside_the_cap_still_cuts_exactly() {
    let hole = Hole {
        offset: 4.0,
        radius: 3.0,
        seam: 0.0,
    };
    cut_exactly("hole on the cap", SMALL_ROUNDED, hole);
}

/// General position: the same hole through a sharp post, no round.
#[test]
fn hole_across_a_sharp_rim_still_cuts_exactly() {
    let post = Post {
        round: 0.0,
        ..SMALL_ROUNDED
    };
    for seam in [0.0, FRAC_PI_2] {
        let hole = Hole {
            offset: 8.0,
            radius: 3.0,
            seam,
        };
        cut_exactly(&format!("sharp post, seam {seam}"), post, hole);
    }
}

/// Every seam angle of the hole on the rounded post's outline: the seam
/// line crosses the cap, the round, or neither.
#[test]
fn hole_on_the_cap_outline_cuts_at_every_seam_angle() {
    for k in 0..12 {
        let hole = Hole {
            offset: 8.0,
            radius: 3.0,
            seam: f64::from(k) * PI / 6.0,
        };
        cut_exactly(&format!("seam {k}/12 turn"), SMALL_ROUNDED, hole);
    }
}

/// A straight outline through production dispatch: a slab whose top is
/// the diagonal rectangle `|x + y| ≤ 1` by `|x − y| ≤ 4` (1 thick), cut by
/// a unit cylinder on its middle. The cylinder's circle on the top crosses
/// the rectangle at 0°, 90°, 180° and 270°, evenly spaced hits the
/// closed-circle collector would set aside as an inscribed polygon; a
/// straight outline is trimmed at its exact line crossings instead, at
/// every seam angle of the cylinder off those crossings, and never reaches
/// the split-circle writer's disc-cap test. The removed volume is the
/// disc's part inside the strip, `1 + π/2`.
#[test]
fn diagonal_slab_hole_cuts_exactly_whatever_the_seam() {
    use remus_operations::primitives::make_box;
    let half = std::f64::consts::FRAC_1_SQRT_2;
    // A seam at 90° lies on a crossing and refuses (before this branch
    // too); the other crossings and every angle between them cut.
    for degrees in [0.0_f64, 45.0, 135.0, 180.0, 225.0, 270.0, 315.0] {
        let mut topo = Topology::new();
        let slab = make_box(&mut topo, 2.0 * half, 4.0, 1.0).unwrap();
        transform_solid(&mut topo, slab, &Mat4::translation(-half, -2.0, -1.0)).unwrap();
        transform_solid(&mut topo, slab, &Mat4::rotation_z(FRAC_PI_2 / 2.0)).unwrap();
        let tool = make_cylinder(&mut topo, 1.0, 3.0).unwrap();
        transform_solid(&mut topo, tool, &Mat4::rotation_z(degrees.to_radians())).unwrap();
        transform_solid(&mut topo, tool, &Mat4::translation(0.0, 0.0, -2.0)).unwrap();
        let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        let result = boolean_with_context(&mut topo, BooleanOp::Cut, slab, tool, &context)
            .unwrap_or_else(|e| panic!("seam {degrees}°: exact-only cut refused: {e}"));
        assert!(
            matches!(result.quality, BooleanQuality::Exact),
            "seam {degrees}°"
        );
        let validation = validate_solid(&topo, result.solid).unwrap();
        assert!(
            validation.is_valid(),
            "seam {degrees}°: {:?}",
            validation.issues
        );
        let expected = 8.0 * half - (1.0 + FRAC_PI_2);
        let measured = solid_volume(&topo, result.solid, 1e-3).unwrap();
        assert!(
            (measured - expected).abs() <= VOLUME_REL * expected,
            "seam {degrees}°: cut measures {measured}, oracle {expected}"
        );
    }
}
