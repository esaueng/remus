//! A keyhole: a round hole across a tube or a rod, and a slot from the end
//! down into it. Every one was refused as `ExactOnlyUnattainable`, whichever
//! was cut first, for one of these reasons:
//!
//! - Each side of the slot meets the wall along a straight line, and the
//!   section ran the wall's full height although the slot's side ends inside
//!   the hole. Split where it leaves the hole, its lower part lay partly on
//!   the wall under the hole, where the slot does not reach, partly in the
//!   hole. Neither face alone proves all of it away, so it stayed as an edge
//!   with nothing to join. A stretch is now dropped when each part of it is
//!   proven off one of the two faces, whichever that is.
//! - On the hole's own wall a side of the slot runs along a ruling between the
//!   rims in the tube's two walls. It was ended on the rims' chords, short of
//!   the rims.
//! - The rim of a hole cut second ended up to a micro-radian past the slot's
//!   side, beside the vertex it was said to end on.
//! - The slot's floor may pass through a vertex of the hole's rim. No single
//!   edge of the rim tells its two sides apart there, so a section that left
//!   that vertex into the hole was not proven off the wall.
//! - With the slot cut first, the plane of its floor holds two rulings of the
//!   hole's wall that lie beside the floor. The floor dropped them, the wall
//!   kept them as edges no other face has.
//!
//! Each result is read against an integral over the height of the exact cross
//! section, by strict validation, a closed edge-manifold display mesh and
//! ray-cast material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

/// Outer radius and height of the body.
const R: f64 = 10.0;
const H: f64 = 40.0;
/// The hole's radius and the height of its axis.
const HOLE: f64 = 3.0;
const LEVEL: f64 = 20.0;

/// One keyhole at unit scale.
#[derive(Clone, Copy, Debug)]
struct Keyhole {
    /// The tube's inner radius; `None` for a rod.
    bore: Option<f64>,
    /// The slot's sides across the hole's axis, and its floor's height.
    sides: [f64; 2],
    floor: f64,
    /// The angle of the hole and the slot about the body's axis.
    turn: f64,
}

/// Where a keyhole is cut: its scale and the body's foot.
#[derive(Clone, Copy, Debug)]
struct Place {
    scale: f64,
    foot: [f64; 3],
}

impl Keyhole {
    /// How far the hole and the slot reach across the hole's axis at height
    /// `z`; `None` clear of both. They overlap wherever both reach it.
    fn reach(&self, z: f64) -> Option<[f64; 2]> {
        let d = z - LEVEL;
        let round = (d.abs() < HOLE).then(|| (HOLE * HOLE - d * d).sqrt());
        let slot = (z > self.floor).then_some(self.sides);
        match (round, slot) {
            (Some(c), Some([a, b])) => Some([a.min(-c), b.max(c)]),
            (Some(c), None) => Some([-c, c]),
            (None, slot) => slot,
        }
    }

    /// The volume left, by Simpson's rule over the height between the levels
    /// where the cross section's form changes, each part stretched so that
    /// the hole's top and bottom are smooth.
    fn volume(&self) -> f64 {
        // The area of the disc of radius `r` with 0 < x and a < y < b.
        let half_disc = |r: f64, [a, b]: [f64; 2]| {
            let f = |y: f64| 0.5 * (y * (r * r - y * y).sqrt() + r * r * (y / r).asin());
            f(b) - f(a)
        };
        let ring =
            |cut: [f64; 2]| half_disc(R, cut) - self.bore.map_or(0.0, |bore| half_disc(bore, cut));
        let mut levels = vec![0.0, LEVEL - HOLE, self.floor, LEVEL + HOLE, H];
        for side in self.sides {
            if side.abs() < HOLE {
                let d = (HOLE * HOLE - side * side).sqrt();
                levels.extend([LEVEL - d, LEVEL + d]);
            }
        }
        levels.compact_sort_by(f64::total_cmp);
        let whole = PI * (R * R - self.bore.map_or(0.0, |bore| bore * bore)) * H;
        let steps = 400;
        let removed: f64 = levels
            .windows(2)
            .map(|part| {
                let (middle, half) = (f64::midpoint(part[0], part[1]), 0.5 * (part[1] - part[0]));
                let at = |k: i32| {
                    let angle = FRAC_PI_2 * (f64::from(2 * k) / f64::from(steps) - 1.0);
                    let z = half.mul_add(angle.sin(), middle);
                    self.reach(z).map_or(0.0, ring) * half * angle.cos()
                };
                let sum: f64 = (1..steps)
                    .map(|k| at(k) * if k % 2 == 1 { 4.0 } else { 2.0 })
                    .sum();
                (at(0) + at(steps) + sum) * PI / (3.0 * f64::from(steps))
            })
            .sum();
        whole - removed
    }

    fn cut(&self, topo: &mut Topology, place: Place, hole_first: bool) -> SolidId {
        let Place { scale: s, foot } = place;
        let context = OperationContext::default().with_fallback(FallbackPolicy::ExactOnly);
        let cut = |topo: &mut Topology, from, tool| {
            boolean_with_context(topo, BooleanOp::Cut, from, tool, &context)
                .unwrap_or_else(|e| panic!("{self:?} {place:?} hole first {hole_first}: {e}"))
                .solid
        };
        let put = Mat4::translation(foot[0], foot[1], foot[2]);
        let mut body = make_cylinder(topo, R * s, H * s).unwrap();
        transform_solid(topo, body, &put).unwrap();
        if let Some(bore) = self.bore {
            let bore = make_cylinder(topo, bore * s, H * s).unwrap();
            transform_solid(topo, bore, &put).unwrap();
            body = cut(topo, body, bore);
        }
        let put = put * Mat4::rotation_z(self.turn);
        let hole = make_cylinder(topo, HOLE * s, 20.0 * s).unwrap();
        let lie = Mat4::translation(0.0, 0.0, LEVEL * s) * Mat4::rotation_y(FRAC_PI_2);
        transform_solid(topo, hole, &(put * lie)).unwrap();
        let [a, b] = self.sides;
        let slot = make_box(topo, 20.0 * s, (b - a) * s, 25.0 * s).unwrap();
        let lie = Mat4::translation(0.0, a * s, self.floor * s);
        transform_solid(topo, slot, &(put * lie)).unwrap();
        let tools = if hole_first {
            [hole, slot]
        } else {
            [slot, hole]
        };
        tools
            .into_iter()
            .fold(body, |body, tool| cut(topo, body, tool))
    }

    /// Material at a point of the body's own frame at unit scale, and how far
    /// it lies from any boundary at least.
    fn material(&self, [x, y, z]: [f64; 3]) -> (bool, f64) {
        let r = x.hypot(y);
        let (sin, cos) = self.turn.sin_cos();
        let (along, across) = (x * cos + y * sin, y * cos - x * sin);
        let [a, b] = self.sides;
        // Signed gaps, negative inside.
        let body = (r - R).max(-z).max(z - H);
        let bore = self.bore.map_or(f64::INFINITY, |bore| r - bore);
        let hole = (across.hypot(z - LEVEL) - HOLE).max(-along);
        let slot = (a - across).max(across - b).max(self.floor - z).max(-along);
        let gaps = [body, bore, hole, slot];
        let inside = body < 0.0 && bore > 0.0 && hole > 0.0 && slot > 0.0;
        (
            inside,
            gaps.into_iter().map(f64::abs).fold(f64::INFINITY, f64::min),
        )
    }

    fn check(&self, place: Place, hole_first: bool) {
        let what = format!("{self:?} {place:?} hole first {hole_first}");
        let mut topo = Topology::new();
        let body = self.cut(&mut topo, place, hole_first);
        let Place { scale: s, foot } = place;
        let report = validate_solid(&topo, body).unwrap();
        assert!(report.is_valid(), "{what}: {:?}", report.issues);
        let (got, want) = (
            solid_volume(&topo, body, 0.01 * s).unwrap(),
            self.volume() * s * s * s,
        );
        assert!(
            (got - want).abs() < 1e-7 * want,
            "{what}: volume {got} for {want}"
        );
        let (mesh, _) =
            tessellate_solid_grouped_with_tolerance(&topo, body, 0.02 * s, 0.3).unwrap();
        let census = edge_census(&mesh);
        assert_eq!(
            (census.boundary_edges, census.non_manifold_edges),
            (0, 0),
            "{what}: open or non-manifold mesh"
        );
        let mut asked = [0, 0];
        for (i, j, k) in
            (0..9).flat_map(|i| (0..9).flat_map(move |j| (0..11).map(move |k| (i, j, k))))
        {
            let p = [
                f64::from(i).mul_add(2.41, -9.6),
                f64::from(j).mul_add(2.37, -9.4),
                f64::from(k).mul_add(3.83, 0.7),
            ];
            let (inside, clear) = self.material(p);
            if clear < 0.05 {
                continue;
            }
            asked[usize::from(inside)] += 1;
            let q = Point3::new(
                p[0].mul_add(s, foot[0]),
                p[1].mul_add(s, foot[1]),
                p[2].mul_add(s, foot[2]),
            );
            let got = classify_point(&topo, body, q, &ClassifyOptions::default()).unwrap();
            let want = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(got, want, "{what}: at {p:?}");
        }
        assert!(asked[0] > 100 && asked[1] > 30, "{what}: {asked:?}");
    }
}

const HERE: Place = Place {
    scale: 1.0,
    foot: [0.0; 3],
};

fn keyhole(bore: Option<f64>, turn: f64) -> Keyhole {
    Keyhole {
        bore,
        sides: [-2.5, 2.5],
        floor: LEVEL,
        turn,
    }
}

#[test]
fn a_slot_into_a_hole_across_a_tube() {
    for turn in [0.0, 0.05, 0.31, 1.0, 2.2, PI, 4.0] {
        keyhole(Some(8.0), turn).check(HERE, true);
    }
}

#[test]
fn a_slot_into_a_hole_across_a_rod() {
    for turn in [0.0, 0.05, 0.31, 1.0, 2.2, PI, 4.0] {
        keyhole(None, turn).check(HERE, true);
    }
}

#[test]
fn the_slot_may_end_anywhere_in_the_hole() {
    for floor in [18.4, 19.0, 20.7, 21.5] {
        for sides in [[-2.0, 2.0], [-1.0, 2.0], [-2.8, 0.4]] {
            let key = Keyhole {
                sides,
                floor,
                ..keyhole(Some(8.0), 1.0)
            };
            key.check(HERE, true);
        }
    }
}

/// A side of the slot beside the hole or past its edge: the floor then meets
/// the hole's rim, at a knot of it.
#[test]
fn the_slot_may_be_wider_than_the_hole() {
    for sides in [[-2.5, 3.5], [-3.5, 3.5], [-1.0, 5.0], [-6.0, 1.0]] {
        for bore in [Some(8.0), None] {
            for turn in [1.0, 2.2] {
                let key = Keyhole {
                    sides,
                    ..keyhole(bore, turn)
                };
                key.check(HERE, true);
            }
        }
    }
}

#[test]
fn a_keyhole_is_cut_the_same_at_every_size_and_place() {
    for bore in [Some(8.0), None] {
        for scale in [0.01, 1.0, 30.0] {
            for foot in [[0.0; 3], [300.0 * scale, -700.0 * scale, 500.0 * scale]] {
                keyhole(bore, 1.0).check(Place { scale, foot }, true);
            }
        }
    }
}

#[test]
fn the_slot_may_come_first() {
    for bore in [Some(8.0), None] {
        for turn in [0.0, 0.05, 0.31, 1.0, 2.2, PI, 4.0] {
            keyhole(bore, turn).check(HERE, false);
        }
        let small = Place {
            scale: 0.01,
            foot: [3.0, -7.0, 5.0],
        };
        keyhole(bore, 1.0).check(small, false);
    }
}
