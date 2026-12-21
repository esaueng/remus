//! A solid ring torus and a box touching it along a plane parallel to the
//! torus axis (the box face tangent to the outer equator) or square to it
//! (the top circle).
//!
//! Before the fix the intersection of a tangent slab with a complete torus
//! could come back as the whole torus (`48π²`, 473.741 for R6 r2): phase VF
//! put the torus's one vertex, at the tangency point, on the box face, no
//! section split the torus face, and the builder classified the face by its
//! interior sample, which for a complete torus is that same vertex, so the
//! face read inside or outside the box by rounding alone. The same coin flip
//! refused union and cuts in some placements and the intersection in others,
//! and slabs a hair into the tube (narrower than the plane × torus grid)
//! also kept the whole torus.
//!
//! Every expected volume here comes from closed forms or from an independent
//! slicing integral of the torus beyond a plane (`torus_beyond`), never from
//! the kernel's own section of the pair.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_torus};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

type V = [f64; 3];

const MAJOR: f64 = 6.0;
const MINOR: f64 = 2.0;

/// The whole torus, `2π² R r²`.
fn torus_volume() -> f64 {
    2.0 * PI * PI * MAJOR * MINOR * MINOR
}

/// Area of the part of a disc of radius `rho` about the origin with `x ≥ c`.
fn disc_beyond(rho: f64, c: f64) -> f64 {
    if c >= rho {
        0.0
    } else if c <= -rho {
        PI * rho * rho
    } else {
        rho * rho * (c / rho).acos() - c * (rho * rho - c * c).sqrt()
    }
}

/// Volume of the torus (axis `z`, centre at the origin) with `x ≥ c`,
/// integrated slice by slice along the axis: each slice is an annulus, whose
/// part beyond the line is a difference of two circular segments. Simpson on
/// `z = h sin θ` over the slices that reach past the plane.
fn torus_beyond(c: f64) -> f64 {
    let reach = if c > MAJOR {
        let lean = c - MAJOR;
        if lean >= MINOR {
            return 0.0;
        }
        (MINOR * MINOR - lean * lean).sqrt()
    } else {
        MINOR
    };
    let slice = |z: f64| {
        let half = (MINOR * MINOR - z * z).max(0.0).sqrt();
        disc_beyond(MAJOR + half, c) - disc_beyond(MAJOR - half, c)
    };
    let n = 8000;
    let step = PI / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let theta = -PI / 2.0 + f64::from(i) * step;
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * slice(reach * theta.sin()) * reach * theta.cos();
    }
    sum * step / 3.0
}

fn frame(origin: V, x: V, y: V, z: V) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], origin[0]],
        [x[1], y[1], z[1], origin[1]],
        [x[2], y[2], z[2], origin[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// A rigid placement, optionally scaled uniformly by `scale`.
struct Placement {
    name: &'static str,
    m: Mat4,
    scale: f64,
}

fn placements() -> Vec<Placement> {
    // A tilted frame whose sample lies on the opposing slab.
    let bench = frame(
        [
            3.529_299_022_607_270_7,
            4.080_707_484_038_514_5,
            2.543_364_911_909_704_6,
        ],
        [
            0.113_894_249_198_637_89,
            0.739_525_109_744_224_8,
            -0.663_423_478_675_024_8,
        ],
        [
            0.642_702_607_586_318,
            0.454_371_979_692_521_4,
            0.616_830_172_958_527,
        ],
        [
            0.757_602_440_730_774_2,
            -0.496_637_409_110_601_84,
            -0.423_544_360_924_192_7,
        ],
    );
    let far = Mat4::translation(1.0e4, -3.0e3, 5.0e3)
        * Mat4::rotation_z(0.7)
        * Mat4::rotation_x(-1.1)
        * Mat4::rotation_y(0.3);
    vec![
        Placement {
            name: "identity",
            m: Mat4::identity(),
            scale: 1.0,
        },
        Placement {
            name: "bench",
            m: bench,
            scale: 1.0,
        },
        Placement {
            name: "bench/100",
            m: bench * Mat4::scale(1.0e-2, 1.0e-2, 1.0e-2),
            scale: 1.0e-2,
        },
        Placement {
            name: "bench*100",
            m: bench * Mat4::scale(1.0e2, 1.0e2, 1.0e2),
            scale: 1.0e2,
        },
        Placement {
            name: "far",
            m: far,
            scale: 1.0,
        },
    ]
}

/// A box of `size` with its corner at `corner`, in the torus's own frame
/// (`turn` maps the box's axes there), then placed by `m`.
fn make_pair(topo: &mut Topology, m: &Mat4, turn: &Mat4, corner: V, size: V) -> (SolidId, SolidId) {
    let torus = make_torus(topo, MAJOR, MINOR, 32).unwrap();
    transform_solid(topo, torus, m).unwrap();
    let slab = make_box(topo, size[0], size[1], size[2]).unwrap();
    let local = Mat4::translation(corner[0], corner[1], corner[2]) * *turn;
    transform_solid(topo, slab, &(*m * local)).unwrap();
    (torus, slab)
}

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    solid_volume(topo, solid, 1e-3).unwrap()
}

fn face_count(topo: &Topology, solid: SolidId) -> usize {
    solid_faces(topo, solid).map_or(0, |f| f.len())
}

fn close(got: f64, want: f64, rel: f64) -> bool {
    (got - want).abs() <= rel * want.abs().max(1e-300)
}

/// The four results of one operand pair, in both argument orders.
const ALL: [BooleanOp; 3] = [BooleanOp::Intersect, BooleanOp::Fuse, BooleanOp::Cut];

#[derive(Clone, Copy)]
struct Expect {
    torus: f64,
    slab: f64,
    common: f64,
}

/// Runs every operation in both orders. Operations in `exact` must succeed;
/// the others may refuse with a typed error, but an accepted result must match.
fn check_pair(
    label: &str,
    build: &dyn Fn(&mut Topology) -> (SolidId, SolidId),
    want: Expect,
    exact: &[BooleanOp],
) {
    let cases = [
        (BooleanOp::Intersect, false, want.common),
        (BooleanOp::Intersect, true, want.common),
        (BooleanOp::Fuse, false, want.torus + want.slab - want.common),
        (BooleanOp::Fuse, true, want.torus + want.slab - want.common),
        (BooleanOp::Cut, false, want.torus - want.common),
        (BooleanOp::Cut, true, want.slab - want.common),
    ];
    for (op, swap, expected) in cases {
        let mut topo = Topology::new();
        let (torus, slab) = build(&mut topo);
        let before = (volume(&topo, torus), volume(&topo, slab));
        assert!(
            close(before.0, want.torus, 1e-6) && close(before.1, want.slab, 1e-9),
            "{label}: operands measure {before:?}"
        );
        let (a, b) = if swap { (slab, torus) } else { (torus, slab) };
        let tag = format!("{label} {op:?} swap={swap}");
        match boolean(&mut topo, op, a, b) {
            Ok(result) => {
                let got = volume(&topo, result);
                if expected == 0.0 {
                    assert_eq!(
                        face_count(&topo, result),
                        0,
                        "{tag}: expected empty, volume {got}"
                    );
                } else {
                    // The torus is meshed at a 1e-3 deflection relative to
                    // its own size; the slicing oracle is far tighter.
                    let rel = if want.common > 0.0 && op == BooleanOp::Intersect {
                        1e-3
                    } else {
                        1e-6
                    };
                    assert!(
                        close(got, expected, rel),
                        "{tag}: volume {got}, want {expected}"
                    );
                    assert!(
                        validate_solid(&topo, result).unwrap().is_valid(),
                        "{tag}: result fails validation"
                    );
                }
                if op == BooleanOp::Intersect {
                    assert!(
                        !close(got, want.torus, 1e-3),
                        "{tag}: the whole torus came back ({got})"
                    );
                }
            }
            Err(e) => {
                assert!(!exact.contains(&op), "{tag}: refused: {e}");
                assert!(
                    matches!(e, OperationsError::ExactOnlyUnattainable { .. }),
                    "{tag}: refused with an untyped error: {e}"
                );
            }
        }
    }
}

#[test]
fn slicing_oracle_matches_closed_forms() {
    let full = torus_volume();
    assert!(close(torus_beyond(-MAJOR - MINOR - 1.0), full, 1e-9));
    assert!(close(torus_beyond(0.0), full / 2.0, 1e-9));
    assert!(torus_beyond(MAJOR + MINOR).abs() < 1e-12);
    for c in [0.5, 3.0, 4.0, 5.5, 7.0, 7.9] {
        assert!(
            close(torus_beyond(c) + torus_beyond(-c), full, 1e-9),
            "symmetry at {c}"
        );
    }
    // Beyond the major radius only the outer half of each slice reaches; the
    // volume there is ∫ segment(ρ₂(z), c) dz, here checked by a plain midpoint
    // rule in polar coordinates at c = R (x ≥ R): ∫∫ over the tube's section.
    let c = MAJOR;
    let n = 1500;
    let mut grid = 0.0;
    for i in 0..n {
        let rho = MAJOR - MINOR + (f64::from(i) + 0.5) * 2.0 * MINOR / f64::from(n);
        for j in 0..n {
            let z = -MINOR + (f64::from(j) + 0.5) * 2.0 * MINOR / f64::from(n);
            let d = rho - MAJOR;
            if d * d + z * z <= MINOR * MINOR && rho > c {
                // The arc of the circle of radius ρ with x ≥ c has angle 2 acos(c/ρ).
                grid += 2.0 * (c / rho).acos() * rho;
            }
        }
    }
    grid *= (2.0 * MINOR / f64::from(n)).powi(2);
    assert!(
        close(torus_beyond(c), grid, 1e-3),
        "{} vs {grid}",
        torus_beyond(c)
    );
}

#[test]
fn captured_outer_tangent_slabs_give_empty_intersections() {
    // Two placements previously kept the entire torus or refused.
    // Use a 20 × 20 × 2 box whose `z`
    // axis is the torus's `x` axis, touching the outer equator.
    let frames = [
        (
            "tangent sample",
            frame(
                [
                    3.529_299_022_607_270_7,
                    4.080_707_484_038_514_5,
                    2.543_364_911_909_704_6,
                ],
                [
                    0.113_894_249_198_637_89,
                    0.739_525_109_744_224_8,
                    -0.663_423_478_675_024_8,
                ],
                [
                    0.642_702_607_586_318,
                    0.454_371_979_692_521_4,
                    0.616_830_172_958_527,
                ],
                [
                    0.757_602_440_730_774_2,
                    -0.496_637_409_110_601_84,
                    -0.423_544_360_924_192_7,
                ],
            ),
            frame(
                [
                    -5.494_475_770_662_033,
                    17.522_388_935_158_087,
                    3.919_114_978_958_800_7,
                ],
                [
                    0.993_492_878_685_840_8,
                    -0.084_779_326_500_329_14,
                    0.076_055_018_234_643_93,
                ],
                [
                    -6.938_893_903_907_228e-18,
                    -0.667_768_730_816_248_3,
                    -0.744_368_807_879_573_4,
                ],
                [
                    0.113_894_249_198_637_89,
                    0.739_525_109_744_224_8,
                    -0.663_423_478_675_024_8,
                ],
            ),
        ),
        (
            "turned tangent sample",
            frame(
                [
                    3.475_287_749_359_735,
                    3.637_648_749_041_542,
                    -2.586_893_901_845_550_6,
                ],
                [
                    0.747_372_805_370_778,
                    -0.462_983_094_640_617_27,
                    -0.476_529_688_339_782_6,
                ],
                [
                    -0.663_196_295_987_299_2,
                    -0.476_609_264_490_866_6,
                    -0.577_073_896_472_715,
                ],
                [
                    0.040_056_994_157_571_05,
                    0.747_322_061_147_984_8,
                    -0.663_253_476_538_636_6,
                ],
            ),
            frame(
                [
                    2.810_221_051_988_319,
                    1.898_078_826_321_576_4,
                    -18.727_884_663_630_142,
                ],
                [
                    0.664_404_914_033_764,
                    0.520_798_336_935_868,
                    0.536_036_568_204_652_4,
                ],
                [
                    -2.775_557_561_562_891_4e-17,
                    -0.717_227_820_376_365_1,
                    0.696_838_757_301_980_6,
                ],
                [
                    0.747_372_805_370_778,
                    -0.462_983_094_640_617_27,
                    -0.476_529_688_339_782_6,
                ],
            ),
        ),
    ];
    for (name, ta, tb) in frames {
        let build = |topo: &mut Topology| {
            let torus = make_torus(topo, MAJOR, MINOR, 32).unwrap();
            transform_solid(topo, torus, &ta).unwrap();
            let slab = make_box(topo, 20.0, 20.0, 2.0).unwrap();
            transform_solid(topo, slab, &tb).unwrap();
            (torus, slab)
        };
        let want = Expect {
            torus: torus_volume(),
            slab: 800.0,
            common: 0.0,
        };
        // The two lineage APIs run the general builder. A pure tangency
        // selects no faces for it to assemble, in either operand order; the
        // empty result is reported once the contact is certified, and the
        // assembly failure otherwise.
        for swap in [false, true] {
            use remus_algo::error::AlgoError;
            use remus_operations::boolean::{boolean_regions, boolean_with_entity_evolution};
            use remus_topology::topology::live_state;
            let mut topo = Topology::new();
            let (a, b) = build(&mut topo);
            let (a, b) = if swap { (b, a) } else { (a, b) };
            let before = live_state(&topo);
            let no_faces = |e: OperationsError| {
                assert!(
                    matches!(&e, OperationsError::EmptyResult { .. })
                        || matches!(&e, OperationsError::Algo(AlgoError::AssemblyFailed(why)) if why == "no faces selected"),
                    "{name} {swap}: {e:?}"
                );
            };
            no_faces(boolean_regions(&mut topo, BooleanOp::Intersect, a, b).unwrap_err());
            assert_eq!(live_state(&topo), before);
            no_faces(
                boolean_with_entity_evolution(&mut topo, BooleanOp::Intersect, a, b).unwrap_err(),
            );
            assert_eq!(live_state(&topo), before);
        }
        check_pair(name, &build, want, &ALL);
    }
}

/// A slab in the torus's own frame: corner, size and axis turn.
struct Slab {
    name: &'static str,
    corner: V,
    size: V,
    turn: Mat4,
}

fn slab_x(name: &'static str, from: f64, width: f64) -> Slab {
    Slab {
        name,
        corner: [from, -10.0, -10.0],
        size: [width, 20.0, 20.0],
        turn: Mat4::identity(),
    }
}

#[test]
fn touching_and_clear_slabs_give_empty_intersections() {
    let outer = MAJOR + MINOR;
    // A box turned so its local `z` runs along the torus `x`: the captured
    // layout, a 20 × 20 × 2 box.
    let along_x = frame(
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, -1.0],
        [1.0, 0.0, 0.0],
    );
    // A box whose `x` axis points along (1, 1, 0)/√2.
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let diagonal = frame([0.0, 0.0, 0.0], [h, h, 0.0], [-h, h, 0.0], [0.0, 0.0, 1.0]);
    let slabs = [
        slab_x("outer +x", outer, 2.0),
        Slab {
            name: "outer +x turned",
            corner: [outer, -10.0, 10.0],
            size: [20.0, 20.0, 2.0],
            turn: along_x,
        },
        Slab {
            name: "outer -x",
            corner: [-outer - 2.0, -10.0, -10.0],
            size: [2.0, 20.0, 20.0],
            turn: Mat4::identity(),
        },
        Slab {
            name: "outer +y",
            corner: [-10.0, outer, -10.0],
            size: [20.0, 2.0, 20.0],
            turn: Mat4::identity(),
        },
        Slab {
            name: "outer diagonal",
            corner: [outer * h + 10.0 * h, outer * h - 10.0 * h, -10.0],
            size: [2.0, 20.0, 20.0],
            turn: diagonal,
        },
        Slab {
            name: "top circle",
            corner: [-10.0, -10.0, MINOR],
            size: [20.0, 20.0, 2.0],
            turn: Mat4::identity(),
        },
        Slab {
            name: "bottom circle",
            corner: [-10.0, -10.0, -MINOR - 2.0],
            size: [20.0, 20.0, 2.0],
            turn: Mat4::identity(),
        },
        slab_x("gap 1e-3", outer + 1e-3, 2.0),
        slab_x("gap 1e-6", outer + 1e-6, 2.0),
    ];
    for placement in placements() {
        let s3 = placement.scale.powi(3);
        for slab in &slabs {
            let build = |topo: &mut Topology| {
                make_pair(topo, &placement.m, &slab.turn, slab.corner, slab.size)
            };
            let want = Expect {
                torus: torus_volume() * s3,
                slab: slab.size.iter().product::<f64>() * s3,
                common: 0.0,
            };
            check_pair(
                &format!("{} {}", placement.name, slab.name),
                &build,
                want,
                &ALL,
            );
        }
    }
}

#[test]
fn slabs_into_the_tube_are_exact_or_refused() {
    let outer = MAJOR + MINOR;
    let mut slabs: Vec<(String, f64, f64)> = [2e-7, 5e-7, 1e-6, 1e-5, 1e-4, 1e-3, 0.1, 1.0]
        .iter()
        .map(|d| (format!("depth {d:e}"), outer - d, 2.0))
        .collect();
    // Internally tangent: the plane x = R − r touches the inner equator and
    // crosses the tube everywhere else.
    slabs.push(("inner tangent".into(), MAJOR - MINOR, 6.0));
    slabs.push(("crossing".into(), 7.0, 2.0));
    for placement in placements().into_iter().take(2) {
        for (name, from, width) in &slabs {
            let build = |topo: &mut Topology| {
                make_pair(
                    topo,
                    &placement.m,
                    &Mat4::identity(),
                    [*from, -10.0, -10.0],
                    [*width, 20.0, 20.0],
                )
            };
            let common = torus_beyond(*from);
            assert!(common > 0.0, "{name}: the slab overlaps the tube");
            let want = Expect {
                torus: torus_volume(),
                slab: width * 400.0,
                common,
            };
            check_pair(&format!("{} {name}", placement.name), &build, want, &[]);
        }
    }
}

#[test]
fn non_convex_tangent_tool_never_keeps_the_whole_torus() {
    // An L of two boxes, one arm touching the outer equator at (8, 0, 0),
    // the other arm clear of the torus. Not convex, so only the GFA decides.
    let outer = MAJOR + MINOR;
    for placement in placements().into_iter().take(2) {
        let build = |topo: &mut Topology| {
            let torus = make_torus(topo, MAJOR, MINOR, 32).unwrap();
            transform_solid(topo, torus, &placement.m).unwrap();
            let arm = make_box(topo, 2.0, 20.0, 20.0).unwrap();
            transform_solid(
                topo,
                arm,
                &(placement.m * Mat4::translation(outer, -10.0, -10.0)),
            )
            .unwrap();
            let foot = make_box(topo, 10.0, 2.0, 20.0).unwrap();
            transform_solid(
                topo,
                foot,
                &(placement.m * Mat4::translation(outer + 2.0, 8.0, -10.0)),
            )
            .unwrap();
            let tool = boolean(topo, BooleanOp::Fuse, arm, foot).unwrap();
            (torus, tool)
        };
        let want = Expect {
            torus: torus_volume(),
            slab: 800.0 + 400.0,
            common: 0.0,
        };
        check_pair(&format!("{} L tool", placement.name), &build, want, &[]);
    }
}
