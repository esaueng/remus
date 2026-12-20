//! A torus crossed by a box: the torus band between two plane sections of its
//! tube, closed by the planar faces those sections bound.
//!
//! The band's rims are fitted section curves. Its integrator read them as
//! sampled polylines in the torus chart, so its vector area missed the planar
//! faces it closes against by the chords' sagittas (about 1e-3 mm² on a torus
//! of radius 3), every result's volume depended on the point it was measured
//! about, and `|a ∪ b| + |a ∩ b| − |a| − |b|` came out up to 4e-3 mm³ off. The
//! rims are now read on their own edge curves at every abscissa.
//!
//! Each case is checked against an independent volume: the torus ∩ box
//! integrated in the torus's own coordinates `(θ, φ, ρ)`, the `ρ` limits of
//! the box in closed form, the `φ` integral split where a limit changes and
//! refined adaptively, the `θ` integral by composite Gauss.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::cast_precision_loss,
    clippy::unreadable_literal
)]

use remus_check::properties::PropertiesOptions;
use remus_check::properties::face_integrator::integrate_face_about;
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::primitives::{make_box, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

/// A torus (`major`, `minor`) placed by the frame `t_*` and a cube of side
/// `side` placed by the frame `b_*`, its corner at `b_origin`.
struct Case {
    t_origin: [f64; 3],
    t_x: [f64; 3],
    t_y: [f64; 3],
    t_z: [f64; 3],
    major: f64,
    minor: f64,
    b_origin: [f64; 3],
    b_x: [f64; 3],
    b_y: [f64; 3],
    b_z: [f64; 3],
    side: f64,
}

fn cases() -> Vec<Case> {
    vec![
        Case {
            t_origin: [
                -2.5138104008900797,
                -1.7844616890729232,
                -0.5598560866173581,
            ],
            t_x: [
                0.021176296430688538,
                0.9997375400657676,
                0.008741593260226036,
            ],
            t_y: [0.3815685640367857, 0.0, -0.9243405384050324],
            t_z: [
                -0.9240979360481143,
                0.02290962643186531,
                -0.38146841757656347,
            ],
            major: 3.2338123262218006,
            minor: 1.0077573756722855,
            b_origin: [-8.917169548939667, -7.652653131298634, 2.3362277501135456],
            b_x: [
                0.9765020664091854,
                -0.06483787362484214,
                -0.2055231481911468,
            ],
            b_y: [0.0, 0.9536681342243136, -0.300860581939736],
            b_z: [0.21550803766586316, 0.29379097996522224, 0.9312589037386345],
            side: 12.935249304887202,
        },
        Case {
            t_origin: [0.3001740608021253, -0.5926545726103907, 1.8874383548741545],
            t_x: [
                0.4723888766378617,
                -0.7993568301884548,
                -0.37131847147682395,
            ],
            t_y: [0.0, -0.4212872528473342, 0.9069272576057831],
            t_z: [
                -0.8813902366312092,
                -0.4284223484126527,
                -0.1990114121144031,
            ],
            major: 3.7198900414472496,
            minor: 1.2738660264350417,
            b_origin: [-6.4592172021869025, 0.8045680608406585, -6.123634878309217],
            b_x: [0.9520381889089721, -0.2969955759486159, 0.07359969243056899],
            b_y: [
                1.3877787807814457e-17,
                0.24053820041110616,
                0.9706396726607596,
            ],
            b_z: [-0.3059792261885183, -0.924086036043147, 0.22900155268281286],
            side: 14.879560165788998,
        },
        Case {
            t_origin: [2.6294770817545903, 1.082108697632152, 2.126978349145718],
            t_x: [
                0.9210572912347491,
                -0.2330463824714917,
                -0.31199815685394333,
            ],
            t_y: [
                -2.7755575615628914e-17,
                0.8011721752380498,
                -0.5984339108241874,
            ],
            t_z: [0.3894271000627802, 0.5511919168867434, 0.7379254735374099],
            major: 2.4953807190837796,
            minor: 0.7722304541347139,
            b_origin: [-2.1607123081741615, 1.2978487385426627, -3.132827602090799],
            b_x: [0.8687067701395019, 0.46274323328317823, 0.17668403313379757],
            b_y: [0.0, -0.3567020116867258, 0.9342182158674938],
            b_z: [0.4953267078543158, -0.8115616889117383, -0.3098694524746384],
            side: 9.981522876335118,
        },
        Case {
            t_origin: [1.7039319787941434, -2.014933612051069, 2.186030288176431],
            t_x: [
                0.9608386693851565,
                -0.06130491525631826,
                0.27024203740272845,
            ],
            t_y: [
                -6.938893903907228e-18,
                0.9752214726286117,
                0.22123082815033324,
            ],
            t_z: [
                -0.2771083748538864,
                -0.21256713454694237,
                0.9370305021163079,
            ],
            major: 3.059727616932333,
            minor: 0.887104241614988,
            b_origin: [-1.7672198991359505, -8.366995186355474, -2.5688588193572692],
            b_x: [0.5207341627829998, 0.040480593605350716, 0.8527586137073297],
            b_y: [
                3.469446951953614e-18,
                0.9988751922723594,
                -0.0474167719573706,
            ],
            b_z: [
                -0.8537188833045033,
                0.024691533047093813,
                0.5201484369726552,
            ],
            side: 12.238910467729331,
        },
    ]
}

fn place(o: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

fn operands(topo: &mut Topology, c: &Case) -> (SolidId, SolidId) {
    let a = make_torus(topo, c.major, c.minor, 32).unwrap();
    transform_solid(topo, a, &place(c.t_origin, c.t_x, c.t_y, c.t_z)).unwrap();
    let b = make_box(topo, c.side, c.side, c.side).unwrap();
    transform_solid(topo, b, &place(c.b_origin, c.b_x, c.b_y, c.b_z)).unwrap();
    (a, b)
}

fn volume(topo: &Topology, s: SolidId) -> f64 {
    remus_operations::measure::mass_properties(topo, s)
        .unwrap()
        .mass
}

/// The solid's volume as the sum of its faces' contributions about `reference`.
fn volume_about(topo: &Topology, s: SolidId, reference: Point3) -> f64 {
    let options = PropertiesOptions {
        gauss_order: 8,
        ..Default::default()
    };
    remus_topology::explorer::solid_faces(topo, s)
        .unwrap()
        .into_iter()
        .map(|f| {
            integrate_face_about(topo, f, &options, reference)
                .unwrap()
                .volume
        })
        .sum()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Five-point Gauss–Legendre rule on `[-1, 1]`, in closed form.
fn gauss5() -> [(f64, f64); 5] {
    let a = (5.0 - 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let b = (5.0 + 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let wa = (322.0 + 13.0 * 70.0f64.sqrt()) / 900.0;
    let wb = (322.0 - 13.0 * 70.0f64.sqrt()) / 900.0;
    [(-b, wb), (-a, wa), (0.0, 128.0 / 225.0), (a, wa), (b, wb)]
}

fn adapt(rule: &dyn Fn(f64, f64) -> f64, p0: f64, p1: f64, whole: f64, depth: usize) -> f64 {
    let mid = 0.5 * (p0 + p1);
    let (l, r) = (rule(p0, mid), rule(mid, p1));
    if depth == 0 || ((l + r) - whole).abs() <= 1e-14 {
        l + r
    } else {
        adapt(rule, p0, mid, l, depth - 1) + adapt(rule, mid, p1, r, depth - 1)
    }
}

/// Volume of the torus inside the box, independent of the kernel: in the
/// torus's coordinates a point is `C + (R + ρ cos φ) e(θ) + ρ sin φ z` with
/// Jacobian `ρ (R + ρ cos φ)`. Each box slab bounds `ρ` linearly, so the `ρ`
/// integral is closed form; the `φ` integral is split wherever a bound
/// becomes active, reaches the tube's radius or meets another (all roots of
/// `P cos φ + Q sin φ = K`), and each piece refined adaptively.
fn oracle(c: &Case, panels: usize) -> f64 {
    use std::f64::consts::TAU;
    let g = gauss5();
    let (big, small, s) = (c.major, c.minor, c.side);
    let axes = [c.b_x, c.b_y, c.b_z];
    let mut total = 0.0;
    for panel in 0..panels {
        let t0 = TAU * panel as f64 / panels as f64;
        let t1 = TAU * (panel + 1) as f64 / panels as f64;
        for &(x, w) in &g {
            let th = (0.5 * (t1 - t0)).mul_add(x, 0.5 * (t0 + t1));
            let e = [0, 1, 2].map(|i| th.cos() * c.t_x[i] + th.sin() * c.t_y[i]);
            let cen = [0, 1, 2].map(|i| c.t_origin[i] + big * e[i] - c.b_origin[i]);
            // Each slab face as `ρ (A cos φ + B sin φ) = β`.
            let mut bounds = Vec::new();
            for k in axes {
                let q = dot(cen, k);
                bounds.push((dot(e, k), dot(c.t_z, k), -q));
                bounds.push((dot(e, k), dot(c.t_z, k), s - q));
            }
            let mut breaks = vec![0.0, TAU];
            let mut roots = |p: f64, q: f64, k: f64| {
                let m = p.hypot(q);
                if m > 0.0 && k.abs() <= m {
                    let base = q.atan2(p);
                    let d = (k / m).acos();
                    breaks.push((base + d).rem_euclid(TAU));
                    breaks.push((base - d).rem_euclid(TAU));
                }
            };
            for &(a, b, beta) in &bounds {
                roots(a, b, beta / small);
                roots(a, b, 0.0);
            }
            for i in 0..bounds.len() {
                for j in i + 1..bounds.len() {
                    let (a1, b1, e1) = bounds[i];
                    let (a2, b2, e2) = bounds[j];
                    roots(e1 * a2 - e2 * a1, e1 * b2 - e2 * b1, 0.0);
                }
            }
            breaks.compact_sort_by(f64::total_cmp);
            let integrand = |ph: f64| {
                let (mut lo, mut hi) = (0.0f64, small);
                for k in axes {
                    let q = dot(cen, k);
                    let wk = ph.cos() * dot(e, k) + ph.sin() * dot(c.t_z, k);
                    if wk > 0.0 {
                        lo = lo.max(-q / wk);
                        hi = hi.min((s - q) / wk);
                    } else if wk < 0.0 {
                        lo = lo.max((s - q) / wk);
                        hi = hi.min(-q / wk);
                    } else if q < 0.0 || q > s {
                        hi = lo;
                    }
                }
                if hi > lo {
                    big * (hi * hi - lo * lo) / 2.0 + ph.cos() * (hi.powi(3) - lo.powi(3)) / 3.0
                } else {
                    0.0
                }
            };
            let rule = |p0: f64, p1: f64| {
                g.iter()
                    .map(|&(y, v)| {
                        v * 0.5
                            * (p1 - p0)
                            * integrand((0.5 * (p1 - p0)).mul_add(y, 0.5 * (p0 + p1)))
                    })
                    .sum::<f64>()
            };
            let mut inner = 0.0;
            for pair in breaks.windows(2) {
                if pair[1] > pair[0] {
                    inner += adapt(&rule, pair[0], pair[1], rule(pair[0], pair[1]), 40);
                }
            }
            total += w * 0.5 * (t1 - t0) * inner;
        }
    }
    total
}

/// The four results match the independent volume, and each reads the same
/// about points ten units apart along every axis.
#[test]
fn torus_box_booleans_match_an_independent_volume() {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    for (index, c) in cases().iter().enumerate() {
        let common = oracle(c, 1024);
        let torus = 2.0 * std::f64::consts::PI.powi(2) * c.major * c.minor * c.minor;
        let cube = c.side.powi(3);
        for (op, swap, expected, label) in [
            (BooleanOp::Intersect, false, common, "a ∩ b"),
            (BooleanOp::Cut, false, torus - common, "a ∖ b"),
            (BooleanOp::Cut, true, cube - common, "b ∖ a"),
            (BooleanOp::Fuse, false, cube + torus - common, "a ∪ b"),
        ] {
            let mut topo = Topology::new();
            let (a, b) = operands(&mut topo, c);
            let (x, y) = if swap { (b, a) } else { (a, b) };
            let result = boolean_with_context(&mut topo, op, x, y, &context)
                .unwrap()
                .solid;
            let measured = volume(&topo, result);
            assert!(
                (measured - expected).abs() < 2e-6,
                "case {index} {label}: {measured} against {expected}"
            );
            let origin = volume_about(&topo, result, Point3::new(0.0, 0.0, 0.0));
            for shift in [
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(0.0, 10.0, 0.0),
                Point3::new(0.0, 0.0, 10.0),
            ] {
                let moved = volume_about(&topo, result, shift);
                assert!(
                    (moved - origin).abs() < 1e-6,
                    "case {index} {label}: {moved} about {shift:?}, {origin} about the origin"
                );
            }
        }
    }
}

#[test]
fn fitted_band_after_rigid_translation() {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    let mut topo = Topology::new();
    let (a, b) = operands(&mut topo, &cases()[0]);
    let common = boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &context)
        .unwrap()
        .solid;
    let measured = volume_about(&topo, common, Point3::new(0., 0., 0.));
    let offset = [1024., -512., 2097152.];
    let frame = place(offset, [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    transform_solid(&mut topo, common, &frame).unwrap();
    for reference in [
        Point3::new(1024., -512., 2097152.),
        Point3::new(1034., -512., 2097152.),
    ] {
        let shifted = volume_about(&topo, common, reference);
        assert!((shifted - measured).abs() < 1e-6, "{shifted} vs {measured}");
    }
}
