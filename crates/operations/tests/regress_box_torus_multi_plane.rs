//! A box whose corner stands inside a torus's tube: the torus face the box
//! keeps is a band whose rims wind the tube, one folding back over the tube
//! angle where the box's corner edge passes through it (random chains case
//! `3380337607eb3cb4`). Volumes are held to an independent quadrature of the
//! tube's slices clipped to the box.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal,
    clippy::excessive_precision,
    clippy::print_stderr,
    missing_docs
)]

use std::f64::consts::{PI, TAU};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_check::properties::accumulator::GProps;
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_box, make_torus};
use remus_operations::tessellate::{is_watertight, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A frame: origin and three orthonormal axes.
#[derive(Clone, Copy)]
struct Frame {
    origin: V,
    x: V,
    y: V,
    z: V,
}

impl Frame {
    fn matrix(&self) -> Mat4 {
        let (o, x, y, z) = (self.origin, self.x, self.y, self.z);
        Mat4([
            [x[0], y[0], z[0], o[0]],
            [x[1], y[1], z[1], o[1]],
            [x[2], y[2], z[2], o[2]],
            [0.0, 0.0, 0.0, 1.0],
        ])
    }
}

// Gauss–Kronrod 7–15 on [-1, 1].
const XGK: [f64; 8] = [
    0.991_455_371_120_812_6,
    0.949_107_912_342_758_5,
    0.864_864_423_359_769_1,
    0.741_531_185_599_394_4,
    0.586_087_235_467_691_1,
    0.405_845_151_377_397_2,
    0.207_784_955_007_898_5,
    0.0,
];
const WGK: [f64; 8] = [
    0.022_935_322_010_529_22,
    0.063_092_092_629_978_55,
    0.104_790_010_322_250_2,
    0.140_653_259_715_525_9,
    0.169_004_726_639_267_9,
    0.190_350_578_064_785_4,
    0.204_432_940_075_298_9,
    0.209_482_141_084_727_8,
];
const WG: [f64; 4] = [
    0.129_484_966_168_869_7,
    0.279_705_391_489_276_7,
    0.381_830_050_505_118_9,
    0.417_959_183_673_469_4,
];

/// Adaptive Gauss–Kronrod on `[a, b]`, each piece split until its Kronrod and
/// Gauss estimates agree within `density` times its width (so a kink costs a
/// few levels, not a halving of the budget per level), or it is narrower
/// than `1e-12` of the whole range, where the rounding of the integrand
/// dominates.
fn integrate(f: &dyn Fn(f64) -> f64, a: f64, b: f64, density: f64) -> f64 {
    piece(f, a, b, density, 1e-12 * (b - a))
}

fn piece(f: &dyn Fn(f64) -> f64, a: f64, b: f64, density: f64, narrowest: f64) -> f64 {
    let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
    let (mut k, mut g) = (WGK[7] * f(c), WG[3] * f(c));
    for i in 0..7 {
        let (l, r) = (f(c - h * XGK[i]), f(c + h * XGK[i]));
        k += WGK[i] * (l + r);
        if i % 2 == 1 {
            g += WG[i / 2] * (l + r);
        }
    }
    let (k, g) = (k * h, g * h);
    if (k - g).abs() <= density * (b - a) || b - a <= narrowest {
        return k;
    }
    piece(f, a, c, density, narrowest) + piece(f, c, b, density, narrowest)
}

/// Volume of a solid torus (frame `t`, radii `major`, `minor`) inside a box
/// (frame `b`, sizes `size`), by quadrature over the ring angle `u`, then the
/// tube angle `φ` (`z = r sin φ`), the radial integral `∫ ρ dρ` over the
/// chord of the tube's slice the box keeps taken exactly.
fn torus_in_box(t: Frame, major: f64, minor: f64, b: Frame, size: V) -> f64 {
    let local = |v: V| [dot(v, t.x), dot(v, t.y), dot(v, t.z)];
    let rel = [
        b.origin[0] - t.origin[0],
        b.origin[1] - t.origin[1],
        b.origin[2] - t.origin[2],
    ];
    let o = local(rel);
    // Slabs `lo ≤ n·p ≤ hi` in the torus frame.
    let slabs: Vec<(V, f64, f64)> = [b.x, b.y, b.z]
        .iter()
        .zip(size)
        .map(|(&axis, s)| {
            let n = local(axis);
            let lo = dot(n, o);
            (n, lo, lo + s)
        })
        .collect();
    let slice = |u: f64, phi: f64| -> f64 {
        let (su, cu) = u.sin_cos();
        let (sp, cp) = phi.sin_cos();
        let z = minor * sp;
        let w = minor * cp;
        let (mut r0, mut r1) = (major - w, major + w);
        for &(n, lo, hi) in &slabs {
            let a = n[0] * cu + n[1] * su;
            let (l, h) = (lo - n[2] * z, hi - n[2] * z);
            if a.abs() < 1e-300 {
                if l > 0.0 || h < 0.0 {
                    return 0.0;
                }
                continue;
            }
            let (p, q) = if a > 0.0 {
                (l / a, h / a)
            } else {
                (h / a, l / a)
            };
            r0 = r0.max(p);
            r1 = r1.min(q);
        }
        if r1 > r0 {
            0.5 * (r1 * r1 - r0 * r0) * minor * cp
        } else {
            0.0
        }
    };
    let scale = major * minor * minor;
    // At each `u` the slice is smooth in `φ` between the angles where a
    // slab's plane meets the tube's circle and where two planes meet each
    // other inside the tube: 20-point Gauss on each piece.
    let inner = |u: f64| {
        let (su, cu) = u.sin_cos();
        let mut breaks = vec![-PI / 2.0, PI / 2.0];
        let lines: Vec<(f64, f64, f64)> = slabs
            .iter()
            .flat_map(|&(n, lo, hi)| {
                let a = n[0] * cu + n[1] * su;
                [(a, n[2], lo), (a, n[2], hi)]
            })
            .collect();
        for &(a, b, c) in &lines {
            // a (R + r cos φ) + b r sin φ = c.
            let k = minor * a.hypot(b);
            let q = (c - a * major) / k;
            if q.abs() < 1.0 {
                let base = b.atan2(a);
                // The hit at tube angle ψ lies at height `r sin ψ`; the
                // slice is taken over `φ = asin(sin ψ)` on both sides.
                for psi in [base + q.acos(), base - q.acos()] {
                    breaks.push(psi.sin().asin());
                }
            }
        }
        for (i, &(a1, b1, c1)) in lines.iter().enumerate() {
            for &(a2, b2, c2) in &lines[i + 1..] {
                let det = a1 * b2 - a2 * b1;
                if det.abs() > 1e-12 {
                    let z = (a1 * c2 - a2 * c1) / det;
                    if z.abs() < minor {
                        breaks.push((z / minor).asin());
                    }
                }
            }
        }
        breaks.retain(|phi| phi.abs() <= PI / 2.0);
        breaks.compact_sort_by(f64::total_cmp);
        breaks
            .windows(2)
            .map(|w| gauss20(&|phi| slice(u, phi), w[0], w[1]))
            .sum::<f64>()
    };
    // A box can hold a sliver of the ring narrower than one Kronrod rule's
    // spacing over the whole turn, where every node reads zero: the turn is
    // cut into short pieces first.
    let pieces = 256;
    (0..pieces)
        .map(|k| {
            let (a, b) = (
                TAU * k as f64 / pieces as f64,
                TAU * (k + 1) as f64 / pieces as f64,
            );
            integrate(&inner, a, b, 1e-13 * scale)
        })
        .sum()
}

/// 20-point Gauss–Legendre on `[a, b]`.
fn gauss20(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const X: [f64; 10] = [
        0.076_526_521_133_497_33,
        0.227_785_851_141_645_08,
        0.373_706_088_715_419_56,
        0.510_867_001_950_827_1,
        0.636_053_680_726_515_0,
        0.746_331_906_460_150_8,
        0.839_116_971_822_218_8,
        0.912_234_428_251_325_9,
        0.963_971_927_277_913_8,
        0.993_128_599_185_094_9,
    ];
    const W: [f64; 10] = [
        0.152_753_387_130_725_85,
        0.149_172_986_472_603_75,
        0.142_096_109_318_382_05,
        0.131_688_638_449_176_63,
        0.118_194_531_961_518_42,
        0.101_930_119_817_240_44,
        0.083_276_741_576_704_75,
        0.062_672_048_334_109_06,
        0.040_601_429_800_386_94,
        0.017_614_007_139_152_12,
    ];
    let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = 0.0;
    for k in 0..10 {
        sum += W[k] * (f(c - h * X[k]) + f(c + h * X[k]));
    }
    sum * h
}

fn torus_volume(major: f64, minor: f64) -> f64 {
    2.0 * PI * PI * major * minor * minor
}

#[test]
fn oracle_matches_closed_forms() {
    let id = Frame {
        origin: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let (rr, r) = (6.0, 2.0);
    let whole = torus_in_box(
        id,
        rr,
        r,
        Frame {
            origin: [-10.0, -10.0, -10.0],
            ..id
        },
        [20.0; 3],
    );
    assert!(
        (whole - torus_volume(rr, r)).abs() < 1e-10 * whole,
        "{whole}"
    );
    let half = torus_in_box(
        id,
        rr,
        r,
        Frame {
            origin: [0.0, -10.0, -10.0],
            ..id
        },
        [20.0; 3],
    );
    assert!((2.0 * half - whole).abs() < 1e-10 * whole, "{half}");
    let top = torus_in_box(
        id,
        rr,
        r,
        Frame {
            origin: [-10.0, -10.0, 0.0],
            ..id
        },
        [20.0; 3],
    );
    assert!((2.0 * top - whole).abs() < 1e-10 * whole, "{top}");
}

/// Columns of the rotation by `angle` about `axis`.
fn rotation(axis: V, angle: f64) -> [V; 3] {
    let n = dot(axis, axis).sqrt();
    let k = [axis[0] / n, axis[1] / n, axis[2] / n];
    let (s, c) = angle.sin_cos();
    let column = |e: V| {
        let kxe = [
            k[1] * e[2] - k[2] * e[1],
            k[2] * e[0] - k[0] * e[2],
            k[0] * e[1] - k[1] * e[0],
        ];
        let ke = dot(k, e);
        [0, 1, 2].map(|i| e[i] * c + kxe[i] * s + k[i] * ke * (1.0 - c))
    };
    [
        column([1.0, 0.0, 0.0]),
        column([0.0, 1.0, 0.0]),
        column([0.0, 0.0, 1.0]),
    ]
}

/// A box and a torus, each built at the origin and placed by its frame.
#[derive(Clone)]
struct Case {
    name: String,
    torus: Frame,
    major: f64,
    minor: f64,
    boxf: Frame,
    size: V,
}

impl Case {
    /// The case scaled by `scale` about the origin and moved by `shift`.
    fn placed(&self, scale: f64, shift: V, tag: &str) -> Self {
        let place = |f: Frame| Frame {
            origin: [0, 1, 2].map(|i| f.origin[i] * scale + shift[i]),
            ..f
        };
        Self {
            name: format!("{} {tag}", self.name),
            torus: place(self.torus),
            major: self.major * scale,
            minor: self.minor * scale,
            boxf: place(self.boxf),
            size: self.size.map(|s| s * scale),
        }
    }
}

/// A unit-size neighbour of the chain's case: a torus (major 3.5, minor 1.2)
/// on the `z` axis, its seam turned `seam` about it, and a box turned off
/// every axis whose corner stands inside the tube at ring angle 0.4, tube
/// angle `tube`, 0.6 from the tube's centre, then moved back `back` along
/// its first axis and `side` along its second (so an edge, or only a face,
/// passes through that point).
fn neighbour(name: &str, tube: f64, back: f64, side: f64, seam: f64) -> Case {
    let (major, minor) = (3.5, 1.2);
    let q = rotation([1.0, 2.0, 0.5], 0.7);
    let rho = major + 0.6 * tube.cos();
    let p = [rho * 0.4_f64.cos(), rho * 0.4_f64.sin(), 0.6 * tube.sin()];
    let corner = [0, 1, 2].map(|i| p[i] - back * q[0][i] - side * q[1][i]);
    let (s, c) = seam.sin_cos();
    Case {
        name: format!("{name} seam {seam}"),
        torus: Frame {
            origin: [0.0; 3],
            x: [c, s, 0.0],
            y: [-s, c, 0.0],
            z: [0.0, 0.0, 1.0],
        },
        major,
        minor,
        boxf: Frame {
            origin: corner,
            x: q[0],
            y: q[1],
            z: q[2],
        },
        size: [7.0, 6.0, 8.0],
    }
}

/// The random-chains case `3380337607eb3cb4`: its box and torus, no chain.
fn chain_case() -> Case {
    Case {
        name: "chain 3380337607eb3cb4".into(),
        torus: Frame {
            origin: [0.46085829196313277, 2.8045158072326704, 0.8209286158522628],
            x: [0.8832429535109277, 0.2832580895761095, 0.37369337666459423],
            y: [0.0, -0.7969309152820123, 0.6040704563772129],
            z: [0.4689156481429187, -0.5335409740193033, -0.7038836153578512],
        },
        major: 3.558061197647798,
        minor: 1.1969334202958597,
        boxf: Frame {
            origin: [0.5726849845783039, 1.05629619033036, -4.789536634209213],
            x: [
                0.9868179854268154,
                -0.01321133086365921,
                -0.16129390681291217,
            ],
            y: [
                1.734723475976807e-18,
                0.996662289595862,
                -0.08163504454297822,
            ],
            z: [0.1618340620455455, 0.08055893019613011, 0.9835242727698659],
        },
        size: [6.977690573981758, 5.409660720129545, 8.407844898499576],
    }
}

/// How the four booleans of a case came out.
#[derive(Default, Debug)]
struct Tally {
    right: usize,
    refused: Vec<String>,
    wrong: Vec<String>,
    worst: f64,
}

/// Regression limit on the relative mass error. The torus faces are read on
/// their own boundary, so what remains is how well the booleans' sections
/// follow the carriers, an absolute length that shows at the smallest scale.
const VOLUME_TOL: f64 = 1e-7;

#[allow(clippy::too_many_lines)]
/// Run intersect, both cuts and fuse on `case`, each result held to the
/// quadrature oracle (`mass_properties` and `solid_volume`), validation and a
/// closed display mesh within the deflection's slab of it, and the pieces
/// to inclusion–exclusion.
fn judge(case: &Case, tally: &mut Tally, reduced: bool) {
    let common = torus_in_box(case.torus, case.major, case.minor, case.boxf, case.size);
    let (vb, vt) = (
        case.size.iter().product::<f64>(),
        torus_volume(case.major, case.minor),
    );
    let area = 2.0
        * (case.size[0] * case.size[1] + case.size[1] * case.size[2] + case.size[2] * case.size[0])
        + 4.0 * PI * PI * case.major * case.minor;
    let deflection = case.minor / 100.0;
    // The strict volume allowance for this pair at 1e-7 length tolerance.
    let budget = 10.0 * area * 1e-7 + 1e-9 * (vb + vt);
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let mut measured = [None; 4];
    for (k, (op, torus_first, want)) in [
        (BooleanOp::Intersect, false, common),
        (BooleanOp::Cut, false, vb - common),
        (BooleanOp::Cut, true, vt - common),
        (BooleanOp::Fuse, false, vb + vt - common),
    ]
    .into_iter()
    .enumerate()
    {
        let label = format!(
            "{}: {op:?}{}",
            case.name,
            if torus_first { " torus first" } else { "" }
        );
        let mut topo = Topology::new();
        let b = make_box(&mut topo, case.size[0], case.size[1], case.size[2]).unwrap();
        transform_solid(&mut topo, b, &case.boxf.matrix()).unwrap();
        let t = make_torus(&mut topo, case.major, case.minor, 32).unwrap();
        transform_solid(&mut topo, t, &case.torus.matrix()).unwrap();
        let (x, y) = if torus_first { (t, b) } else { (b, t) };
        let out = match boolean_with_context(&mut topo, op, x, y, &ctx) {
            Ok(out) => out.solid,
            Err(error) => {
                tally.refused.push(format!("{label}: {error}"));
                continue;
            }
        };
        let mut faults = Vec::new();
        if !validate_solid(&topo, out).is_ok_and(|report| report.is_valid()) {
            faults.push("invalid".to_string());
        }
        if reduced {
            let faces = remus_topology::explorer::solid_faces(&topo, out).unwrap();
            let kinds: Vec<_> = faces
                .iter()
                .map(|&f| topo.face(f).unwrap().surface().type_tag())
                .collect();
            assert!(
                kinds.contains(&"torus")
                    && kinds.iter().all(|&kind| matches!(kind, "plane" | "torus")),
                "{label}: {kinds:?}"
            );
            // In both primitives, box only, torus only, neither. Substitution
            // in the six slabs and tube equation gives >0.97 clearance.
            for ([x, y, z], inside) in [
                ([3.0, 5.0, 1.0], [true, false, false, true]),
                ([5.0, 4.0, -3.0], [false, true, false, true]),
                ([-1.0, 0.0, 2.0], [false, false, true, true]),
                ([-5.0, 6.0, 6.0], [false; 4]),
            ] {
                let p = Point3::new(x, y, z);
                let side = classify_point(&topo, out, p, &ClassifyOptions::default()).unwrap();
                let expected = if inside[k] {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(side, expected, "{label} at {p:?}");
            }
        }
        match mass_properties(&topo, out) {
            Ok(props) => {
                let error = (props.mass - want).abs() / want;
                tally.worst = tally.worst.max(error);
                if reduced {
                    eprintln!(
                        "{label}: mass {} oracle {want} relative {error:e} budget {budget}",
                        props.mass
                    );
                    assert!((props.mass - want).abs() <= budget, "{label}");
                }
                if !error.is_finite() || error > VOLUME_TOL {
                    faults.push(format!("mass {} for {want}", props.mass));
                }
                measured[k] = Some(props.mass);
            }
            Err(error) => faults.push(format!("mass refused: {error}")),
        }
        // `solid_volume` reads some bodies on their closed mesh, to its chord
        // accuracy.
        match solid_volume(&topo, out, deflection) {
            Ok(v) if (v - want).abs() <= deflection * area => {
                if reduced {
                    assert!(
                        (v - want).abs() <= budget,
                        "{label}: solid_volume {v} for {want}"
                    );
                }
            }
            Ok(v) => faults.push(format!("solid_volume {v} for {want}")),
            Err(error) => faults.push(format!("solid_volume refused: {error}")),
        }
        match tessellate_solid(&topo, out, deflection) {
            Ok(mesh) => {
                let v = mesh_volume(&mesh);
                if !is_watertight(&mesh) {
                    faults.push("open or non-manifold mesh".to_string());
                }
                if !v.is_finite() || (v - want).abs() > deflection * area {
                    faults.push(format!("mesh volume {v} for {want}"));
                }
            }
            Err(error) => faults.push(format!("mesh refused: {error}")),
        }
        if faults.is_empty() {
            tally.right += 1;
        } else {
            tally.wrong.push(format!("{label}: {}", faults.join(", ")));
        }
    }
    if reduced && let [Some(i), Some(b), Some(t), Some(f)] = measured {
        for residual in [i + b - vb, i + t - vt, i + f - vb - vt] {
            assert!(residual.abs() <= budget, "{residual} exceeds {budget}");
        }
    }
    if let [Some(i), Some(b_less), Some(t_less), _] = measured
        && ((i + b_less - vb).abs() > VOLUME_TOL * vb || (i + t_less - vt).abs() > VOLUME_TOL * vt)
    {
        tally.wrong.push(format!(
            "{}: inclusion–exclusion {i} {b_less} {t_less}",
            case.name
        ));
    }
}

fn mesh_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    let anchor = mesh
        .positions
        .first()
        .copied()
        .unwrap_or(remus_math::vec::Point3::new(0.0, 0.0, 0.0));
    mesh.indices
        .chunks(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize] - anchor);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn report(title: &str, tally: &Tally) {
    eprintln!(
        "{title}: {} right, {} refused, {} wrong, worst volume error {:.2e}",
        tally.right,
        tally.refused.len(),
        tally.wrong.len(),
        tally.worst
    );
    for line in tally.refused.iter().chain(&tally.wrong) {
        eprintln!("  {line}");
    }
}

/// The chain's box less its torus measured 287.62 (289.18) and their common
/// part 18.31 (28.19): the torus face the box keeps is a band between two
/// rims that wind the tube, one folding back where the box's corner edge
/// passes through the tube, and the face integrator read it with that rim
/// dropped. Every boolean of the pair is now built and right.
#[test]
fn chain_box_and_torus() {
    let mut tally = Tally::default();
    judge(&chain_case(), &mut tally, true);
    report("chain", &tally);
    assert_eq!(tally.right, 4, "{:?} {:?}", tally.refused, tally.wrong);
}

/// Keep every previously successful operation. Allow a previously refused
/// one to succeed only if it also passes all the checks.
fn right_or_refused(title: &str, cases: &[(Case, usize)]) {
    let mut tally = Tally::default();
    for (case, minimum) in cases {
        let before = tally.right;
        judge(case, &mut tally, false);
        assert!(tally.right - before >= *minimum, "{}: {tally:?}", case.name);
        if *minimum == 3 {
            // Of the four far operations, only the intersection may refuse.
            assert!(
                tally
                    .refused
                    .iter()
                    .filter(|line| line.starts_with(&case.name))
                    .all(|line| line.contains("Intersect"))
            );
        }
    }
    report(title, &tally);
    assert!(tally.wrong.is_empty(), "{} wrong", tally.wrong.len());
}

/// A box corner, edge or face through the tube on its outer and inner
/// sides and over its top, the torus's seam turned `seam`.
fn neighbours(seam: f64) -> Vec<(Case, usize)> {
    let corner = if seam.abs() < f64::EPSILON { 0 } else { 4 };
    vec![
        (neighbour("corner outer", 0.3, 0.0, 0.0, seam), corner),
        (neighbour("corner inner", PI - 0.3, 0.0, 0.0, seam), corner),
        (neighbour("corner top", 1.4, 0.0, 0.0, seam), corner),
        (neighbour("edge outer", 0.3, 2.5, 0.0, seam), 4),
        (neighbour("edge inner", PI - 0.3, 2.5, 0.0, seam), 4),
        (neighbour("face outer", 0.3, 2.5, 2.5, seam), 4),
        (neighbour("face inner", PI - 0.3, 2.5, 2.5, seam), 0),
    ]
}

/// The chain's case and a corner neighbour at a hundredth and a hundred
/// times the size and far out: right or refused, never wrong.
#[test]
fn scaled_and_placed_are_right_or_refused() {
    let chain = chain_case();
    let corner = neighbour("corner outer", 0.3, 0.0, 0.0, 2.0);
    let mut cases = Vec::new();
    for (case, large, far) in [(chain, 0, 3), (corner, 4, 4)] {
        cases.push((case.placed(0.01, [0.0; 3], "scale 0.01"), 4));
        cases.push((case.placed(100.0, [0.0; 3], "scale 100"), large));
        cases.push((case.placed(1.0, [3.0e4, -2.0e4, 1.0e4], "far"), far));
    }
    right_or_refused("scaled and placed", &cases);
}

#[test]
fn neighbours_are_right_or_refused() {
    right_or_refused("neighbours, seam 0", &neighbours(0.0));
}

#[test]
fn neighbours_with_turned_seam_are_right_or_refused() {
    right_or_refused("neighbours, seam 2", &neighbours(2.0));
}

#[test]
fn neighbours_with_seam_turned_back_are_right_or_refused() {
    right_or_refused("neighbours, seam 4.5", &neighbours(4.5));
}

/// The fuse of the box corner neighbour, moved `3.7e4` out and back: its
/// torus face, the torus less the patch the box's corner holds, keeps that
/// patch. The move leaves its seam vertices `1e-12` off their iso-lines, the
/// outline's `v` window came out `8e-13` wider than a period, and the patch,
/// left a period below the window, was never subtracted (the whole torus was
/// read in its place, the volume `0.4955` short).
#[test]
fn pocket_kept_after_a_far_move() {
    let case = neighbour("corner outer", 0.3, 0.0, 0.0, 2.0);
    let want = torus_in_box(case.torus, case.major, case.minor, case.boxf, case.size);
    let want = case.size.iter().product::<f64>() + torus_volume(case.major, case.minor) - want;
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let mut topo = Topology::new();
    let b = make_box(&mut topo, case.size[0], case.size[1], case.size[2]).unwrap();
    transform_solid(&mut topo, b, &case.boxf.matrix()).unwrap();
    let t = make_torus(&mut topo, case.major, case.minor, 32).unwrap();
    transform_solid(&mut topo, t, &case.torus.matrix()).unwrap();
    let out = boolean_with_context(&mut topo, BooleanOp::Fuse, b, t, &ctx)
        .unwrap()
        .solid;
    let shift = [3.0e4, -2.0e4, 1.0e4];
    for sign in [1.0, -1.0] {
        let frame = Frame {
            origin: shift.map(|c| sign * c),
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        };
        transform_solid(&mut topo, out, &frame.matrix()).unwrap();
        let mass = mass_properties(&topo, out).unwrap().mass;
        assert!(
            (mass - want).abs() <= VOLUME_TOL * want,
            "{mass} for {want}"
        );
    }
}

/// Two oblique boxes. On the thick tube a short slit used to enclose the
/// complement. On the other tube an interior diagonal coincided with a
/// triangulation edge on the neighbouring wall.
#[test]
fn rotated_boxes_keep_the_right_band_and_share_only_the_rims() {
    let mut failures = Vec::new();
    for case in [
        Case {
            name: "leaning rims".into(),
            major: 1.4035887615798173,
            minor: 1.2162140667022345,
            size: [3.0967343598654757, 1.3887246289313129, 9.0],
            boxf: Frame {
                origin: [0.702218647067776, 2.6211923555036414, -1.6553532649207332],
                x: [0.9488233568777541, 0.2913224481419294, 0.12192402819716516],
                y: [-0.3098832336912282, 0.9332693031509546, 0.18160613776301562],
                z: [
                    -0.06088200818220335,
                    -0.21009435738430637,
                    0.975783655363717,
                ],
            },
            ..chain_case()
        },
        Case {
            name: "shared diagonal".into(),
            minor: 1.3317863942278425,
            boxf: Frame {
                origin: [0.5504220088187766, 1.182132325465733, -5.140474326385046],
                x: [0.9291506449676413, 0.20191141842759933, -0.3096947821077567],
                y: [-0.174936696783731, 0.9780923493076682, 0.1128384169695915],
                z: [0.3256934618235572, -0.05066690571133535, 0.9441168537797775],
            },
            ..chain_case()
        },
    ] {
        let common = torus_in_box(case.torus, case.major, case.minor, case.boxf, case.size);
        let outside = torus_volume(case.major, case.minor) - common;
        let vb = case.size.iter().product::<f64>();
        let mut ctx = OperationContext::new();
        ctx.fallback = FallbackPolicy::ExactOnly;
        for (op, want) in [(BooleanOp::Cut, outside), (BooleanOp::Fuse, vb + outside)] {
            let mut topo = Topology::new();
            let b = make_box(&mut topo, case.size[0], case.size[1], case.size[2]).unwrap();
            transform_solid(&mut topo, b, &case.boxf.matrix()).unwrap();
            let t = make_torus(&mut topo, case.major, case.minor, 32).unwrap();
            transform_solid(&mut topo, t, &case.torus.matrix()).unwrap();
            let (x, y) = if op == BooleanOp::Cut { (t, b) } else { (b, t) };
            let out = boolean_with_context(&mut topo, op, x, y, &ctx)
                .unwrap()
                .solid;
            assert!(validate_solid(&topo, out).unwrap().is_valid());
            let mass = mass_properties(&topo, out).unwrap().mass;
            eprintln!("{} {op:?} mass {mass} want {want}", case.name);
            assert!((mass - want).abs() <= VOLUME_TOL * want);
            for d in [0.3, 0.1, 0.05, 0.02, 0.01, 0.005] {
                let mesh = tessellate_solid(&topo, out, d).unwrap();
                let value = mesh_volume(&mesh);
                let closed = is_watertight(&mesh);
                let label = format!(
                    "{} {op:?} at {d} got {value} for {want} closed {closed} non-manifold {}",
                    case.name,
                    remus_operations::tessellate::non_manifold_edge_count(&mesh)
                );
                eprintln!("{label}");
                // Scale mesh error with chord deflection relative to the
                // tube radius. Only the exposed tube is curved, so a large
                // box cannot hide a missing band in the union.
                let allowance = outside * (d / case.minor).min(0.25);
                if !closed || !value.is_finite() || (value - want).abs() > allowance {
                    failures.push(label);
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// An oblique box edge inside the tube. The single-edge rim and the folded
/// composite rim give opposite errors on the cut and intersection when
/// replaced by coarse chart chords. Check both against radial integration.
#[test]
fn tilted_folded_rims_match_clipped_tube_volumes() {
    for (major, minor, size, boxf) in [
        (
            4.0692340068932005,
            0.8507069255653504,
            [12.455507086390135, 13.000632458997506, 12.402466135347556],
            Frame {
                origin: [-2.476963975222362, -3.4567575332638465, -4.394940432628761],
                x: [0.9835085338879955, 0.14763403200995764, 0.1044756256835455],
                y: [
                    -0.12786770725854404,
                    0.9761167454469153,
                    -0.17563014746496447,
                ],
                z: [
                    -0.12790939453350875,
                    0.15937469011924282,
                    0.9788967744044652,
                ],
            },
        ),
        (
            3.7184124088193773,
            1.3804954371671447,
            [6.78009178739737, 6.868914288756351, 13.011754274931201],
            Frame {
                origin: [0.5923774793169736, -5.077177968401628, -1.8019506940527266],
                x: [-0.3299913698743301, 0.5453026897988433, -0.7705521866211331],
                y: [
                    -0.8951376469199586,
                    0.07841610340209193,
                    0.43883881755586795,
                ],
                z: [0.2997236875441493, 0.834563293720362, 0.4622443292237974],
            },
        ),
    ] {
        let torus = Frame {
            origin: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        };
        let common = torus_in_box(torus, major, minor, boxf, size);
        let vt = torus_volume(major, minor);
        let vb = size.iter().product::<f64>();
        let [x, y, z] = size;
        let area = 2.0 * (x * y + x * z + y * z) + 4.0 * PI * PI * major * minor;
        let budget = 10.0 * area * 1e-7 + 1e-9 * (vb + vt);
        let mut ctx = OperationContext::new();
        ctx.fallback = FallbackPolicy::ExactOnly;
        for (op, box_first, want) in [
            (BooleanOp::Cut, false, vt - common),
            (BooleanOp::Intersect, false, common),
            (BooleanOp::Fuse, false, vt + vb - common),
            (BooleanOp::Cut, true, vb - common),
        ] {
            let mut topo = Topology::new();
            let b = make_box(&mut topo, x, y, z).unwrap();
            transform_solid(&mut topo, b, &boxf.matrix()).unwrap();
            let t = make_torus(&mut topo, major, minor, 32).unwrap();
            let (a, b) = if box_first { (b, t) } else { (t, b) };
            let s = boolean_with_context(&mut topo, op, a, b, &ctx)
                .unwrap()
                .solid;
            assert!(validate_solid(&topo, s).unwrap().is_valid());
            for actual in [
                mass_properties(&topo, s).unwrap().mass,
                solid_volume(&topo, s, minor / 100.0).unwrap(),
            ] {
                let error = (actual - want).abs();
                assert!(
                    error <= budget && error <= 3e-6 * want,
                    "major {major} {op:?} box first {box_first}: {actual} for {want}"
                );
            }
        }
    }
}

/// The first block cuts a folded band from the tube. A disjoint block at
/// the back cuts one disc. Treating all three loops as discs still paired
/// every edge, but left an open mesh and measured 349.87 instead of 351.60.
#[test]
fn winding_rims_and_an_independent_disc() {
    let case = chain_case();
    let t = case.torus;
    let back = Frame {
        origin: [0, 1, 2].map(|i| t.origin[i] - 6.0 * t.x[i] - 4.0 * t.y[i] - 2.0 * t.z[i]),
        ..t
    };
    let size = [2.1, 8.0, 4.0];
    let boxes = [(case.boxf, case.size), (back, size)];
    let want: f64 = boxes
        .iter()
        .map(|&(frame, dims)| {
            dims.iter().product::<f64>() - torus_in_box(t, case.major, case.minor, frame, dims)
        })
        .sum();
    let mut ctx = OperationContext::new().with_touching_results(true);
    ctx.fallback = FallbackPolicy::ExactOnly;
    for swap in [false, true] {
        let mut topo = Topology::new();
        let [a, b] = boxes.map(|(frame, [x, y, z])| {
            let block = make_box(&mut topo, x, y, z).unwrap();
            transform_solid(&mut topo, block, &frame.matrix()).unwrap();
            block
        });
        let (a, b) = if swap { (b, a) } else { (a, b) };
        let blank = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &ctx)
            .unwrap()
            .solid;
        let tool = make_torus(&mut topo, case.major, case.minor, 32).unwrap();
        transform_solid(&mut topo, tool, &t.matrix()).unwrap();
        let cut = boolean_with_context(&mut topo, BooleanOp::Cut, blank, tool, &ctx)
            .unwrap()
            .solid;
        assert!(validate_solid(&topo, cut).unwrap().is_valid());
        for got in [
            mass_properties(&topo, cut).unwrap().mass,
            solid_volume(&topo, cut, 0.01).unwrap(),
        ] {
            assert!((got - want).abs() < 5e-4, "{got} for {want}");
        }
        assert!(is_watertight(&tessellate_solid(&topo, cut, 0.01).unwrap()));
        let faces = remus_topology::explorer::solid_faces(&topo, cut).unwrap();
        let mut holes: Vec<_> = faces
            .iter()
            .filter_map(|&id| {
                let f = topo.face(id).unwrap();
                matches!(f.surface(), remus_topology::face::FaceSurface::Torus(_))
                    .then_some(f.inner_wires().len())
            })
            .collect();
        holes.compact_sort_unstable();
        assert_eq!(holes, [0, 1], "one disc and one two-rim band");
    }
}

/// The same mixed section with a third block entirely inside the tube.
/// Its centre lies on the generating circle and its half-diagonal is
/// sqrt(3)/4 of the tube radius. Neither remaining piece may be changed.
#[test]
fn winding_rims_do_not_restore_a_swallowed_block() {
    let case = chain_case();
    let t = case.torus;
    let at = |x: f64, y: f64, z: f64| Frame {
        origin: [0, 1, 2].map(|i| t.origin[i] + x * t.x[i] + y * t.y[i] + z * t.z[i]),
        ..t
    };
    let h = case.minor / 4.0;
    let angle = 65_f64.to_radians();
    let inside = at(
        case.major * angle.cos() - h,
        case.major * angle.sin() - h,
        -h,
    );
    let back = at(-6.0, -4.0, -2.0);
    let boxes = [(case.boxf, case.size), (back, [2.1, 8.0, 4.0])];
    let want: f64 = boxes
        .iter()
        .map(|&(frame, dims)| {
            dims.iter().product::<f64>() - torus_in_box(t, case.major, case.minor, frame, dims)
        })
        .sum();
    let exact = OperationContext::new()
        .with_touching_results(true)
        .with_fallback(FallbackPolicy::ExactOnly);
    let mut topo = Topology::new();
    let [a, b, cube] = [boxes[0], boxes[1], (inside, [2.0 * h; 3])].map(|(frame, [x, y, z])| {
        let block = make_box(&mut topo, x, y, z).unwrap();
        transform_solid(&mut topo, block, &frame.matrix()).unwrap();
        block
    });
    let pair = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &exact)
        .unwrap()
        .solid;
    let blank = boolean_with_context(&mut topo, BooleanOp::Fuse, pair, cube, &exact)
        .unwrap()
        .solid;
    let tool = make_torus(&mut topo, case.major, case.minor, 32).unwrap();
    transform_solid(&mut topo, tool, &t.matrix()).unwrap();
    // No exact containment certificate for the cube in this nonconvex tool.
    // The permissive path can resolve it, unless its mesh exceeds the limit.
    let refused = boolean_with_context(&mut topo, BooleanOp::Cut, blank, tool, &exact);
    assert!(matches!(
        refused,
        Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
    ));
    let fine =
        OperationContext::new().with_fallback(FallbackPolicy::AllowApproximate { budget: 0.001 });
    let limited = boolean_with_context(&mut topo, BooleanOp::Cut, blank, tool, &fine);
    assert!(
        matches!(&limited, Err(remus_operations::OperationsError::InvalidInput { reason }) if reason.contains("work limit")),
        "{limited:?}"
    );
    let permissive = OperationContext::new();
    let cut = boolean_with_context(&mut topo, BooleanOp::Cut, blank, tool, &permissive).unwrap();
    assert!(matches!(
        cut.quality,
        remus_operations::boolean::BooleanQuality::Approximate { .. }
    ));
    assert!(validate_solid(&topo, cut.solid).unwrap().is_valid());
    for got in [
        mass_properties(&topo, cut.solid).unwrap().mass,
        solid_volume(&topo, cut.solid, 0.01).unwrap(),
    ] {
        assert!((got - want).abs() < 5e-4, "{got} for {want}");
    }
    assert!(is_watertight(
        &tessellate_solid(&topo, cut.solid, 0.01).unwrap()
    ));
}

/// A body's mass, centre and inertia from its closed form: `along` its frame's
/// axes about its centre.
fn closed_form(mass: f64, center: V, frame: Frame, along: V) -> GProps {
    // `∫ (P − centre)_a (P − centre)_b` from the second moments along the axes.
    let half = 0.5 * (along[0] + along[1] + along[2]);
    let axes = [frame.x, frame.y, frame.z];
    let product = |a: usize, b: usize| -> f64 {
        (0..3)
            .map(|i| (half - along[i]) * axes[i][a] * axes[i][b])
            .sum()
    };
    let [xx, yy, zz] = [0, 1, 2].map(|a| product(a, a));
    GProps {
        mass,
        center: Point3::new(center[0], center[1], center[2]),
        inertia: [
            yy + zz,
            xx + zz,
            xx + yy,
            product(0, 1),
            product(0, 2),
            product(1, 2),
        ],
    }
}

/// How far two bodies' masses, centres and inertias are apart, each against
/// what the mass gives over `reach`.
fn apart(a: &GProps, b: &GProps, reach: f64) -> f64 {
    let turn = (0..6).map(|i| (a.inertia[i] - b.inertia[i]).abs() / (b.mass * reach * reach));
    turn.fold((a.mass - b.mass).abs() / b.mass, f64::max)
        .max((a.center - b.center).length() / reach)
}

/// Sections of a ring by the planes of a box are fitted splines on the tube.
/// Read by chords in the ring's chart they left the parts up to `1e-5` of the
/// ring short. On their own boundary the parts add up to the ring, the box
/// and both, in every moment, and to what the slices of the tube give. The
/// slab's rims run once round the tube each and were right before (a control).
#[test]
fn every_moment_of_the_parts_adds_up() {
    let mut worst = 0.0_f64;
    for case in split_rings() {
        let (t, b) = (case.torus, case.boxf);
        let (major, minor, size) = (case.major, case.minor, case.size);
        let whole = torus_volume(major, minor);
        let (r2, s2) = (major * major, minor * minor);
        let across = whole * (0.5 * r2 + 0.625 * s2);
        let ring = closed_form(
            whole,
            t.origin,
            t,
            [across, across, whole * (r2 + 0.75 * s2)],
        );
        let block = size.iter().product::<f64>();
        let middle = [0, 1, 2]
            .map(|i| b.origin[i] + 0.5 * (size[0] * b.x[i] + size[1] * b.y[i] + size[2] * b.z[i]));
        let [x, y, z] = size.map(|s| s * s);
        let turn = [y + z, x + z, x + y].map(|s| block * s / 12.0);
        let block = closed_form(block, middle, b, turn);
        let common = torus_in_box(t, major, minor, b, size);

        let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        let measure = |op, ring_first| {
            let mut topo = Topology::new();
            let x = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
            transform_solid(&mut topo, x, &b.matrix()).unwrap();
            let y = make_torus(&mut topo, major, minor, 32).unwrap();
            transform_solid(&mut topo, y, &t.matrix()).unwrap();
            let (x, y) = if ring_first { (y, x) } else { (x, y) };
            let out = boolean_with_context(&mut topo, op, x, y, &ctx)
                .unwrap_or_else(|error| panic!("{} {op:?} {ring_first}: {error}", case.name));
            mass_properties(&topo, out.solid)
                .unwrap_or_else(|error| panic!("{} {op:?} {ring_first}: {error}", case.name))
        };
        let shared = measure(BooleanOp::Intersect, false);
        let sum = |a: &GProps, b: &GProps| {
            let mut sum = a.clone();
            sum.add(b);
            sum
        };
        let reach = major + minor + size.iter().fold(0.0, |a: f64, s| a.max(*s));
        let both = sum(&ring, &block);
        let mut check = |what: &str, off: f64| {
            eprintln!("{} {what}: {off:.1e}", case.name);
            worst = worst.max(off);
        };
        check("shared", (shared.mass - common).abs() / whole);
        let less = measure(BooleanOp::Cut, true);
        check("ring", apart(&sum(&less, &shared), &ring, reach));
        let less = measure(BooleanOp::Cut, false);
        check("box", apart(&sum(&less, &shared), &block, reach));
        let fused = measure(BooleanOp::Fuse, false);
        check("both", apart(&sum(&fused, &shared), &both, reach));
    }
    assert!(worst < 1e-9, "{worst:e}");
}

/// A ring split by an edge, a corner and two parallel planes of a box, and by
/// an edge and a corner that stand inside the tube.
fn split_rings() -> Vec<Case> {
    let ring = |name: &str, lean: (V, f64), corner: V, size: V| {
        let [x, y, z] = rotation(lean.0, lean.1);
        Case {
            name: name.into(),
            torus: Frame {
                origin: [0.0; 3],
                x: [1.0, 0.0, 0.0],
                y: [0.0, 1.0, 0.0],
                z: [0.0, 0.0, 1.0],
            },
            major: 4.9925,
            minor: 1.1989,
            boxf: Frame {
                origin: [0, 1, 2].map(|i| corner[0] * x[i] + corner[1] * y[i] + corner[2] * z[i]),
                x,
                y,
                z,
            },
            size,
        }
    };
    let (some, more) = (([1.0, 2.0, 0.5], 0.4), ([-1.0, 1.0, 2.0], 0.9));
    let cube = [12.0; 3];
    vec![
        ring("edge", some, [0.4, 0.3, -6.0], cube),
        ring("corner", some, [0.4, 0.3, 0.2], cube),
        ring("slab", some, [-1.3, -8.0, -8.0], [1.9, 16.0, 16.0]),
        ring("edge in the tube", more, [4.0, -6.0, 0.3], cube),
        ring("corner in the tube", more, [3.2, 2.9, 0.1], cube),
        chain_case(),
    ]
}
