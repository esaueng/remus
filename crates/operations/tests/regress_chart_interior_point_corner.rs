//! A face split by curved sections whose region has a corner between dense
//! samples of its outline, so the chart arrangement found no interior point
//! for it and the exact boolean was refused as `ExactOnlyUnattainable` (the
//! conformance suite's `extrusions-50dde665c4e6c647`, `moved a ∩ moved b`).
//!
//! The chart arrangement ranks interior candidates on an outline thinned to
//! at most 256 vertices by a fixed stride. A region whose outline is a long
//! run of section samples closed by a few straight edges lost a corner to the
//! stride: the thinned outline read a chord across the corner, and every
//! ranked candidate climbed into the cut-off corner, a point on the boundary
//! the exact clearance check rejects. Vertices where the outline turns now
//! survive the thinning, and the rest of the ranking grid is tried after the
//! refined candidates.
//!
//! The scene is the suite's: a star prism and a thin cylinder through it,
//! placed as built and moved together by a rigid motion (the suite's frames,
//! bit for bit). Every operation is held to strict validation, a closed
//! edge-manifold display mesh, its volume against an independent slice
//! integral (inclusion–exclusion for union and differences), and ray-cast
//! material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::OnceLock;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::builder::wire_plane;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::Wire;
use remus_topology::{OrientedEdge, Topology};

/// The star profile, counter-clockwise, star-shaped about the origin; the
/// prism's height; the cylinder's radius, height and frame
/// `(origin; x, y, z)` relative to the prism's; and the suite's frames of
/// both after its rigid motion.
const STAR: [[f64; 2]; 10] = [
    [3.296_996_279_621_875, 1.085_949_670_592_760_5],
    [1.110_814_346_652_344_8, 1.541_917_961_459_202],
    [-0.013_971_629_791_684_434, 3.471_206_699_184_302],
    [-1.123_190_614_127_234_8, 1.532_926_076_800_725_1],
    [-3.305_631_221_711_366_6, 1.059_374_051_479_471_2],
    [-1.804_984_322_027_844, -0.594_517_543_755_322],
    [-2.029_020_819_498_780_4, -2.816_477_528_570_308],
    [0.007_648_953_953_341_328, -1.900_358_125_749_617],
    [2.051_627_391_379_954_5, -2.800_052_892_686_225],
    [1.809_711_635_549_391_9, -0.579_968_368_754_988_3],
];
const PRISM_H: f64 = 11.149_997_932_112_594;
const PIN_R: f64 = 0.682_373_836_400_88;
const PIN_H: f64 = 12.0;
const PIN: [[f64; 3]; 4] = [
    [
        -1.407_141_855_440_245,
        2.360_137_563_138_559_7,
        0.241_172_714_505_674_8,
    ],
    [
        0.972_110_416_091_771_1,
        0.094_898_009_032_554_27,
        -0.214_466_097_105_209_14,
    ],
    [0.0, 0.914_475_379_760_956_5, 0.404_641_544_840_682_93],
    [
        0.234_523_642_573_374_16,
        -0.393_356_260_523_093_3,
        0.888_971_041_925_103_8,
    ],
];
const MOVED_PRISM: [[f64; 3]; 4] = [
    [
        24.385_374_941_775_723,
        48.377_304_014_361_46,
        17.423_435_492_712_03,
    ],
    [
        -0.796_622_334_733_264_6,
        -0.588_244_613_286_329,
        -0.139_144_280_312_703_15,
    ],
    [
        -0.517_459_786_909_281,
        0.544_646_282_311_696_3,
        0.659_996_815_216_444_5,
    ],
    [
        -0.312_455_156_359_955_74,
        0.597_769_773_494_499_4,
        -0.738_270_325_260_612_6,
    ],
];
const MOVED_PIN: [[f64; 3]; 4] = [
    [
        24.209_703_633_238_533,
        50.634_653_539_384_62,
        18.998_863_850_247_204,
    ],
    [
        -0.756_499_734_912_734_9,
        -0.648_354_218_255_983_9,
        0.085_702_734_767_532_22,
    ],
    [
        -0.599_636_572_307_818,
        0.739_948_100_458_261,
        0.304_815_993_312_592_1,
    ],
    [
        -0.261_044_310_851_420_6,
        0.179_202_724_024_728_92,
        -0.948_547_442_922_189_4,
    ],
];

/// The identity frame.
const IDENTITY: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
];

fn frame_matrix([o, x, y, z]: [[f64; 3]; 4], s: f64) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], o[0] * s],
        [x[1], y[1], z[1], o[1] * s],
        [x[2], y[2], z[2], o[2] * s],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// The prism and the cylinder at scale `s`, built as the suite's adapter
/// builds them: the profile drawn in the prism's frame (`o + u x + v y`) and
/// extruded along its `z`, the cylinder placed by its frame.
fn operands(topo: &mut Topology, s: f64, moved: bool) -> (SolidId, SolidId) {
    let (prism_frame, pin_frame) = if moved {
        (MOVED_PRISM, MOVED_PIN)
    } else {
        (IDENTITY, PIN)
    };
    let [o, x, y, z] = prism_frame;
    let (o, x, y) = (
        Point3::new(o[0] * s, o[1] * s, o[2] * s),
        Vec3::new(x[0], x[1], x[2]),
        Vec3::new(y[0], y[1], y[2]),
    );
    let verts: Vec<_> = STAR
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(o + x * (p[0] * s) + y * (p[1] * s), 1e-7)))
        .collect();
    let n = verts.len();
    let edges = (0..n)
        .map(|i| {
            let e = Edge::with_tolerance(verts[i], verts[(i + 1) % n], EdgeCurve::Line, None);
            OrientedEdge::new(topo.add_edge(e), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    let prism =
        extrude_preserving_curves(topo, face, Vec3::new(z[0], z[1], z[2]), PRISM_H * s).unwrap();
    let pin = make_cylinder(topo, PIN_R * s, PIN_H * s).unwrap();
    transform_solid(topo, pin, &frame_matrix(pin_frame, s)).unwrap();
    (prism, pin)
}

fn exact_only() -> OperationContext {
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    ctx.with_touching_results(true)
}

// ---------------------------------------------------------------------------
// Independent oracles, in the prism's frame at unit scale.
// ---------------------------------------------------------------------------

fn shoelace(poly: &[[f64; 2]]) -> f64 {
    (0..poly.len())
        .map(|i| {
            let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
            a[0].mul_add(b[1], -(a[1] * b[0]))
        })
        .sum::<f64>()
        / 2.0
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

/// Clip a polygon to the half-plane `a x + b y + c >= 0`.
fn clip(poly: &[[f64; 2]], (a, b, c): (f64, f64, f64)) -> Vec<[f64; 2]> {
    let side = |p: [f64; 2]| a.mul_add(p[0], b.mul_add(p[1], c));
    let mut out = Vec::with_capacity(poly.len() + 2);
    for i in 0..poly.len() {
        let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
        let (sp, sq) = (side(p), side(q));
        if sp >= 0.0 {
            out.push(p);
        }
        if (sp >= 0.0) != (sq >= 0.0) {
            let t = sp / (sp - sq);
            out.push([t.mul_add(q[0] - p[0], p[0]), t.mul_add(q[1] - p[1], p[1])]);
        }
    }
    out
}

/// The area of the star ∩ the cylinder's slice at height `z`: the ellipse
/// the wall cuts (sampled at `n` points exactly on the wall), clipped to the
/// strip between the caps, then to each triangle of the star's fan about the
/// origin.
fn slice_area(z: f64, n: u32) -> f64 {
    let [o, x, y, w] = PIN;
    let ellipse: Vec<[f64; 2]> = (0..n)
        .map(|k| {
            let (sn, cs) = (std::f64::consts::TAU * f64::from(k) / f64::from(n)).sin_cos();
            let radial = [
                PIN_R * cs.mul_add(x[0], sn * y[0]),
                PIN_R * cs.mul_add(x[1], sn * y[1]),
                PIN_R * cs.mul_add(x[2], sn * y[2]),
            ];
            let t = (z - o[2] - radial[2]) / w[2];
            [
                t.mul_add(w[0], o[0] + radial[0]),
                t.mul_add(w[1], o[1] + radial[1]),
            ]
        })
        .collect();
    // `t = ((x, y, z) − o)·w` is affine in `(x, y)`: keep `0 ≤ t ≤ PIN_H`.
    let c0 = z.mul_add(w[2], -dot(o, w));
    let region = clip(&ellipse, (w[0], w[1], c0));
    let region = clip(&region, (-w[0], -w[1], PIN_H - c0));
    let mut total = 0.0;
    for i in 0..STAR.len() {
        let (a, b) = (STAR[i], STAR[(i + 1) % STAR.len()]);
        let mut piece = region.clone();
        for (p, q) in [([0.0, 0.0], a), (a, b), (b, [0.0, 0.0])] {
            let (ex, ey) = (q[0] - p[0], q[1] - p[1]);
            piece = clip(&piece, (-ey, ex, ey.mul_add(p[0], -(ex * p[1]))));
            if piece.is_empty() {
                break;
            }
        }
        total += shoelace(&piece).abs();
    }
    total
}

/// The unit prism ∩ cylinder by Simpson's rule over `z`, split where the
/// cylinder's caps start and stop cutting the slices.
fn intersection_volume(n_z: u32, n_theta: u32) -> f64 {
    let [o, _, _, w] = PIN;
    let reach = PIN_R * w[2].mul_add(-w[2], 1.0).sqrt();
    let mut breaks = vec![0.0, PRISM_H];
    for zc in [o[2], PIN_H.mul_add(w[2], o[2])] {
        for b in [zc - reach, zc + reach] {
            if b > 0.0 && b < PRISM_H {
                breaks.push(b);
            }
        }
    }
    breaks.compact_sort_by(f64::total_cmp);
    let mut v = 0.0;
    for pair in breaks.windows(2) {
        let (lo, hi) = (pair[0], pair[1]);
        let h = (hi - lo) / f64::from(2 * n_z);
        let mut sum = slice_area(lo, n_theta) + slice_area(hi, n_theta);
        for k in 1..2 * n_z {
            let weight = if k % 2 == 1 { 4.0 } else { 2.0 };
            sum += weight * slice_area(h.mul_add(f64::from(k), lo), n_theta);
        }
        v += sum * h / 3.0;
    }
    v
}

/// The common volume: the wall's sampled ellipse is inscribed, its area
/// short by a term in `1 / n²`, so it is extrapolated from two samplings
/// (Richardson); the `z` rule at half its steps agrees within `1e-6`.
fn common_volume() -> f64 {
    static COMMON: OnceLock<f64> = OnceLock::new();
    *COMMON.get_or_init(|| {
        let (fine, coarse) = (
            intersection_volume(400, 2048),
            intersection_volume(400, 1024),
        );
        let half_z = intersection_volume(200, 2048);
        assert!((fine - half_z).abs() < 1e-6 * fine, "{fine} vs {half_z}");
        fine + (fine - coarse) / 3.0
    })
}

/// Signed gap of the unit star prism (negative inside).
fn prism_gap(p: [f64; 3]) -> f64 {
    let mut inside = false;
    let mut dist = f64::MAX;
    for i in 0..STAR.len() {
        let (a, b) = (STAR[i], STAR[(i + 1) % STAR.len()]);
        if (a[1] > p[1]) != (b[1] > p[1])
            && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]
        {
            inside = !inside;
        }
        let (ex, ey) = (b[0] - a[0], b[1] - a[1]);
        let t = ((p[0] - a[0]).mul_add(ex, (p[1] - a[1]) * ey) / ex.mul_add(ex, ey * ey))
            .clamp(0.0, 1.0);
        dist = dist.min((p[0] - a[0] - t * ex).hypot(p[1] - a[1] - t * ey));
    }
    let planar = if inside { -dist } else { dist };
    planar.max(-p[2]).max(p[2] - PRISM_H)
}

/// Signed gap of the unit cylinder (negative inside).
fn pin_gap(p: [f64; 3]) -> f64 {
    let [o, x, y, w] = PIN;
    let q = [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
    let t = dot(q, w);
    (dot(q, x).hypot(dot(q, y)) - PIN_R).max(-t).max(t - PIN_H)
}

/// Strict validation, a closed edge-manifold mesh, the volume and ray-cast
/// probes of `body`, a result in the scene at scale `s`.
fn check(
    topo: &Topology,
    body: SolidId,
    (s, moved): (f64, bool),
    want: f64,
    gap: &dyn Fn([f64; 3]) -> f64,
    what: &str,
) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.02 * s, DEFAULT_ANGULAR_TOL).unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
    let got = solid_volume(topo, body, 1e-3 * s).unwrap();
    let want = want * s.powi(3);
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "{what}: volume {got}, slice integral {want}"
    );
    let [o, x, y, z] = if moved { MOVED_PRISM } else { IDENTITY };
    let world = |p: [f64; 3]| {
        let c = |i: usize| (o[i] + p[0] * x[i] + p[1] * y[i] + p[2] * z[i]) * s;
        Point3::new(c(0), c(1), c(2))
    };
    let n = [16_u32, 16, 24];
    let (lo, hi): ([f64; 3], [f64; 3]) = ([-4.0, -4.0, -1.0], [4.0, 4.0, 13.0]);
    let mut read = 0;
    for i in 0..=n[0] {
        for j in 0..=n[1] {
            for k in 0..=n[2] {
                let p = [
                    (hi[0] - lo[0]).mul_add(f64::from(i) / f64::from(n[0]), lo[0]),
                    (hi[1] - lo[1]).mul_add(f64::from(j) / f64::from(n[1]), lo[1]),
                    (hi[2] - lo[2]).mul_add(f64::from(k) / f64::from(n[2]), lo[2]),
                ];
                let g = gap(p);
                if g.abs() < 0.05 {
                    continue;
                }
                let want = if g < 0.0 {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                let got =
                    classify_point(topo, body, world(p), &ClassifyOptions::default()).unwrap();
                assert_eq!(got, want, "{what}: probe {p:?}");
                read += 1;
            }
        }
    }
    assert!(read > 5000, "{what}: only {read} probes read");
}

/// An operation, whether the pin is the first operand, the result's volume
/// in the unit scene and its signed gap there.
type Case<'a> = (BooleanOp, bool, f64, &'a dyn Fn([f64; 3]) -> f64);

/// Every operation of the scene at scale `s`, as built or moved.
fn check_scene(s: f64, moved: bool) {
    let common = common_volume();
    let prism = shoelace(&STAR) * PRISM_H;
    let pin = std::f64::consts::PI * PIN_R * PIN_R * PIN_H;
    let cases: [Case; 4] = [
        (BooleanOp::Intersect, false, common, &|p| {
            prism_gap(p).max(pin_gap(p))
        }),
        (BooleanOp::Fuse, false, prism + pin - common, &|p| {
            prism_gap(p).min(pin_gap(p))
        }),
        (BooleanOp::Cut, false, prism - common, &|p| {
            prism_gap(p).max(-pin_gap(p))
        }),
        (BooleanOp::Cut, true, pin - common, &|p| {
            pin_gap(p).max(-prism_gap(p))
        }),
    ];
    for (op, pin_first, want, gap) in cases {
        let what = format!(
            "{op:?}{} at scale {s}{}",
            if pin_first { " (pin first)" } else { "" },
            if moved { ", moved" } else { "" }
        );
        let mut topo = Topology::new();
        let (a, b) = operands(&mut topo, s, moved);
        let (a, b) = if pin_first { (b, a) } else { (a, b) };
        let out = boolean_with_context(&mut topo, op, a, b, &exact_only())
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(out.quality, BooleanQuality::Exact, "{what}");
        check(&topo, out.solid, (s, moved), want, gap, &what);
    }
}

/// The suite's `moved a ∩ moved b`, with the union and both differences, at
/// three scales: the moved star face's split had a region whose corner lay
/// between dense samples of the pin's section.
#[test]
fn star_prism_and_pin_moved_together() {
    for s in [1.0, 0.1, 10.0] {
        check_scene(s, true);
    }
}

/// Control: the same operands as built.
#[test]
fn star_prism_and_pin_as_built() {
    for s in [1.0, 0.1, 10.0] {
        check_scene(s, false);
    }
}
