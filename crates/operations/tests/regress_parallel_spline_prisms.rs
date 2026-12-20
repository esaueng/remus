//! Booleans of two prisms extruded from closed cubic spline profiles along
//! parallel axes (`extrude_preserving_curves`: one ruled NURBS wall per
//! Bézier span), the second profile turned or shifted and lifted.
//!
//! Every such operation was refused as `ExactOnlyUnattainable` in both
//! orders: phase EF's sampler missed where a cap's spline edges cross the
//! other prism's walls, and phase FF marched each pair of walls and each cap
//! against the other prism's walls on its own. Walls with parallel rulings
//! now meet along exact rulings over their profiles' certified crossings,
//! and a cap meets a wall in the wall's profile at the cap's height cut at
//! those crossings to the cap's own material.
//!
//! The two prisms of a benchmark seed's turned and shifted cases, a
//! constructed blob turned and shifted at three scales and far from the
//! origin, and a spline prism against a box, each in both operand orders,
//! are held to an independent oracle: the area of the profiles' overlap by
//! Green's theorem over the exact boundary of `A ∩ B` (each profile's Bézier
//! pieces cut at their crossings, found from chord crossings refined by
//! Newton, and integrated by Gauss–Legendre, exact on cubics), times the
//! prisms' common height, with `|A ∪ B| = |A| + |B| − |A ∩ B|` and
//! `|A ∖ B| = |A| − |A ∩ B|`, every volume within the error control of
//! `solid_volume` (1e-8 of the operands); strict validation, a closed
//! edge-manifold display mesh and ray-cast material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// Which material an operation keeps, from a point's side of each operand.
type Keep = fn(bool, bool) -> bool;

/// Profile control points of a benchmark seed's turned pair: a closed
/// uniform cubic, its first three points repeated at the end.
const TURN_A: &[[f64; 2]] = &[
    [2.801_860_663_413_204_4, 0.0],
    [2.567_943_937_734_215_3, 1.482_603_123_714_716_4],
    [1.379_755_753_407_181_8, 2.389_807_066_936_713_3],
    [1.707_513_984_222_268_5e-16, 2.788_581_957_526_212_7],
    [-1.478_020_647_694_243_7, 2.560_006_856_442_291_3],
    [-1.682_133_032_855_744, 0.971_179_959_332_025_3],
    [-2.790_185_857_661_741_3, 3.416_992_179_611_664e-16],
    [-2.179_280_367_485_408, -1.258_208_106_807_366],
    [-1.151_009_952_895_204_2, -1.993_607_718_431_951_6],
    [-4.884_311_554_764_415e-16, -2.658_895_369_214_516],
    [1.270_143_525_842_360_6, -2.199_953_119_663_641_5],
    [2.157_623_321_111_984, -1.245_704_405_253_82],
    [2.801_860_663_413_204_4, 0.0],
    [2.567_943_937_734_215_3, 1.482_603_123_714_716_4],
    [1.379_755_753_407_181_8, 2.389_807_066_936_713_3],
];
const TURN_B: &[[f64; 2]] = &[
    [2.787_863_030_624_791, 0.279_719_322_996_888_8],
    [2.407_101_578_874_299, 1.731_562_900_611_871_3],
    [1.134_280_117_087_439_3, 2.515_613_716_813_649],
    [-0.278_393_664_419_541_9, 2.774_650_662_957_732_5],
    [-1.726_210_931_940_638, 2.399_661_634_166_511],
    [-1.770_685_587_762_267_1, 0.798_395_016_845_428_7],
    [-2.776_246_550_273_273_6, -0.278_553_787_250_031_8],
    [-2.042_781_828_801_291_3, -1.469_487_311_977_332],
    [-0.946_231_027_422_643, -2.098_557_239_962_246_5],
    [0.265_446_609_215_114_26, -2.645_611_967_406_898],
    [1.483_426_935_112_936_3, -2.062_159_749_665_019],
    [2.271_207_118_515_926, -1.024_078_163_949_250_9],
    [2.787_863_030_624_791, 0.279_719_322_996_888_8],
    [2.407_101_578_874_299, 1.731_562_900_611_871_3],
    [1.134_280_117_087_439_3, 2.515_613_716_813_649],
];
const TURN_HEIGHT: f64 = 5.913_208_355_872_665;
const TURN_LIFT: f64 = 1.751_749_848_883_579_2;

/// The same seed's shifted pair.
const SHIFT_A: &[[f64; 2]] = &[
    [5.751_749_559_795_825, 0.0],
    [4.370_172_054_891_742, 3.175_115_852_579_428_7],
    [1.816_920_805_268_128_5, 5.591_907_250_724_923],
    [-1.881_817_905_881_669_8, 5.791_639_988_893_627],
    [-3.712_562_356_666_698, 2.697_334_439_990_164],
    [-5.907_517_746_040_329, 7.234_622_698_594_476e-16],
    [-3.732_132_792_417_367_7, -2.711_553_193_854_620_2],
    [-1.739_106_021_708_854_8, -5.352_417_972_415_688],
    [1.569_635_757_649_722_2, -4.830_842_130_680_16],
    [3.566_769_143_280_332_3, -2.591_409_470_170_409_3],
    [5.751_749_559_795_825, 0.0],
    [4.370_172_054_891_742, 3.175_115_852_579_428_7],
    [1.816_920_805_268_128_5, 5.591_907_250_724_923],
];
const SHIFT_B: &[[f64; 2]] = &[
    [5.889_003_868_496_180_5, 0.509_452_747_278_847_8],
    [4.507_426_363_592_097_5, 3.684_568_599_858_276_4],
    [1.954_175_113_968_484_2, 6.101_359_998_003_771],
    [-1.744_563_597_181_314, 6.301_092_736_172_476],
    [-3.575_308_047_966_342, 3.206_787_187_269_011_7],
    [-5.770_263_437_339_974, 0.509_452_747_278_848_6],
    [-3.594_878_483_717_012, -2.202_100_446_575_772_5],
    [-1.601_851_713_008_499, -4.842_965_225_136_84],
    [1.706_890_066_350_078, -4.321_389_383_401_311_5],
    [3.704_023_451_980_688_3, -2.081_956_722_891_561_6],
    [5.889_003_868_496_180_5, 0.509_452_747_278_847_8],
    [4.507_426_363_592_097_5, 3.684_568_599_858_276_4],
    [1.954_175_113_968_484_2, 6.101_359_998_003_771],
];
const SHIFT_HEIGHT: f64 = 4.679_793_529_748_888;
const SHIFT_LIFT: f64 = 0.929_247_845_189_983_5;

/// A second seed's pair, the second profile turned by only 0.01 rad and
/// standing below the first.
const SMALL_TURN_A: &[[f64; 2]] = &[
    [3.140_094_544_517_889_4, 0.0],
    [2.389_860_079_401_794, 1.535_869_813_923_942],
    [1.376_352_876_984_942_5, 3.013_792_411_489_133_5],
    [-0.454_539_394_960_934_9, 3.161_390_932_742_787],
    [-2.338_932_594_938_956_6, 2.699_272_106_939_47],
    [-3.012_291_715_528_385_7, 0.884_488_652_137_896],
    [-3.699_883_759_089_994_7, -1.086_383_892_461_214_8],
    [-2.778_044_167_234_962_3, -3.206_033_875_747_037_7],
    [-0.617_502_303_476_124_9, -4.294_822_857_598_472],
    [1.581_694_135_861_133, -3.463_427_049_607_789],
    [2.662_651_351_150_616, -1.711_182_119_189_031_5],
    [3.140_094_544_517_889_4, 0.0],
    [2.389_860_079_401_794, 1.535_869_813_923_942],
    [1.376_352_876_984_942_5, 3.013_792_411_489_133_5],
];
const SMALL_TURN_B: &[[f64; 2]] = &[
    [3.139_937_541_099_032, 0.031_400_422_098_704_88],
    [2.374_382_145_231_378_7, 1.559_691_223_559_185_5],
    [1.346_146_638_095_904, 3.027_405_022_503_151_7],
    [-0.486_130_050_612_151_2, 3.156_687_546_319_969],
    [-2.365_807_920_476_721_3, 2.675_748_208_329_576_3],
    [-3.020_985_841_305_067, 0.854_322_012_964_649_9],
    [-3.688_835_108_582_117_6, -1.123_327_794_665_940_1],
    [-2.745_845_461_762_952, -3.233_653_554_056_396_7],
    [-0.574_523_915_842_488_7, -4.300_783_038_363_320_5],
    [1.616_248_745_074_499_3, -3.447_437_201_954_158],
    [2.679_629_755_688_789_6, -1.684_470_491_057_562_3],
    [3.139_937_541_099_032, 0.031_400_422_098_704_88],
    [2.374_382_145_231_378_7, 1.559_691_223_559_185_5],
    [1.346_146_638_095_904, 3.027_405_022_503_151_7],
];
const SMALL_TURN_HEIGHT: f64 = 5.223_149_433_776_643;
const SMALL_TURN_LIFT: f64 = -1.785_013_261_413_187_3;

/// A constructed irregular blob (eight points, closed by repetition).
const BLOB: &[[f64; 2]] = &[
    [3.0, 0.2],
    [2.1, 2.4],
    [0.3, 2.9],
    [-1.9, 2.2],
    [-3.1, 0.1],
    [-2.0, -2.3],
    [0.4, -2.7],
    [2.4, -1.8],
    [3.0, 0.2],
    [2.1, 2.4],
    [0.3, 2.9],
];

/// Samples per profile for the point-membership reads.
const SAMPLES: usize = 6000;

/// A placement: uniform scale, a rigid turn onto the frame `axes` (the
/// images of x, y and z, orthonormal), then a translation.
#[derive(Clone, Copy)]
struct Place {
    scale: f64,
    axes: [[f64; 3]; 3],
    at: [f64; 3],
}

/// The axes of the unturned frame.
const IDENTITY: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

impl Place {
    fn point(self, x: f64, y: f64, z: f64) -> Point3 {
        let [u, v, w] = self.axes;
        let at = |k: usize| (x * u[k] + y * v[k] + z * w[k]) * self.scale + self.at[k];
        Point3::new(at(0), at(1), at(2))
    }

    /// The direction the prisms rise along.
    fn rise(self) -> Vec3 {
        let w = self.axes[2];
        Vec3::new(w[0], w[1], w[2])
    }
}

/// The frame turned by `angle` about the unit `axis` (Rodrigues).
fn turned(axis: [f64; 3], angle: f64) -> [[f64; 3]; 3] {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let k = [axis[0] / n, axis[1] / n, axis[2] / n];
    let (s, c) = angle.sin_cos();
    let image = |e: [f64; 3]| {
        let dot = k[0] * e[0] + k[1] * e[1] + k[2] * e[2];
        let cross = [
            k[1] * e[2] - k[2] * e[1],
            k[2] * e[0] - k[0] * e[2],
            k[0] * e[1] - k[1] * e[0],
        ];
        [0, 1, 2].map(|i| e[i] * c + cross[i] * s + k[i] * dot * (1.0 - c))
    };
    IDENTITY.map(image)
}

/// `ctrl` turned by `turn` about the origin and moved by `shift`.
fn moved(ctrl: &[[f64; 2]], turn: f64, shift: [f64; 2]) -> Vec<[f64; 2]> {
    let (s, c) = turn.sin_cos();
    ctrl.iter()
        .map(|p| {
            [
                c * p[0] - s * p[1] + shift[0],
                s * p[0] + c * p[1] + shift[1],
            ]
        })
        .collect()
}

/// The closed uniform cubic over `ctrl` in the unplaced frame.
fn profile_curve(ctrl: &[[f64; 2]]) -> NurbsCurve {
    let n = ctrl.len();
    #[allow(clippy::cast_precision_loss)]
    let knots = (0..n + 4).map(|k| k as f64).collect();
    let points = ctrl.iter().map(|p| Point3::new(p[0], p[1], 0.0)).collect();
    NurbsCurve::new(3, knots, points, vec![1.0; n]).unwrap()
}

/// A prism over the profile `ctrl`, one edge per Bézier span, from `z0`
/// up `h`, placed.
fn prism(topo: &mut Topology, ctrl: &[[f64; 2]], z0: f64, h: f64, place: Place) -> SolidId {
    let n = ctrl.len();
    #[allow(clippy::cast_precision_loss)]
    let knots = (0..n + 4).map(|k| k as f64).collect();
    let points = ctrl.iter().map(|p| place.point(p[0], p[1], z0)).collect();
    let curve = NurbsCurve::new(3, knots, points, vec![1.0; n]).unwrap();
    let spans = curve_to_bezier_segments(&curve).unwrap();
    let vertices: Vec<_> = spans
        .iter()
        .map(|c| topo.add_vertex(Vertex::new(c.evaluate(c.domain().0), 1e-7)))
        .collect();
    let m = vertices.len();
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, c)| {
            let domain = c.domain();
            let mut edge = Edge::with_tolerance(
                vertices[i],
                vertices[(i + 1) % m],
                EdgeCurve::NurbsCurve(c),
                Some(1e-7),
            );
            edge.set_trim(Some(domain));
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    remus_operations::extrude::extrude_preserving_curves(topo, face, place.rise(), h * place.scale)
        .unwrap()
}

/// A closed boundary as polynomial or rational pieces, each over its own
/// domain, run in order.
fn profile_pieces(ctrl: &[[f64; 2]]) -> Vec<NurbsCurve> {
    curve_to_bezier_segments(&profile_curve(ctrl)).unwrap()
}

/// The outline of an axis-aligned rectangle as four straight pieces.
fn rectangle_pieces(rect: [[f64; 2]; 4]) -> Vec<NurbsCurve> {
    (0..4)
        .map(|k| {
            let (p, q) = (rect[k], rect[(k + 1) % 4]);
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![Point3::new(p[0], p[1], 0.0), Point3::new(q[0], q[1], 0.0)],
                vec![1.0, 1.0],
            )
            .unwrap()
        })
        .collect()
}

/// `½ ∮ (x dy − y dx)` over `piece` from `a` to `b` by five-point
/// Gauss–Legendre: exact up to rounding for a polynomial piece of degree up
/// to three.
fn green(piece: &NurbsCurve, a: f64, b: f64) -> f64 {
    const NODES: [(f64, f64); 5] = [
        (0.0, 0.568_888_888_888_888_9),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    NODES
        .iter()
        .map(|&(x, w)| {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let d = piece.derivatives(t, 1);
            0.5 * w * 0.5 * (b - a) * (d[0].x() * d[1].y() - d[0].y() * d[1].x())
        })
        .sum()
}

/// Signed area of a closed boundary.
fn enclosed(pieces: &[NurbsCurve]) -> f64 {
    pieces
        .iter()
        .map(|c| {
            let (a, b) = c.domain();
            green(c, a, b)
        })
        .sum()
}

/// Area enclosed by the exact profile (Green's theorem, exact for cubics).
fn profile_area(ctrl: &[[f64; 2]]) -> f64 {
    enclosed(&profile_pieces(ctrl)).abs()
}

/// Every crossing of two pieces, as parameters on each: crossings of their
/// 64-chord polylines refined by Newton's method on the curves themselves.
fn piece_crossings(p: &NurbsCurve, q: &NurbsCurve) -> Vec<(f64, f64)> {
    const CHORDS: usize = 64;
    let samples = |c: &NurbsCurve| -> Vec<(f64, [f64; 2])> {
        let (a, b) = c.domain();
        (0..=CHORDS)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let t = a + (b - a) * i as f64 / CHORDS as f64;
                let x = c.evaluate(t);
                (t, [x.x(), x.y()])
            })
            .collect()
    };
    let (sp, sq) = (samples(p), samples(q));
    let mut out: Vec<(f64, f64)> = Vec::new();
    for wp in sp.windows(2) {
        for wq in sq.windows(2) {
            let (a, b, c, d) = (wp[0].1, wp[1].1, wq[0].1, wq[1].1);
            let r = [b[0] - a[0], b[1] - a[1]];
            let s = [d[0] - c[0], d[1] - c[1]];
            let den = r[0] * s[1] - r[1] * s[0];
            if den == 0.0 {
                continue;
            }
            let w = [c[0] - a[0], c[1] - a[1]];
            let u = (w[0] * s[1] - w[1] * s[0]) / den;
            let v = (w[0] * r[1] - w[1] * r[0]) / den;
            if !((-1e-9..=1.0 + 1e-9).contains(&u) && (-1e-9..=1.0 + 1e-9).contains(&v)) {
                continue;
            }
            let (mut t, mut sv) = (
                wp[0].0 + u * (wp[1].0 - wp[0].0),
                wq[0].0 + v * (wq[1].0 - wq[0].0),
            );
            for _ in 0..40 {
                let dp = p.derivatives(t, 1);
                let dq = q.derivatives(sv, 1);
                let f = [dp[0].x() - dq[0].x(), dp[0].y() - dq[0].y()];
                // Solve dp dt − dq ds = −f.
                let det = -dp[1].x() * dq[1].y() + dp[1].y() * dq[1].x();
                t += (f[0] * dq[1].y() - f[1] * dq[1].x()) / det;
                sv += (f[0] * dp[1].y() - f[1] * dp[1].x()) / det;
            }
            let (pa, pb) = p.domain();
            let (qa, qb) = q.domain();
            if t < pa - 1e-12 || t > pb + 1e-12 || sv < qa - 1e-12 || sv > qb + 1e-12 {
                continue;
            }
            if !out
                .iter()
                .any(|&(t0, s0)| (t0 - t).abs() < 1e-9 && (s0 - sv).abs() < 1e-9)
            {
                out.push((t, sv));
            }
        }
    }
    out
}

/// Area of the overlap of the regions two closed boundaries enclose: by
/// Green's theorem over the boundary of `P ∩ Q`, the stretches of each
/// boundary inside the other, cut at the curves' crossings; each stretch is
/// read in or out at its middle against the other's dense `ring`.
fn overlap_area(
    (p, p_ring): (&[NurbsCurve], &[[f64; 2]]),
    (q, q_ring): (&[NurbsCurve], &[[f64; 2]]),
) -> f64 {
    let mut cuts_p: Vec<Vec<f64>> = p.iter().map(|c| vec![c.domain().0, c.domain().1]).collect();
    let mut cuts_q: Vec<Vec<f64>> = q.iter().map(|c| vec![c.domain().0, c.domain().1]).collect();
    for (i, cp) in p.iter().enumerate() {
        for (j, cq) in q.iter().enumerate() {
            for (t, s) in piece_crossings(cp, cq) {
                cuts_p[i].push(t);
                cuts_q[j].push(s);
            }
        }
    }
    let part = |pieces: &[NurbsCurve], cuts: &mut [Vec<f64>], other: &[[f64; 2]]| -> f64 {
        let sign = enclosed(pieces).signum();
        let mut sum = 0.0;
        for (piece, cuts) in pieces.iter().zip(cuts.iter_mut()) {
            cuts.compact_sort_by(f64::total_cmp);
            for w in cuts.windows(2) {
                if w[1] - w[0] < 1e-12 {
                    continue;
                }
                let mid = piece.evaluate(0.5 * (w[0] + w[1]));
                let mid = [mid.x(), mid.y()];
                assert!(
                    distance(other, mid) > 1e-6,
                    "overlap oracle: stretch middle {mid:?} on the other boundary"
                );
                if inside(other, mid) {
                    sum += sign * green(piece, w[0], w[1]);
                }
            }
        }
        sum
    };
    part(p, &mut cuts_p, q_ring) + part(q, &mut cuts_q, p_ring)
}

/// The profile sampled densely (for point membership only), the way it runs.
fn ring(ctrl: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let curve = profile_curve(ctrl);
    let (a, b) = curve.domain();
    #[allow(clippy::cast_precision_loss)]
    (0..SAMPLES)
        .map(|i| {
            let p = curve.evaluate(a + (b - a) * i as f64 / SAMPLES as f64);
            [p.x(), p.y()]
        })
        .collect()
}

fn inside(ring: &[[f64; 2]], p: [f64; 2]) -> bool {
    let n = ring.len();
    let mut odd = false;
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > p[0] {
                odd = !odd;
            }
        }
    }
    odd
}

fn distance(ring: &[[f64; 2]], p: [f64; 2]) -> f64 {
    let n = ring.len();
    (0..n)
        .map(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let t =
                (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
            (p[0] - a[0] - t * dx).hypot(p[1] - a[1] - t * dy)
        })
        .fold(f64::INFINITY, f64::min)
}

/// One pair of prisms: profiles, heights and the lift of the second.
struct Pair {
    name: &'static str,
    a: Vec<[f64; 2]>,
    b: Vec<[f64; 2]>,
    height: f64,
    lift: f64,
}

fn pairs() -> Vec<Pair> {
    vec![
        Pair {
            name: "seed turn",
            a: TURN_A.to_vec(),
            b: TURN_B.to_vec(),
            height: TURN_HEIGHT,
            lift: TURN_LIFT,
        },
        Pair {
            name: "seed shift",
            a: SHIFT_A.to_vec(),
            b: SHIFT_B.to_vec(),
            height: SHIFT_HEIGHT,
            lift: SHIFT_LIFT,
        },
        Pair {
            name: "blob turned",
            a: BLOB.to_vec(),
            b: moved(BLOB, 0.37, [0.0, 0.0]),
            height: 4.0,
            lift: 1.25,
        },
        Pair {
            name: "blob turned and shifted",
            a: BLOB.to_vec(),
            b: moved(BLOB, -0.6, [1.3, -0.45]),
            height: 3.0,
            lift: 0.8,
        },
    ]
}

const PLACES: [Place; 4] = [
    Place {
        scale: 1.0,
        axes: IDENTITY,
        at: [0.0, 0.0, 0.0],
    },
    Place {
        scale: 0.01,
        axes: IDENTITY,
        at: [0.0, 0.0, 0.0],
    },
    Place {
        scale: 100.0,
        axes: IDENTITY,
        at: [0.0, 0.0, 0.0],
    },
    Place {
        scale: 1.0,
        axes: IDENTITY,
        at: [700.0, -400.0, 250.0],
    },
];

fn check_body(topo: &Topology, body: SolidId, scale: f64, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.02 * scale, DEFAULT_ANGULAR_TOL)
            .unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
}

/// Ray-cast probes on a grid over both prisms, clear of both profiles and of
/// every cap by `margin` (unplaced units).
#[allow(clippy::too_many_arguments)]
fn check_probes(
    topo: &Topology,
    body: SolidId,
    place: Place,
    rings: [&[[f64; 2]]; 2],
    spans: [(f64, f64); 2],
    keep: Keep,
    what: &str,
) {
    let margin = 0.05;
    let reach = rings
        .iter()
        .flat_map(|r| r.iter())
        .fold(0.0_f64, |m, p| m.max(p[0].abs()).max(p[1].abs()))
        + 0.5;
    let (z_lo, z_hi) = (
        spans[0].0.min(spans[1].0) - 0.5,
        spans[0].1.max(spans[1].1) + 0.5,
    );
    let mut read = [0_usize; 2];
    for i in 0..=14 {
        for j in 0..=14 {
            let xy = [
                -reach + 2.0 * reach * f64::from(i) / 14.0,
                -reach + 2.0 * reach * f64::from(j) / 14.0,
            ];
            if rings.iter().any(|r| distance(r, xy) < margin) {
                continue;
            }
            let plan = [inside(rings[0], xy), inside(rings[1], xy)];
            for k in 0..=6 {
                let z = z_lo + (z_hi - z_lo) * f64::from(k) / 6.0;
                if spans
                    .iter()
                    .any(|s| (z - s.0).abs() < margin || (z - s.1).abs() < margin)
                {
                    continue;
                }
                let in_a = plan[0] && z > spans[0].0 && z < spans[0].1;
                let in_b = plan[1] && z > spans[1].0 && z < spans[1].1;
                let want = keep(in_a, in_b);
                let got = classify_point(
                    topo,
                    body,
                    place.point(xy[0], xy[1], z),
                    &ClassifyOptions::default(),
                )
                .unwrap();
                let want = if want {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(got, want, "{what}: probe {xy:?} at z {z}");
                read[usize::from(want == PointClassification::Inside)] += 1;
            }
        }
    }
    assert!(
        read[0] > 50 && read[1] > 20,
        "{what}: only {read:?} probes read"
    );
}

/// Every operation in both orders, exact, against the oracle volumes.
fn check_pair(pair: &Pair, place: Place) {
    let rings = [ring(&pair.a), ring(&pair.b)];
    let spans = [(0.0, pair.height), (pair.lift, pair.lift + pair.height)];
    let cube = place.scale.powi(3);
    let vol_a = profile_area(&pair.a) * pair.height * cube;
    let vol_b = profile_area(&pair.b) * pair.height * cube;
    // `solid_volume` holds each trimmed face's integral to 1e-8 of its
    // magnitude (its error control), so the operands' size bounds the
    // reading's error, not the result's.
    let reading = 1e-8 * (vol_a + vol_b);
    let overlap = (pair.height - pair.lift.abs()) * cube;
    let common = overlap_area(
        (&profile_pieces(&pair.a), &rings[0]),
        (&profile_pieces(&pair.b), &rings[1]),
    ) * overlap;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let ops: [(BooleanOp, Keep); 3] = [
        (BooleanOp::Intersect, |a, b| a && b),
        (BooleanOp::Fuse, |a, b| a || b),
        (BooleanOp::Cut, |a, b| a && !b),
    ];
    for (op, keep) in ops {
        let mut volumes = [0.0; 2];
        for flip in [false, true] {
            let what = format!(
                "{} at scale {} {:?}: {op:?} {}",
                pair.name,
                place.scale,
                place.at,
                if flip { "B, A" } else { "A, B" }
            );
            let mut topo = Topology::new();
            let a = prism(&mut topo, &pair.a, spans[0].0, pair.height, place);
            let b = prism(&mut topo, &pair.b, spans[1].0, pair.height, place);
            let (first, second) = if flip { (b, a) } else { (a, b) };
            let outcome = boolean_with_context(&mut topo, op, first, second, &context)
                .unwrap_or_else(|e| panic!("{what}: refused: {e}"));
            let volume = solid_volume(&topo, outcome.solid, 0.01 * place.scale).unwrap();
            volumes[usize::from(flip)] = volume;
            check_body(&topo, outcome.solid, place.scale, &what);
            let (rings_in, spans_in) = if flip {
                ([&rings[1][..], &rings[0][..]], [spans[1], spans[0]])
            } else {
                ([&rings[0][..], &rings[1][..]], spans)
            };
            check_probes(&topo, outcome.solid, place, rings_in, spans_in, keep, &what);
            let own = if flip { vol_b } else { vol_a };
            let (want, exact) = match op {
                BooleanOp::Intersect => (common, None),
                BooleanOp::Fuse => (vol_a + vol_b - common, None),
                BooleanOp::Cut => (own - common, Some(own)),
            };
            assert!(
                (volume - want).abs() <= reading,
                "{what}: volume {volume} against the overlap oracle {want}"
            );
            // Exact identities: the cut and the common part add to the
            // first operand, read by its exact Green integral.
            if let Some(own) = exact {
                let mut topo = Topology::new();
                let a = prism(&mut topo, &pair.a, spans[0].0, pair.height, place);
                let b = prism(&mut topo, &pair.b, spans[1].0, pair.height, place);
                let (first, second) = if flip { (b, a) } else { (a, b) };
                let both =
                    boolean_with_context(&mut topo, BooleanOp::Intersect, first, second, &context)
                        .unwrap();
                let both = solid_volume(&topo, both.solid, 0.01 * place.scale).unwrap();
                assert!(
                    (volume + both - own).abs() <= reading,
                    "{what}: cut {volume} and common {both} against the operand {own}"
                );
            }
        }
        if op != BooleanOp::Cut {
            assert!(
                (volumes[0] - volumes[1]).abs() <= reading,
                "{}: {op:?} differs between orders: {volumes:?}",
                pair.name
            );
        }
    }
}

#[test]
fn parallel_spline_prisms_boolean_exactly_in_both_orders() {
    for pair in pairs() {
        check_pair(&pair, PLACES[0]);
    }
}

#[test]
fn parallel_spline_prisms_boolean_exactly_at_scale_and_far_out() {
    let pair = &pairs()[3];
    for place in &PLACES[1..] {
        check_pair(pair, *place);
    }
}

/// The prisms turned and moved off the coordinate frame, as a caller places
/// them on a frame of its own: the turned pair on a frame a consumer used,
/// and the shifted blob turned about a skew axis. A ruling where the walls
/// cross runs across the cap profiles' chords off their planes; reading its
/// crossings with them in a coordinate plane moved its end up the wall
/// when the frame was turned, away from the cap's section that ends there,
/// and the walls came back unsplit.
#[test]
fn parallel_spline_prisms_boolean_exactly_in_a_turned_frame() {
    let pairs = pairs();
    check_pair(
        &pairs[0],
        Place {
            scale: 1.0,
            axes: [
                [
                    0.428_167_267_317_059,
                    -0.754_810_899_253_603_5,
                    -0.496_923_834_773_709_16,
                ],
                [
                    -0.217_289_884_449_713_2,
                    -0.619_734_462_795_420_2,
                    0.754_131_488_362_276_1,
                ],
                [
                    -0.877_187_492_679_912_9,
                    -0.214_917_895_931_534_54,
                    -0.429_362_784_477_520_1,
                ],
            ],
            at: [
                -41.100_010_948_424_44,
                5.987_024_086_446_624,
                19.109_217_198_945_757,
            ],
        },
    );
    check_pair(
        &pairs[3],
        Place {
            scale: 1.0,
            axes: turned([1.0, 2.0, 3.0], 1.1),
            at: [3.0, -2.0, 5.0],
        },
    );
}

/// A pair whose second profile is turned by only 0.01 rad: between two
/// neighbouring crossings the profiles bound a lens a few ten-thousandths
/// wide, narrower than the sagitta of the chords its edges were sampled
/// with, so its interior sample landed in the other prism and the lens was
/// left out of the union's cap, the shell open.
#[test]
fn parallel_spline_prisms_a_hair_apart_boolean_exactly() {
    let pair = Pair {
        name: "seed small turn",
        a: SMALL_TURN_A.to_vec(),
        b: SMALL_TURN_B.to_vec(),
        height: SMALL_TURN_HEIGHT,
        lift: SMALL_TURN_LIFT,
    };
    check_pair(&pair, PLACES[0]);
}

/// A box whose top is a cap square to a spline prism's walls: the cap meets
/// each wall in its profile at the box's height, cut to the box's outline.
#[test]
fn spline_prism_and_box_boolean_exactly() {
    let ctrl = BLOB;
    let (x0, y0, x1, y1) = (-1.2, -3.5, 4.0, 1.1);
    let (z0, z1) = (-1.0, 2.2);
    let height = 4.0;
    let rect = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let rect_ring: Vec<[f64; 2]> = (0..4)
        .flat_map(|k| {
            let (p, q) = (rect[k], rect[(k + 1) % 4]);
            (0..SAMPLES / 4).map(move |i| {
                #[allow(clippy::cast_precision_loss)]
                let f = i as f64 / (SAMPLES / 4) as f64;
                [p[0] + f * (q[0] - p[0]), p[1] + f * (q[1] - p[1])]
            })
        })
        .collect();
    let common = overlap_area(
        (&profile_pieces(ctrl), &ring(ctrl)),
        (&rectangle_pieces(rect), &rect_ring),
    ) * z1;
    let vol_prism = profile_area(ctrl) * height;
    let vol_box = (x1 - x0) * (y1 - y0) * (z1 - z0);
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (op, flip) in [
        (BooleanOp::Intersect, false),
        (BooleanOp::Intersect, true),
        (BooleanOp::Fuse, false),
        (BooleanOp::Fuse, true),
        (BooleanOp::Cut, false),
        (BooleanOp::Cut, true),
    ] {
        let what = format!("spline prism and box: {op:?} flipped {flip}");
        let mut topo = Topology::new();
        let prism = prism(&mut topo, ctrl, 0.0, height, PLACES[0]);
        let cuboid = make_box(&mut topo, x1 - x0, y1 - y0, z1 - z0).unwrap();
        remus_operations::transform::transform_solid(
            &mut topo,
            cuboid,
            &remus_math::mat::Mat4::translation(x0, y0, z0),
        )
        .unwrap();
        let (first, second) = if flip {
            (cuboid, prism)
        } else {
            (prism, cuboid)
        };
        let outcome = boolean_with_context(&mut topo, op, first, second, &context)
            .unwrap_or_else(|e| panic!("{what}: refused: {e}"));
        let volume = solid_volume(&topo, outcome.solid, 0.01).unwrap();
        check_body(&topo, outcome.solid, 1.0, &what);
        let want = match (op, flip) {
            (BooleanOp::Intersect, _) => common,
            (BooleanOp::Fuse, _) => vol_prism + vol_box - common,
            (BooleanOp::Cut, false) => vol_prism - common,
            (BooleanOp::Cut, true) => vol_box - common,
        };
        assert!(
            (volume - want).abs() <= 1e-8 * (vol_prism + vol_box),
            "{what}: volume {volume} against the overlap oracle {want}"
        );
    }
}
