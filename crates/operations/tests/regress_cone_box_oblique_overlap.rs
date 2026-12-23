//! Cones placed obliquely through boxes, every boolean exact.
//!
//! The six pairs cover narrowing and widening frusta and a pointed cone.
//! Exact-only booleans of each pair once failed in
//! three ways: a valid result reported as a disconnected shell (each cone
//! piece's standalone mesh skinned its whole parametric band, not its
//! elliptic trim), wrong volumes (a section span kept past the cone's rim
//! by the extent's margin; the point of a cone cut off by an oblique plane
//! classified by an interior point outside it and integrated across the
//! seam), and a refusal of the cone's two pieces left when the box cuts
//! through its point.
//!
//! Every result is held to validation, a closed mesh, and volumes from an
//! independent oracle: the box swept in columns along `z`, each column's
//! chord through the cone solved in closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
};
use remus_operations::{
    boolean::{BooleanOp, boolean_with_context},
    measure::{face_area, mass_properties},
    primitives::{make_box, make_cone},
    tessellate::{tessellate_solid, tessellate_with_uvs, welded_mesh_quality},
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{Topology, explorer::solid_faces, solid::SolidId};

/// A box at `box_origin` and a cone (`make_cone(bottom, top, height)`)
/// placed by the frame `cone_origin`, `cone_x`, `cone_y`, `cone_z`.
struct Case {
    box_origin: [f64; 3],
    box_size: [f64; 3],
    cone_origin: [f64; 3],
    cone_x: [f64; 3],
    cone_y: [f64; 3],
    cone_z: [f64; 3],
    bottom: f64,
    top: f64,
    height: f64,
}

const FRUSTUM_THROUGH_BOX_LONG: Case = Case {
    box_origin: [
        -3.266_944_604_419_312_4,
        -4.536_514_398_623_312_5,
        -4.982_298_166_048_971,
    ],
    box_size: [
        6.533_889_208_838_625,
        9.073_028_797_246_625,
        9.964_596_332_097_942,
    ],
    cone_origin: [
        -1.045_300_193_930_757_6,
        3.439_515_137_560_543,
        -4.538_741_734_530_657_5,
    ],
    cone_x: [
        0.977_182_926_489_148_5,
        0.157_630_500_085_619_74,
        -0.142_359_241_431_179_42,
    ],
    cone_y: [
        1.387_778_780_781_445_7e-17,
        0.670_242_971_735_913,
        0.742_141_737_701_506_9,
    ],
    cone_z: [
        0.212_399_454_279_203_34,
        -0.725_208_235_116_900_6,
        0.654_949_988_579_683,
    ],
    bottom: 2.460_722_763_059_006_7,
    top: 4.580_711_307_834_33,
    height: 14.460_315_352_844_11,
};

const FRUSTUM_NARROWING_THROUGH_BOX: Case = Case {
    box_origin: [
        -1.844_652_811_615_939,
        -2.720_851_783_423_900_5,
        -2.507_063_745_873_093_6,
    ],
    box_size: [
        3.689_305_623_231_878,
        5.441_703_566_847_801,
        5.014_127_491_746_187,
    ],
    cone_origin: [
        -2.360_678_443_826_835_3,
        -1.606_055_086_730_348_5,
        -4.135_263_720_527_435,
    ],
    cone_x: [
        0.715_624_252_471_890_9,
        0.056_372_689_749_508_41,
        -0.696_206_901_089_362_5,
    ],
    cone_y: [0.0, 0.996_737_866_519_134_7, 0.080_707_034_680_280_95],
    cone_z: [
        0.698_485_453_874_343_4,
        -0.057_755_911_362_299_02,
        0.713_289_790_638_183,
    ],
    bottom: 4.111_184_930_261_134_5,
    top: 2.019_247_947_839_023,
    height: 7.480_217_636_041_757,
};

const WIDE_FRUSTUM_THROUGH_BOX: Case = Case {
    box_origin: [
        -1.759_085_103_617_016_5,
        -4.021_815_614_940_584,
        -4.756_303_654_616_765,
    ],
    box_size: [
        3.518_170_207_234_033,
        8.043_631_229_881_168,
        9.512_607_309_233_53,
    ],
    cone_origin: [
        -6.053_812_917_999_371,
        8.905_032_027_020_436,
        -1.071_468_370_774_204_8,
    ],
    cone_x: [
        0.886_681_205_360_501_4,
        0.449_370_755_303_239_5,
        -0.108_914_481_767_322_46,
    ],
    cone_y: [
        1.387_778_780_781_445_7e-17,
        0.235_551_239_906_821_59,
        0.971_861_931_232_188_6,
    ],
    cone_z: [
        0.462_381_271_312_375_2,
        -0.861_731_708_628_941_6,
        0.208_858_857_324_741_2,
    ],
    bottom: 5.509_081_746_073_827,
    top: 1.280_931_943_254_693_7,
    height: 17.716_906_179_308_218,
};

const WIDENING_FRUSTUM_THROUGH_BOX: Case = Case {
    box_origin: [
        -4.321_480_966_617_829,
        -3.721_054_940_277_096,
        -3.703_372_261_269_816,
    ],
    box_size: [
        8.642_961_933_235_657,
        7.442_109_880_554_192,
        7.406_744_522_539_632,
    ],
    cone_origin: [
        -1.200_727_125_701_476_9,
        -4.215_695_611_006_332,
        -3.657_729_426_072_372,
    ],
    cone_x: [
        0.988_300_747_675_593_2,
        0.137_956_866_936_617,
        0.065_034_875_327_750_75,
    ],
    cone_y: [0.0, 0.426_408_860_282_703_86, -0.904_530_532_305_242_6],
    cone_z: [
        -0.152_517_645_352_475_6,
        0.893_948_201_372_673_6,
        0.421_420_195_432_893_8,
    ],
    bottom: 2.274_297_646_033_303,
    top: 2.869_142_770_973_325_3,
    height: 7.996_181_356_648_790_5,
};

/// A cone ending in a point, which the
/// box's corner cuts off, leaving two pieces of the cone outside the box.
const POINTED_CONE_TIP_THROUGH_BOX: Case = Case {
    box_origin: [
        -1.620_170_277_115_492_2,
        -2.319_033_265_508_245,
        -3.972_383_175_271_213,
    ],
    box_size: [
        3.240_340_554_230_984_4,
        4.638_066_531_016_49,
        7.944_766_350_542_426,
    ],
    cone_origin: [
        -3.189_798_484_117_758_5,
        4.179_645_085_257_748,
        -5.795_732_956_064_270_5,
    ],
    cone_x: [
        0.922_261_237_323_326_3,
        0.212_588_056_109_233_34,
        -0.322_863_018_214_450_4,
    ],
    cone_y: [0.0, 0.835_205_385_752_826_5, 0.549_938_145_257_693_5],
    cone_z: [
        0.386_567_212_953_772_3,
        -0.507_186_634_296_655_6,
        0.770_277_552_483_507_9,
    ],
    bottom: 3.418_672_542_343_812,
    top: 0.0,
    height: 18.869_970_308_156_69,
};

const SHORT_FRUSTUM_THROUGH_BOX: Case = Case {
    box_origin: [
        -1.959_534_484_527_619,
        -4.230_580_754_192_053,
        -4.621_482_218_998_802,
    ],
    box_size: [
        3.919_068_969_055_238,
        8.461_161_508_384_105,
        9.242_964_437_997_603,
    ],
    cone_origin: [
        -0.774_536_592_500_794_5,
        -1.713_928_061_237_193_4,
        -0.516_428_269_387_338_3,
    ],
    cone_x: [
        0.601_758_960_007_398_3,
        -0.556_714_521_156_717_5,
        0.572_673_638_282_801_7,
    ],
    cone_y: [0.0, -0.717_027_156_098_415_9, -0.697_045_233_408_433_8],
    cone_z: [
        0.798_677_753_571_998_8,
        0.419_453_214_733_973_4,
        -0.431_477_515_750_845_25,
    ],
    bottom: 3.833_772_589_141_097,
    top: 1.578_093_097_143_774_8,
    height: 6.634_592_617_504_037,
};

fn translation(o: [f64; 3]) -> Mat4 {
    Mat4([
        [1.0, 0.0, 0.0, o[0]],
        [0.0, 1.0, 0.0, o[1]],
        [0.0, 0.0, 1.0, o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

fn frame(o: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

fn build(topo: &mut Topology, c: &Case) -> (SolidId, SolidId) {
    let a = make_box(topo, c.box_size[0], c.box_size[1], c.box_size[2]).unwrap();
    transform_solid(topo, a, &translation(c.box_origin)).unwrap();
    let b = make_cone(topo, c.bottom, c.top, c.height).unwrap();
    let placement = frame(c.cone_origin, c.cone_x, c.cone_y, c.cone_z);
    transform_solid(topo, b, &placement).unwrap();
    (a, b)
}

fn cone_volume(c: &Case) -> f64 {
    let (r0, r1) = (c.bottom, c.top);
    std::f64::consts::PI * c.height * r0.mul_add(r0, r0.mul_add(r1, r1 * r1)) / 3.0
}

fn box_volume(c: &Case) -> f64 {
    c.box_size.iter().product()
}

/// Independent volume of the cone inside the box: `n × n` columns of the
/// box along `z` (midpoint rule), each column's chord through the cone
/// found in closed form in the cone's frame (between its two caps, inside
/// its lateral quadric on the cone's side of the apex).
fn overlap_by_columns(c: &Case, n: usize) -> f64 {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]));
    let (x, y, z) = (c.cone_x, c.cone_y, c.cone_z);
    // The column direction `e_z` and a column foot in the cone's frame.
    let d = [x[2], y[2], z[2]];
    let k = (c.top - c.bottom) / c.height;
    let (dx, dy) = (c.box_size[0] / n as f64, c.box_size[1] / n as f64);
    let (z0, z1) = (c.box_origin[2], c.box_origin[2] + c.box_size[2]);
    let mut total = 0.0;
    for i in 0..n {
        let px = (i as f64 + 0.5).mul_add(dx, c.box_origin[0]);
        for j in 0..n {
            let py = (j as f64 + 0.5).mul_add(dy, c.box_origin[1]);
            let q = [
                px - c.cone_origin[0],
                py - c.cone_origin[1],
                -c.cone_origin[2],
            ];
            let p = [dot(x, q), dot(y, q), dot(z, q)];
            // Between the caps: 0 <= p.z + t d.z <= h.
            let (mut lo, mut hi) = (z0, z1);
            if d[2].abs() > 1e-15 {
                let (ta, tb) = ((0.0 - p[2]) / d[2], (c.height - p[2]) / d[2]);
                lo = lo.max(ta.min(tb));
                hi = hi.min(ta.max(tb));
            } else if !(0.0..=c.height).contains(&p[2]) {
                continue;
            }
            if lo >= hi {
                continue;
            }
            // Inside the wall: |xy|² <= r(z)², r(z) = bottom + k z >= 0 on
            // the slab, so the quadric's other nappe never reaches it.
            let rr = k.mul_add(p[2], c.bottom);
            let rk = k * d[2];
            let qa = d[0].mul_add(d[0], d[1] * d[1]) - rk * rk;
            let qb = 2.0 * (p[0].mul_add(d[0], p[1] * d[1]) - rr * rk);
            let qc = p[0].mul_add(p[0], p[1] * p[1]) - rr * rr;
            let mut add = |u: f64, v: f64| {
                if v > u {
                    total += v - u;
                }
            };
            if qa.abs() < 1e-14 {
                if qb.abs() < 1e-14 {
                    if qc <= 0.0 {
                        add(lo, hi);
                    }
                } else if qb > 0.0 {
                    add(lo, hi.min(-qc / qb));
                } else {
                    add(lo.max(-qc / qb), hi);
                }
                continue;
            }
            let disc = qb.mul_add(qb, -4.0 * qa * qc);
            if disc < 0.0 {
                if qa < 0.0 {
                    add(lo, hi);
                }
                continue;
            }
            let s = disc.sqrt();
            let (t1, t2) = ((-qb - s) / (2.0 * qa), (-qb + s) / (2.0 * qa));
            let (t1, t2) = (t1.min(t2), t1.max(t2));
            if qa > 0.0 {
                add(lo.max(t1), hi.min(t2));
            } else {
                add(lo, hi.min(t1));
                add(lo.max(t2), hi);
            }
        }
    }
    total * dx * dy
}

/// The signed volume a closed triangle mesh encloses.
fn mesh_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let p = |i: u32| mesh.positions[i as usize];
            let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
            let (b, c) = (b - a, c - a);
            let (a, cross) = (a - remus_math::vec::Point3::new(0.0, 0.0, 0.0), b.cross(c));
            a.dot(cross) / 6.0
        })
        .sum()
}

/// Runs every boolean of the pair exact-only and holds each result to
/// validation, a closed mesh within its chord slab, the oracle's volume
/// and the volume identities between the four results.
fn check(name: &str, c: &Case) {
    let mut topo = Topology::new();
    let (a, b) = build(&mut topo, c);
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let (va, vb) = (box_volume(c), cone_volume(c));
    let both = overlap_by_columns(c, 600);
    // The oracle's midpoint rule converges to a few parts in 1e7 of the
    // operands at this column count.
    let oracle_band = 2e-6 * (va + vb);
    let mut got = Vec::new();
    for (label, op, l, r, expected) in [
        ("a ∪ b", BooleanOp::Fuse, a, b, va + vb - both),
        ("a ∩ b", BooleanOp::Intersect, a, b, both),
        ("a ∖ b", BooleanOp::Cut, a, b, va - both),
        ("b ∖ a", BooleanOp::Cut, b, a, vb - both),
    ] {
        let out = boolean_with_context(&mut topo, op, l, r, &ctx)
            .unwrap_or_else(|e| panic!("{name} {label}: exact boolean refused: {e}"));
        let report = validate_solid(&topo, out.solid).unwrap();
        assert!(
            report.is_valid(),
            "{name} {label}: invalid result: {:?}",
            report.issues
        );
        let volume = mass_properties(&topo, out.solid).unwrap().mass;
        assert!(
            (volume - expected).abs() <= oracle_band,
            "{name} {label}: volume {volume} against the oracle's {expected}"
        );
        let deflection = 0.01;
        let mesh = tessellate_solid(&topo, out.solid, deflection).unwrap();
        let quality = welded_mesh_quality(&mesh);
        assert_eq!(
            (quality.boundary_edges, quality.non_manifold_edges),
            (0, 0),
            "{name} {label}: mesh not closed: {quality:?}"
        );
        let area: f64 = solid_faces(&topo, out.solid)
            .unwrap()
            .iter()
            .map(|&f| face_area(&topo, f, 1e-4).unwrap())
            .sum();
        let enclosed = mesh_volume(&mesh);
        assert!(
            (enclosed - volume).abs() <= deflection * area,
            "{name} {label}: mesh encloses {enclosed}, the solid measures {volume}"
        );
        got.push(volume);
    }
    let [union, common, a_less_b, b_less_a] = got[..] else {
        panic!("{name}: four results expected");
    };
    // The campaign held the identities to about a millionth of the
    // operands; the curved faces' integration reads within it.
    let identity_band = 1e-6 * (va + vb);
    for (what, lhs, rhs) in [
        ("|a ∖ b| + |a ∩ b| = |a|", a_less_b + common, va),
        ("|b ∖ a| + |a ∩ b| = |b|", b_less_a + common, vb),
        ("|a ∪ b| + |a ∩ b| = |a| + |b|", union + common, va + vb),
    ] {
        assert!(
            (lhs - rhs).abs() <= identity_band,
            "{name}: {what}: {lhs} against {rhs}"
        );
    }
}

#[test]
fn frustum_through_box_long() {
    check("frustum through box long", &FRUSTUM_THROUGH_BOX_LONG);
}

#[test]
fn frustum_narrowing_through_box() {
    check(
        "frustum narrowing through box",
        &FRUSTUM_NARROWING_THROUGH_BOX,
    );
}

#[test]
fn wide_frustum_through_box() {
    check("wide frustum through box", &WIDE_FRUSTUM_THROUGH_BOX);
}

#[test]
fn widening_frustum_through_box() {
    check(
        "widening frustum through box",
        &WIDENING_FRUSTUM_THROUGH_BOX,
    );
}

#[test]
fn pointed_cone_tip_through_box() {
    check(
        "pointed cone tip through box",
        &POINTED_CONE_TIP_THROUGH_BOX,
    );
}

#[test]
fn short_frustum_through_box() {
    check("short frustum through box", &SHORT_FRUSTUM_THROUGH_BOX);
}

/// The area of a triangle mesh.
fn mesh_area(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let p = |i: u32| mesh.positions[i as usize];
            0.5 * (p(t[1]) - p(t[0])).cross(p(t[2]) - p(t[0])).length()
        })
        .sum()
}

/// A cone ending in a point (radius 2, height 6) less a box whose top face
/// crosses the axis at mid height, square and tilted: the point is left,
/// its cap one ellipse, against the column oracle in the box's frame. A
/// tilted cut leaves the cap with no seam, a loop winding once round the
/// axis; its standalone face mesh and the solid's mesh must cover the cap,
/// not the band beyond it. The pair is also placed far out.
#[test]
fn pointed_cone_tip_beyond_oblique_plane() {
    for (tilt, offset, place) in [
        (0.0, 0.0, [0.0; 3]),
        (0.3, 0.0, [0.0; 3]),
        (0.3, 0.4, [0.0; 3]),
        (0.6, 0.2, [0.0; 3]),
        (0.3, 0.4, [250.0, -120.0, 80.0]),
        (0.6, 0.2, [1.0e4, -3.0e3, 2.0e4]),
    ] {
        let mut topo = Topology::new();
        let cone = make_cone(&mut topo, 2.0, 0.0, 6.0).unwrap();
        // Wide and deep enough to hold all of the cone below the plane.
        let side = 8.0;
        let bx = make_box(&mut topo, side, side, side).unwrap();
        let (s, co) = f64::sin_cos(tilt);
        let (x, y, z) = ([co, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, co]);
        let top = [offset, 0.0, 3.0];
        let o: [f64; 3] =
            std::array::from_fn(|i| top[i] - side * z[i] - 0.5 * side * (x[i] + y[i]));
        transform_solid(&mut topo, bx, &frame(o, x, y, z)).unwrap();
        // Both moved together: the pair in the box's frame is unchanged.
        transform_solid(&mut topo, bx, &translation(place)).unwrap();
        transform_solid(&mut topo, cone, &translation(place)).unwrap();
        // The same pair in the box's frame: the box axis-aligned at the
        // origin, the cone placed by the inverse rotation.
        let inv = |v: [f64; 3]| {
            [
                v[0] * x[0] + v[1] * x[1] + v[2] * x[2],
                v[0] * y[0] + v[1] * y[1] + v[2] * y[2],
                v[0] * z[0] + v[1] * z[1] + v[2] * z[2],
            ]
        };
        let local = Case {
            box_origin: [0.0; 3],
            box_size: [side; 3],
            cone_origin: inv([-o[0], -o[1], -o[2]]),
            cone_x: inv([1.0, 0.0, 0.0]),
            cone_y: inv([0.0, 1.0, 0.0]),
            cone_z: inv([0.0, 0.0, 1.0]),
            bottom: 2.0,
            top: 0.0,
            height: 6.0,
        };
        let expected = cone_volume(&local) - overlap_by_columns(&local, 1600);
        let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        let out = boolean_with_context(&mut topo, BooleanOp::Cut, cone, bx, &ctx).unwrap();
        let report = validate_solid(&topo, out.solid).unwrap();
        assert!(
            report.is_valid(),
            "tilt {tilt}, offset {offset}: {:?}",
            report.issues
        );
        let volume = mass_properties(&topo, out.solid).unwrap().mass;
        assert!(
            (volume - expected).abs() <= 1e-4 * expected,
            "tilt {tilt}, offset {offset}, at {place:?}: volume {volume} against the oracle's {expected}"
        );
        let faces = solid_faces(&topo, out.solid).unwrap();
        if tilt != 0.0 {
            // A seam ruling would exercise a different fan construction.
            let seamless = faces.iter().any(|&id| {
                let face = topo.face(id).unwrap();
                if !matches!(face.surface(), remus_topology::face::FaceSurface::Cone(_)) {
                    return false;
                }
                let [rim] = topo.wire(face.outer_wire()).unwrap().edges() else {
                    return false;
                };
                let edge = topo.edge(rim.edge()).unwrap();
                edge.is_closed()
                    && matches!(edge.curve(), remus_topology::edge::EdgeCurve::Ellipse(_))
            });
            assert!(
                seamless,
                "missing closed elliptical rim at tilt {tilt}, offset {offset}, at {place:?}"
            );
        }
        // The point left above the plane is material all the way to the
        // apex; beside it, off the cone's wall, is air.
        let probes: Vec<_> = [
            [0.0, 0.0, 4.5],
            [0.0, 0.0, 5.9],
            [0.05, -0.05, 5.5],
            [0.6, 0.0, 5.0],
            [0.0, -0.3, 5.5],
        ]
        .iter()
        .map(|p| remus_math::vec::Point3::new(p[0] + place[0], p[1] + place[1], p[2] + place[2]))
        .collect();
        let classes =
            remus_operations::classify::classify_points(&topo, out.solid, &probes, 1e-4, 1e-7)
                .unwrap();
        let inside: Vec<_> = classes
            .iter()
            .map(|class| {
                matches!(
                    class,
                    remus_operations::classify::PointClassification::Inside
                )
            })
            .collect();
        assert_eq!(
            inside,
            [true, true, true, false, false],
            "tilt {tilt}, offset {offset}, at {place:?}: {classes:?}"
        );
        let area: f64 = faces
            .iter()
            .map(|&f| face_area(&topo, f, 1e-4).unwrap())
            .sum();
        for deflection in [0.05, 0.01] {
            let mesh = tessellate_solid(&topo, out.solid, deflection).unwrap();
            let quality = welded_mesh_quality(&mesh);
            assert_eq!(
                (quality.boundary_edges, quality.non_manifold_edges),
                (0, 0),
                "tilt {tilt}, offset {offset}, at {place:?}, deflection {deflection}: {quality:?}"
            );
            let enclosed = mesh_volume(&mesh);
            assert!(
                (enclosed - volume).abs() <= deflection * area,
                "tilt {tilt}, offset {offset}, at {place:?}, deflection {deflection}: \
                 the mesh encloses {enclosed}, the solid measures {volume}"
            );
            // Each face's own mesh covers that face: its area within the
            // chord slab of the face's exact area.
            for &f in &faces {
                let exact = face_area(&topo, f, 1e-4).unwrap();
                let own = mesh_area(&tessellate_with_uvs(&topo, f, deflection).unwrap().mesh);
                assert!(
                    (own - exact).abs() <= 0.1 * exact,
                    "tilt {tilt}, offset {offset}, at {place:?}, deflection {deflection}: \
                     face {f:?} meshes {own} against its area {exact}"
                );
            }
        }
    }
}

/// A pointed cone whose point a box's top face cuts across obliquely, its
/// seam cut away: the common part keeps the point as one cone face holding
/// the apex, bounded by a loop winding once round the axis (an ellipse, an
/// arc and a spline), with no edge reaching the apex.
const POINTED_CONE_TIP_INSIDE_BOX: Case = Case {
    box_origin: [
        -4.490_147_148_397_188,
        -4.812_801_085_867_736,
        -4.862_303_299_431_333,
    ],
    box_size: [
        8.980_294_296_794_376,
        9.625_602_171_735_473,
        9.724_606_598_862_666,
    ],
    cone_origin: [
        2.055_206_649_756_380_3,
        -4.817_586_055_507_725,
        3.955_877_779_142_756,
    ],
    cone_x: [
        0.991_355_885_971_845_1,
        0.107_878_372_646_199_58,
        -0.074_671_038_992_274_31,
    ],
    cone_y: [
        6.938_893_903_907_228e-18,
        -0.569_137_903_311_427_4,
        -0.822_242_085_406_890_5,
    ],
    cone_z: [
        -0.131_200_256_665_061_63,
        0.815_134_531_061_885_5,
        -0.564_218_210_377_458_5,
    ],
    bottom: 3.581_429_241_351_533_4,
    top: 0.0,
    height: 8.424_452_931_816_57,
};

/// A second pointed cone ending inside a box, its base crossing two of the
/// box's faces.
const POINTED_CONE_TIP_INSIDE_BOX_SECOND: Case = Case {
    box_origin: [
        -3.715_788_274_607_305_7,
        -4.549_231_764_327_891,
        -4.400_730_704_670_289_5,
    ],
    box_size: [
        7.431_576_549_214_611,
        9.098_463_528_655_781,
        8.801_461_409_340_579,
    ],
    cone_origin: [
        3.622_753_997_445_008,
        0.894_025_297_120_907,
        2.387_378_023_443_223_4,
    ],
    cone_x: [
        -0.210_252_516_437_346_88,
        0.974_205_563_925_612_2,
        -0.081_959_737_360_140_38,
    ],
    cone_y: [
        0.363_196_248_041_096_7,
        1.387_778_780_781_445_7e-17,
        -0.931_712_662_471_038,
    ],
    cone_z: [
        -0.907_679_659_759_231,
        -0.225_662_400_980_712_77,
        -0.353_827_805_638_543_1,
    ],
    bottom: 4.145_772_481_563_779,
    top: 0.0,
    height: 6.038_215_073_257_547,
};

/// Signed clearance of `p` from the box's boundary: positive inside.
fn box_clearance(c: &Case, p: [f64; 3]) -> f64 {
    (0..3)
        .map(|i| (p[i] - c.box_origin[i]).min(c.box_origin[i] + c.box_size[i] - p[i]))
        .fold(f64::INFINITY, f64::min)
}

/// Signed clearance of `p` from the cone's boundary in the cone's frame,
/// positive inside: its caps along the axis, and its wall measured square
/// to the wall's meridian line (the cone has one nappe between its caps).
fn cone_clearance(c: &Case, p: [f64; 3]) -> f64 {
    let q = [
        p[0] - c.cone_origin[0],
        p[1] - c.cone_origin[1],
        p[2] - c.cone_origin[2],
    ];
    let dot = |a: [f64; 3]| a[0] * q[0] + a[1] * q[1] + a[2] * q[2];
    let (lx, ly, lz) = (dot(c.cone_x), dot(c.cone_y), dot(c.cone_z));
    let slope = (c.top - c.bottom) / c.height;
    let wall = (slope.mul_add(lz, c.bottom) - lx.hypot(ly)) / slope.hypot(1.0);
    lz.min(c.height - lz).min(wall)
}

/// The van der Corput radical inverse of `i` in `base`.
fn radical_inverse(mut i: u64, base: u64) -> f64 {
    let (mut f, mut out) = (1.0, 0.0);
    while i > 0 {
        f /= base as f64;
        out += f * (i % base) as f64;
        i /= base;
    }
    out
}

/// Sample points of the box's and the cone's common bounding box: a
/// shifted Halton sequence (bases 2, 3, 5) and a `24³` grid of cell centres.
fn overlap_samples(c: &Case) -> Vec<[f64; 3]> {
    let r = c.bottom.max(c.top);
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for corner in 0..8 {
        let local = [
            if corner & 1 == 0 { -r } else { r },
            if corner & 2 == 0 { -r } else { r },
            if corner & 4 == 0 { 0.0 } else { c.height },
        ];
        for i in 0..3 {
            let w = c.cone_origin[i]
                + local[0] * c.cone_x[i]
                + local[1] * c.cone_y[i]
                + local[2] * c.cone_z[i];
            lo[i] = lo[i].min(w);
            hi[i] = hi[i].max(w);
        }
    }
    for i in 0..3 {
        lo[i] = lo[i].max(c.box_origin[i]);
        hi[i] = hi[i].min(c.box_origin[i] + c.box_size[i]);
    }
    let at = |t: [f64; 3]| std::array::from_fn(|i| t[i].mul_add(hi[i] - lo[i], lo[i]));
    let shift = [
        0.414_213_562_373_095,
        0.732_050_807_568_877,
        0.236_067_977_499_79,
    ];
    let mut points: Vec<[f64; 3]> = (1..=4096_u64)
        .map(|n| {
            at(std::array::from_fn(|i| {
                (radical_inverse(n, [2, 3, 5][i]) + shift[i]).fract()
            }))
        })
        .collect();
    let m = 24;
    for i in 0..m {
        for j in 0..m {
            for k in 0..m {
                let cell = |n: usize| (n as f64 + 0.5) / m as f64;
                points.push(at([cell(i), cell(j), cell(k)]));
            }
        }
    }
    points
}

/// The common part and the box less the cone of a pointed cone whose point
/// stays inside a box, exact-only: the common part's cone face holds the
/// apex with no edge reaching it. Each result's volume against the column
/// oracle, and the material of every sample point clear of the operands'
/// boundaries classified as the operands' closed forms place it. The
/// classifier once read such a face's trim as a strip unwrapped across the
/// axis, and boxed it by its edges alone so rays toward the point skipped
/// it: hundreds of points were misplaced in both results.
fn check_tip_inside_box(name: &str, c: &Case) {
    use remus_operations::classify::{PointClassification, classify_points};
    let mut topo = Topology::new();
    let (a, b) = build(&mut topo, c);
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let both = overlap_by_columns(c, 600);
    let band = 2e-6 * (box_volume(c) + cone_volume(c));
    let samples = overlap_samples(c);
    for (label, op, keep) in [
        ("a ∩ b", BooleanOp::Intersect, true),
        ("a ∖ b", BooleanOp::Cut, false),
    ] {
        let out = boolean_with_context(&mut topo, op, a, b, &ctx)
            .unwrap_or_else(|e| panic!("{name} {label}: exact boolean refused: {e}"));
        let report = validate_solid(&topo, out.solid).unwrap();
        assert!(report.is_valid(), "{name} {label}: {:?}", report.issues);
        let expected = if keep { both } else { box_volume(c) - both };
        let volume = mass_properties(&topo, out.solid).unwrap().mass;
        assert!(
            (volume - expected).abs() <= band,
            "{name} {label}: volume {volume} against the oracle's {expected}"
        );
        let faces = solid_faces(&topo, out.solid).unwrap();
        assert!(
            faces
                .iter()
                .any(|&f| remus_check::util::cone_face_may_hold_apex(&topo, f).unwrap()),
            "{name} {label}: no cone face holds the apex: the case no longer covers the cap"
        );
        let points: Vec<_> = samples
            .iter()
            .map(|p| remus_math::vec::Point3::new(p[0], p[1], p[2]))
            .collect();
        let got = classify_points(&topo, out.solid, &points, 1e-4, 1e-7).unwrap();
        let mut wrong = Vec::new();
        for (p, class) in samples.iter().zip(&got) {
            let (inside_box, inside_cone) = (box_clearance(c, *p), cone_clearance(c, *p));
            let inside = if keep {
                inside_box.min(inside_cone)
            } else {
                inside_box.min(-inside_cone)
            };
            if inside.abs() <= 1e-6 {
                continue;
            }
            let read_inside = match class {
                PointClassification::Inside => true,
                PointClassification::Outside => false,
                PointClassification::OnBoundary => continue,
            };
            if read_inside != (inside > 0.0) {
                wrong.push((*p, inside));
            }
        }
        assert!(
            wrong.is_empty(),
            "{name} {label}: {} of {} points misplaced, first {:?}",
            wrong.len(),
            samples.len(),
            &wrong[..wrong.len().min(4)]
        );
    }
}

#[test]
fn pointed_cone_tip_inside_box_classifies() {
    check_tip_inside_box("pointed cone tip inside box", &POINTED_CONE_TIP_INSIDE_BOX);
}

#[test]
fn second_pointed_cone_tip_inside_box_classifies() {
    check_tip_inside_box(
        "second pointed cone tip inside box",
        &POINTED_CONE_TIP_INSIDE_BOX_SECOND,
    );
}

/// The common part of the first tip case taken on as an operand: the boolean
/// engine bounds and charts a cone face by its boundary, which misses a
/// point no edge reaches, so its cut, common part and union with a small box
/// across the point once came back exact and wrong (the cut unchanged, the
/// common part empty). Each is now refused under exact-only, the arena's
/// operands unchanged, and the same box against the box operand, which
/// holds no such face, is still exact.
#[test]
fn cone_tip_common_part_as_an_operand_is_refused() {
    let c = &POINTED_CONE_TIP_INSIDE_BOX;
    let mut topo = Topology::new();
    let (a, b) = build(&mut topo, c);
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let common = boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &ctx)
        .unwrap()
        .solid;
    let common_volume = mass_properties(&topo, common).unwrap().mass;
    for origin in [[-1.0, -1.0, -3.0], [0.0, 0.5, -2.0], [-2.0, -3.0, 0.0]] {
        let tool = make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
        transform_solid(&mut topo, tool, &translation(origin)).unwrap();
        for op in [BooleanOp::Cut, BooleanOp::Intersect, BooleanOp::Fuse] {
            for (l, r) in [(common, tool), (tool, common)] {
                let refused = boolean_with_context(&mut topo, op, l, r, &ctx);
                assert!(
                    matches!(
                        refused,
                        Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
                    ),
                    "{op:?} with the box at {origin:?}: {:?}",
                    refused.map(|out| mass_properties(&topo, out.solid).map(|m| m.mass))
                );
            }
            let control = boolean_with_context(&mut topo, op, a, tool, &ctx).unwrap();
            assert!(validate_solid(&topo, control.solid).unwrap().is_valid());
        }
        assert_eq!(
            mass_properties(&topo, common).unwrap().mass.to_bits(),
            common_volume.to_bits()
        );
    }
}

/// The apex of a case's cone, where its point ends.
fn cone_apex(c: &Case) -> remus_math::vec::Point3 {
    let p: [f64; 3] = std::array::from_fn(|i| c.height.mul_add(c.cone_z[i], c.cone_origin[i]));
    remus_math::vec::Point3::new(p[0], p[1], p[2])
}

/// A cube of side `side` centred `along` the first tip case's axis from its
/// apex (negative into the cone).
fn tip_cube(topo: &mut Topology, side: f64, along: f64) -> SolidId {
    let c = &POINTED_CONE_TIP_INSIDE_BOX;
    let apex = cone_apex(c);
    let centre = [
        along.mul_add(c.cone_z[0], apex.x()),
        along.mul_add(c.cone_z[1], apex.y()),
        along.mul_add(c.cone_z[2], apex.z()),
    ];
    let cube = make_box(topo, side, side, side).unwrap();
    transform_solid(topo, cube, &translation(centre.map(|x| x - 0.5 * side))).unwrap();
    cube
}

/// The common part of the first tip case reaches its apex, 8.4 along the
/// axis from the rim its edges run on. Its box reaches the apex, so a
/// compound intersection does not prune a small cube across the point as
/// clear of it (it once returned no regions), and the routes that run
/// before the boolean refuses such a cap (store-local and the N-way fuse)
/// do not run: every boolean with the cube is refused, the common part
/// unchanged. A cube past the point is still pruned as clear of it.
#[test]
fn cone_tip_common_part_takes_no_early_exact_route() {
    use remus_operations::{
        OperationsError, boolean::boolean_compound_regions, compound_ops::fuse_solids,
        measure::solid_bounding_box, performance,
    };
    use remus_topology::compound::Compound;
    let c = &POINTED_CONE_TIP_INSIDE_BOX;
    let mut topo = Topology::new();
    let (a, b) = build(&mut topo, c);
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let common = boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &ctx)
        .unwrap()
        .solid;
    let common_volume = mass_properties(&topo, common).unwrap().mass;
    let apex = cone_apex(c);
    let bounds = solid_bounding_box(&topo, common).unwrap();
    assert!(
        bounds.contains_point(apex),
        "the common part's box {bounds:?} misses the apex {apex:?}"
    );

    // A cube holding the point, and one beyond it clear of the cone.
    let across = tip_cube(&mut topo, 0.3, -0.1);
    let beyond = tip_cube(&mut topo, 0.3, 1.0);
    let common_compound = topo.add_compound(Compound::new(vec![common]));
    let across_compound = topo.add_compound(Compound::new(vec![across]));
    let beyond_compound = topo.add_compound(Compound::new(vec![beyond]));
    assert!(matches!(
        boolean_compound_regions(
            &mut topo,
            BooleanOp::Intersect,
            common_compound,
            across_compound
        ),
        Err(OperationsError::ExactOnlyUnattainable { .. })
    ));
    let clear = boolean_compound_regions(
        &mut topo,
        BooleanOp::Intersect,
        common_compound,
        beyond_compound,
    );
    assert!(
        matches!(clear, Err(OperationsError::EmptyResult { .. })),
        "a cube past the point: {:?}",
        clear.map(|out| out.regions.len())
    );

    // Route observations come through the trace, on a clock that reads
    // zero.
    let routes = |phases: &[performance::Phase]| -> Vec<&'static str> {
        phases
            .iter()
            .map(|phase| phase.name)
            .filter(|name| name.starts_with("boolean.route."))
            .collect()
    };
    performance::configure(Some(|| 0.0));
    remus_operations::boolean::set_thread_store_local_cuts(true);
    for op in [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect] {
        let refused = boolean_with_context(&mut topo, op, common, across, &ctx);
        assert!(
            matches!(refused, Err(OperationsError::ExactOnlyUnattainable { .. })),
            "store-local {op:?}: {:?}",
            refused.map(|out| mass_properties(&topo, out.solid).map(|m| m.mass))
        );
        let taken = routes(&performance::drain());
        assert!(
            !taken.contains(&"boolean.route.store_local_attempt"),
            "{op:?} tried the store-local route: {taken:?}"
        );
    }
    remus_operations::boolean::set_thread_store_local_cuts(false);

    // Three solids that touch: the common part and two cubes across its
    // point, overlapping each other.
    let second = tip_cube(&mut topo, 0.3, -0.25);
    let fused = fuse_solids(&mut topo, &[common, across, second]);
    let taken = routes(&performance::drain());
    performance::configure(None);
    assert!(
        matches!(fused, Err(OperationsError::ExactOnlyUnattainable { .. })),
        "fuse_solids: {:?}",
        fused.map(|solid| mass_properties(&topo, solid).map(|m| m.mass))
    );
    assert!(
        !taken.contains(&"boolean.route.nary"),
        "the N-way fuse ran: {taken:?}"
    );
    assert_eq!(
        mass_properties(&topo, common).unwrap().mass.to_bits(),
        common_volume.to_bits()
    );
}
