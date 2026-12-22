//! Regression: the material distance between a pointed cone and a ball, a
//! box or another cone that it touches at its apex or along a ruling, or
//! that a box cuts through (brep-conformance
//! `booleans/touching/cone-at-its-apex-or-along-a-line` and
//! `booleans/degenerate/cone-cut-through-its-apex`).
//!
//! The boundary search refused every such pair: a certified minimum needed
//! complete sphere pairs or straight-edged planar faces. The convex route
//! (a ball, a certified frustum or cone, a convex polytope) found witnesses
//! on both bodies within rounding of each other but refused them as
//! contact, and it skipped two cones on skew axes altogether. Contact and
//! overlap now read zero for a point both bodies hold by their closed forms
//! within the rounding of reading it (at most a quarter of the linear
//! tolerance), a gap is reported only above a support-function bound, and a
//! skew cone pair takes the same route.
//!
//! Every distance is held to its closed form, and every witness to its own
//! body by closed-form membership (the frame's coordinates of a cone, box or
//! ball, never the kernel's classifier) and to the reported distance, in
//! both orders, at three scales, near and far from the origin. The gaps are
//! closed forms: a ball on the cone's axis below its apex, a box face under
//! a cone lying along its ruling, and two tips facing each other, where
//! the apex is each body's point nearest the other (it lies in the other's
//! polar cone). A box cutting through a cone shares material with it; its
//! common point is checked the same way.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::distance::material_distance;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

/// An orthonormal right-handed frame, as the suite places its primitives.
#[derive(Clone, Copy)]
struct Frame {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

fn v(c: [f64; 3]) -> Vec3 {
    Vec3::new(c[0], c[1], c[2])
}

fn frame(o: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Frame {
    Frame {
        origin: Point3::new(o[0], o[1], o[2]),
        x: v(x),
        y: v(y),
        z: v(z),
    }
}

impl Frame {
    fn matrix(&self) -> Mat4 {
        let (o, x, y, z) = (self.origin, self.x, self.y, self.z);
        Mat4([
            [x.x(), y.x(), z.x(), o.x()],
            [x.y(), y.y(), z.y(), o.y()],
            [x.z(), y.z(), z.z(), o.z()],
            [0.0, 0.0, 0.0, 1.0],
        ])
    }

    /// The frame scaled by `s` about the world origin, turned by the
    /// rotation `turn` and shifted, each direction turned on its own so no
    /// shift rounds it off square.
    fn moved(&self, (s, turn, shift): &Scene) -> Self {
        let dir = |d: Vec3| {
            let p = turn.mul_point(Point3::new(d.x(), d.y(), d.z()));
            Vec3::new(p.x(), p.y(), p.z())
        };
        let o = self.origin;
        Self {
            origin: turn.mul_point(Point3::new(o.x() * s, o.y() * s, o.z() * s)) + *shift,
            x: dir(self.x),
            y: dir(self.y),
            z: dir(self.z),
        }
    }

    fn local(&self, p: Point3) -> [f64; 3] {
        let d = p - self.origin;
        [d.dot(self.x), d.dot(self.y), d.dot(self.z)]
    }
}

#[derive(Clone, Copy)]
enum Shape {
    /// Bottom radius at local `z = 0`, top radius at `z = height`.
    Cone(f64, f64, f64),
    Box([f64; 3]),
    Ball(f64),
}

#[derive(Clone, Copy)]
struct Body {
    frame: Frame,
    shape: Shape,
}

impl Body {
    fn scaled(self, scene: &Scene) -> Self {
        let s = scene.0;
        Self {
            frame: self.frame.moved(scene),
            shape: match self.shape {
                Shape::Cone(r0, r1, h) => Shape::Cone(r0 * s, r1 * s, h * s),
                Shape::Box(d) => Shape::Box(d.map(|x| x * s)),
                Shape::Ball(r) => Shape::Ball(r * s),
            },
        }
    }

    fn build(&self, topo: &mut Topology) -> SolidId {
        let solid = match self.shape {
            Shape::Cone(r0, r1, h) if r0.to_bits() == r1.to_bits() => {
                make_cylinder(topo, r0, h).unwrap()
            }
            Shape::Cone(r0, r1, h) => make_cone(topo, r0, r1, h).unwrap(),
            Shape::Box(d) => make_box(topo, d[0], d[1], d[2]).unwrap(),
            Shape::Ball(r) => make_sphere(topo, r, 32).unwrap(),
        };
        transform_solid(topo, solid, &self.frame.matrix())
            .unwrap_or_else(|e| panic!("{e}: {:?}", self.frame.matrix()));
        solid
    }

    /// How far `p` lies outside the closed body, read in the frame alone (a
    /// lower bound of its distance for the cone, exact for the others).
    fn excess(&self, p: Point3) -> f64 {
        let [x, y, z] = self.frame.local(p);
        match self.shape {
            Shape::Cone(r0, r1, h) => {
                let rho = x.hypot(y);
                let radius = r0 + (r1 - r0) * z.clamp(0.0, h) / h;
                // The wall's outward offset, over the slant.
                let slant = h.hypot(r1 - r0);
                let wall = (rho - radius) * h / slant;
                wall.max(-z).max(z - h)
            }
            Shape::Box(d) => (0..3)
                .map(|k| (-[x, y, z][k]).max([x, y, z][k] - d[k]))
                .fold(f64::NEG_INFINITY, f64::max),
            Shape::Ball(r) => x.hypot(y).hypot(z) - r,
        }
    }
}

fn check(a: Body, b: Body, expected: f64, tol: f64, what: &str) {
    let mut topo = Topology::new();
    let (sa, sb) = (a.build(&mut topo), b.build(&mut topo));
    for (first, second, id_a, id_b, order) in [(a, b, sa, sb, "a b"), (b, a, sb, sa, "b a")] {
        let hit = material_distance(&topo, id_a, id_b)
            .unwrap_or_else(|e| panic!("{what} ({order}): refused: {e}"));
        assert!(
            (hit.distance - expected).abs() <= tol,
            "{what} ({order}): distance {} against {expected}",
            hit.distance
        );
        assert!(
            ((hit.point_b - hit.point_a).length() - hit.distance).abs() <= tol,
            "{what} ({order}): witnesses {} apart for distance {}",
            (hit.point_b - hit.point_a).length(),
            hit.distance
        );
        let (ea, eb) = (first.excess(hit.point_a), second.excess(hit.point_b));
        assert!(
            ea <= tol && eb <= tol,
            "{what} ({order}): witnesses outside their bodies by {ea} and {eb}"
        );
    }
}

/// A uniform scale, a rotation and a shift.
type Scene = (f64, Mat4, Vec3);

/// No motion, and a turn about a skew axis with a shift, at three scales.
fn scenes() -> Vec<Scene> {
    let turn = Mat4::rotation_z(0.7) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
    [0.1, 1.0, 10.0]
        .into_iter()
        .flat_map(|s| {
            [
                (s, Mat4::identity(), Vec3::new(0.0, 0.0, 0.0)),
                (s, turn, Vec3::new(300.0, -200.0, 100.0)),
            ]
        })
        .collect()
}

fn each_scene(a: Body, b: Body, gap: f64, what: &str) {
    for scene in scenes() {
        let s = scene.0;
        check(
            a.scaled(&scene),
            b.scaled(&scene),
            gap * s,
            1e-9 * (s + 1.0),
            &format!("{what}, scale {s}, shift {:?}", scene.2),
        );
    }
}

// `booleans/touching/cone-at-its-apex-or-along-a-line`, seed 1
// (cones-touching-f5f797d7ba321cf7): an inverted cone standing on its apex
// on top of a ball.
fn cone_on_ball(gap: f64) -> (Body, Body) {
    let r = 1.845_090_481_924_615_7;
    let cone = Body {
        frame: frame(
            [0.0; 3],
            [
                0.986_688_904_696_485_5,
                0.007_551_470_328_415_449,
                -0.162_443_776_872_889_08,
            ],
            [0.0, 0.998_921_242_823_137_9, 0.046_436_522_659_193_02],
            [
                0.162_619_203_505_766_53,
                -0.045_818_401_680_512_69,
                0.985_624_506_959_213_8,
            ],
        ),
        shape: Shape::Cone(0.0, 4.886_165_352_704_584, 7.975_256_418_084_808),
    };
    let ball = Body {
        frame: frame(
            [0.0, 0.0, -r - gap],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ),
        shape: Shape::Ball(r),
    };
    (cone, ball)
}

// cones-touching-c244c4c0cabe9ea0: a cone lying along a ruling on a box top.
fn cone_on_box(gap: f64) -> (Body, Body) {
    let w = 21.712_753_595_944_34;
    let cone = Body {
        frame: frame(
            [0.0; 3],
            [0.530_483_022_859_365_5, 0.0, -0.847_695_560_008_420_6],
            [0.0, 1.0, 0.0],
            [0.847_695_560_008_420_6, 0.0, 0.530_483_022_859_365_5],
        ),
        shape: Shape::Cone(0.0, 4.178_793_410_868_909, 6.677_583_387_103_26),
    };
    let block = Body {
        frame: frame(
            [-w, -w, -w - gap],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ),
        shape: Shape::Box([2.0 * w, 2.0 * w, w]),
    };
    (cone, block)
}

// cones-touching-d9fa0358ec4b597c: two cones on skew axes, tip to tip.
fn cone_on_cone(gap: f64) -> (Body, Body) {
    let upper = Body {
        frame: frame(
            [0.0; 3],
            [
                0.971_100_739_037_588_1,
                -0.068_777_128_312_877_77,
                -0.228_545_534_328_903_73,
            ],
            [0.0, 0.957_579_766_766_784_7, -0.288_168_336_704_208_3],
            [
                0.238_669_970_127_475_76,
                0.279_840_484_740_689_23,
                0.929_906_419_194_666,
            ],
        ),
        shape: Shape::Cone(0.0, 1.552_600_661_119_152_5, 3.098_081_999_416_511),
    };
    let lower = Body {
        frame: frame(
            [0.0, 0.0, -gap],
            [
                0.999_999_663_139_742_2,
                -7.532_637_559_181_492e-6,
                0.000_820_770_163_827_947_3,
            ],
            [
                8.470_329_472_543_003e-22,
                -0.999_957_889_190_298_5,
                -0.009_177_137_139_811_577,
            ],
            [
                0.000_820_804_728_579_674_5,
                0.009_177_134_048_398_792,
                -0.999_957_552_344_225_9,
            ],
        ),
        shape: Shape::Cone(0.0, 2.311_241_749_871_209_4, 3.533_081_500_383_975_3),
    };
    (upper, lower)
}

#[test]
fn pointed_cone_contacts_measure_zero() {
    for (name, (a, b)) in [
        ("apex on a ball", cone_on_ball(0.0)),
        ("ruling on a box", cone_on_box(0.0)),
        ("tip to tip", cone_on_cone(0.0)),
    ] {
        each_scene(a, b, 0.0, name);
    }
}

#[test]
fn pointed_cone_gaps_and_overlaps_beside_contact() {
    for gap in [1e-6, 1e-3, 0.25] {
        for (name, (a, b)) in [
            ("apex over a ball", cone_on_ball(gap)),
            ("ruling over a box", cone_on_box(gap)),
            ("tips apart", cone_on_cone(gap)),
        ] {
            each_scene(a, b, gap, &format!("{name} by {gap}"));
        }
    }
    for push in [1e-6, 1e-3, 0.25] {
        for (name, (a, b)) in [
            ("apex into a ball", cone_on_ball(-push)),
            ("ruling into a box", cone_on_box(-push)),
            ("tips crossed", cone_on_cone(-push)),
        ] {
            each_scene(a, b, 0.0, &format!("{name} by {push}"));
        }
    }
}

// `booleans/degenerate/cone-cut-through-its-apex`: seed 1
// (cone-apex-cuts-c4c29686b3550722, a pointed cone) and seed 37
// (cone-apex-cuts-a2b5f316c96f8212, a frustum cut through its virtual
// apex), each with a box slab across it.
#[test]
fn boxes_cutting_through_a_cone_share_material() {
    let pointed = (
        Body {
            frame: frame(
                [
                    -2.183_346_418_775_693_5,
                    -3.409_623_904_237_758_3,
                    0.808_373_670_184_197_5,
                ],
                [
                    -0.109_165_587_016_621_49,
                    -0.264_198_456_074_524_4,
                    -0.958_270_343_076_083_3,
                ],
                [
                    0.176_503_235_035_947_06,
                    0.943_560_550_572_826_2,
                    -0.280_250_058_741_386_3,
                ],
                [
                    0.978_227_725_344_749_1,
                    -0.199_731_477_765_881_57,
                    -0.056_372_459_200_352_94,
                ],
            ),
            shape: Shape::Cone(6.0, 0.0, 8.0),
        },
        Body {
            frame: frame(
                [
                    -6.520_740_901_227_974,
                    8.209_873_163_298_914,
                    13.346_886_221_563_619,
                ],
                [
                    0.661_446_485_875_077_9,
                    -0.749_224_457_457_361_8,
                    -0.033_930_202_935_324_665,
                ],
                [
                    3.469_446_951_953_614e-18,
                    0.045_240_731_180_732_366,
                    -0.998_976_113_949_794_6,
                ],
                [
                    0.749_992_364_176_802_9,
                    0.660_769_240_045_233_3,
                    0.029_924_322_657_914_497,
                ],
            ),
            shape: Shape::Box([24.0, 24.0, 7.2]),
        },
    );
    let frustum = (
        Body {
            frame: frame(
                [
                    4.287_634_044_102_619,
                    -4.737_390_228_445_289,
                    -1.133_925_703_855_344_3,
                ],
                [
                    0.015_421_378_329_328_883,
                    0.999_874_639_728_863_7,
                    0.003_589_696_017_614_441,
                ],
                [
                    -0.115_712_753_971_618_4,
                    0.005_350_652_200_709_405,
                    -0.993_268_306_697_304_7,
                ],
                [
                    -0.993_162_997_527_962_6,
                    0.014_902_192_727_992_036,
                    0.115_780_762_621_302_32,
                ],
            ),
            shape: Shape::Cone(6.0, 3.0, 4.0),
        },
        Body {
            frame: frame(
                [
                    -8.083_913_307_418_088,
                    -4.162_732_735_699_397,
                    11.422_131_993_332_577,
                ],
                [
                    0.781_300_016_453_395,
                    0.586_777_273_080_122_4,
                    -0.212_750_360_955_228_87,
                ],
                [0.0, -0.340_861_063_318_288_6, -0.940_113_682_228_658],
                [
                    -0.624_155_657_099_993_4,
                    0.734_510_835_393_312_3,
                    -0.266_314_754_378_900_6,
                ],
            ),
            shape: Shape::Box([24.0, 24.0, 7.2]),
        },
    );
    for (name, (a, b)) in [("pointed", pointed), ("frustum", frustum)] {
        each_scene(a, b, 0.0, name);
    }
}

// The foot falls on the common diagonal of the box top's two triangles.
// Rounding the two sets of barycentric coordinates independently can put
// the foot just outside both triangles. It is still on the bounded face.
#[test]
fn apex_above_a_face_diagonal() {
    for w in [26.895_571_811_192_64, 27.705_229_673_125_38, 4.0] {
        let gap = 0.0625;
        let axes = |o| frame(o, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let cone = Body {
            frame: axes([0.0, 0.0, gap]),
            shape: Shape::Cone(0.0, 2.0, 5.0),
        };
        let block = Body {
            frame: axes([-w, -w, -w]),
            shape: Shape::Box([2.0 * w, 2.0 * w, w]),
        };
        each_scene(cone, block, gap, "apex above a diagonal");
    }
}

// Review of #2852. The centre and off-centre feet lie on a face diagonal.
// Both the positive certificate and the common-point test need this foot.
#[test]
fn ball_over_a_rotated_box_diagonal() {
    let axes = |o| frame(o, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let block = Body {
        frame: axes([0.0; 3]),
        shape: Shape::Box([2.0, 3.0, 1.0]),
    };
    for angle in [1.0_f64, 20.0, 26.0, 30.0] {
        let turn = Mat4::rotation_y(angle.to_radians());
        let scene = (1.0, turn, Vec3::new(0.0, 0.0, 0.0));
        for [x, y] in [[1.0, 1.5], [0.5, 0.75], [0.5, 2.25]] {
            for gap in [0.0, 0.5] {
                let ball = Body {
                    frame: axes([x, y, 1.2 + gap]),
                    shape: Shape::Ball(0.2),
                };
                check(
                    ball.scaled(&scene),
                    block.scaled(&scene),
                    gap,
                    1e-12,
                    &format!("ball over a diagonal at {angle} degrees, ({x}, {y}), gap {gap}"),
                );
            }
        }
    }
}

// The two long sides of a thin triangle have almost the same direction.
// A second projection of a witness on the top face must keep that witness.
#[test]
fn gaps_above_slender_faces() {
    let axes = |o| frame(o, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    for width in [0.001, 0.0001] {
        let block = Body {
            frame: axes([0.0; 3]),
            shape: Shape::Box([2.0, width, 1.0]),
        };
        for angle in [0.1, -0.6, 1.3] {
            let turn = Mat4::rotation_z(angle) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
            let scene = (1.0, turn, Vec3::new(0.0, 0.0, 0.0));
            for [x, y] in [[1.8, 0.9], [0.6, 0.2], [0.6, 0.7]] {
                for gap in [0.5, 0.0] {
                    let ball = Body {
                        frame: axes([x, y * width, 1.2 + gap]),
                        shape: Shape::Ball(0.2),
                    };
                    check(
                        ball.scaled(&scene),
                        block.scaled(&scene),
                        gap,
                        1e-12,
                        &format!("width {width}, rotation {angle}, ({x}, {y}), gap {gap}"),
                    );
                }
            }
        }
    }
}

// A tiny tilt in the line from a ball to its foot is magnified over
// the whole edge by the support bound. Include points near both ends.
#[test]
fn small_ball_beside_a_long_rotated_edge() {
    let axes = |o| frame(o, [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let turn = Mat4::rotation_z(0.1) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
    let scene = (1., turn, Vec3::new(0., 0., 0.));
    for (height, radius, gap) in [(10., 0.01, 0.001), (30., 0.05, 0.01), (100., 0.1, 0.001)] {
        let block = Body {
            frame: axes([0.; 3]),
            shape: Shape::Box([2., 1., height]),
        };
        for along in [0.3, 0.5, 0.7, 0.001, 0.999] {
            for distance in [gap, 0.] {
                let k = (radius + distance) / std::f64::consts::SQRT_2;
                let ball = Body {
                    frame: axes([2. + k, 1. + k, height * along]),
                    shape: Shape::Ball(radius),
                };
                check(
                    block.scaled(&scene),
                    ball.scaled(&scene),
                    distance,
                    1e-12,
                    &format!("height {height}, radius {radius}, along {along}, gap {distance}"),
                );
            }
        }
    }
}

// The box ends at (2, 1, z) along u. The lower rim starts exactly
// `gap` farther along u and the upper rim lies strictly beyond it.
// Turning the cylinder axis around u preserves those supporting planes
// while changing the convergence of alternating projections.
#[test]
fn tilted_rim_beside_a_long_edge() {
    let q = std::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(q, q, 0.);
    let turn = Mat4::rotation_z(0.1) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
    let (s, c) = 0.6_f64.sin_cos();
    let radius = 0.05;
    let block = Body {
        frame: frame([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]),
        shape: Shape::Box([2., 1., 10.]),
    };
    for side in [
        Vec3::new(0., 0., 1.),
        Vec3::new(-q * 0.12_f64.cos(), q * 0.12_f64.cos(), 0.12_f64.sin()),
    ] {
        let x = u * s - side * c;
        let z = u * c + side * s;
        for top in [radius, 0.5 * radius] {
            for gap in [0.001, 1e-6] {
                let rim = Body {
                    frame: Frame {
                        origin: Point3::new(2., 1., 5.) + u * gap + x * radius,
                        x,
                        y: side.cross(u),
                        z,
                    },
                    shape: Shape::Cone(radius, top, 1.),
                };
                for rotation in [turn, Mat4::identity()] {
                    let scene = (1., rotation, Vec3::new(0., 0., 0.));
                    check(
                        block.scaled(&scene),
                        rim.scaled(&scene),
                        gap,
                        1e-12,
                        &format!("side {side:?}, upper radius {top}, gap {gap}, turn {rotation:?}"),
                    );
                }
            }
        }
    }
}

// At two fifths of the ruling, the wall and the box edge have opposite
// supporting normals. The facing points are exactly `gap` apart. Tilting
// the ruling about the gap preserves this even when the squared distance
// varies too little along the edge to locate the pair by subtraction.
#[test]
fn nearly_parallel_ruling_beside_a_long_edge() {
    let q = std::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(q, q, 0.);
    let turn = Mat4::rotation_z(0.1) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
    let block = Body {
        frame: frame([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]),
        shape: Shape::Box([2., 1., 10.]),
    };
    let (radius, height) = (0.5_f64, 4.);
    for top in [radius, 0.5 * radius, 0.] {
        let (s, c) = (radius - top).atan2(height).sin_cos();
        for tilt in [1e-6_f64, 1e-4, 0., 0.1] {
            let ruling = Vec3::new(-q * tilt.sin(), q * tilt.sin(), tilt.cos());
            let z = ruling * c - u * s;
            let x = -(u * c + ruling * s);
            for gap in [0.001, 1e-5] {
                let rho = radius + (top - radius) * 0.4;
                let wall = Body {
                    frame: Frame {
                        origin: Point3::new(2., 1., 5.) + u * gap - x * rho - z * (height * 0.4),
                        x,
                        y: z.cross(x),
                        z,
                    },
                    shape: Shape::Cone(radius, top, height),
                };
                for rotation in [Mat4::identity(), turn] {
                    let scene = (1., rotation, Vec3::new(0., 0., 0.));
                    check(
                        block.scaled(&scene),
                        wall.scaled(&scene),
                        gap,
                        1e-12,
                        &format!(
                            "wall tilt {tilt}, upper radius {top}, gap {gap}, turn {rotation:?}"
                        ),
                    );
                }
            }
        }
    }
}

// The rod and the box touch parallel support planes a known distance
// apart. Relative to the thin rod the foot can be many radii from its
// base. Normalizing a rounded station error then tilts the proposed
// support plane enough to lose even a well-resolved gap.
#[test]
fn a_long_thin_rod_beside_a_box_corner() {
    let block = Body {
        frame: frame([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]),
        shape: Shape::Box([2., 1., 3.]),
    };
    let corner = Point3::new(2., 1., 3.);
    let u = v([1., 1., 1.]).normalize().unwrap();
    let side = v([0., 0., 1.]).cross(u).normalize().unwrap();
    for (radius, height) in [(0.01, 6.), (0.25, 20.), (0.0005, 20.)] {
        for spin in [0_f64, 1.1, 2.] {
            let z = side * spin.cos() + u.cross(side) * spin.sin();
            for gap in [0.01, 0.0001] {
                let rod = Body {
                    frame: Frame {
                        origin: corner + u * (gap + radius) - z * (0.8 * height),
                        x: -u,
                        y: z.cross(-u),
                        z,
                    },
                    shape: Shape::Cone(radius, radius, height),
                };
                check(
                    block,
                    rod,
                    gap,
                    1e-12,
                    &format!("rod r={radius} h={height} spin={spin} gap={gap}"),
                );
            }
        }
    }
}

// At a small gap far from the origin, subtracting the two rounded
// witnesses can swing the proposed support outside a rim's normal cone.
// The leftmost point of the lower circle faces the corner or edge along
// -u. The entire rod lies beyond the plane through that point.
#[test]
fn a_short_gap_to_a_displaced_rim() {
    let block = Body {
        frame: frame([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]),
        shape: Shape::Box([2., 1., 3.]),
    };
    let scene = (
        1.,
        Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4),
        v([30000., 10000., -20000.]),
    );
    for (p, n) in [
        (Point3::new(2., 1., 3.), v([1., 1., 1.])),
        (Point3::new(2., 1., 1.2), v([1., 1., 0.])),
    ] {
        let u = n.normalize().unwrap();
        let side = v([1., 0., 0.]).cross(u).normalize().unwrap();
        for tilt in [0.00001_f64, 0.07, 0.72] {
            let (s, c) = tilt.sin_cos();
            let x = u * c - side * s;
            let z = u * s + side * c;
            for gap in [1.5e-8, 3e-8, 8e-8] {
                let radius = 0.75;
                for top in [radius, 0.] {
                    let rod = Body {
                        frame: Frame {
                            origin: p + u * gap + x * radius,
                            x,
                            y: z.cross(x),
                            z,
                        },
                        shape: Shape::Cone(radius, top, 1.5),
                    };
                    check(
                        block.scaled(&scene),
                        rod.scaled(&scene),
                        gap,
                        1e-10,
                        &format!("rim at {p:?} tilt={tilt} gap={gap} top={top}"),
                    );
                }
            }
        }
    }
}

// The sheared box supports u along its entire high edge parallel to by.
// The closest point of the lower rim is gap beyond p along u. Tilting
// the cone away from the parallel ruling puts the apex strictly beyond
// that plane, so the supporting pair realizes the prescribed gap.
#[test]
fn a_cone_rim_next_to_an_almost_parallel_box_edge() {
    let shift = Point3::new(300., -200., 100.);
    let bx = v([1., 0., 0.]);
    let (sn, cs) = 0.07307_f64.sin_cos();
    let by = v([sn, cs, 0.]);
    let bz = v([-0.01043, -0.25408, 0.96713]);
    let block = Body {
        frame: Frame {
            origin: shift,
            x: bx,
            y: by,
            z: bz,
        },
        shape: Shape::Box([9.457, 1.59, 2.18369]),
    };
    let p = shift + bx * 9.457 + by * 1.17247 + bz * 2.18369;
    let (a, b) = (0.61102_f64 + 1e-6).sin_cos();
    let u = v([cs * a, -sn * a, b]);
    let (radius, height) = (2.5774_f64, 49.7237);
    let gap = 1.11885e-6;
    let q = p + u * gap;
    let (s, c) = (5.84e-9 - radius.atan2(height)).sin_cos();
    let z = -by * c + u * s;
    let x = -by * s - u * c;
    let cone = Body {
        frame: Frame {
            origin: q - x * radius,
            x,
            y: z.cross(x),
            z,
        },
        shape: Shape::Cone(radius, 0., height),
    };
    let mut topo = Topology::new();
    let (sa, sb) = (block.build(&mut topo), cone.build(&mut topo));
    for (first, second, pa, pb) in [(sa, sb, p, q), (sb, sa, q, p)] {
        let hit = material_distance(&topo, first, second).unwrap();
        assert!((hit.distance - gap).abs() < 1e-12);
        assert!(((hit.point_b - hit.point_a).length() - hit.distance).abs() < 1e-12);
        assert!((hit.point_a - pa).length() < 1e-10);
        assert!((hit.point_b - pb).length() < 1e-10);
    }
}

// A box corner is one gap along the outward normal of a cone ruling
// through the apex. That ruling's tangent plane and the support plane
// of the box are parallel, and the apex and corner attain the gap.
// Far from the origin, subtracting their rounded positions can turn
// the direction far enough to select the opposite end of the ruling.
#[test]
fn a_corner_above_a_distant_cone_tip() {
    let block = Body {
        frame: frame([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]),
        shape: Shape::Box([1., 2., 3.]),
    };
    let r = 0.09;
    let h = 3.;
    let n = v([0.6 * h, 0.8 * h, r]).normalize().unwrap();
    for gap in [3e-5, 3e-7, 3e-8] {
        let cone = Body {
            frame: Frame {
                origin: Point3::new(0., 0., -h) - n * gap,
                ..block.frame
            },
            shape: Shape::Cone(r, 0., h),
        };
        for turn in [
            Mat4::rotation_x(0.),
            Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4),
        ] {
            let scene = (1., turn, v([30000., 10000., -20000.]));
            check(block.scaled(&scene), cone.scaled(&scene), gap, 1e-10, "tip");
        }
    }
}
