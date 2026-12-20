//! A cylinder through a torus's tube, crossing it twice (kernel-bench tori
//! cases `tori-59cf39aa90eb5217` and `tori-0555acbc6af7e6be`).
//!
//! Each torus face of `torus ∩ cylinder` and `torus ∖ cylinder` (and of the
//! complementary `cylinder ∖ torus` and the union) is a periodic band: a
//! piece of the tube between two cuts across it, bounded by two loops that
//! each wind the tube once and the ring not at all. The solid tessellation
//! meshed it with its band mesher, but the face's own mesh entry point read
//! it only in the chart, where one loop is a hole that winds a period, and
//! refused it ("torus hole winds a parameter period"). Validation meshes the
//! faces of a two-lump result one by one, so the sound intersection and cut
//! were declined. A periodic band is now meshed by the band mesher there too.
//!
//! Witnesses are independent of the kernel: the torus and cylinder in closed
//! form, and the volume and torus area inside the cylinder integrated in the
//! torus's own coordinates. A face that only looks like a band (its loops
//! turning the same way round the tube) is still refused.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::f64::consts::{PI, TAU};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::primitives::{make_cylinder, make_torus};
use remus_operations::tessellate::TriangleMesh;
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

/// A torus and a cylinder as the suite places them: frame columns `x, y, z`
/// and origin; the cylinder's axis is its frame's `z`, from its origin up.
struct Scene {
    origin: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
    major: f64,
    minor: f64,
    c_origin: [f64; 3],
    c_x: [f64; 3],
    c_y: [f64; 3],
    c_z: [f64; 3],
    radius: f64,
    height: f64,
}

/// `tori-59cf39aa90eb5217` (seed 1) and `tori-0555acbc6af7e6be` (seed 37).
const SCENES: [Scene; 2] = [
    Scene {
        origin: [
            1.299_553_522_762_730_4,
            2.844_509_073_525_924_4,
            0.468_266_761_561_110_47,
        ],
        x: [
            0.950_665_366_143_101_6,
            0.255_257_149_567_214_9,
            0.176_292_793_984_391_3,
        ],
        y: [0.0, -0.568_286_343_295_287_6, 0.822_830_864_773_600_2],
        z: [
            0.310_218_248_360_734_8,
            -0.782_236_805_333_839_5,
            -0.540_250_144_622_938_9,
        ],
        major: 2.129_463_303_702_963,
        minor: 0.564_554_489_422_592_1,
        c_origin: [
            4.150_909_682_842_369,
            1.662_078_484_218_865,
            3.402_560_849_943_699_7,
        ],
        c_x: [
            0.742_811_040_582_463,
            0.250_235_235_235_538_37,
            -0.620_978_328_957_954_1,
        ],
        c_y: [0.0, -0.927_523_949_778_211_5, -0.373_763_725_617_970_2],
        c_z: [
            -0.669_501_126_204_279_4,
            0.277_635_821_958_262_7,
            -0.688_975_030_299_909_6,
        ],
        radius: 1.239_376_370_164_000_2,
        height: 8.517_853_214_811_852,
    },
    Scene {
        origin: [
            2.667_438_518_321_214,
            -0.877_529_910_468_356_7,
            1.848_927_172_279_527_3,
        ],
        x: [
            0.976_302_756_468_170_2,
            -0.177_422_969_702_412_75,
            0.123_911_329_323_147_73,
        ],
        y: [0.0, 0.572_578_929_262_102_5, 0.819_849_601_917_976_4],
        z: [
            -0.216_409_167_348_919_96,
            -0.800_421_426_241_852_3,
            0.559_010_386_934_184,
        ],
        major: 1.270_005_930_942_549,
        minor: 0.345_699_274_886_552_05,
        c_origin: [
            0.774_350_698_680_226_4,
            -1.781_974_121_392_449_4,
            0.417_194_154_231_179_9,
        ],
        c_x: [
            0.666_721_790_465_791_4,
            -0.398_048_879_326_536_2,
            -0.630_110_421_898_398_6,
        ],
        c_y: [0.0, 0.845_437_770_669_761_6, -0.534_073_942_375_906_9],
        c_z: [
            0.745_306_684_605_8,
            0.356_078_735_101_988_5,
            0.563_671_784_188_350_5,
        ],
        radius: 0.721_902_789_888_328,
        height: 5.080_023_723_770_196,
    },
];

/// The display deflection the band meshes are read at.
const DEFLECTION: f64 = 1e-3;

fn frame(o: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// A rigid motion: a turn about a unit axis by `angle`, then `t`.
fn motion(axis: [f64; 3], angle: f64, t: [f64; 3]) -> Mat4 {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let (x, y, z) = (axis[0] / n, axis[1] / n, axis[2] / n);
    let (s, c) = angle.sin_cos();
    let k = 1.0 - c;
    Mat4([
        [c + x * x * k, x * y * k - z * s, x * z * k + y * s, t[0]],
        [y * x * k + z * s, c + y * y * k, y * z * k - x * s, t[1]],
        [z * x * k - y * s, z * y * k + x * s, c + z * z * k, t[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// The scene's torus and cylinder in closed form, moved by `m`.
struct Closed {
    centre: Point3,
    tx: Vec3,
    ty: Vec3,
    tz: Vec3,
    major: f64,
    minor: f64,
    c_origin: Point3,
    c_axis: Vec3,
    radius: f64,
    height: f64,
}

impl Closed {
    fn new(s: &Scene, m: &Mat4) -> Self {
        let p = |a: [f64; 3]| m.mul_point(Point3::new(a[0], a[1], a[2]));
        let d = |a: [f64; 3]| {
            let r = &m.0;
            Vec3::new(
                r[0][0] * a[0] + r[0][1] * a[1] + r[0][2] * a[2],
                r[1][0] * a[0] + r[1][1] * a[1] + r[1][2] * a[2],
                r[2][0] * a[0] + r[2][1] * a[1] + r[2][2] * a[2],
            )
        };
        Self {
            centre: p(s.origin),
            tx: d(s.x),
            ty: d(s.y),
            tz: d(s.z),
            major: s.major,
            minor: s.minor,
            c_origin: p(s.c_origin),
            c_axis: d(s.c_z),
            radius: s.radius,
            height: s.height,
        }
    }

    /// Signed distance from the torus (negative inside the tube).
    fn torus_distance(&self, p: Point3) -> f64 {
        let d = p - self.centre;
        let h = d.dot(self.tz);
        let radial = (d - self.tz * h).length();
        (radial - self.major).hypot(h) - self.minor
    }

    /// The torus's outward normal nearest `p`.
    fn torus_normal(&self, p: Point3) -> Vec3 {
        let d = p - self.centre;
        let h = d.dot(self.tz);
        let radial = d - self.tz * h;
        let ring = radial * (self.major / radial.length());
        (d - ring).normalize().unwrap()
    }

    /// Distance from the cylinder's axis less its radius, and the height
    /// along the axis.
    fn cylinder_reading(&self, p: Point3) -> (f64, f64) {
        let d = p - self.c_origin;
        let h = d.dot(self.c_axis);
        ((d - self.c_axis * h).length() - self.radius, h)
    }

    /// Positive outside the (finite) cylinder, negative inside.
    fn cylinder_side(&self, p: Point3) -> f64 {
        let (wall, h) = self.cylinder_reading(p);
        wall.max(-h).max(h - self.height)
    }

    /// The torus point at tube radius `rho`, tube angle `v`, ring angle `u`.
    fn torus_point(&self, rho: f64, v: f64, u: f64) -> Point3 {
        let k = self.major + rho * v.cos();
        self.centre + self.tx * (k * u.cos()) + self.ty * (k * u.sin()) + self.tz * (rho * v.sin())
    }

    /// How much ring angle the circle at `(rho, v)` spends inside the
    /// cylinder: a fine scan for sign changes, each bisected.
    fn ring_angle_inside(&self, rho: f64, v: f64) -> f64 {
        const SCAN: usize = 720;
        let side = |u: f64| self.cylinder_side(self.torus_point(rho, v, u));
        #[allow(clippy::cast_precision_loss)]
        let at = |i: usize| TAU * i as f64 / SCAN as f64;
        let mut inside = 0.0;
        let mut prev = side(0.0);
        for i in 0..SCAN {
            let (lo, hi) = (at(i), at(i + 1));
            let next = side(hi);
            if prev < 0.0 && next < 0.0 {
                inside += hi - lo;
            } else if (prev < 0.0) != (next < 0.0) {
                let (mut a, mut b) = (lo, hi);
                for _ in 0..60 {
                    let mid = 0.5 * (a + b);
                    if (side(mid) < 0.0) == (prev < 0.0) {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                let cross = 0.5 * (a + b);
                inside += if prev < 0.0 { cross - lo } else { hi - cross };
            }
            prev = next;
        }
        inside
    }

    /// Volume of the torus inside the cylinder and area of the torus inside
    /// it: `∫∫∫ ρ (R + ρ cos v) dρ dv du` over the inside, Gauss–Legendre in
    /// `ρ`, the periodic trapezoid rule in `v`; the area is the slice `ρ = r`.
    fn inside(&self) -> (f64, f64) {
        const NODES: [(f64, f64); 8] = [
            (-0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
            (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
            (-0.525_532_409_916_329, 0.313_706_645_877_887_3),
            (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
            (0.183_434_642_495_649_8, 0.362_683_783_378_362),
            (0.525_532_409_916_329, 0.313_706_645_877_887_3),
            (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
            (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
        ];
        const ROWS: usize = 48;
        let r = self.minor;
        let (mut volume, mut area) = (0.0, 0.0);
        for j in 0..ROWS {
            #[allow(clippy::cast_precision_loss)]
            let v = TAU * j as f64 / ROWS as f64;
            #[allow(clippy::cast_precision_loss)]
            let dv = TAU / ROWS as f64;
            for (x, w) in NODES {
                let rho = 0.5 * r * (x + 1.0);
                volume += 0.5
                    * r
                    * w
                    * dv
                    * rho
                    * (self.major + rho * v.cos())
                    * self.ring_angle_inside(rho, v);
            }
            area += dv * r * (self.major + r * v.cos()) * self.ring_angle_inside(r, v);
        }
        (volume, area)
    }

    fn torus_volume(&self) -> f64 {
        2.0 * PI * PI * self.major * self.minor * self.minor
    }

    fn torus_area(&self) -> f64 {
        4.0 * PI * PI * self.major * self.minor
    }
}

fn build(scene: &Scene, m: &Mat4) -> (Topology, SolidId, SolidId) {
    let mut topo = Topology::new();
    let torus = make_torus(&mut topo, scene.major, scene.minor, 32).unwrap();
    let place = *m * frame(scene.origin, scene.x, scene.y, scene.z);
    transform_solid(&mut topo, torus, &place).unwrap();
    let cylinder = make_cylinder(&mut topo, scene.radius, scene.height).unwrap();
    let place = *m * frame(scene.c_origin, scene.c_x, scene.c_y, scene.c_z);
    transform_solid(&mut topo, cylinder, &place).unwrap();
    (topo, torus, cylinder)
}

fn exact(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> SolidId {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    boolean_with_context(topo, op, a, b, &context)
        .unwrap()
        .solid
}

fn torus_faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| topo.face(f).unwrap().surface().type_tag() == "torus")
        .collect()
}

fn errors(topo: &Topology, solid: SolidId) -> Vec<String> {
    validate_solid(topo, solid)
        .unwrap_or_else(|e| panic!("validation declined the solid: {e}"))
        .issues
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.description)
        .collect()
}

fn triangle(mesh: &TriangleMesh, t: &[u32]) -> [Point3; 3] {
    [0, 1, 2].map(|k| mesh.positions[t[k] as usize])
}

/// One band face's own mesh, read against the closed forms: on the torus,
/// facing the face's way out, wholly on the `inside` (or outside) of the
/// cylinder up to the chord error, and open only along the cylinder's wall,
/// where its two loops lie. Returns the mesh's area.
fn check_band_mesh(
    topo: &Topology,
    face: FaceId,
    shapes: &Closed,
    inside: bool,
    what: &str,
) -> f64 {
    let reversed = topo.face(face).unwrap().is_reversed();
    let sampled = remus_operations::tessellate::tessellate_with_uvs(topo, face, DEFLECTION)
        .unwrap_or_else(|e| panic!("{what}: band face not meshed: {e}"));
    let mesh = sampled.mesh;
    let remus_topology::face::FaceSurface::Torus(torus) = topo.face(face).unwrap().surface() else {
        panic!("expected torus face");
    };
    assert_eq!(mesh.positions.len(), sampled.uvs.len());
    for (&p, [u, v]) in mesh.positions.iter().zip(sampled.uvs) {
        assert!(
            (torus.evaluate(u, v) - p).length() < 1e-7,
            "{what}: UV off vertex"
        );
    }
    assert!(!mesh.indices.is_empty(), "{what}: empty band mesh");
    for p in &mesh.positions {
        let off = shapes.torus_distance(*p).abs();
        assert!(off < 1e-7, "{what}: mesh vertex {off:e} off the torus");
    }
    let mut area = 0.0;
    let mut directed = std::collections::BTreeMap::<(u32, u32), i32>::new();
    for t in mesh.indices.chunks_exact(3) {
        let [a, b, c] = triangle(&mesh, t);
        let n = (b - a).cross(c - a);
        area += 0.5 * n.length();
        let centroid = Point3::new(
            (a.x() + b.x() + c.x()) / 3.0,
            (a.y() + b.y() + c.y()) / 3.0,
            (a.z() + b.z() + c.z()) / 3.0,
        );
        let out = shapes.torus_normal(centroid) * if reversed { -1.0 } else { 1.0 };
        assert!(n.dot(out) > 0.0, "{what}: a triangle faces into the face");
        let side = shapes.cylinder_side(centroid);
        if inside {
            assert!(
                side < DEFLECTION,
                "{what}: triangle {side:e} outside the cylinder"
            );
        } else {
            assert!(
                side > -DEFLECTION,
                "{what}: triangle {side:e} inside the cylinder"
            );
        }
        for k in 0..3 {
            *directed.entry((t[k], t[(k + 1) % 3])).or_default() += 1;
        }
    }
    let mut open = std::collections::BTreeMap::new();
    for (&(a, b), &uses) in &directed {
        assert_eq!(uses, 1, "{what}: a directed edge used {uses} times");
        if !directed.contains_key(&(b, a)) {
            assert!(open.insert(a, b).is_none(), "{what}: branched boundary");
            for g in [a, b] {
                let (wall, _) = shapes.cylinder_reading(mesh.positions[g as usize]);
                assert!(
                    wall.abs() < 1e-6,
                    "{what}: open edge {wall:e} off the cylinder's wall"
                );
            }
        }
    }
    let mut loops = 0;
    while let Some((&start, _)) = open.first_key_value() {
        let mut current = start;
        loop {
            current = open.remove(&current).expect("open boundary chain");
            if current == start {
                break;
            }
        }
        loops += 1;
    }
    assert_eq!(loops, 2, "{what}: a band has two boundary loops");
    area
}

/// Every Boolean of the pair, in both orders, validated and read against
/// the closed forms; `m` moves the whole scene.
fn check_scene(scene: &Scene, m: &Mat4, what: &str) {
    let shapes = Closed::new(scene, m);
    let (volume_in, area_in) = shapes.inside();
    let volume_out = shapes.torus_volume() - volume_in;
    let area_out = shapes.torus_area() - area_in;
    let cylinder_volume = PI * scene.radius * scene.radius * scene.height;

    let (mut topo, torus, cylinder) = build(scene, m);
    // (operation, operands, its volume, whether its torus faces lie inside
    // the cylinder, the torus area they hold)
    let cases = [
        (
            "a ∩ b",
            BooleanOp::Intersect,
            torus,
            cylinder,
            volume_in,
            true,
            area_in,
        ),
        (
            "b ∩ a",
            BooleanOp::Intersect,
            cylinder,
            torus,
            volume_in,
            true,
            area_in,
        ),
        (
            "a ∖ b",
            BooleanOp::Cut,
            torus,
            cylinder,
            volume_out,
            false,
            area_out,
        ),
        (
            "b ∖ a",
            BooleanOp::Cut,
            cylinder,
            torus,
            cylinder_volume - volume_in,
            true,
            area_in,
        ),
        (
            "a ∪ b",
            BooleanOp::Fuse,
            torus,
            cylinder,
            cylinder_volume + volume_out,
            false,
            area_out,
        ),
    ];
    let mut masses = Vec::new();
    for (name, op, a, b, volume, inside, torus_area) in cases {
        let what = format!("{what} {name}");
        let result = exact(&mut topo, op, a, b);
        let found = errors(&topo, result);
        assert!(found.is_empty(), "{what}: {found:?}");
        // The whole solid's closed mesh holds the integrated volume within
        // its chord slab.
        let solid = remus_operations::tessellate::tessellate_solid(&topo, result, DEFLECTION)
            .unwrap_or_else(|e| panic!("{what}: solid not meshed: {e}"));
        let (mut enclosed, mut boundary) = (0.0, 0.0);
        for t in solid.indices.chunks_exact(3) {
            let [a, b, c] = triangle(&solid, t);
            let (a, b, c) = (a - Point3::new(0.0, 0.0, 0.0), b - a, c - a);
            enclosed += a.dot(b.cross(c)) / 6.0;
            boundary += 0.5 * b.cross(c).length();
        }
        assert!(
            (enclosed - volume).abs() <= DEFLECTION * boundary,
            "{what}: mesh encloses {enclosed}, not {volume}"
        );
        masses.push(
            remus_operations::measure::mass_properties(&topo, result)
                .unwrap()
                .mass,
        );
        let bands = torus_faces(&topo, result);
        assert_eq!(bands.len(), 2, "{what}: the tube is crossed twice");
        let meshed: f64 = bands
            .iter()
            .enumerate()
            .map(|(i, &f)| check_band_mesh(&topo, f, &shapes, inside, &format!("{what} band {i}")))
            .sum();
        // The chord slab: a mesh within DEFLECTION of a surface whose
        // principal curvatures are at most 1/r reads its area to within
        // about 2 DEFLECTION / r of it.
        let slab = 2.0 * DEFLECTION / scene.minor * torus_area;
        assert!(
            (meshed - torus_area).abs() <= slab,
            "{what}: band meshes hold {meshed} of torus area, not {torus_area}"
        );
    }
    // The complementary pieces make up the operands in closed form.
    let [inter, inter_swapped, torus_less, cylinder_less, union] = masses[..] else {
        unreachable!()
    };
    let close = |got: f64, want: f64, what: &str| {
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: {got} against {want}"
        );
    };
    close(inter_swapped, inter, "b ∩ a against a ∩ b");
    close(inter + torus_less, shapes.torus_volume(), "a ∩ b + a ∖ b");
    close(inter + cylinder_less, cylinder_volume, "a ∩ b + b ∖ a");
    close(
        union + inter,
        cylinder_volume + shapes.torus_volume(),
        "a ∪ b + a ∩ b",
    );
}

#[test]
fn torus_cylinder_bands_validate_and_mesh() {
    for (i, scene) in SCENES.iter().enumerate() {
        check_scene(scene, &Mat4::identity(), &format!("scene {i}"));
    }
}

#[test]
fn moved_torus_cylinder_bands_validate_and_mesh() {
    let m = motion([0.3, -0.5, 0.7], 2.2, [3.76, -25.6, 18.1]);
    for (i, scene) in SCENES.iter().enumerate() {
        check_scene(scene, &m, &format!("moved scene {i}"));
    }
}

/// A band's own loops with the inner one turned round wind the tube the same
/// way: they bound no band and no chart region, and are still refused.
#[test]
fn loops_winding_the_same_way_are_still_refused() {
    use remus_topology::wire::{OrientedEdge, Wire};
    let scene = &SCENES[0];
    let (mut topo, torus, cylinder) = build(scene, &Mat4::identity());
    let result = exact(&mut topo, BooleanOp::Intersect, torus, cylinder);
    let band = torus_faces(&topo, result)[0];
    let face = topo.face(band).unwrap();
    let (outer, inner, surface) = (
        face.outer_wire(),
        face.inner_wires()[0],
        face.surface().clone(),
    );
    let turned: Vec<_> = topo
        .wire(inner)
        .unwrap()
        .edges()
        .iter()
        .rev()
        .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
        .collect();
    let turned = topo.add_wire(Wire::new(turned, true).unwrap());
    let bad = topo.add_face(remus_topology::face::Face::new(
        outer,
        vec![turned],
        surface,
    ));
    match remus_operations::tessellate::tessellate(&topo, bad, DEFLECTION) {
        Err(OperationsError::InvalidInput { reason }) => {
            assert_eq!(reason, "torus hole winds a parameter period");
        }
        other => panic!("expected the winding hole refused, got {other:?}"),
    }
}

#[test]
fn an_open_wire_does_not_bound_a_torus_band() {
    use remus_topology::wire::Wire;
    let scene = &SCENES[0];
    let (mut topo, torus, cylinder) = build(scene, &Mat4::identity());
    let result = exact(&mut topo, BooleanOp::Intersect, torus, cylinder);
    let band = torus_faces(&topo, result)[0];
    let face = topo.face(band).unwrap();
    let (outer, inner, surface) = (
        face.outer_wire(),
        face.inner_wires()[0],
        face.surface().clone(),
    );
    let copy = topo.wire(inner).unwrap().edges().to_vec();
    let open = topo.add_wire(Wire::new(copy, false).unwrap());
    let bad = topo.add_face(remus_topology::face::Face::new(outer, vec![open], surface));
    assert!(matches!(
        remus_operations::tessellate::tessellate(&topo, bad, DEFLECTION),
        Err(OperationsError::InvalidInput { .. })
    ));
}
