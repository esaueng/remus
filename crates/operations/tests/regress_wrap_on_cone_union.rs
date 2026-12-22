//! Labels wrapped onto a cone and fused to it (a consumer's Wrap emboss: a
//! rectangle and two discs on an R12 → R6 frustum 30 tall, at four places
//! and four depths).
//!
//! Four defects met here:
//!
//! - Two labels' caps lie on one offset cone, side by side. Phase EF found
//!   each cap's rim edges dozens of times on the other's infinite carrier
//!   and handed the pieces to that cap's splitter as sections, which it left
//!   out. Since #2847 an uncarried section on a cone face refuses the exact
//!   result, so a label set whose pieces' boxes overlap was refused: ten of
//!   the sixteen placements. A crossing certified off a cone face's trim is
//!   now dropped, as one off a plane's always was.
//! - Fusing the labels one at a time gave a wrong solid (less volume than the
//!   bare frustum), then that same refusal by accident: the ray classifier
//!   flattened a frustum's lateral with a hole in it into the disc of its
//!   rim, and read the next label's buried half as outside the frustum. It
//!   now reads the lateral on the cone, holes and all.
//! - At 75° the rectangle's hole crosses the lateral's chart seam, and the
//!   face splitter's polygon of it took in the rest of the turn: the next
//!   label's section was dropped as running through that hole. A section with
//!   a point certified on the face is now kept.
//! - The N-way fuse left some of the lateral's holes wound like its outer
//!   wire, so every result failed strict validation. It now orients them as
//!   a pairwise fuse does.
//!
//! Volumes are read against the wrap's own closed form, integrated over the
//! profile in the cone's development and independent of the kernel: at a
//! normal offset `d` the development's area grows by `1 + d tan β / ρ`, with
//! `β` the generator's angle from the base plane and `ρ` the distance from
//! the apex along it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cone;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_operations::wrap::{WrapCone, wrap_profile_on_cone};
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_polygon_wire};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const R_BASE: f64 = 12.0;
/// The apex of the R12 → R6 frustum's cone, and the tangent of its
/// generator's angle from the base plane.
const APEX: f64 = 60.0;
const TAN: f64 = APEX / R_BASE;
/// The plane of the profiles.
const SKETCH_X: f64 = 14.0;

/// One closed profile, `(y, z)` in its plane.
#[derive(Clone, Copy)]
enum Label {
    /// Centre and size.
    Rect([f64; 2], [f64; 2]),
    /// Centre and radius.
    Disc([f64; 2], f64),
    /// Centre, outer and inner radius.
    Ring([f64; 2], f64, f64),
}

const LABELS: [Label; 3] = [
    Label::Rect([-3.5, 15.0], [5.0, 4.0]),
    Label::Disc([2.0, 15.0], 1.45),
    Label::Disc([5.0, 15.0], 0.9),
];

/// `∬ dA` and `∬ dA / ρ` over a disc, by the midpoint rule round it
/// (spectrally accurate) and Simpson's along the radius.
fn disc_integrals([y, z]: [f64; 2], r: f64, rho: impl Fn(f64, f64) -> f64) -> [f64; 2] {
    let (n, m) = (64, 64);
    let ring = |s: f64| {
        (0..m)
            .map(|k| {
                let t = TAU * (f64::from(k) + 0.5) / f64::from(m);
                s / rho(s.mul_add(t.cos(), y), s.mul_add(t.sin(), z))
            })
            .sum::<f64>()
            * TAU
            / f64::from(m)
    };
    [PI * r * r, simpson(0.0, r, n, ring)]
}

fn simpson(a: f64, b: f64, n: i32, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / f64::from(n);
    (0..=n)
        .map(|k| {
            let w = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(f64::from(k).mul_add(h, a))
        })
        .sum::<f64>()
        * h
        / 3.0
}

struct Scene {
    /// Turn of the labels about the axis, in degrees, and their origin's
    /// height.
    turn: f64,
    along: f64,
    /// How far the labels stand off the cone; they reach a quarter of it in.
    depth: f64,
    /// Radius of the body's top; zero for a pointed cone.
    r_top: f64,
    s: f64,
    off: [f64; 3],
}

impl Scene {
    const fn new(turn: f64, along: f64, depth: f64) -> Self {
        Self {
            turn,
            along,
            depth,
            r_top: 6.0,
            s: 1.0,
            off: [0.0; 3],
        }
    }

    fn at(&self, p: [f64; 3]) -> Point3 {
        let w = |i: usize| (p[i] + self.off[i]) * self.s;
        Point3::new(w(0), w(1), w(2))
    }

    fn height(&self) -> f64 {
        (R_BASE - self.r_top) * TAN
    }

    fn body(&self, topo: &mut Topology) -> SolidId {
        let (r0, r1, h) = (R_BASE * self.s, self.r_top * self.s, self.height() * self.s);
        let body = make_cone(topo, r0, r1, h).unwrap();
        let p = self.at([0.0; 3]);
        transform_solid(topo, body, &Mat4::translation(p.x(), p.y(), p.z())).unwrap();
        body
    }

    fn piece(&self, topo: &mut Topology, label: Label) -> SolidId {
        let circle = |topo: &mut Topology, [y, z]: [f64; 2], r: f64, ccw: bool| -> WireId {
            let centre = self.at([SKETCH_X, y, z]);
            let edge = make_circle_edge(topo, centre, X, r * self.s, 1e-7).unwrap();
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, ccw)], true).unwrap())
        };
        let (outer, inner) = match label {
            Label::Rect([y, z], [w, h]) => {
                let corners = [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
                    .map(|(a, b)| self.at([SKETCH_X, a * w + y, b * h + z]));
                (make_polygon_wire(topo, &corners, 1e-7).unwrap(), vec![])
            }
            Label::Disc(c, r) => (circle(topo, c, r, true), vec![]),
            Label::Ring(c, r, bore) => {
                let hole = circle(topo, c, bore, false);
                (circle(topo, c, r, true), vec![hole])
            }
        };
        let d = self.at([SKETCH_X, 0.0, 0.0]).x();
        let face = topo.add_face(Face::new(outer, inner, FaceSurface::Plane { normal: X, d }));
        let (sin, cos) = self.turn.to_radians().sin_cos();
        let cone = WrapCone {
            apex: self.at([0.0, 0.0, APEX]),
            axis: Vec3::new(0.0, 0.0, -1.0),
            reference: Vec3::new(cos, -sin, 0.0),
            half_angle: TAN.atan(),
            origin: self.at([0.0, 0.0, self.along]),
        };
        let depth = self.depth * self.s;
        wrap_profile_on_cone(topo, face, &cone, -depth / 4.0, depth).unwrap()
    }

    fn solids(&self, topo: &mut Topology, labels: &[Label]) -> Vec<SolidId> {
        let mut solids = vec![self.body(topo)];
        solids.extend(labels.iter().map(|&label| self.piece(topo, label)));
        solids
    }

    /// Distance from the apex, along the generator, of the label point that
    /// develops to `(y, z)`, and its angle from the label's reference.
    fn polar(&self, y: f64, z: f64) -> (f64, f64) {
        let down = (APEX - self.along) / TAN.atan().sin() - (z - self.along);
        (y.hypot(down), y.atan2(down))
    }

    /// The label's volume outside the cone.
    fn stands_off(&self, label: Label) -> f64 {
        let rho = |y: f64, z: f64| self.polar(y, z).0;
        let [area, curved] = match label {
            Label::Rect([y, z], [w, h]) => [
                w * h,
                simpson(y - w / 2.0, y + w / 2.0, 64, |y| {
                    simpson(z - h / 2.0, z + h / 2.0, 64, |z| 1.0 / rho(y, z))
                }),
            ],
            Label::Disc(c, r) => disc_integrals(c, r, rho),
            Label::Ring(c, r, bore) => {
                let (outer, inner) = (disc_integrals(c, r, rho), disc_integrals(c, bore, rho));
                [outer[0] - inner[0], outer[1] - inner[1]]
            }
        };
        self.depth * area + TAN * self.depth * self.depth / 2.0 * curved
    }

    fn body_volume(&self) -> f64 {
        PI * self.height() * (R_BASE * R_BASE + R_BASE * self.r_top + self.r_top * self.r_top) / 3.0
    }

    /// The point standing `d` off the cone over the label point `(y, z)`.
    fn over(&self, [y, z]: [f64; 2], d: f64) -> Point3 {
        let (rho, phi) = self.polar(y, z);
        let (sin_b, cos_b) = TAN.atan().sin_cos();
        let theta = phi / cos_b - self.turn.to_radians();
        let r = rho.mul_add(cos_b, d * sin_b);
        let height = d.mul_add(cos_b, rho.mul_add(-sin_b, APEX));
        self.at([r * theta.cos(), r * theta.sin(), height])
    }

    fn check(&self, topo: &Topology, solid: SolidId, labels: &[Label], what: &str) {
        let what = format!(
            "{what}, turn {} along {} depth {} scale {}",
            self.turn, self.along, self.depth, self.s
        );
        let report = validate_solid(topo, solid).unwrap();
        assert!(report.is_valid(), "{what}: {:?}", report.issues);

        let expected = labels
            .iter()
            .fold(self.body_volume(), |v, &l| v + self.stands_off(l))
            * self.s.powi(3);
        let volume = solid_volume(topo, solid, 0.05 * self.s).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-8 * expected,
            "{what}: volume {volume} against {expected}"
        );

        // The body's lateral and planes, each label's cap and walls.
        let mut census = [0_usize; 3];
        for face in solid_faces(topo, solid).unwrap() {
            match topo.face(face).unwrap().surface() {
                FaceSurface::Cone(_) => census[0] += 1,
                FaceSurface::Plane { .. } => census[1] += 1,
                FaceSurface::Nurbs(_) => census[2] += 1,
                other => panic!("{what}: unexpected {} face", other.type_tag()),
            }
        }
        let walls: usize = labels
            .iter()
            .map(|label| {
                if matches!(label, Label::Rect(..)) {
                    4
                } else {
                    2
                }
            })
            .sum();
        let planes = if self.r_top > 0.0 { 2 } else { 1 };
        assert_eq!(census, [1 + labels.len(), planes, walls], "{what}");

        let (mesh, _) = tessellate_solid_grouped_with_tolerance(
            topo,
            solid,
            0.05 * self.s,
            DEFAULT_ANGULAR_TOL,
        )
        .unwrap();
        let edges = edge_census(&mesh);
        assert_eq!(
            (edges.boundary_edges, edges.non_manifold_edges),
            (0, 0),
            "{what}: open or non-manifold mesh"
        );

        let options = ClassifyOptions::default();
        let expect = |p: Point3, inside: bool, name: &str| {
            let want = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            let got = classify_point(topo, solid, p, &options).unwrap();
            assert_eq!(got, want, "{what}: {name} at {p:?}");
        };
        for &label in labels {
            let (Label::Rect(at, _) | Label::Disc(at, _) | Label::Ring(at, ..)) = label;
            expect(self.over(at, -0.1 * self.depth), true, "under the label");
            expect(self.over(at, 0.5 * self.depth), true, "in the label");
            expect(self.over(at, 1.1 * self.depth), false, "over the label");
        }
        expect(
            self.over([-0.2, 15.0], 0.5 * self.depth),
            false,
            "between labels",
        );
        expect(
            self.over([-0.2, 15.0], -0.1 * self.depth),
            true,
            "under the gap",
        );
    }

    /// Fused in one call, and one label at a time.
    fn check_fuses(&self, labels: &[Label]) {
        let mut topo = Topology::new();
        let solids = self.solids(&mut topo, labels);
        let all = fuse_solids(&mut topo, &solids).unwrap();
        self.check(&topo, all, labels, "one call");

        let mut topo = Topology::new();
        let solids = self.solids(&mut topo, labels);
        let mut body = solids[0];
        for &label in &solids[1..] {
            body = boolean(&mut topo, BooleanOp::Fuse, body, label).unwrap();
        }
        self.check(&topo, body, labels, "one at a time");
    }
}

macro_rules! placements {
    ($($name:ident: $turn:expr, $along:expr, $depth:expr;)*) => {$(
        #[test]
        fn $name() {
            Scene::new($turn, $along, $depth).check_fuses(&LABELS);
        }
    )*};
}

placements! {
    turn_0_depth_0_8: 0.0, 0.0, 0.8;
    turn_0_depth_1_2: 0.0, 0.0, 1.2;
    turn_0_depth_1_6: 0.0, 0.0, 1.6;
    turn_0_depth_2_0: 0.0, 0.0, 2.0;
    turn_30_depth_0_8: 30.0, 1.5, 0.8;
    turn_30_depth_1_2: 30.0, 1.5, 1.2;
    turn_30_depth_1_6: 30.0, 1.5, 1.6;
    turn_30_depth_2_0: 30.0, 1.5, 2.0;
    turn_40_depth_0_8: 40.0, 2.0, 0.8;
    turn_40_depth_1_2: 40.0, 2.0, 1.2;
    turn_40_depth_1_6: 40.0, 2.0, 1.6;
    turn_40_depth_2_0: 40.0, 2.0, 2.0;
    turn_75_depth_0_8: 75.0, -3.0, 0.8;
    turn_75_depth_1_2: 75.0, -3.0, 1.2;
    turn_75_depth_1_6: 75.0, -3.0, 1.6;
    turn_75_depth_2_0: 75.0, -3.0, 2.0;
}

#[test]
fn a_tenth_and_ten_times_the_size_and_far_out() {
    for (s, off) in [
        (0.1, [0.0; 3]),
        (10.0, [0.0; 3]),
        (1.0, [1000.0, -700.0, 250.0]),
    ] {
        let mut scene = Scene::new(30.0, 1.5, 2.0);
        (scene.s, scene.off) = (s, off);
        scene.check_fuses(&LABELS);
    }
}

/// The lateral of a pointed cone runs through the apex, where its chart
/// outline cannot be read.
#[test]
fn on_a_pointed_cone() {
    for (turn, along) in [(30.0, 1.5), (75.0, -3.0)] {
        let mut scene = Scene::new(turn, along, 2.0);
        scene.r_top = 0.0;
        scene.check_fuses(&LABELS);
    }
}

/// A dot in a ring's bore: its cap is off the ring's cap only by the ring's
/// hole. No curved face can yet be split into nested loops, so this is
/// refused today; it must never come back wrong.
#[test]
fn a_dot_inside_a_ring_is_fused_right_or_refused() {
    let labels = [
        Label::Ring([3.0, 15.0], 2.5, 1.5),
        Label::Disc([3.0, 15.0], 0.8),
    ];
    for depth in [0.8, 1.6] {
        let scene = Scene::new(0.0, 0.0, depth);
        let expected = labels
            .iter()
            .fold(scene.body_volume(), |v, &label| v + scene.stands_off(label));
        right_or_refused(&scene, &labels, expected);
    }
}

/// Labels whose caps really cross on their common cone: a crossing on a cap
/// is never dropped, so the fuse is right or refused, never wrong.
#[test]
fn overlapping_labels_are_fused_right_or_refused() {
    let labels = [
        Label::Rect([-1.0, 15.0], [4.0, 4.0]),
        Label::Disc([1.0, 15.3], 1.2),
    ];
    // The disc's part past the rectangle's edge `y = 1`, half of it.
    let half_disc = |scene: &Scene| {
        let ([y, z], r) = ([1.0, 15.3], 1.2_f64);
        let curved = simpson(0.0, PI / 2.0, 128, |t| {
            // `y = 1 + r sin t`, so the chord's ends are smooth.
            let (reach, across) = (r * t.sin(), r * t.cos());
            across
                * simpson(-across, across, 64, |dz| {
                    1.0 / scene.polar(y + reach, z + dz).0
                })
        });
        scene.depth * PI * r * r / 2.0 + TAN * scene.depth * scene.depth / 2.0 * curved
    };
    for depth in [0.8, 1.6] {
        let scene = Scene::new(0.0, 0.0, depth);
        let expected = scene.body_volume() + scene.stands_off(labels[0]) + half_disc(&scene);
        right_or_refused(&scene, &labels, expected);
    }
}

/// Fused in one call and one label at a time, `labels` come out valid and of
/// the `expected` volume, or are refused as exact-only.
fn right_or_refused(scene: &Scene, labels: &[Label], expected: f64) {
    for one_call in [true, false] {
        let mut topo = Topology::new();
        let solids = scene.solids(&mut topo, labels);
        let fused = if one_call {
            fuse_solids(&mut topo, &solids)
        } else {
            solids[1..].iter().try_fold(solids[0], |body, &label| {
                boolean(&mut topo, BooleanOp::Fuse, body, label)
            })
        };
        match fused {
            Ok(fused) => {
                let volume = solid_volume(&topo, fused, 0.05).unwrap();
                assert!(
                    (volume - expected).abs() <= 1e-8 * expected,
                    "depth {} one call {one_call}: volume {volume} against {expected}",
                    scene.depth
                );
                let report = validate_solid(&topo, fused).unwrap();
                assert!(report.is_valid(), "{:?}", report.issues);
            }
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
            Err(error) => panic!("depth {} one call {one_call}: {error}", scene.depth),
        }
    }
}
