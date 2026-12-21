//! Opt-in touching results (`OperationContext::with_touching_results`).
//!
//! An exact boolean refuses by default when its result touches itself or
//! another lump with zero thickness: two boxes sharing an edge, a bore whose
//! wall is tangent to the block's top, a cavity tangent to the skin, a
//! cylinder inscribed in a block's square leaving four corner pieces that
//! meet the block's sides along lines. With touching results allowed the
//! same booleans build those results as validated solids:
//!
//! - lumps the GFA left sharing an edge four ways get one copy of the edge
//!   each, paired by the material sectors round it;
//! - a cavity that touches the skin is placed by points beside it rather
//!   than on it;
//! - the tangent-contact gate lets the contact through.
//!
//! Every such result must pass full validation or is still refused.
//!
//! Each class is checked at three scales, about the origin, turned by exact
//! quarter turns and moved a hundred part sizes out, and turned about a
//! skew axis and moved out. Turned about a skew axis (which rounds the
//! contact off exact), and at a hundredth of the scale away from the
//! origin, the exact engine still stops short of some of these results on
//! its own, so there a refusal is allowed but must leave the operands
//! unchanged:
//!
//! - with the option off: refused as before, both operands unchanged;
//! - with the option on: an exact result of the closed-form volume, with no
//!   validation error, a display mesh enclosing that volume to its chord
//!   error, and classified material and air on either side of the contact.
//!
//! Results the default path already accepts (boxes meeting at a vertex, a
//! cavity touching the skin at a point) come back bit for bit the same with
//! the option on. A ring a torus's tube cuts from a coaxial cylinder, whose
//! two seams the GFA welds into one edge though they lie 7e-4 apart, is
//! still refused with the option on.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::classify::{ClassifyOptions, classify_point};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::copy::copy_and_transform_solid;
use remus_operations::primitives;
use remus_operations::transform::rotation_degrees;
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::solid::SolidId;

/// Scales the classes are built at.
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];

/// Relative volume agreement required of an exact touching result.
const VOLUME_RELATIVE: f64 = 1e-9;

/// Where a part built about the origin at unit scale is put.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Pose {
    /// Scaled about the origin.
    Origin,
    /// Turned by exact quarter turns and moved a hundred part sizes out.
    QuarterTurned,
    /// Turned about a skew axis and moved a hundred part sizes out. The
    /// turn rounds the contact off exact, and the exact engine stops short
    /// of some of these results on its own (shell assembly, the acceptance
    /// gate); a refusal must still leave the operands as they were.
    Skew,
}

/// A placement of a part built about the origin at unit scale.
#[derive(Clone, Copy, Debug)]
struct Placement {
    scale: f64,
    pose: Pose,
}

impl Placement {
    fn all() -> Vec<Self> {
        SCALES
            .iter()
            .flat_map(|&scale| {
                [Pose::Origin, Pose::QuarterTurned, Pose::Skew].map(|pose| Self { scale, pose })
            })
            .collect()
    }

    /// Whether the exact engine may stop short of a touching result here on
    /// its own: turned about a skew axis, and at a hundredth of the scale
    /// away from the origin, where its shell assembly can read a growth
    /// shell as a hole (`no outer shell found`) before any touching step.
    fn may_refuse(self) -> bool {
        self.pose == Pose::Skew || (self.scale < 1.0 && self.pose != Pose::Origin)
    }

    fn matrix(self) -> Mat4 {
        let scale = Mat4::scale(self.scale, self.scale, self.scale);
        let far = 1e3 * self.scale;
        let out = Mat4::translation(far, -2.0 * far, 0.5 * far);
        let origin = Point3::new(0.0, 0.0, 0.0);
        match self.pose {
            Pose::Origin => scale,
            Pose::QuarterTurned => {
                let about_z = rotation_degrees(Vec3::new(0.0, 0.0, 1.0), 90.0, origin).unwrap();
                let about_x = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), -90.0, origin).unwrap();
                out * about_z * about_x * scale
            }
            Pose::Skew => out * Mat4::rotation_z(0.7) * Mat4::rotation_x(0.3) * scale,
        }
    }

    fn point(self, x: f64, y: f64, z: f64) -> Point3 {
        self.matrix().mul_point(Point3::new(x, y, z))
    }

    fn volume(self, unit: f64) -> f64 {
        unit * self.scale.powi(3)
    }
}

fn place(topo: &mut Topology, solid: SolidId, local: Mat4, placement: Placement) -> SolidId {
    copy_and_transform_solid(topo, solid, &(placement.matrix() * local)).unwrap()
}

fn context(touching: bool) -> OperationContext {
    OperationContext::new()
        .with_fallback(FallbackPolicy::ExactOnly)
        .with_touching_results(touching)
}

/// The operands of one class at one placement, with the closed-form volume
/// of the result and probes `(point, inside)` placed clear of the contact.
struct Case {
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    volume: f64,
    probes: Vec<(Point3, bool)>,
}

/// Two boxes sharing the edge x = 7, y = 1: the union is two lumps meeting
/// along a line.
fn boxes_sharing_an_edge(topo: &mut Topology, placement: Placement) -> Case {
    let a = primitives::make_box(topo, 7.0, 1.0, 4.0).unwrap();
    let b = primitives::make_box(topo, 3.0, 6.0, 4.0).unwrap();
    let a = place(topo, a, Mat4::identity(), placement);
    let b = place(topo, b, Mat4::translation(7.0, 1.0, 0.0), placement);
    let p = |x, y, z| placement.point(x, y, z);
    Case {
        op: BooleanOp::Fuse,
        a,
        b,
        volume: placement.volume(28.0 + 72.0),
        probes: vec![
            (p(3.5, 0.5, 2.0), true),
            (p(8.5, 4.0, 2.0), true),
            (p(3.5, 4.0, 2.0), false),
            (p(8.5, 0.5, 2.0), false),
        ],
    }
}

/// A bore of radius 1.5 along x whose wall is tangent to the block's top.
fn bore_flush_with_the_top(topo: &mut Topology, placement: Placement) -> Case {
    let a = primitives::make_box(topo, 10.0, 6.0, 6.0).unwrap();
    let b = primitives::make_cylinder(topo, 1.5, 14.0).unwrap();
    let a = place(topo, a, Mat4::identity(), placement);
    let along_x = Mat4::translation(-2.0, 3.0, 4.5) * Mat4::rotation_y(FRAC_PI_2);
    let b = place(topo, b, along_x, placement);
    let p = |x, y, z| placement.point(x, y, z);
    Case {
        op: BooleanOp::Cut,
        a,
        b,
        volume: placement.volume(360.0 - PI * 1.5 * 1.5 * 10.0),
        probes: vec![
            (p(5.0, 3.0, 4.5), false),
            (p(5.0, 1.0, 1.0), true),
            (p(5.0, 0.5, 5.5), true),
        ],
    }
}

/// A ball of radius 5 cut from the centre of a 10 cube: a cavity tangent to
/// all six faces.
fn ball_inscribed_in_a_cube(topo: &mut Topology, placement: Placement) -> Case {
    let a = primitives::make_box(topo, 10.0, 10.0, 10.0).unwrap();
    let b = primitives::make_sphere(topo, 5.0, 16).unwrap();
    let a = place(topo, a, Mat4::identity(), placement);
    let b = place(topo, b, Mat4::translation(5.0, 5.0, 5.0), placement);
    let p = |x, y, z| placement.point(x, y, z);
    Case {
        op: BooleanOp::Cut,
        a,
        b,
        volume: placement.volume(1000.0 - 4.0 / 3.0 * PI * 125.0),
        probes: vec![
            (p(5.0, 5.0, 5.0), false),
            (p(5.0, 5.0, 9.0), false),
            (p(0.5, 0.5, 0.5), true),
            (p(9.5, 0.5, 9.5), true),
        ],
    }
}

/// A cylinder of radius 5 and height 7 cut from inside a 10 × 10 × 9 block
/// whose square it is inscribed in: a cavity tangent to the four sides along
/// lines.
fn cylinder_cavity_in_a_block(topo: &mut Topology, placement: Placement) -> Case {
    let a = primitives::make_box(topo, 10.0, 10.0, 9.0).unwrap();
    let b = primitives::make_cylinder(topo, 5.0, 7.0).unwrap();
    let a = place(topo, a, Mat4::translation(-5.0, -5.0, -1.0), placement);
    let b = place(topo, b, Mat4::identity(), placement);
    let p = |x, y, z| placement.point(x, y, z);
    Case {
        op: BooleanOp::Cut,
        a,
        b,
        volume: placement.volume(100.0 * 9.0 - PI * 25.0 * 7.0),
        probes: vec![
            (p(0.0, 0.0, 3.5), false),
            (p(4.5, 4.5, 3.5), true),
            (p(0.0, 0.0, 7.5), true),
            (p(0.0, 0.0, -0.5), true),
        ],
    }
}

/// A cylinder of the block's height inscribed in its square, cut through:
/// four corner pieces, each touching its two neighbours' sides along a line.
fn cylinder_through_its_square(topo: &mut Topology, placement: Placement) -> Case {
    let a = primitives::make_box(topo, 10.0, 10.0, 8.0).unwrap();
    let b = primitives::make_cylinder(topo, 5.0, 8.0).unwrap();
    let a = place(topo, a, Mat4::identity(), placement);
    let b = place(topo, b, Mat4::translation(5.0, 5.0, 0.0), placement);
    let p = |x, y, z| placement.point(x, y, z);
    Case {
        op: BooleanOp::Cut,
        a,
        b,
        volume: placement.volume(800.0 - PI * 25.0 * 8.0),
        probes: vec![
            (p(0.5, 0.5, 4.0), true),
            (p(9.5, 9.5, 4.0), true),
            (p(5.0, 5.0, 4.0), false),
            (p(5.0, 0.5, 4.0), false),
        ],
    }
}

/// A ball of a cylinder's radius cut from inside it: a cavity tangent to the
/// wall along a circle.
fn ball_in_a_cylinder(topo: &mut Topology, placement: Placement) -> Case {
    let a = primitives::make_cylinder(topo, 5.0, 18.0).unwrap();
    let b = primitives::make_sphere(topo, 5.0, 16).unwrap();
    let a = place(topo, a, Mat4::identity(), placement);
    let b = place(topo, b, Mat4::translation(0.0, 0.0, 8.0), placement);
    let p = |x, y, z| placement.point(x, y, z);
    Case {
        op: BooleanOp::Cut,
        a,
        b,
        volume: placement.volume(PI * 25.0 * 18.0 - 4.0 / 3.0 * PI * 125.0),
        probes: vec![
            (p(0.0, 0.0, 8.0), false),
            (p(0.0, 0.0, 15.0), true),
            (p(4.9, 0.0, 1.0), true),
            (p(0.0, 0.0, 1.0), true),
        ],
    }
}

/// What an operand looks like to a caller: its volume and face count.
fn fingerprint(topo: &Topology, solid: SolidId) -> (f64, usize) {
    let volume = remus_operations::measure::solid_volume(topo, solid, 1e-6).unwrap();
    (volume, explorer::solid_faces(topo, solid).unwrap().len())
}

fn validation_errors(topo: &Topology, solid: SolidId) -> Vec<String> {
    remus_operations::validate::validate_solid(topo, solid)
        .unwrap()
        .issues
        .into_iter()
        .filter(|issue| issue.severity == remus_operations::validate::Severity::Error)
        .map(|issue| issue.description)
        .collect()
}

/// The signed volume a triangle mesh encloses.
fn mesh_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    let origin = Point3::new(0.0, 0.0, 0.0);
    mesh.indices
        .chunks(3)
        .map(|triangle| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[triangle[k] as usize] - origin);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn check_class(name: &str, build: fn(&mut Topology, Placement) -> Case) {
    for placement in Placement::all() {
        let label = format!("{name} at {placement:?}");
        let mut topo = Topology::new();
        let case = build(&mut topo, placement);
        let before = [fingerprint(&topo, case.a), fingerprint(&topo, case.b)];

        // Off: the refusal is what it was, and the operands are untouched.
        match boolean_with_context(&mut topo, case.op, case.a, case.b, &context(false)) {
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
            Ok(outcome) => panic!(
                "{label}: refused by default, built {:?} of volume {:?}",
                outcome.quality,
                remus_operations::measure::solid_volume(&topo, outcome.solid, 1e-3)
            ),
            Err(error) => panic!("{label}: expected the exact-only refusal, got {error}"),
        }
        assert_eq!(
            [fingerprint(&topo, case.a), fingerprint(&topo, case.b)],
            before,
            "{label}: a refusal must leave the operands unchanged"
        );

        // On: the touching result, exact and sound (or, where the engine
        // may stop short on its own, a refusal that leaves the operands as
        // they were).
        let outcome = match boolean_with_context(&mut topo, case.op, case.a, case.b, &context(true))
        {
            Ok(outcome) => outcome,
            Err(OperationsError::ExactOnlyUnattainable { cause }) if placement.may_refuse() => {
                assert_eq!(
                    [fingerprint(&topo, case.a), fingerprint(&topo, case.b)],
                    before,
                    "{label}: refused ({cause:?}), the operands must be unchanged"
                );
                continue;
            }
            Err(error) => panic!("{label}: the touching result must build, got {error:?}"),
        };
        assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}");
        let solid = outcome.solid;
        let errors = validation_errors(&topo, solid);
        assert!(errors.is_empty(), "{label}: validation errors {errors:?}");

        let volume =
            remus_operations::measure::solid_volume(&topo, solid, 1e-5 * placement.scale).unwrap();
        assert!(
            (volume - case.volume).abs() <= VOLUME_RELATIVE * case.volume,
            "{label}: volume {volume}, closed form {}",
            case.volume
        );

        // The display mesh encloses the same material to its chord error.
        let deflection = 2e-3 * placement.scale;
        let mesh =
            remus_operations::tessellate::tessellate_solid(&topo, solid, deflection).unwrap();
        let meshed = mesh_volume(&mesh);
        assert!(
            (meshed - case.volume).abs() <= 5e-3 * case.volume,
            "{label}: mesh encloses {meshed}, closed form {}",
            case.volume
        );

        let options = ClassifyOptions::default();
        for &(point, inside) in &case.probes {
            let got = format!(
                "{:?}",
                classify_point(&topo, solid, point, &options).unwrap()
            );
            let want = if inside { "Inside" } else { "Outside" };
            assert_eq!(got, want, "{label}: classify {point:?}");
        }
        assert_eq!(
            [fingerprint(&topo, case.a), fingerprint(&topo, case.b)],
            before,
            "{label}: the operands must be unchanged"
        );
    }
}

#[test]
fn boxes_sharing_an_edge_fuse_to_two_touching_lumps() {
    check_class("boxes sharing an edge", boxes_sharing_an_edge);
}

#[test]
fn a_bore_flush_with_the_top_is_cut() {
    check_class("bore flush with the top", bore_flush_with_the_top);
}

#[test]
fn a_ball_inscribed_in_a_cube_is_cut_as_a_cavity() {
    check_class("ball inscribed in a cube", ball_inscribed_in_a_cube);
}

#[test]
fn a_cylinder_inscribed_in_a_block_is_cut_as_a_cavity() {
    check_class("cylinder cavity in a block", cylinder_cavity_in_a_block);
}

#[test]
fn a_cylinder_through_its_square_leaves_four_touching_corners() {
    check_class("cylinder through its square", cylinder_through_its_square);
}

#[test]
fn a_ball_of_the_cylinder_radius_is_cut_as_a_cavity() {
    check_class("ball in a cylinder", ball_in_a_cylinder);
}

/// Results the default path already builds come back bit for bit the same
/// with touching results allowed.
#[test]
fn results_accepted_by_default_are_unchanged() {
    type Build = fn(&mut Topology) -> (BooleanOp, SolidId, SolidId);
    let builds: [(&str, Build); 2] = [
        ("boxes meeting at a vertex", |topo| {
            let a = primitives::make_box(topo, 3.0, 5.0, 3.0).unwrap();
            let b = primitives::make_box(topo, 2.0, 2.0, 2.0).unwrap();
            let b = copy_and_transform_solid(topo, b, &Mat4::translation(3.0, 5.0, 3.0)).unwrap();
            (BooleanOp::Fuse, a, b)
        }),
        ("cavity touching the skin at a point", |topo| {
            let a = primitives::make_box(topo, 10.0, 10.0, 10.0).unwrap();
            let b = primitives::make_sphere(topo, 3.0, 16).unwrap();
            let b = copy_and_transform_solid(topo, b, &Mat4::translation(5.0, 5.0, 3.0)).unwrap();
            (BooleanOp::Cut, a, b)
        }),
    ];
    for (name, build) in builds {
        let mut results = Vec::new();
        for touching in [false, true] {
            let mut topo = Topology::new();
            let (op, a, b) = build(&mut topo);
            let outcome = boolean_with_context(&mut topo, op, a, b, &context(touching))
                .unwrap_or_else(|error| panic!("{name}: must build, got {error}"));
            let solid = outcome.solid;
            let counts = explorer::solid_entity_counts(&topo, solid).unwrap();
            let volume = remus_operations::measure::solid_volume(&topo, solid, 1e-3).unwrap();
            results.push((outcome.quality, counts, volume.to_bits()));
        }
        assert_eq!(
            results[0], results[1],
            "{name}: the option changed the result"
        );
    }
}

/// A torus's tube dipping 7e-4 into a coaxial cylinder: the GFA welds the
/// two faces' seams, a meridian arc and a straight ruling up to 7e-4 apart,
/// into one edge used four times. No pairing of its uses is a sound
/// boundary, so the ring is refused with or without the option, and the
/// operands are left as they were.
#[test]
fn a_ring_whose_seams_were_welded_is_still_refused() {
    for placement in [
        Placement {
            scale: 1.0,
            pose: Pose::Origin,
        },
        Placement {
            scale: 1.0,
            pose: Pose::QuarterTurned,
        },
    ] {
        let mut topo = Topology::new();
        let torus = primitives::make_torus(
            &mut topo,
            3.498_713_720_372_143,
            0.961_430_568_416_316_9,
            16,
        )
        .unwrap();
        let cylinder =
            primitives::make_cylinder(&mut topo, 2.538_015_627_590_651, 3.922_861_136_832_634)
                .unwrap();
        let torus = place(&mut topo, torus, Mat4::identity(), placement);
        let cylinder = place(
            &mut topo,
            cylinder,
            Mat4::translation(0.0, 0.0, -1.0),
            placement,
        );
        let before = [fingerprint(&topo, torus), fingerprint(&topo, cylinder)];
        for touching in [false, true] {
            match boolean_with_context(
                &mut topo,
                BooleanOp::Intersect,
                torus,
                cylinder,
                &context(touching),
            ) {
                Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
                Ok(outcome) => panic!(
                    "{placement:?}, touching {touching}: the welded ring came back {:?}",
                    outcome.quality
                ),
                Err(error) => panic!("{placement:?}: expected the exact-only refusal, got {error}"),
            }
            assert_eq!(
                [fingerprint(&topo, torus), fingerprint(&topo, cylinder)],
                before,
                "{placement:?}: the operands must be unchanged"
            );
        }
    }
}
