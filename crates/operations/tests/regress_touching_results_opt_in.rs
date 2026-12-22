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
use remus_math::compact_sort::CompactSort;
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

/// Builds one case of a class at a placement.
type Build = fn(&mut Topology, Placement) -> Case;

fn check_class(name: &str, build: Build) {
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

/// Unifying and healing a touching result cannot slip it past full
/// validation: with either option the result is held to it again, so every
/// class comes back valid, of its closed-form volume, or refused with the
/// operands unchanged (healing, which holds its result to its own
/// validators, refuses touching edges with its own typed error).
#[test]
fn unified_and_healed_touching_results_are_validated_again() {
    use remus_operations::boolean::{BooleanOptions, boolean_outcome_with_options};
    let classes: [(&str, Build); 6] = [
        ("boxes sharing an edge", boxes_sharing_an_edge),
        ("bore flush with the top", bore_flush_with_the_top),
        ("ball inscribed in a cube", ball_inscribed_in_a_cube),
        ("cylinder cavity in a block", cylinder_cavity_in_a_block),
        ("cylinder through its square", cylinder_through_its_square),
        ("ball in a cylinder", ball_in_a_cylinder),
    ];
    let placements = [
        Placement {
            scale: 1.0,
            pose: Pose::Origin,
        },
        Placement {
            scale: 100.0,
            pose: Pose::QuarterTurned,
        },
    ];
    for (name, build) in classes {
        for placement in placements {
            for (unify_faces, heal_after_boolean) in [(true, false), (false, true), (true, true)] {
                let label = format!(
                    "{name} at {placement:?}, unify {unify_faces}, heal {heal_after_boolean}"
                );
                let mut topo = Topology::new();
                let case = build(&mut topo, placement);
                let before = [fingerprint(&topo, case.a), fingerprint(&topo, case.b)];
                let options = BooleanOptions {
                    unify_faces,
                    heal_after_boolean,
                    ..BooleanOptions::default()
                };
                match boolean_outcome_with_options(
                    &mut topo,
                    case.op,
                    case.a,
                    case.b,
                    &options,
                    &context(true),
                ) {
                    Ok(outcome) => {
                        assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}");
                        let errors = validation_errors(&topo, outcome.solid);
                        assert!(errors.is_empty(), "{label}: validation errors {errors:?}");
                        let volume = remus_operations::measure::solid_volume(
                            &topo,
                            outcome.solid,
                            1e-5 * placement.scale,
                        )
                        .unwrap();
                        assert!(
                            (volume - case.volume).abs() <= VOLUME_RELATIVE * case.volume,
                            "{label}: volume {volume}, closed form {}",
                            case.volume
                        );
                    }
                    Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
                    // Healing holds its result to its own validators, which
                    // read a touching edge as a defect: its typed refusal.
                    Err(OperationsError::HealingValidationFailed { .. }) if heal_after_boolean => {}
                    Err(error) => panic!("{label}: {error:?}"),
                }
                assert_eq!(
                    [fingerprint(&topo, case.a), fingerprint(&topo, case.b)],
                    before,
                    "{label}"
                );
            }
        }
    }
}

// ── Pairing faces round a shared edge ────────────────────────────────────

/// One piece of a planar profile in the plane z = 0: a line to the next
/// point, or an arc to it about `centre`, clockwise seen from +z through
/// `sweep` radians.
#[derive(Clone, Copy)]
enum Piece {
    Line,
    Clockwise { centre: (f64, f64), sweep: f64 },
}

/// The profile through `points` (each piece runs from its point to the
/// next) extruded `height` along +z.
fn extruded_profile(
    topo: &mut Topology,
    points: &[(f64, f64)],
    pieces: &[Piece],
    height: f64,
) -> SolidId {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};
    let vertices: Vec<_> = points
        .iter()
        .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)))
        .collect();
    let mut uses = Vec::new();
    for (i, piece) in pieces.iter().enumerate() {
        let j = (i + 1) % points.len();
        let edge = match *piece {
            Piece::Line => Edge::new(vertices[i], vertices[j], EdgeCurve::Line),
            Piece::Clockwise { centre, sweep } => {
                let centre = Point3::new(centre.0, centre.1, 0.0);
                let start = Point3::new(points[i].0, points[i].1, 0.0);
                let end = Point3::new(points[j].0, points[j].1, 0.0);
                let circle = Circle3D::new_with_ref(
                    centre,
                    Vec3::new(0.0, 0.0, -1.0),
                    (start - centre).length(),
                    start - centre,
                )
                .unwrap();
                assert!((circle.evaluate(sweep) - end).length() < 1e-12, "arc end");
                let mut edge = Edge::new(vertices[i], vertices[j], EdgeCurve::Circle(circle));
                edge.set_trim(Some((0.0, sweep)));
                edge
            }
        };
        uses.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let face = remus_topology::builder::make_planar_face_from_wire(topo, wire).unwrap();
    remus_operations::extrude::extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), height).unwrap()
}

/// The faces of `solid` grouped by shared edges.
fn edge_connected_components(
    topo: &Topology,
    solid: SolidId,
) -> Vec<Vec<remus_topology::face::FaceId>> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let faces = explorer::solid_faces(topo, solid).unwrap();
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut owner = std::collections::HashMap::new();
    for (index, &face_id) in faces.iter().enumerate() {
        let face = topo.face(face_id).unwrap();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).unwrap().edges() {
                if let Some(&other) = owner.get(&oriented.edge()) {
                    let (a, b) = (root(&mut parent, index), root(&mut parent, other));
                    parent[a] = b;
                } else {
                    owner.insert(oriented.edge(), index);
                }
            }
        }
    }
    let mut groups: std::collections::BTreeMap<usize, Vec<_>> = std::collections::BTreeMap::new();
    for (index, &face) in faces.iter().enumerate() {
        groups
            .entry(root(&mut parent, index))
            .or_default()
            .push(face);
    }
    groups.into_values().collect()
}

/// The volume each edge-connected group of `solid`'s faces encloses, read
/// as a solid of its own, smallest first.
fn component_volumes(topo: &mut Topology, solid: SolidId) -> Vec<f64> {
    let mut volumes: Vec<f64> = edge_connected_components(topo, solid)
        .into_iter()
        .map(|faces| {
            let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
            let lump = topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));
            remus_operations::measure::solid_volume(topo, lump, 1e-6).unwrap()
        })
        .collect();
    volumes.compact_sort_by(f64::total_cmp);
    volumes
}

/// The area a closed polygon encloses (shoelace).
fn polygon_area(points: &[(f64, f64)]) -> f64 {
    let n = points.len();
    0.5 * (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
}

/// The area between a chord and its arc, of radius `r` through `angle`.
fn segment_area(r: f64, angle: f64) -> f64 {
    0.5 * r * r * (angle - angle.sin())
}

/// Two lumps meeting along the z axis, 1000 long (review of #2813): lump 1
/// between the plane y = 0 (leaving the axis at 0°) and a cylinder of
/// radius 0.1 tangent to it there, curving into +y; lump 2 outside the
/// wedge between a plane leaving at 20° and a cylinder of radius 1 leaving
/// at −10°, curving towards +y. Round the axis the faces leave at −10°
/// (lump 2's cylinder), 0° (lump 1's plane and, tangent to it, its
/// cylinder) and 20° (lump 2's plane). A chord a thousandth of the edge
/// long (1.0) puts lump 1's cylinder at 42° and lump 2's at 12.5°, pairing
/// each lump's plane with the other's cylinder: one figure-8 shell joining
/// the two lumps along the axis, which full validation accepts.
///
/// The fuse must build the two lumps as two closed groups of faces, each
/// enclosing its own lump's closed-form volume, or refuse.
#[test]
fn faces_round_a_shared_edge_pair_by_their_exact_leaving_directions() {
    let degrees = |a: f64| a.to_radians();
    let height = 1000.0;
    // Lump 1: the origin, along y = 0 to x = 0.25, up to the 10° ray, back
    // along it to the small cylinder, round it to the origin.
    let (s10, c10) = degrees(10.0).sin_cos();
    let small = (0.0, 0.1);
    let on_small = (0.2 * s10 * c10, 0.2 * s10 * s10);
    let lump_1 = [(0.0, 0.0), (0.25, 0.0), (0.25, 0.25 * s10 / c10), on_small];
    // Lump 2: the origin, along the 20° ray, round a square, to the large
    // cylinder at its 290° point and round it to the origin.
    let (s20, c20) = degrees(20.0).sin_cos();
    let large = (degrees(80.0).cos(), degrees(80.0).sin());
    let on_large = (
        large.0 + degrees(290.0).cos(),
        large.1 + degrees(290.0).sin(),
    );
    let lump_2 = [
        (0.0, 0.0),
        (0.5 * c20, 0.5 * s20),
        (-2.0, 2.0),
        (-2.0, -2.0),
        (2.0, -2.0),
        on_large,
    ];
    let areas = [
        polygon_area(&lump_1) - segment_area(0.1, degrees(20.0)),
        polygon_area(&lump_2) - segment_area(1.0, degrees(30.0)),
    ];
    let mut topo = Topology::new();
    let mut pieces_1 = [Piece::Line; 4];
    pieces_1[3] = Piece::Clockwise {
        centre: small,
        sweep: degrees(20.0),
    };
    let mut pieces_2 = [Piece::Line; 6];
    pieces_2[5] = Piece::Clockwise {
        centre: large,
        sweep: degrees(30.0),
    };
    let a = extruded_profile(&mut topo, &lump_1, &pieces_1, height);
    let b = extruded_profile(&mut topo, &lump_2, &pieces_2, height);
    let before = [fingerprint(&topo, a), fingerprint(&topo, b)];
    let want = [areas[0] * height, areas[1] * height];
    for (lump, (volume, _)) in before.iter().enumerate() {
        assert!(
            (volume - want[lump]).abs() <= 1e-9 * want[lump],
            "lump {lump}: {volume} against {}",
            want[lump]
        );
    }
    match boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context(true)) {
        Ok(outcome) => {
            let solid = outcome.solid;
            let errors = validation_errors(&topo, solid);
            assert!(errors.is_empty(), "validation errors {errors:?}");
            let volumes = component_volumes(&mut topo, solid);
            assert_eq!(
                volumes.len(),
                2,
                "the lumps must stay two closed groups of faces, got volumes {volumes:?}"
            );
            for (got, want) in volumes.iter().zip(want) {
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "a lump of volume {got}, closed form {want}"
                );
            }
        }
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
        Err(error) => panic!("expected the lumps or the exact-only refusal, got {error}"),
    }
    assert_eq!([fingerprint(&topo, a), fingerprint(&topo, b)], before);
}

/// Three wedges of 60° meeting along the z axis, fused one after the
/// other: the second fuse meets an edge six faces use. Every result is the
/// wedges as separate closed groups of faces, each of the closed-form
/// volume, or a refusal leaving the operands unchanged.
#[test]
fn three_wedges_meeting_along_one_line_stay_three_lumps() {
    for placement in [
        Placement {
            scale: 1.0,
            pose: Pose::Origin,
        },
        Placement {
            scale: 100.0,
            pose: Pose::QuarterTurned,
        },
    ] {
        let mut topo = Topology::new();
        let wedge = |topo: &mut Topology, from: f64| {
            let (a, b) = (from.to_radians(), (from + 60.0).to_radians());
            let points = [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(4.0 * a.cos(), 4.0 * a.sin(), 0.0),
                Point3::new(4.0 * b.cos(), 4.0 * b.sin(), 0.0),
            ];
            let wire = remus_topology::builder::make_polygon_wire(topo, &points, 1e-7).unwrap();
            let face = remus_topology::builder::make_planar_face_from_wire(topo, wire).unwrap();
            let solid =
                remus_operations::extrude::extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), 3.0)
                    .unwrap();
            place(topo, solid, Mat4::identity(), placement)
        };
        let wedges = [
            wedge(&mut topo, 0.0),
            wedge(&mut topo, 120.0),
            wedge(&mut topo, 240.0),
        ];
        let one = placement.volume(16.0 * 60f64.to_radians().sin() / 2.0 * 3.0);
        let label = format!("three wedges at {placement:?}");
        let first = match boolean_with_context(
            &mut topo,
            BooleanOp::Fuse,
            wedges[0],
            wedges[1],
            &context(true),
        ) {
            Ok(outcome) => outcome.solid,
            Err(OperationsError::ExactOnlyUnattainable { .. }) => continue,
            Err(error) => panic!("{label}: {error}"),
        };
        assert_eq!(component_volumes(&mut topo, first).len(), 2, "{label}");
        let before = [fingerprint(&topo, first), fingerprint(&topo, wedges[2])];
        match boolean_with_context(&mut topo, BooleanOp::Fuse, first, wedges[2], &context(true)) {
            Ok(outcome) => {
                let solid = outcome.solid;
                let errors = validation_errors(&topo, solid);
                assert!(errors.is_empty(), "{label}: validation errors {errors:?}");
                let volumes = component_volumes(&mut topo, solid);
                assert_eq!(volumes.len(), 3, "{label}: {volumes:?}");
                for volume in volumes {
                    assert!(
                        (volume - one).abs() <= 1e-9 * one,
                        "{label}: {volume} against {one}"
                    );
                }
            }
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
            Err(error) => panic!("{label}: {error}"),
        }
        assert_eq!(
            [fingerprint(&topo, first), fingerprint(&topo, wedges[2])],
            before,
            "{label}"
        );
    }
}

/// Two quadrants of a block left touching along the z axis by two cuts:
/// every face at the shared edge comes from a cutting tool, reversed in the
/// result. The result is the two quadrants as separate closed groups of
/// faces, or a refusal leaving the operands unchanged.
#[test]
fn reversed_faces_at_a_split_edge_pair_by_material() {
    for placement in Placement::all() {
        let label = format!("quadrants at {placement:?}");
        let mut topo = Topology::new();
        let block = primitives::make_box(&mut topo, 2.0, 2.0, 1.0).unwrap();
        let block = place(
            &mut topo,
            block,
            Mat4::translation(-1.0, -1.0, 0.0),
            placement,
        );
        let tool_box = |topo: &mut Topology, x: f64, y: f64| {
            let tool = primitives::make_box(topo, 2.0, 2.0, 3.0).unwrap();
            place(topo, tool, Mat4::translation(x, y, -1.0), placement)
        };
        let first = tool_box(&mut topo, 0.0, 0.0);
        let second = tool_box(&mut topo, -2.0, -2.0);
        let ell =
            match boolean_with_context(&mut topo, BooleanOp::Cut, block, first, &context(true)) {
                Ok(outcome) => outcome.solid,
                Err(error) => panic!("{label}: the L must build, got {error}"),
            };
        let before = [fingerprint(&topo, ell), fingerprint(&topo, second)];
        match boolean_with_context(&mut topo, BooleanOp::Cut, ell, second, &context(true)) {
            Ok(outcome) => {
                let solid = outcome.solid;
                let errors = validation_errors(&topo, solid);
                assert!(errors.is_empty(), "{label}: validation errors {errors:?}");
                let volumes = component_volumes(&mut topo, solid);
                let one = placement.volume(1.0);
                assert_eq!(volumes.len(), 2, "{label}: {volumes:?}");
                for volume in volumes {
                    assert!(
                        (volume - one).abs() <= 1e-9 * one,
                        "{label}: {volume} against {one}"
                    );
                }
                let p = |x, y, z| placement.point(x, y, z);
                let options = ClassifyOptions::default();
                for (point, inside) in [
                    (p(-0.5, 0.5, 0.5), true),
                    (p(0.5, -0.5, 0.5), true),
                    (p(0.5, 0.5, 0.5), false),
                    (p(-0.5, -0.5, 0.5), false),
                ] {
                    let got = format!(
                        "{:?}",
                        classify_point(&topo, solid, point, &options).unwrap()
                    );
                    assert_eq!(got, if inside { "Inside" } else { "Outside" }, "{label}");
                }
            }
            Err(OperationsError::ExactOnlyUnattainable { .. }) if placement.may_refuse() => {}
            Err(error) => panic!("{label}: {error:?}"),
        }
        assert_eq!(
            [fingerprint(&topo, ell), fingerprint(&topo, second)],
            before,
            "{label}"
        );
    }
}

#[test]
fn edge_interval_connects_the_closed_union_without_a_tunnel() {
    for z in [0., 1., 3.] {
        let mut topo = Topology::new();
        let a = primitives::make_box(&mut topo, 3., 2., 4.).unwrap();
        let b = primitives::make_box(&mut topo, 2., 1., 4.).unwrap();
        let b = copy_and_transform_solid(&mut topo, b, &Mat4::translation(3., 2., z)).unwrap();
        let union = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context(true)).unwrap();
        assert!(matches!(union.quality, BooleanQuality::Exact));
        assert_eq!(
            remus_operations::validate::solid_betti_numbers(&topo, union.solid).unwrap(),
            [1, 0, 0],
            "edge overlap {}",
            4. - z
        );
    }
}
