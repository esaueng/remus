//! Face-set delete (`delete_faces`) with curved kept neighbours, against
//! closed forms.
//!
//! Each part is built natively, blended, and its blend faces deleted: the
//! closure must grow the kept cylinders, cones, planes and spheres back over
//! the gap and give the sharp part again. Every result is held to its
//! closed-form volume, both validators, a closed manifold mesh, ray-cast
//! material probes where the blend was, the absence of the blend's carrier
//! kind, and complete face, edge and vertex history. The parts:
//!
//! - an equal-diameter pipe tee (run along x, branch along z, Ø30 with Ø24
//!   bores) with its outer seam filleted R2 and R4 and with its bore seam
//!   filleted R1. Its seams are two half-ellipses crossing where the walls
//!   are tangent, and both come back exactly as ellipses lying on both
//!   cylinders;
//! - a post on a block with its foot rounded (a torus band);
//! - a block with a through hole whose top rim is rounded (a torus band);
//! - a cylinder with its top rim chamfered (a cone band).
//!
//! Each is also read moved and turned far out (1e5 along a skew direction),
//! and the tee and the post at a second scale. A sphere's rim round whose
//! closure the kept faces cannot tell between two arcs of one circle is
//! refused as ambiguous with the arena unchanged, and a seam round between
//! crossing cylinders of different radii, whose walls meet along a curve
//! with no closed form, is refused as an unsupported neighbour unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;
use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::delete_faces::{
    DeleteFacesError, DeleteFacesResult, DeleteRoute, WitnessVerdict, delete_faces,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder, make_sphere};
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKind;
use remus_topology::solid::SolidId;

/// The tee's outer radius, bore radius, run half-length and branch height.
const OUTER: f64 = 15.0;
const BORE: f64 = 12.0;
const RUN_HALF: f64 = 50.0;
const BRANCH_TOP: f64 = 50.0;

/// A placement of the part: a similarity and its scale.
#[derive(Clone, Copy)]
struct Placement {
    matrix: Mat4,
    scale: f64,
}

impl Placement {
    fn identity() -> Self {
        Self {
            matrix: Mat4::identity(),
            scale: 1.0,
        }
    }

    /// Turned about two axes and moved 1e5 along a skew direction.
    fn far() -> Self {
        Self {
            matrix: Mat4::translation(1e5 * 0.6, -1e5 * 0.48, 1e5 * 0.64)
                * Mat4::rotation_z(0.7)
                * Mat4::rotation_x(-0.4),
            scale: 1.0,
        }
    }

    /// Scaled by `scale` and turned.
    fn scaled(scale: f64) -> Self {
        Self {
            matrix: Mat4::rotation_y(0.3) * Mat4::scale(scale, scale, scale),
            scale,
        }
    }

    fn point(self, p: [f64; 3]) -> Point3 {
        self.matrix.mul_point(Point3::new(p[0], p[1], p[2]))
    }
}

fn classify(topo: &Topology, solid: SolidId, p: Point3) -> PointClassification {
    classify_point(topo, solid, p, &ClassifyOptions::default()).unwrap()
}

/// What a refusal must leave alone: every live entity of the arena and the
/// source solid's STEP text.
fn fingerprint(topo: &Topology, solid: SolidId) -> (String, String) {
    (
        remus_io::step::writer::write_step(topo, &[solid]).unwrap(),
        remus_topology::topology::live_state(topo),
    )
}

/// The faces of `solid` on a carrier of the kind `kind` names.
fn faces_of_kind(topo: &Topology, solid: SolidId, kind: &str) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| topo.face(f).unwrap().surface().type_tag() == kind)
        .collect()
}

/// What the sharp part must be.
struct Expect<'a> {
    volume: f64,
    /// Carrier kind no result face may have.
    gone: &'a str,
    /// Points (in the part's own frame) that must be material.
    inside: &'a [[f64; 3]],
    /// Points (in the part's own frame) that must be air.
    outside: &'a [[f64; 3]],
    /// Whether the independent witness must agree. Where it may decline
    /// (the tee: its material across the equal walls' tangent crossing
    /// is past the exact booleans), it must still have run and never
    /// disagreed, which would have refused the delete.
    witness_agrees: bool,
}

/// Hold `result` to the sharp part.
fn assert_sharp(
    topo: &Topology,
    source: SolidId,
    result: &DeleteFacesResult,
    placement: Placement,
    expect: &Expect<'_>,
    label: &str,
) {
    let solid = result.solid;
    assert_eq!(result.route, DeleteRoute::Closure, "{label}: route");
    if expect.witness_agrees {
        assert_eq!(result.witness, WitnessVerdict::Agreed, "{label}: witness");
    } else {
        assert_ne!(result.witness, WitnessVerdict::NotRun, "{label}: witness");
    }
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: strict: {strict:?}");

    let s3 = placement.scale.powi(3);
    let expected = expect.volume * s3;
    let volume = solid_volume(topo, solid, 0.005 * placement.scale).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-6 * expected,
        "{label}: volume {volume}, expected {expected}"
    );

    for &face in &solid_faces(topo, solid).unwrap() {
        assert_ne!(
            topo.face(face).unwrap().surface().type_tag(),
            expect.gone,
            "{label}: face {} is still a blend",
            face.index()
        );
    }

    let mesh = tessellate_solid(topo, solid, 0.05 * placement.scale).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh"
    );

    for &probe in expect.inside {
        assert_eq!(
            classify(topo, solid, placement.point(probe)),
            PointClassification::Inside,
            "{label}: probe {probe:?} is not material"
        );
    }
    for &probe in expect.outside {
        assert_eq!(
            classify(topo, solid, placement.point(probe)),
            PointClassification::Outside,
            "{label}: probe {probe:?} is material"
        );
    }

    // History: every source face accounted for; every source edge and
    // vertex recorded once, its target an entity of the result.
    assert!(
        result.evolution.is_complete(),
        "{label}: evolution incomplete"
    );
    let result_edges: BTreeSet<usize> = solid_edges(topo, solid)
        .unwrap()
        .iter()
        .map(|e| e.index())
        .collect();
    let result_vertices: BTreeSet<usize> = solid_vertices(topo, solid)
        .unwrap()
        .iter()
        .map(|v| v.index())
        .collect();
    let sources: BTreeSet<_> = result
        .boundary_history
        .iter()
        .map(|(key, _)| *key)
        .collect();
    assert_eq!(
        sources.len(),
        result.boundary_history.len(),
        "{label}: a source recorded twice"
    );
    assert_eq!(
        sources.len(),
        solid_edges(topo, source).unwrap().len() + solid_vertices(topo, source).unwrap().len(),
        "{label}: history does not cover the source"
    );
    for (key, target) in &result.boundary_history {
        let Some(target) = target else { continue };
        assert_eq!(key.kind, target.kind, "{label}: {key:?} -> {target:?}");
        let held = match target.kind {
            EntityKind::Edge => result_edges.contains(&target.index),
            EntityKind::Vertex => result_vertices.contains(&target.index),
            EntityKind::Face => false,
        };
        assert!(held, "{label}: {key:?} -> {target:?} is not in the result");
    }
}

/// A cylinder of `radius` along x over `from..from + length`.
fn along_x(topo: &mut Topology, radius: f64, from: f64, length: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, length).unwrap();
    let placement = Mat4::translation(from, 0.0, 0.0) * Mat4::rotation_y(PI / 2.0);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

/// The equal-diameter tee: run along x over `-50..50`, branch along z over
/// `0..50`, both Ø30 with Ø24 bores.
fn tee(topo: &mut Topology) -> SolidId {
    let run = along_x(topo, OUTER, -RUN_HALF, 2.0 * RUN_HALF);
    let branch = make_cylinder(topo, OUTER, BRANCH_TOP).unwrap();
    let body = boolean(topo, BooleanOp::Fuse, run, branch).unwrap();
    let run_bore = along_x(topo, BORE, -RUN_HALF - 2.0, 2.0 * RUN_HALF + 4.0);
    let body = boolean(topo, BooleanOp::Cut, body, run_bore).unwrap();
    let branch_bore = make_cylinder(topo, BORE, BRANCH_TOP + 2.0).unwrap();
    boolean(topo, BooleanOp::Cut, body, branch_bore).unwrap()
}

/// The tee's closed-form volume: both tubes, less the run's outer cylinder
/// inside the branch's and the run's bore inside the branch's (half a
/// Steinmetz solid each, `8 r³ / 3`).
fn tee_volume() -> f64 {
    PI * (OUTER * OUTER - BORE * BORE) * (2.0 * RUN_HALF + BRANCH_TOP)
        - 8.0 / 3.0 * (OUTER.powi(3) - BORE.powi(3))
}

/// The ellipse edges whose minor semi-axis is `radius`.
fn seam(topo: &Topology, solid: SolidId, radius: f64) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(),
                EdgeCurve::Ellipse(e) if (e.semi_minor() - radius).abs() < 1e-6 * radius)
        })
        .collect()
}

fn fillet(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], radius: f64) -> SolidId {
    let edges = filter_filletable_edges(topo, solid, edges).unwrap();
    assert!(!edges.is_empty(), "no filletable edges for R{radius}");
    let result = fillet_cascade(topo, solid, &edges, radius)
        .unwrap_or_else(|e| panic!("R{radius} fillet: {e}"));
    assert!(result.failed.is_empty(), "R{radius}: partial blend");
    result.solid
}

/// The seam of radius `radius` came back as ellipse arcs making up two
/// half-ellipses (a whole turn of parameter between them), every sample on
/// both cylinders of that radius.
fn assert_seam(topo: &Topology, solid: SolidId, radius: f64, placement: Placement, label: &str) {
    let radius = radius * placement.scale;
    let edges = seam(topo, solid, radius);
    assert!(!edges.is_empty(), "{label}: no seam ellipse");
    let run_axis = placement.matrix.mul_point(Point3::new(1.0, 0.0, 0.0))
        - placement.matrix.mul_point(Point3::new(0.0, 0.0, 0.0));
    let branch_axis = placement.matrix.mul_point(Point3::new(0.0, 0.0, 1.0))
        - placement.matrix.mul_point(Point3::new(0.0, 0.0, 0.0));
    let origin = placement.point([0.0, 0.0, 0.0]);
    let from_axis = |p: Point3, axis: Vec3| {
        let axis = axis.normalize().unwrap();
        (p - origin).cross(axis).length()
    };
    let mut sweep = 0.0;
    for &edge in &edges {
        let data = topo.edge(edge).unwrap();
        let (t0, t1) = data.strict_domain().unwrap();
        sweep += t1 - t0;
        for p in remus_operations::tessellate::sample_edge_fixed(topo, edge, 16).unwrap() {
            for axis in [run_axis, branch_axis] {
                let off = (from_axis(p, axis) - radius).abs();
                assert!(
                    off < 1e-9 * radius.max(1.0),
                    "{label}: seam sample {off} off a wall"
                );
            }
        }
    }
    assert!(
        (sweep - 2.0 * PI).abs() < 1e-9,
        "{label}: the seam ellipses sweep {sweep}, not two half turns"
    );
}

fn tee_case(
    fillet_outer: Option<f64>,
    fillet_bore: Option<f64>,
    placement: Placement,
    label: &str,
) {
    let mut topo = Topology::new();
    let mut solid = tee(&mut topo);
    let mut outside = Vec::new();
    let mut inside = vec![[-30.0, 0.0, 13.5], [13.5, 0.0, 30.0], [-30.0, 0.0, -13.5]];
    if let Some(radius) = fillet_outer {
        let edges = seam(&topo, solid, OUTER);
        solid = fillet(&mut topo, solid, &edges, radius);
        // Air the round filled: outside both walls, inside the corner the
        // ball does not reach.
        let d = 0.15 * radius;
        outside.push([OUTER + d, 0.0, OUTER + d]);
        outside.push([-OUTER - d, 0.0, OUTER + d]);
    }
    if let Some(radius) = fillet_bore {
        let edges = seam(&topo, solid, BORE);
        solid = fillet(&mut topo, solid, &edges, radius);
        // Wall the round cut away from the bores' convex corner.
        let d = 0.15 * radius;
        inside.push([BORE + d, 0.0, BORE + d]);
        inside.push([-BORE - d, 0.0, BORE + d]);
    }
    transform_solid(&mut topo, solid, &placement.matrix).unwrap();
    let blends = faces_of_kind(&topo, solid, "nurbs");
    assert!(!blends.is_empty(), "{label}: no blend faces");
    let result =
        delete_faces(&mut topo, solid, &blends).unwrap_or_else(|e| panic!("{label}: refused: {e}"));
    assert_sharp(
        &topo,
        solid,
        &result,
        placement,
        &Expect {
            volume: tee_volume(),
            gone: "nurbs",
            inside: &inside,
            outside: &outside,
            witness_agrees: false,
        },
        label,
    );
    if fillet_outer.is_some() {
        assert_seam(&topo, result.solid, OUTER, placement, label);
    }
    if fillet_bore.is_some() {
        assert_seam(&topo, result.solid, BORE, placement, label);
    }
}

#[test]
fn tee_outer_seam_r4_deletes_to_the_sharp_tee() {
    tee_case(Some(4.0), None, Placement::identity(), "tee outer R4");
}

#[test]
fn tee_outer_seam_r2_deletes_to_the_sharp_tee() {
    tee_case(Some(2.0), None, Placement::identity(), "tee outer R2");
}

#[test]
fn tee_bore_seam_deletes_to_the_sharp_tee() {
    tee_case(None, Some(1.0), Placement::identity(), "tee bore R1");
}

#[test]
fn far_tee_deletes_to_the_sharp_tee() {
    tee_case(Some(4.0), None, Placement::far(), "tee outer R4 1e5 out");
}

#[test]
fn scaled_tee_deletes_to_the_sharp_tee() {
    tee_case(
        Some(4.0),
        None,
        Placement::scaled(0.01),
        "tee outer R4 at 0.01",
    );
}

/// A 100 × 60 × 20 block with a Ø16 post 15 tall at its middle.
fn post_on_block(topo: &mut Topology) -> SolidId {
    let block = make_box(topo, 100.0, 60.0, 20.0).unwrap();
    let post = make_cylinder(topo, 8.0, 15.0).unwrap();
    transform_solid(topo, post, &Mat4::translation(50.0, 30.0, 20.0)).unwrap();
    boolean(topo, BooleanOp::Fuse, block, post).unwrap()
}

/// The circle edges of `solid` of `radius` at height `z`.
fn circles_at(topo: &Topology, solid: SolidId, radius: f64, z: f64) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(),
                EdgeCurve::Circle(c) if (c.radius() - radius).abs() < 1e-9
                    && (c.center().z() - z).abs() < 1e-9)
        })
        .collect()
}

fn boss_foot_case(placement: Placement, label: &str) {
    let mut topo = Topology::new();
    let part = post_on_block(&mut topo);
    let foot = circles_at(&topo, part, 8.0, 20.0);
    let solid = fillet(&mut topo, part, &foot, 3.0);
    transform_solid(&mut topo, solid, &placement.matrix).unwrap();
    let blends = faces_of_kind(&topo, solid, "torus");
    assert!(!blends.is_empty(), "{label}: no torus band");
    let result =
        delete_faces(&mut topo, solid, &blends).unwrap_or_else(|e| panic!("{label}: refused: {e}"));
    assert_sharp(
        &topo,
        solid,
        &result,
        placement,
        &Expect {
            volume: 100.0 * 60.0 * 20.0 + PI * 64.0 * 15.0,
            gone: "torus",
            inside: &[[50.0, 30.0, 30.0], [50.0, 30.0, 10.0], [60.0, 30.0, 19.5]],
            outside: &[[58.5, 30.0, 20.5], [50.0, 38.5, 20.5]],
            witness_agrees: true,
        },
        label,
    );
}

#[test]
fn boss_foot_round_deletes_to_the_sharp_post() {
    boss_foot_case(Placement::identity(), "boss foot");
}

#[test]
fn far_boss_foot_round_deletes_to_the_sharp_post() {
    boss_foot_case(Placement::far(), "boss foot 1e5 out");
}

#[test]
fn scaled_boss_foot_round_deletes_to_the_sharp_post() {
    boss_foot_case(Placement::scaled(10.0), "boss foot at 10");
}

fn hole_rim_case(placement: Placement, label: &str) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 100.0, 60.0, 20.0).unwrap();
    let drill = make_cylinder(&mut topo, 5.0, 22.0).unwrap();
    transform_solid(&mut topo, drill, &Mat4::translation(50.0, 30.0, -1.0)).unwrap();
    let part = boolean(&mut topo, BooleanOp::Cut, block, drill).unwrap();
    let rim = circles_at(&topo, part, 5.0, 20.0);
    let solid = fillet(&mut topo, part, &rim, 2.0);
    transform_solid(&mut topo, solid, &placement.matrix).unwrap();
    let blends = faces_of_kind(&topo, solid, "torus");
    assert!(!blends.is_empty(), "{label}: no torus band");
    let result =
        delete_faces(&mut topo, solid, &blends).unwrap_or_else(|e| panic!("{label}: refused: {e}"));
    assert_sharp(
        &topo,
        solid,
        &result,
        placement,
        &Expect {
            volume: 100.0 * 60.0 * 20.0 - PI * 25.0 * 20.0,
            gone: "torus",
            inside: &[[55.3, 30.0, 19.7], [50.0, 35.3, 19.7], [70.0, 30.0, 10.0]],
            outside: &[[50.0, 30.0, 10.0], [50.0, 30.0, 19.9]],
            witness_agrees: true,
        },
        label,
    );
}

#[test]
fn hole_rim_round_deletes_to_the_sharp_hole() {
    hole_rim_case(Placement::identity(), "hole rim");
}

#[test]
fn far_hole_rim_round_deletes_to_the_sharp_hole() {
    hole_rim_case(Placement::far(), "hole rim 1e5 out");
}

#[test]
fn scaled_hole_rim_round_deletes_to_the_sharp_hole() {
    hole_rim_case(Placement::scaled(0.01), "hole rim at 0.01");
}

fn cylinder_chamfer_case(placement: Placement, label: &str) {
    let mut topo = Topology::new();
    let part = make_cylinder(&mut topo, 10.0, 30.0).unwrap();
    let rim = circles_at(&topo, part, 10.0, 30.0);
    assert_eq!(rim.len(), 1, "{label}: top rim");
    let solid = remus_operations::blend_ops::chamfer_v2(&mut topo, part, &rim, 2.0, 2.0)
        .unwrap()
        .solid;
    transform_solid(&mut topo, solid, &placement.matrix).unwrap();
    let blends = faces_of_kind(&topo, solid, "cone");
    assert_eq!(blends.len(), 1, "{label}: one cone band");
    let result =
        delete_faces(&mut topo, solid, &blends).unwrap_or_else(|e| panic!("{label}: refused: {e}"));
    assert_sharp(
        &topo,
        solid,
        &result,
        placement,
        &Expect {
            volume: PI * 100.0 * 30.0,
            gone: "cone",
            inside: &[[9.7, 0.0, 29.7], [0.0, -9.7, 29.7], [0.0, 0.0, 15.0]],
            outside: &[[0.0, 0.0, 30.3], [10.3, 0.0, 29.0]],
            witness_agrees: true,
        },
        label,
    );
}

#[test]
fn cylinder_end_chamfer_deletes_to_the_cylinder() {
    cylinder_chamfer_case(Placement::identity(), "cylinder chamfer");
}

#[test]
fn far_cylinder_end_chamfer_deletes_to_the_cylinder() {
    cylinder_chamfer_case(Placement::far(), "cylinder chamfer 1e5 out");
}

#[test]
fn scaled_cylinder_end_chamfer_deletes_to_the_cylinder() {
    cylinder_chamfer_case(Placement::scaled(10.0), "cylinder chamfer at 10");
}

/// A ball of radius 10 cut flat at `z = 5`, with a slot 2 wide and 2 deep
/// cut across its flat top along `y`. Deleting the slot's two walls and
/// floor leaves four top corners, each on the rim circle where the sphere
/// meets the top plane. Each run of the wound loop between two corners (a
/// slot edge of the top plane, or the sphere's run down round the slot's
/// end and back up) has both ends on that circle, so it is closed by an arc
/// of it, and both arcs between the corners are candidates: the short one
/// across the slot and the long one round the far side of the ball. The
/// sphere has no axis or tube to wind round, so every closed curve on it
/// bounds a patch, and a plane none either; and the rest of the loop lies
/// on both carriers, so the other face cannot decide either. Both arcs pass
/// every reading the closure takes, and it refuses rather than pick the
/// shorter.
#[test]
fn a_slot_across_a_ball_top_is_refused_as_ambiguous_unchanged() {
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, 10.0, 32).unwrap();
    let cap = make_box(&mut topo, 40.0, 40.0, 20.0).unwrap();
    transform_solid(&mut topo, cap, &Mat4::translation(-20.0, -20.0, 5.0)).unwrap();
    let slot = make_box(&mut topo, 2.0, 40.0, 20.0).unwrap();
    transform_solid(&mut topo, slot, &Mat4::translation(-1.0, -20.0, 3.0)).unwrap();
    let tool = boolean(&mut topo, BooleanOp::Fuse, cap, slot).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, ball, tool).unwrap();
    let mut walls: Vec<FaceId> = Vec::new();
    for face in solid_faces(&topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        if let FaceSurface::Plane { normal, d } = data.surface() {
            let (nx, nz) = (normal.x().abs(), normal.z().abs());
            if (nx > 0.999 && (d.abs() - 1.0).abs() < 1e-9)
                || (nz > 0.999 && (d.abs() - 3.0).abs() < 1e-9)
            {
                walls.push(face);
            }
        }
    }
    assert_eq!(walls.len(), 3, "two walls and a floor");
    let before = fingerprint(&topo, solid);
    match delete_faces(&mut topo, solid, &walls) {
        Err(OperationsError::DeleteFaces(DeleteFacesError::AmbiguousClosure {
            closures,
            reason,
        })) => {
            assert_eq!(closures, 2, "{reason}");
            assert!(reason.contains("branches"), "{reason}");
        }
        Err(other) => panic!("expected an ambiguous closure, got {other}"),
        Ok(result) => panic!("expected a refusal, got {:?}", result.route),
    }
    assert_eq!(fingerprint(&topo, solid), before, "the arena changed");
}

/// A Ø8 drill along z fused through a Ø20 bar along x, its upper seam
/// filleted R1. The drill and bar walls meet along a quartic with no closed
/// form, so the closure cannot grow them back to an exact seam: every route
/// refuses, typed as an unsupported neighbour naming the missing closed
/// form, with the arena unchanged. (An equal-diameter cross, whose seams are
/// ellipses, cannot be filleted across its tangent points, and the tee's
/// half seams, which can, are told apart by their windings: see the tee
/// cases above.)
#[test]
fn a_crossing_cylinder_seam_round_is_refused_unchanged() {
    let mut topo = Topology::new();
    let bar = along_x(&mut topo, 10.0, -30.0, 60.0);
    let drill = make_cylinder(&mut topo, 4.0, 40.0).unwrap();
    transform_solid(&mut topo, drill, &Mat4::translation(0.0, 0.0, -20.0)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Fuse, bar, drill).unwrap();
    let upper: Vec<EdgeId> = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            !matches!(data.curve(), EdgeCurve::Line | EdgeCurve::Circle(_))
                && [data.start(), data.end()].iter().all(|&v| {
                    let p = topo.vertex(v).unwrap().point();
                    (p.x().hypot(p.y()) - 4.0).abs() < 1e-6 && p.z() > 5.0 && p.z() < 15.0
                })
        })
        .collect();
    assert!(!upper.is_empty(), "no upper seam");
    let rounded = fillet(&mut topo, body, &upper, 1.0);
    let band: Vec<FaceId> = solid_faces(&topo, rounded)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            !matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_)
            )
        })
        .collect();
    assert!(!band.is_empty(), "no round band");
    let before = fingerprint(&topo, rounded);
    match delete_faces(&mut topo, rounded, &band) {
        Err(OperationsError::DeleteFaces(DeleteFacesError::UnsupportedNeighbour {
            detail,
            ..
        })) => {
            assert!(detail.contains("no closed form"), "{detail}");
        }
        Err(other) => panic!("expected an unsupported neighbour, got {other}"),
        Ok(result) => panic!("expected a refusal, got {:?}", result.route),
    }
    assert_eq!(fingerprint(&topo, rounded), before, "the arena changed");
}
