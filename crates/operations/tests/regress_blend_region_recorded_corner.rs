//! A blend band that runs into its own fitted boss corner is still a blend
//! region.
//!
//! The equal-radius boss corner (a convex top round meeting a boss's
//! concave seam and shoulder bands at one radius) became a smooth G1
//! carrier with a generating record in #2361. Its old ruled band was not G1
//! to the analytic bands beside it within the exact 1e-10 tangency gate, so
//! `blend_region` left it out as it does a sharp neighbour. The smooth
//! corner passes that gate, and `blend_region` then refused every band
//! beside it as touching freeform geometry. That took away the region proof
//! direct edits read before resizing a band (a shoulder torus beside two
//! corners became "not a blend region"), and the travel limit of a block
//! side whose seam round rolls on a boss wall (the limit reads the round's
//! region), so the move refused with the routes' own words instead of the
//! limit.
//!
//! A corner whose record names a ball of the band's radius is the band's
//! own blend closing the corner: neither a support nor foreign freeform.
//! Without that record (or for another ball) a G1 NURBS neighbour still
//! refuses as freeform.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::arena_io::{deserialize_solid, serialize_solid};
use remus_math::nurbs::generator::SurfaceGenerator;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::RefusalKind;
use remus_operations::blend_ops::{chamfer_v2, fillet_cascade};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::query::edge_is_g1;
use remus_operations::resize_blend::{ResizeBlendError, blend_region, resize_blend};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, face_vertices, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

fn at(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-7
}

/// A `width x depth x height` block at the origin with an r`boss` post of
/// `post` height on the z axis, its five junction edges (the boss's arc on
/// the block top, the two seams down the block sides and the two top edges
/// that meet them) rounded at `radius`: two equal-radius boss corners.
fn corner_post(
    topo: &mut Topology,
    (width, depth, height): (f64, f64, f64),
    (boss, post): (f64, f64),
    radius: f64,
) -> SolidId {
    let block = make_box(topo, width, depth, height).unwrap();
    let cylinder = make_cylinder(topo, boss, post).unwrap();
    let united = boolean(topo, BooleanOp::Fuse, block, cylinder).unwrap();
    let junction: Vec<EdgeId> = solid_edges(topo, united)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            match data.curve() {
                EdgeCurve::Circle(circle) => at(circle.center().z(), height),
                EdgeCurve::Line => {
                    let top = at(a.z(), height) && at(b.z(), height);
                    // Down the block's side, not the boss's own seam line
                    // above the block.
                    let on = |x: f64, y: f64| {
                        at(a.x(), x)
                            && at(b.x(), x)
                            && at(a.y(), y)
                            && at(b.y(), y)
                            && at(a.z().min(b.z()), 0.0)
                            && at(a.z().max(b.z()), height)
                    };
                    (top && ((at(a.x(), 0.0) && at(b.x(), 0.0))
                        || (at(a.y(), 0.0) && at(b.y(), 0.0))))
                        || on(boss, 0.0)
                        || on(0.0, boss)
                }
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::PerpendicularCylinderSection(_) => false,
            }
        })
        .collect();
    assert_eq!(junction.len(), 5);
    let solid = fillet_cascade(topo, united, &junction, radius)
        .unwrap()
        .solid;
    assert!(validate_solid(topo, solid).unwrap().is_valid());
    solid
}

/// The edges of `solid` that `keep` selects from their curve and end points.
fn edges_where(
    topo: &Topology,
    solid: SolidId,
    keep: impl Fn(&EdgeCurve, Point3, Point3) -> bool,
) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            keep(data.curve(), a, b)
        })
        .collect()
}

/// OpenZCAD's direct-edit reference part A: a 40 x 36 x 12 plate and an r8
/// post 24 tall, the junction rounded at r2, then the post's cap and the
/// plate's far corner at r1.5 and the base chamfered at 1.
fn part_a(topo: &mut Topology) -> SolidId {
    let shoulder = corner_post(topo, (40.0, 36.0, 12.0), (8.0, 24.0), 2.0);
    let crown = edges_where(topo, shoulder, |curve, _, _| match curve {
        EdgeCurve::Circle(circle) => at(circle.center().z(), 24.0),
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => false,
    });
    assert_eq!(crown.len(), 4);
    let capped = fillet_cascade(topo, shoulder, &crown, 1.5).unwrap().solid;
    let far = edges_where(topo, capped, |curve, a, b| {
        let (x, y, z) = (
            0.5 * (a.x() + b.x()),
            0.5 * (a.y() + b.y()),
            0.5 * (a.z() + b.z()),
        );
        matches!(curve, EdgeCurve::Line)
            && ((at(x, 40.0) && at(y, 36.0)) || (at(z, 12.0) && (at(x, 40.0) || at(y, 36.0))))
    });
    assert_eq!(far.len(), 3);
    let rounded = fillet_cascade(topo, capped, &far, 1.5).unwrap().solid;
    let base = edges_where(topo, rounded, |_, a, b| at(a.z(), 0.0) && at(b.z(), 0.0));
    assert_eq!(base.len(), 12);
    let solid = chamfer_v2(topo, rounded, &base, 1.0, 1.0).unwrap().solid;
    assert!(validate_solid(topo, solid).unwrap().is_valid());
    solid
}

fn corners(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Nurbs(nurbs) => nurbs.generator().is_some(),
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => false,
        })
        .collect()
}

fn shoulder(topo: &Topology, solid: SolidId) -> FaceId {
    let tori: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Torus(torus) if at(torus.minor_radius(), 2.0))
        })
        .collect();
    assert_eq!(tori.len(), 1);
    tori[0]
}

/// The edges `face` shares with `others` across which the two are G1 to
/// the exact gate `blend_region` reads.
fn g1_edges_to(topo: &Topology, solid: SolidId, face: FaceId, others: &[FaceId]) -> usize {
    let adjacency = topo.build_adjacency(solid).unwrap();
    face_edges(topo, face)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            adjacency.faces_for_edge(edge).iter().any(|&other| {
                other != face
                    && others.contains(&other)
                    && edge_is_g1(topo, edge, face, other).unwrap()
            })
        })
        .count()
}

/// Every band beside the recorded corners, the shoulder torus included, is
/// a region of its own, as it was beside the ruled corners.
#[test]
fn bands_beside_recorded_corners_are_blend_regions() {
    let mut topo = Topology::new();
    let solid = part_a(&mut topo);
    let corners = corners(&topo, solid);
    assert_eq!(corners.len(), 2);
    let torus = shoulder(&topo, solid);
    // The case under test: the smooth corners are G1 to the shoulder.
    assert_eq!(g1_edges_to(&topo, solid, torus, &corners), 2);

    let region = blend_region(&topo, solid, torus).unwrap();
    assert_eq!(region.faces, vec![torus]);
    assert!((region.radius - 2.0).abs() < 1e-12);

    // Every other analytic band of the junction (the seam and top rounds)
    // touching a corner reads as a region too.
    let mut beside = 0;
    for face in solid_faces(&topo, solid).unwrap() {
        if face == torus
            || !matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c) if at(c.radius(), 2.0))
            || g1_edges_to(&topo, solid, face, &corners) == 0
        {
            continue;
        }
        beside += 1;
        let region = blend_region(&topo, solid, face).unwrap();
        assert!(region.faces.contains(&face));
        assert!((region.radius - 2.0).abs() < 1e-12);
    }
    assert!(beside > 0);
}

/// The shoulder resizes both ways beside its recorded corners.
#[test]
fn the_shoulder_beside_recorded_corners_resizes() {
    for radius in [1.5, 3.0] {
        let mut topo = Topology::new();
        let solid = part_a(&mut topo);
        let torus = shoulder(&topo, solid);
        let resized = resize_blend(&mut topo, solid, torus, 2.0, radius).unwrap();
        assert!(
            validate_solid(&topo, resized.solid).unwrap().is_valid(),
            "{radius}"
        );
    }
}

/// The corner is the band's own only by its record of a ball of the band's
/// radius. The same G1 net without a record, or with a record of another
/// ball, is freeform the band closes into, refused as before.
#[test]
fn a_corner_without_its_record_or_of_another_ball_still_refuses() {
    for variant in ["unrecorded", "other ball"] {
        let mut topo = Topology::new();
        let solid = part_a(&mut topo);
        let torus = shoulder(&topo, solid);
        for corner in corners(&topo, solid) {
            let FaceSurface::Nurbs(nurbs) = topo.face(corner).unwrap().surface().clone() else {
                panic!("a recorded corner is a NURBS face")
            };
            let Some(SurfaceGenerator::BossCornerBall(ball)) = nurbs.generator().cloned() else {
                panic!("a boss corner record")
            };
            let net = NurbsSurface::new(
                nurbs.degree_u(),
                nurbs.degree_v(),
                nurbs.knots_u().to_vec(),
                nurbs.knots_v().to_vec(),
                nurbs.control_points().to_vec(),
                nurbs.weights().to_vec(),
            )
            .unwrap();
            assert!(net.generator().is_none());
            let surface = if variant == "unrecorded" {
                net
            } else {
                let mut other = ball;
                other.radius *= 1.5;
                net.with_generator(SurfaceGenerator::BossCornerBall(other))
            };
            topo.face_mut(corner)
                .unwrap()
                .set_surface(FaceSurface::Nurbs(surface));
        }
        assert!(
            matches!(
                blend_region(&topo, solid, torus),
                Err(OperationsError::ResizeBlend(
                    ResizeBlendError::BandTouchesFreeform
                ))
            ),
            "{variant}"
        );
    }
}

/// A record of the band's own radius is trusted only when it regenerates
/// the corner's net, as the cap reader requires. One corner's record moved
/// 5e-7 along the boss axis (five times the linear tolerance; the net, the
/// radius and the G1 contacts untouched) no longer describes its carrier:
/// the band refuses as touching freeform, held in memory and after an
/// arena round trip, which keeps the stale record.
#[test]
fn a_stale_record_of_the_same_ball_still_refuses() {
    let mut topo = Topology::new();
    let solid = part_a(&mut topo);
    let torus = shoulder(&topo, solid);
    let corner = corners(&topo, solid)[0];
    let FaceSurface::Nurbs(nurbs) = topo.face(corner).unwrap().surface().clone() else {
        panic!("a recorded corner is a NURBS face")
    };
    let Some(SurfaceGenerator::BossCornerBall(ball)) = nurbs.generator().cloned() else {
        panic!("a boss corner record")
    };
    let mut stale = ball;
    stale.origin = stale.origin + stale.z * 5e-7;
    let stale = SurfaceGenerator::BossCornerBall(stale);
    topo.face_mut(corner)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(nurbs.with_generator(stale.clone())));
    let refuses = |topo: &Topology, solid: SolidId, torus: FaceId, path: &str| {
        assert!(
            matches!(
                blend_region(topo, solid, torus),
                Err(OperationsError::ResizeBlend(
                    ResizeBlendError::BandTouchesFreeform
                ))
            ),
            "{path}"
        );
    };
    refuses(&topo, solid, torus, "in memory");

    let bytes = serialize_solid(&topo, solid).unwrap();
    let mut loaded = Topology::new();
    let restored = deserialize_solid(&bytes, &mut loaded).unwrap();
    assert!(
        corners(&loaded, restored).iter().any(|&face| matches!(
            loaded.face(face).unwrap().surface(),
            FaceSurface::Nurbs(nurbs) if nurbs.generator() == Some(&stale)
        )),
        "the arena keeps the stale record"
    );
    refuses(&loaded, restored, shoulder(&loaded, restored), "arena");
}

/// OpenZCAD's blended union: a 30 x 18 x 26 block and an r6 boss 35 tall,
/// the junction rounded at r5. Moving the block's front (`y = 0`) out by 12
/// takes the r5 seam round off the boss wall at a move of 6 (its ball
/// centre is 5 in front of the face and 11 from the axis), a limit stated
/// from the round's region beside the recorded corner.
#[test]
fn the_seam_round_beside_a_recorded_corner_states_its_wall_limit() {
    let mut topo = Topology::new();
    let solid = corner_post(&mut topo, (30.0, 18.0, 26.0), (6.0, 35.0), 5.0);
    assert_eq!(corners(&topo, solid).len(), 2);
    let front: Vec<FaceId> = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.y() < -0.999)
                && face_vertices(&topo, face)
                    .unwrap()
                    .into_iter()
                    .all(|vertex| at(topo.vertex(vertex).unwrap().point().y(), 0.0))
        })
        .collect();
    assert_eq!(front.len(), 1);
    let error = move_faces(&mut topo, solid, &front, 12.0).unwrap_err();
    assert_eq!(error.refusal_kind(), RefusalKind::Limit, "{error}");
    let text = error.to_string();
    assert!(
        text.contains("the blend leaves the wall at a move of 6, and 12 was asked"),
        "{text}"
    );
}
