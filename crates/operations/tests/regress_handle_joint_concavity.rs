//! A box with a handle on top: two posts standing on it, capped by spheres
//! and joined by a crossbar, the way the AI CAD demo built "a box with a
//! handle on top, all smooth".
//!
//! Each post wall is split along rulings by the fuse. Rounding one post's
//! joint runs the rolling-ball fillet, whose clean-up unifies co-surface
//! faces. That merge dropped every ruling between the other post's wall
//! pieces, leaving a full-turn cylinder band with no seam: its top loop an
//! outer wire and its foot ring an inner wire. The ray classifier reads such
//! an inner wire as a hole in the outer one, so it counted no crossing of
//! the wall and read the post as air; edge convexity, read with that
//! classifier, then took the post's untouched joint for convex, and the
//! demo could not select it to round it.
//!
//! The merge now keeps one shared ruling as the band's seam (used once each
//! way), as the move-boolean rung already did.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder, make_sphere};
use remus_operations::query::{EdgeConcavity, solid_edge_relations};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Post radius and the box top the posts stand on.
const POST: f64 = 5.0;
const TOP: f64 = 30.0;

fn moved(topo: &mut Topology, solid: SolidId, by: [f64; 3]) -> SolidId {
    transform_solid(topo, solid, &Mat4::translation(by[0], by[1], by[2])).unwrap();
    solid
}

/// The box 80 × 50 × 30 about the z axis, posts at `x = ±20` from the box
/// top to `z = 50`, spheres on the posts and the crossbar between them;
/// `bar` leaves the crossbar out.
fn handle_box(topo: &mut Topology, bar: bool) -> SolidId {
    let body = make_box(topo, 80.0, 50.0, 30.0).unwrap();
    let mut parts = vec![moved(topo, body, [-40.0, -25.0, 0.0])];
    for x in [-20.0, 20.0] {
        let post = make_cylinder(topo, POST, 25.0).unwrap();
        parts.push(moved(topo, post, [x, 0.0, 25.0]));
        let cap = make_sphere(topo, POST, 16).unwrap();
        parts.push(moved(topo, cap, [x, 0.0, 50.0]));
    }
    if bar {
        let crossbar = make_cylinder(topo, POST, 40.0).unwrap();
        let turn =
            rotation_degrees(Vec3::new(0.0, 1.0, 0.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
        transform_solid(topo, crossbar, &turn).unwrap();
        parts.push(moved(topo, crossbar, [-20.0, 0.0, 50.0]));
    }
    fuse_solids(topo, &parts).unwrap()
}

/// The edges of the post at `x`'s joint: arcs of its radius about
/// `(x, 0, TOP)`.
fn joint(topo: &Topology, solid: SolidId, x: f64) -> Vec<EdgeId> {
    remus_topology::explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let EdgeCurve::Circle(circle) = topo.edge(edge).unwrap().curve() else {
                return false;
            };
            let centre = circle.center();
            (circle.radius() - POST).abs() < 1e-9
                && (centre.x() - x).abs() < 1e-9
                && centre.y().abs() < 1e-9
                && (centre.z() - TOP).abs() < 1e-9
        })
        .collect()
}

fn relation(topo: &Topology, solid: SolidId, edges: &[EdgeId]) -> Vec<EdgeConcavity> {
    let relations = solid_edge_relations(topo, solid, None).unwrap();
    edges
        .iter()
        .map(|edge| {
            relations
                .iter()
                .find(|row| row.edge == *edge)
                .expect("joint edge in the relations")
                .concavity
        })
        .collect()
}

/// One post wall (a cylinder face on a post's axis): which post, and whether
/// it is a whole turn with its seam, one wire using a ruling once each way.
struct PostWall {
    right: bool,
    seamed_turn: bool,
}

/// The post walls of `solid`. None of them is a full-turn band without a
/// seam: no wire of a post wall is made of arcs alone (a ring round the
/// axis).
fn post_walls(topo: &Topology, solid: SolidId) -> Vec<PostWall> {
    let mut walls = Vec::new();
    for face in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let FaceSurface::Cylinder(cylinder) = data.surface() else {
            continue;
        };
        if cylinder.axis().z().abs() < 0.5 {
            continue;
        }
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            assert!(
                !topo.wire(wire).unwrap().edges().iter().all(|oe| matches!(
                    topo.edge(oe.edge()).unwrap().curve(),
                    EdgeCurve::Circle(_)
                )),
                "post wall {face:?} at x = {} keeps a ring as a wire",
                cylinder.origin().x()
            );
        }
        let outer = topo.wire(data.outer_wire()).unwrap().edges();
        let seamed_turn = data.inner_wires().is_empty()
            && outer.iter().any(|oe| {
                let uses: Vec<bool> = outer
                    .iter()
                    .filter(|other| other.edge() == oe.edge())
                    .map(remus_topology::OrientedEdge::is_forward)
                    .collect();
                matches!(topo.edge(oe.edge()).unwrap().curve(), EdgeCurve::Line)
                    && uses.len() == 2
                    && uses[0] != uses[1]
            });
        walls.push(PostWall {
            right: cylinder.origin().x() > 0.0,
            seamed_turn,
        });
    }
    walls
}

fn classify(prepared: &PreparedSolid<'_>, point: [f64; 3]) -> PointClassification {
    let options = ClassifyOptions {
        tolerance: 1e-7,
        ..Default::default()
    };
    prepared
        .classify_point(Point3::new(point[0], point[1], point[2]), &options)
        .unwrap()
}

/// The fillet's ring round one post: the corner region `r² (1 − π/4)` swept
/// round the axis at its centroid, `R + r (10 − 3π) / (3 (4 − π))` out.
fn fillet_ring_volume(r: f64) -> f64 {
    let area = r * r * (1.0 - std::f64::consts::FRAC_PI_4);
    let pi = std::f64::consts::PI;
    let centroid = POST + r * (10.0 - 3.0 * pi) / (3.0 * (4.0 - pi));
    std::f64::consts::TAU * centroid * area
}

#[test]
fn rounding_one_post_keeps_the_other_post_joint_concave() {
    for bar in [true, false] {
        let mut topo = Topology::new();
        let part = handle_box(&mut topo, bar);
        let before = solid_volume(&topo, part, 0.01).unwrap();
        let left = joint(&topo, part, -20.0);
        let right = joint(&topo, part, 20.0);
        assert!(!left.is_empty() && !right.is_empty());
        assert!(
            relation(&topo, part, &right)
                .iter()
                .all(|r| *r == EdgeConcavity::Concave),
            "bar {bar}: the fused part's joint is concave"
        );

        let rounded = fillet_cascade(&mut topo, part, &left, 3.0).unwrap().solid;
        let right = joint(&topo, rounded, 20.0);
        assert!(!right.is_empty(), "bar {bar}: the untouched joint survives");
        assert_eq!(
            relation(&topo, rounded, &right),
            vec![EdgeConcavity::Concave; right.len()],
            "bar {bar}: the untouched joint stays concave"
        );
        post_walls(&topo, rounded);

        // The post above its joint is material, the air beside it is not.
        let prepared = PreparedSolid::prepare(&topo, rounded).unwrap();
        for point in [[20.0, 0.0, 40.0], [24.5, 0.0, 30.5], [24.5, 0.0, 29.5]] {
            assert_eq!(
                classify(&prepared, point),
                PointClassification::Inside,
                "bar {bar}: {point:?}"
            );
        }
        for point in [[25.5, 0.0, 30.5], [0.0, 0.0, 40.0]] {
            assert_eq!(
                classify(&prepared, point),
                PointClassification::Outside,
                "bar {bar}: {point:?}"
            );
        }

        let after = solid_volume(&topo, rounded, 0.01).unwrap();
        let ring = fillet_ring_volume(3.0);
        assert!(
            (after - before - ring).abs() < 1e-3 * ring,
            "bar {bar}: the fillet adds its ring, {} against {ring}",
            after - before
        );
        for deflection in [0.5, 0.05] {
            let (mesh, _) = tessellate_solid_grouped_with_tolerance(
                &topo,
                rounded,
                deflection,
                remus_math::chord::DEFAULT_ANGULAR_TOL,
            )
            .unwrap();
            assert_eq!(
                boundary_edge_count(&mesh),
                0,
                "bar {bar}: closed at {deflection}"
            );
            assert_eq!(
                non_manifold_edge_count(&mesh),
                0,
                "bar {bar}: manifold at {deflection}"
            );
        }
    }
}

/// The merge itself: unifying the fused part merges each post wall's pieces
/// into one face that keeps a seam.
#[test]
fn unifying_a_split_post_wall_keeps_its_seam() {
    let mut topo = Topology::new();
    let part = handle_box(&mut topo, true);
    let before = solid_volume(&topo, part, 0.01).unwrap();
    let report = unify_faces_checked(&mut topo, part).unwrap();
    assert!(report.faces_merged > 0, "the post walls merged");
    // Each post wall is one face now, a full turn round its axis with its
    // seam: the merge happened, and kept the seam.
    let walls = post_walls(&topo, part);
    for right in [false, true] {
        let post: Vec<_> = walls.iter().filter(|wall| wall.right == right).collect();
        assert_eq!(post.len(), 1, "post at right = {right} is one wall face");
        assert!(
            post[0].seamed_turn,
            "post at right = {right} keeps its seam"
        );
    }
    let prepared = PreparedSolid::prepare(&topo, part).unwrap();
    for x in [-20.0, 20.0] {
        assert_eq!(
            classify(&prepared, [x, 0.0, 40.0]),
            PointClassification::Inside
        );
    }
    let after = solid_volume(&topo, part, 0.01).unwrap();
    assert!(
        (after - before).abs() < 1e-9 * before,
        "{before} -> {after}"
    );
}
