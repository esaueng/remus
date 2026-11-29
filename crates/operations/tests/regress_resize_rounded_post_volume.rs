//! Measuring a rounded corner post after its diameter is changed with the
//! block's front face just off the post's axis.
//!
//! A 40 × 37.5 × 14.5 block shares its bottom and a corner with an r9.5 post
//! 24 tall. The post's seams with the block's front and left faces, its arc
//! seam with the block top and the two top edges running into it are rounded
//! R2 in one fillet, the post's cap rim R2.25, the far corner R1.5, and the
//! bottom outline chamfered 1. The front face is then moved 0.25 into the
//! block, off the post's axis, and the post resized through its blend group
//! (remove to sharp, resize, re-fillet).
//!
//! The re-filleted front top edge runs into the shoulder as a walked band,
//! degree one along its rail with unevenly spaced stations. Projecting the
//! band's own rail edge onto it, undamped Newton cycled and failed, so
//! `solid_volume` declined the exact face integrals and read the body off a
//! whole-solid mesh: 0.64 low at the default deflection and 0.21 low at
//! 1e-3, so the same body measured two different volumes.
//!
//! The oracle is independent of the resize: the same part built from scratch
//! at the new radius.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::vec::Point3;
use remus_operations::blend_ops::{chamfer_v2_tangent_chain, fillet_cascade};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::edge_param_span;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const WIDTH: f64 = 40.0;
const DEPTH: f64 = 37.5;
const TOP: f64 = 14.5;
const POST_TOP: f64 = 24.0;
const FRONT_MOVE: f64 = -0.25;
const TOL: f64 = 1e-6;

/// An edge's start, middle and end.
fn ends_and_middle(topo: &Topology, edge: EdgeId) -> [Point3; 3] {
    let data = topo.edge(edge).unwrap();
    let start = topo.vertex(data.start()).unwrap().point();
    let end = topo.vertex(data.end()).unwrap().point();
    let (t0, t1) = if matches!(data.curve(), EdgeCurve::Line) {
        (0.0, 1.0)
    } else {
        edge_param_span(topo, data).unwrap()
    };
    let middle = data
        .curve()
        .evaluate_with_endpoints(0.5 * (t0 + t1), start, end);
    [start, middle, end]
}

fn edges_where(topo: &Topology, solid: SolidId, keep: impl Fn([Point3; 3]) -> bool) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| keep(ends_and_middle(topo, edge)))
        .collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < TOL
}

fn on_rim(p: Point3, radius: f64, z: f64) -> bool {
    near(p.x().hypot(p.y()), radius) && near(p.z(), z)
}

fn post_wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    let walls: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if near(cylinder.radius(), radius)
                        && cylinder.origin().x().hypot(cylinder.origin().y()) < TOL)
        })
        .collect();
    assert_eq!(walls.len(), 1, "one post wall at r{radius}");
    walls[0]
}

fn fillet(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], radius: f64) -> SolidId {
    let edges = filter_filletable_edges(topo, solid, edges).unwrap();
    assert!(!edges.is_empty(), "R{radius}: no edges");
    let result = fillet_cascade(topo, solid, &edges, radius).unwrap();
    assert!(!result.is_partial, "R{radius}: {:?}", result.failed);
    result.solid
}

/// The rounded, chamfered part with an r`radius` post, its front face moved
/// off the post's axis.
fn part(topo: &mut Topology, radius: f64) -> SolidId {
    let post = make_cylinder(topo, radius, POST_TOP).unwrap();
    let block = make_box(topo, WIDTH, DEPTH, TOP).unwrap();
    let mut solid = fuse_solids(topo, &[post, block]).unwrap();
    unify_faces_checked(topo, solid).unwrap();

    // The junction: the shoulder arcs, the two seams and the two top edges
    // running into the post.
    let junction = edges_where(topo, solid, |[a, m, b]| {
        let shoulder = on_rim(a, radius, TOP) && on_rim(m, radius, TOP) && on_rim(b, radius, TOP);
        let seam =
            (near(m.x(), 0.0) && near(m.y(), radius)) || (near(m.x(), radius) && near(m.y(), 0.0));
        let on_top = [a, m, b].iter().all(|p| near(p.z(), TOP));
        let top_edge = on_top
            && ([a, m, b].iter().all(|p| near(p.y(), 0.0))
                || [a, m, b].iter().all(|p| near(p.x(), 0.0)));
        shoulder || seam || top_edge
    });
    solid = fillet(topo, solid, &junction, 2.0);

    let cap = edges_where(topo, solid, |[a, m, b]| {
        [a, m, b].iter().all(|&p| on_rim(p, radius, POST_TOP))
    });
    solid = fillet(topo, solid, &cap, 2.25);

    let far_corner = edges_where(topo, solid, |[a, m, b]| {
        let vertical = near(a.x(), b.x()) && near(a.y(), b.y());
        (vertical && near(m.x(), WIDTH) && near(m.y(), DEPTH))
            || (near(m.x(), WIDTH) && near(m.z(), TOP))
            || (near(m.y(), DEPTH) && near(m.z(), TOP))
    });
    solid = fillet(topo, solid, &far_corner, 1.5);

    let outline = edges_where(topo, solid, |[a, m, b]| {
        [a, m, b].iter().all(|p| near(p.z(), 0.0))
    });
    solid = chamfer_v2_tangent_chain(topo, solid, &outline, 1.0, 1.0)
        .unwrap()
        .solid;

    let front = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            let face = topo.face(face).unwrap();
            matches!(face.surface(), FaceSurface::Plane { .. })
                && face
                    .effective_plane_normal()
                    .is_some_and(|n| near(n.y(), -1.0))
        })
        .unwrap();
    move_faces(topo, solid, &[front], FRONT_MOVE).unwrap()
}

#[test]
fn a_resized_rounded_post_measures_the_same_at_every_deflection() {
    let mut topo = Topology::new();
    let source = part(&mut topo, 9.5);
    let faces = solid_faces(&topo, source).unwrap().len();
    for to in [8.5, 10.0] {
        let context = format!("r9.5 -> r{to}");
        let wall = post_wall(&topo, source, 9.5);
        let resized = resize_cylindrical_face(&mut topo, source, wall, to)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        let report = validate_solid(&topo, resized).unwrap();
        assert_eq!(report.error_count(), 0, "{context}: {report:?}");
        assert_eq!(
            solid_faces(&topo, resized).unwrap().len(),
            faces,
            "{context}"
        );
        post_wall(&topo, resized, to);

        let coarse = solid_volume(&topo, resized, 0.08).unwrap();
        let fine = solid_volume(&topo, resized, 1e-3).unwrap();
        assert!(
            (coarse - fine).abs() <= 1e-9 * fine,
            "{context}: volume {coarse} at 0.08, {fine} at 1e-3"
        );

        let mut fresh_topo = Topology::new();
        let fresh = part(&mut fresh_topo, to);
        let expected = solid_volume(&fresh_topo, fresh, 0.08).unwrap();
        // The re-filleted bands are walked again, so the two bodies agree to
        // the walk's tolerance, not bit for bit.
        assert!(
            (coarse - expected).abs() <= 1e-7 * expected,
            "{context}: volume {coarse}, built at r{to} {expected}"
        );
    }
}
