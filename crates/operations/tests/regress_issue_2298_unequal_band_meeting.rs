//! Issue #2298: a larger round meeting an R2 band on a filleted boss corner.
//!
//! The authored part: a 30 × 18 × 18 block with an R6 boss 28 tall standing
//! on its `x = 0, y = 0` corner edge, filleted at R2 along the boss seam
//! (both vertical junction lines and the shoulder arc on the block's top)
//! and along the block's two top edges beside the boss: the five-edge
//! fillet of the report. A later round on the block's far top edge
//! (`x = 30`) ends against the front top edge's R2 band.
//!
//! Only the larger round's order differs from the R2 bands': the blend-group
//! route that takes it (`fillet_through_blend_group`) removes the group to
//! sharp and fillets again in the planner's order (concave first, then
//! larger radii first), so the front top edge's band is rebuilt after the
//! larger round and wraps its end: down the block's vertical corner, round
//! the larger round's end as a torus, along the top edge as a cylinder, and
//! up onto the seam band. `planner_order` builds that order directly. The
//! late order itself is refused on this authored part before it gets there:
//! the group removal cannot restore the seam band's foot on the merged
//! bottom face ("the sharp parent is ambiguous"), a separate limit.
//!
//! The ridge-chain builder walked that whole band as one NURBS surface
//! except its first straight run (the vertical corner): the exact R2
//! cylinder along the top edge was gone, a bspline face grown in its place.
//! Both direct edits of the report were then refused, as reported:
//!
//! * `move_faces` on the `x = 30` side face: "blend end face … is a nurbs
//!   surface; exact removal of a band ending on curved geometry needs a
//!   curved-carrier sharp termination", the larger round ending on the
//!   walked band;
//! * `resize_cylindrical_face` on the boss wall: "move-face does not
//!   support face … (torus): face is adjacent to selected move boundary
//!   edge …", the shoulder torus at the boss's foot.
//!
//! The band now keeps every run with a closed form exact, wherever it falls
//! along the march (`remus_blend::ridge_chain`): only the climb onto the
//! seam band is walked, and it leaves the exact run it meets along that
//! run's tangent, so the public smooth-edge query takes the join for G1
//! rather than a sharp edge. Both edits then take today's exact routes. With R2
//! made later in place of the larger round (equal radii, the report's
//! control) both edits build, as they did.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::{blend_failure_code, fillet_cascade};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::query::{edge_is_g1, edge_normal_angle, filter_filletable_edges};
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const BOSS: f64 = 6.0;
const BOSS_HEIGHT: f64 = 28.0;
const BLOCK: (f64, f64, f64) = (30.0, 18.0, 18.0);
/// The five-edge fillet's radius.
const SMALL: f64 = 2.0;

fn edge_ends(topo: &Topology, edge: EdgeId) -> (Point3, Point3) {
    let data = topo.edge(edge).unwrap();
    (
        topo.vertex(data.start()).unwrap().point(),
        topo.vertex(data.end()).unwrap().point(),
    )
}

fn find_edge(topo: &Topology, solid: SolidId, a: Point3, b: Point3) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let (start, end) = edge_ends(topo, edge);
            ((start - a).length() < 1e-6 && (end - b).length() < 1e-6)
                || ((start - b).length() < 1e-6 && (end - a).length() < 1e-6)
        })
        .unwrap_or_else(|| panic!("edge {a:?} -- {b:?}"))
}

/// The boss on the block's corner edge.
fn sharp_body(topo: &mut Topology) -> SolidId {
    let boss = make_cylinder(topo, BOSS, BOSS_HEIGHT).unwrap();
    let block = make_box(topo, BLOCK.0, BLOCK.1, BLOCK.2).unwrap();
    boolean(topo, BooleanOp::Fuse, boss, block).unwrap()
}

/// The boss seam: both vertical junction lines and the shoulder arc.
fn seam(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let p = Point3::new;
    vec![
        find_edge(topo, solid, p(BOSS, 0.0, 0.0), p(BOSS, 0.0, BLOCK.2)),
        find_edge(topo, solid, p(BOSS, 0.0, BLOCK.2), p(0.0, BOSS, BLOCK.2)),
        find_edge(topo, solid, p(0.0, BOSS, BLOCK.2), p(0.0, BOSS, 0.0)),
    ]
}

/// The block's top edge at `x = BLOCK.0`, from wherever it now starts.
fn far_top_edge(topo: &Topology, solid: SolidId) -> EdgeId {
    let found: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = edge_ends(topo, edge);
            [a, b]
                .iter()
                .all(|q| (q.x() - BLOCK.0).abs() < 1e-9 && (q.z() - BLOCK.2).abs() < 1e-9)
        })
        .collect();
    assert_eq!(found.len(), 1, "one far top edge");
    found[0]
}

fn fillet(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    label: &str,
) -> SolidId {
    let result = fillet_cascade(topo, solid, edges, radius)
        .unwrap_or_else(|e| panic!("{label}: {}: {e}", blend_failure_code(&e)));
    assert!(result.failed.is_empty(), "{label}: partial fillet");
    result.solid
}

/// The report's five-edge R2 fillet round the junction, then `later` on the
/// far top edge.
fn late_order(later: f64) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let body = sharp_body(&mut topo);
    let p = Point3::new;
    let mut five = seam(&topo, body);
    five.push(find_edge(
        &topo,
        body,
        p(BOSS, 0.0, BLOCK.2),
        p(BLOCK.0, 0.0, BLOCK.2),
    ));
    five.push(find_edge(
        &topo,
        body,
        p(0.0, BOSS, BLOCK.2),
        p(0.0, BLOCK.1, BLOCK.2),
    ));
    let rounded = fillet(&mut topo, body, &five, SMALL, "five-edge R2");
    let far = far_top_edge(&topo, rounded);
    let solid = fillet(&mut topo, rounded, &[far], later, "later round");
    (topo, solid)
}

/// The same fillets in the blend group's planner order: the seam, the far
/// top edge at `later`, then the two top edges beside the boss.
fn planner_order(later: f64) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let body = sharp_body(&mut topo);
    let seam = seam(&topo, body);
    let seamed = fillet(&mut topo, body, &seam, SMALL, "seam");
    let far = far_top_edge(&topo, seamed);
    let rounded = fillet(&mut topo, seamed, &[far], later, "far round");
    let p = Point3::new;
    let front = find_edge(
        &topo,
        rounded,
        p(BOSS + SMALL, 0.0, BLOCK.2),
        p(BLOCK.0 - later, 0.0, BLOCK.2),
    );
    let side = find_edge(
        &topo,
        rounded,
        p(0.0, BOSS + SMALL, BLOCK.2),
        p(0.0, BLOCK.1, BLOCK.2),
    );
    let solid = fillet(&mut topo, rounded, &[front, side], SMALL, "top edges");
    (topo, solid)
}

fn mesh_volume(mesh: &TriangleMesh) -> f64 {
    let origin = mesh.positions[0];
    mesh.indices
        .chunks(3)
        .map(|tri| {
            let a = mesh.positions[tri[0] as usize] - origin;
            let b = mesh.positions[tri[1] as usize] - origin;
            let c = mesh.positions[tri[2] as usize] - origin;
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// Both validators clean, a watertight manifold mesh, and the API volume
/// within 1e-4 of the mesh's.
fn verify(topo: &Topology, solid: SolidId, label: &str) {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);
    let volume = solid_volume(topo, solid, 5e-4).unwrap();
    let mesh = tessellate_solid(topo, solid, 2e-3).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh"
    );
    let independent = mesh_volume(&mesh);
    assert!(
        (independent - volume).abs() <= 1e-4 * volume,
        "{label}: mesh volume {independent} vs {volume}"
    );
}

fn parallel(a: Vec3, b: Vec3) -> bool {
    1.0 - a.normalize().unwrap().dot(b.normalize().unwrap()).abs() < 1e-12
}

/// How many cylinder faces of `radius` have their axis along `axis` through
/// `through`.
fn cylinders(topo: &Topology, solid: SolidId, radius: f64, axis: Vec3, through: Point3) -> usize {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(c) => {
                let off = through - c.origin();
                let off = off - c.axis() * off.dot(c.axis());
                (c.radius() - radius).abs() < 1e-9
                    && parallel(c.axis(), axis)
                    && off.length() < 1e-9
            }
            _ => false,
        })
        .count()
}

fn nurbs_faces(topo: &Topology, solid: SolidId) -> usize {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_)))
        .count()
}

/// The block's planar `x = BLOCK.0` side face.
fn side_face(topo: &Topology, solid: SolidId) -> FaceId {
    let found: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { normal, d } => {
                normal.x().abs() > 1.0 - 1e-12 && (d.abs() - BLOCK.0).abs() < 1e-9
            }
            _ => false,
        })
        .collect();
    assert_eq!(found.len(), 1, "one far side face");
    found[0]
}

/// The boss's cylindrical wall.
fn boss_wall(topo: &Topology, solid: SolidId) -> FaceId {
    let found: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - BOSS).abs() < 1e-9)
        })
        .collect();
    assert_eq!(found.len(), 1, "one boss wall");
    found[0]
}

/// The angle in degrees between two unit-able normals.
fn degrees(a: Vec3, b: Vec3) -> f64 {
    let (a, b) = (a.normalize().unwrap(), b.normalize().unwrap());
    a.cross(b).length().atan2(a.dot(b)).to_degrees()
}

/// `face`'s outward unit normal at the point of it nearest `point`.
fn outward(topo: &Topology, face: FaceId, point: Point3) -> Vec3 {
    let data = topo.face(face).unwrap();
    let (u, v) = data.surface().project_point(point).unwrap();
    let normal = data.surface().normal(u, v);
    if data.is_reversed() { -normal } else { normal }
}

/// The largest angle (degrees) a walked face's normal turns by across one
/// of its interior stations: it is linear between them, so each is a
/// crease of the approximation.
fn station_crease(topo: &Topology, face: FaceId) -> f64 {
    let FaceSurface::Nurbs(surface) = topo.face(face).unwrap().surface() else {
        unreachable!()
    };
    let (v0, v1) = surface.domain_v();
    let mut knots: Vec<f64> = surface
        .knots_v()
        .iter()
        .copied()
        .filter(|&v| v0 < v && v < v1)
        .collect();
    knots.dedup();
    let mut worst = 0.0f64;
    for v in knots {
        for u in [0.05, 0.25, 0.5, 0.75, 0.95] {
            let before = surface.normal(u, v - 1e-9).unwrap();
            let after = surface.normal(u, v + 1e-9).unwrap();
            worst = worst.max(degrees(before, after));
        }
    }
    worst
}

/// One circle where a walked piece of an R2 band meets an exact one.
struct Join {
    edge: EdgeId,
    walked: FaceId,
    exact: FaceId,
    /// The largest angle (degrees) between the two faces' normals over 63
    /// interior stations of the circle.
    angle: f64,
    /// The walked face's own largest crease (degrees) across a station.
    crease: f64,
    /// Whether the sampled face is a smooth carrier (cubic across its
    /// stations, the equal-radius boss corner) rather than a ruled walk.
    smooth: bool,
}

/// Every circle where a walked piece of an R2 band meets an exact one (a
/// cylinder or torus of tube radius R2).
fn exact_walked_joins(topo: &Topology, solid: SolidId) -> Vec<Join> {
    let adjacency = topo.build_adjacency(solid).unwrap();
    let mut joins = Vec::new();
    for edge_id in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(edge_id).unwrap();
        if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_)) {
            continue;
        }
        let &[a, b] = adjacency.faces_for_edge(edge_id) else {
            continue;
        };
        let exact_band = |face: FaceId| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(c) => (c.radius() - SMALL).abs() < 1e-9,
            FaceSurface::Torus(t) => (t.minor_radius() - SMALL).abs() < 1e-9,
            _ => false,
        };
        let walked =
            |face: FaceId| matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_));
        let (walked_face, exact_face) = if walked(a) && exact_band(b) {
            (a, b)
        } else if walked(b) && exact_band(a) {
            (b, a)
        } else {
            continue;
        };
        let (start, end) = edge_ends(topo, edge_id);
        let (t0, t1) = edge.strict_domain().unwrap();
        let mut angle = 0.0f64;
        for i in 1..64 {
            let t = (t1 - t0).mul_add(f64::from(i) / 64.0, t0);
            let q = edge.curve().evaluate_with_endpoints(t, start, end);
            angle = angle.max(degrees(
                outward(topo, walked_face, q),
                outward(topo, exact_face, q),
            ));
        }
        joins.push(Join {
            edge: edge_id,
            walked: walked_face,
            exact: exact_face,
            angle,
            crease: station_crease(topo, walked_face),
            smooth: matches!(topo.face(walked_face).unwrap().surface(),
                FaceSurface::Nurbs(n) if n.degree_v() == 3),
        });
    }
    joins
}

/// Each walked piece meets the exact runs beside it on their shared circle
/// no more creased than it is itself across any of its stations; a smooth
/// boss-corner carrier meets them within 1e-3 degrees.
fn assert_joins_no_worse_than_the_walk(topo: &Topology, solid: SolidId, label: &str) -> f64 {
    let joins = exact_walked_joins(topo, solid);
    assert!(!joins.is_empty(), "{label}: no exact-walked join");
    let mut worst = 0.0f64;
    for join in &joins {
        if join.smooth {
            // A smooth carrier has no station creases to compare with: it
            // meets the exact runs G1 to its deviation's order.
            assert!(
                join.angle < 1e-3,
                "{label}: smooth corner join creased {} degrees",
                join.angle
            );
            worst = worst.max(join.angle);
            continue;
        }
        assert!(
            join.angle <= join.crease,
            "{label}: join creased {} degrees, more than the walked face's own {}",
            join.angle,
            join.crease
        );
        worst = worst.max(join.angle);
    }
    worst
}

/// The public smooth-edge query takes every join of the front top edge's
/// band for G1: each walked piece leaves the circle it shares with an exact
/// run along the run's own tangent, so the join is not offered as a sharp
/// edge to fillet or chamfer. That band lies within `SMALL` of the front
/// face `y = 0`. The boss-corner patches beside the seam band
/// (`equal_radius_boss_corner`, a separate builder) are smooth carriers and
/// meet their exact neighbours within 1e-3 degrees.
fn assert_band_joins_smooth(topo: &Topology, solid: SolidId, label: &str) {
    let joins: Vec<Join> = exact_walked_joins(topo, solid)
        .into_iter()
        .filter(|join| {
            let (a, b) = edge_ends(topo, join.edge);
            a.y().max(b.y()) <= SMALL + 1e-9
        })
        .collect();
    assert!(
        !joins.is_empty(),
        "{label}: no exact-walked join on the band"
    );
    for join in &joins {
        let mean = edge_normal_angle(topo, join.edge, join.walked, join.exact)
            .unwrap()
            .map(f64::to_degrees);
        assert!(
            edge_is_g1(topo, join.edge, join.walked, join.exact).unwrap(),
            "{label}: the query takes the join on edge {:?} for a crease (mean {mean:?} degrees, worst {} degrees)",
            join.edge,
            join.angle
        );
    }
    let filletable = filter_filletable_edges(
        topo,
        solid,
        &joins.iter().map(|join| join.edge).collect::<Vec<_>>(),
    )
    .unwrap();
    assert!(
        filletable.is_empty(),
        "{label}: joins offered to fillet: {filletable:?}"
    );
}

/// Offset the far side face by +1 and resize the boss from Ø12 to Ø13:
/// both must build valid solids.
fn assert_edits_build(topo: &Topology, solid: SolidId, label: &str) {
    let mut moved = topo.clone();
    let side = side_face(&moved, solid);
    let result = move_faces(&mut moved, solid, &[side], 1.0)
        .unwrap_or_else(|e| panic!("{label}: side face offset refused: {e}"));
    verify(&moved, result, &format!("{label}: side face offset"));
    let mut resized = topo.clone();
    let wall = boss_wall(&resized, solid);
    let result = resize_cylindrical_face(&mut resized, solid, wall, BOSS + 0.5)
        .unwrap_or_else(|e| panic!("{label}: boss resize refused: {e}"));
    verify(&resized, result, &format!("{label}: boss resize"));
}

/// The front top edge's band keeps its exact R2 run along the edge, wraps
/// the larger round's end as an exact torus and runs down the block's corner
/// as an exact cylinder: only the two climbs onto the seam band are walked.
#[test]
fn a_larger_round_leaves_the_band_it_meets_exact() {
    for later in [4.0, 3.0] {
        let label = format!("R{later} after the R2 band");
        let (topo, solid) = planner_order(later);
        verify(&topo, solid, &label);
        let p = Point3::new;
        // The straight run along the front top edge: the cylinder the
        // five-edge fillet made there.
        assert_eq!(
            cylinders(
                &topo,
                solid,
                SMALL,
                Vec3::new(1.0, 0.0, 0.0),
                p(0.0, SMALL, BLOCK.2 - SMALL)
            ),
            1,
            "{label}: the R2 cylinder along the front top edge"
        );
        // Down the block's vertical corner.
        assert_eq!(
            cylinders(
                &topo,
                solid,
                SMALL,
                Vec3::new(0.0, 0.0, 1.0),
                p(BLOCK.0 - SMALL, SMALL, 0.0)
            ),
            1,
            "{label}: the R2 cylinder down the corner"
        );
        // Round the larger round's end, about its axis.
        let tori: Vec<_> = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .filter_map(|face| match topo.face(face).unwrap().surface() {
                FaceSurface::Torus(t) if parallel(t.z_axis(), Vec3::new(0.0, 1.0, 0.0)) => {
                    Some(t.clone())
                }
                _ => None,
            })
            .collect();
        assert_eq!(tori.len(), 1, "{label}: one torus round the larger round");
        let torus = &tori[0];
        assert!(
            (torus.minor_radius() - SMALL).abs() < 1e-12,
            "{label}: tube radius"
        );
        assert!(
            (torus.major_radius() - (later - SMALL)).abs() < 1e-9,
            "{label}: major radius"
        );
        let center = torus.center();
        assert!(
            (center - p(BLOCK.0 - later, SMALL, BLOCK.2 - later)).length() < 1e-9,
            "{label}: torus centre {center:?}"
        );
        // One walked climb per top edge, nothing else approximate.
        assert_eq!(nurbs_faces(&topo, solid), 2, "{label}: walked faces");
        // Every walked piece meets its exact neighbours G1 within the
        // 0.15 degrees the kernel holds a walked patch to against exact
        // faces (`fillet_unequal_boss_corner`), and the band's own joins
        // pass the public smooth-edge query.
        let worst = assert_joins_no_worse_than_the_walk(&topo, solid, &label);
        assert!(
            worst < 0.15,
            "{label}: exact-walked join creased {worst} degrees"
        );
        assert_band_joins_smooth(&topo, solid, &label);
    }
}

/// The report's two direct edits build on the part with the larger round.
#[test]
fn direct_edits_build_after_a_larger_round_meets_the_band() {
    for later in [4.0, 3.0] {
        let (topo, solid) = planner_order(later);
        assert_edits_build(&topo, solid, &format!("R{later}"));
    }
}

/// The report's control: R2 made later in place of the larger round. The
/// rolling-ball engine rounds it in the order it was made (no rebuild of the
/// band it meets), and both edits build.
#[test]
fn equal_radius_control_still_builds() {
    let (topo, solid) = late_order(SMALL);
    verify(&topo, solid, "late R2");
    assert_edits_build(&topo, solid, "late R2");
}

/// The larger round from barely larger than the band to twice it. Close to
/// R2 the band wraps a round whose end barely turns: the exact runs either
/// side of it would leave contact edges and section arcs far shorter than
/// the band is wide, so the band is built as before, a run that starts it
/// and one walked surface on. Every size gives a valid, watertight,
/// manifold solid whose walked pieces meet their exact neighbours no more
/// creased than they are themselves, and from R2.01 up the band's own
/// joins smoothly.
#[test]
fn a_larger_round_of_any_size_leaves_a_closed_band() {
    for later in [2.0001, 2.001, 2.01, 2.1, 3.0, 4.0] {
        let label = format!("R{later} after the R2 band");
        let (topo, solid) = planner_order(later);
        verify(&topo, solid, &label);
        assert_joins_no_worse_than_the_walk(&topo, solid, &label);
        // Below R2.01 the walk's next station after the corner cylinder is
        // within ten times the linear tolerance of it (1.7e-6 at R2.0001):
        // a column carried along the cylinder there is too short to mesh
        // (it opens the mesh), so that join keeps its chord.
        if later >= 2.01 {
            assert_band_joins_smooth(&topo, solid, &label);
        }
    }
}
