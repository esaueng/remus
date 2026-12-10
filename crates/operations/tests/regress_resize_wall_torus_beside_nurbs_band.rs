//! Resizing a boss wall whose blend group holds a band refit as NURBS
//! (esaueng/remus#2298, ask 2: the torus at the boss's foot carried through
//! the blend-group route).
//!
//! A 60 × 47 × 15 block is fused with an r22.5 boss 30 tall standing on one
//! of its corners. The boss's two seams with the block sides, its arc seam
//! with the block top and the two block-top edges running into it are
//! rounded R2 in one fillet. An R4 fillet on the block's far top edge
//! (`x = 60`) then ends against the R2 band along the front top edge
//! (`y = 0`). The fillet engine of 8edc9cd5 refit that whole R2 band, with
//! the corners at both its ends, as one NURBS face that runs from the boss
//! to the R4 band; the exact R2 cylinder there was gone.
//!
//! That body is stored as `data/foot_torus_beside_refit_band.arena.json`
//! (geometry only, built by [`part`] on that engine), so the recognition it
//! exercises keeps its trigger whatever later fillet engines build there:
//! keeping the band's straight run exact (esaueng/remus#2301) leaves the
//! NURBS face local to the boss, and the group reads as before without the
//! retry below.
//!
//! Resizing the boss (Ø45 → Ø46) used to refuse with the plain partial
//! wall's `move-face does not support face … (torus): face is adjacent to
//! selected move boundary edge …`, the torus being the R2 round at the
//! boss's foot. The blend-group route, which rebuilds that torus, declined:
//! recognition refused the group with `blend member face … has no
//! closed-form sharp feature: the meeting of the sharp edge with a plane
//! has no line or circle form to rounding here`. Reading where the torus's
//! sharp circle ends, it took the third faces from every member the NURBS
//! face rolls on, including the R4 band and the vertical round at the far
//! corner, and asked where the circle meets the block's far side, `x = 60`,
//! which it never reaches.
//!
//! With the same edit, an R2 later fillet (equal to the band it meets) and
//! no later fillet at all both built before; they still do (built by the
//! engine as it stands).
//!
//! Every resize is checked against the part built from scratch at the new
//! radius by the engine as it stands: strict validation, a closed manifold
//! mesh, the same face census, the volume to 1e-9, and every vertex, the
//! foot torus's trim, its restored sharp arc and the R4 band's side in world
//! space.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_cluster::{
    BlendMemberForm, BlendMemberKind, SharpCarrier, recognize_blend_cluster,
};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::journal_ops::resize_cylindrical_face_journaled;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::{
    boundary_edge_count, edge_param_span, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_vertices, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const WIDTH: f64 = 60.0;
const DEPTH: f64 = 47.0;
const TOP: f64 = 15.0;
const BOSS_TOP: f64 = 30.0;
const RADIUS: f64 = 22.5;
/// The junction round's radius.
const JUNCTION: f64 = 2.0;
/// The later round on the far top edge, larger than the band it meets.
const LATER: f64 = 4.0;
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

fn fillet(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], radius: f64) -> SolidId {
    let edges = filter_filletable_edges(topo, solid, edges).unwrap();
    assert!(!edges.is_empty(), "R{radius}: no edges");
    let result = fillet_cascade(topo, solid, &edges, radius).unwrap();
    assert!(!result.is_partial, "R{radius}: {:?}", result.failed);
    result.solid
}

/// The block with an r`radius` boss on its corner, the junction rounded
/// R2, then the far top edge rounded R`later` when given.
fn part(topo: &mut Topology, radius: f64, later: Option<f64>) -> SolidId {
    let boss = make_cylinder(topo, radius, BOSS_TOP).unwrap();
    let block = make_box(topo, WIDTH, DEPTH, TOP).unwrap();
    let mut solid = fuse_solids(topo, &[boss, block]).unwrap();
    unify_faces_checked(topo, solid).unwrap();

    // The junction: the foot arc on the block top, the two seams and the
    // two top edges running into the boss.
    let junction = edges_where(topo, solid, |[a, m, b]| {
        let foot = on_rim(a, radius, TOP) && on_rim(m, radius, TOP) && on_rim(b, radius, TOP);
        let seam =
            (near(m.x(), 0.0) && near(m.y(), radius)) || (near(m.x(), radius) && near(m.y(), 0.0));
        let top_edge = [a, m, b].iter().all(|p| near(p.z(), TOP))
            && ([a, m, b].iter().all(|p| near(p.y(), 0.0))
                || [a, m, b].iter().all(|p| near(p.x(), 0.0)));
        foot || seam || top_edge
    });
    solid = fillet(topo, solid, &junction, JUNCTION);

    if let Some(later) = later {
        let far_top = edges_where(topo, solid, |[a, m, b]| {
            [a, m, b]
                .iter()
                .all(|p| near(p.z(), TOP) && near(p.x(), WIDTH))
        });
        solid = fillet(topo, solid, &far_top, later);
    }
    solid
}

/// The R4 part as the engine of 8edc9cd5 built it with [`part`]: the
/// front band refit whole as one NURBS face from the boss to the R4 band.
fn stored_part(topo: &mut Topology) -> SolidId {
    remus_io::arena_io::deserialize_solids(
        include_bytes!("data/foot_torus_beside_refit_band.arena.json"),
        topo,
    )
    .unwrap()[0]
}

/// The boss wall at `radius`.
fn boss_wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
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
    assert_eq!(walls.len(), 1, "one boss wall at r{radius}");
    walls[0]
}

/// The R2 torus at the foot of an r`radius` boss.
fn foot_torus(topo: &Topology, solid: SolidId, radius: f64) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Torus(torus)
                    if near(torus.major_radius(), radius + JUNCTION)
                        && near(torus.minor_radius(), JUNCTION)
                        && near(torus.center().z(), TOP + JUNCTION)
                        && torus.center().x().hypot(torus.center().y()) < TOL)
        })
        .collect()
}

/// The faces' carrier kinds, sorted.
fn census(topo: &Topology, solid: SolidId) -> Vec<&'static str> {
    let mut kinds: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| topo.face(face).unwrap().surface().type_tag())
        .collect();
    kinds.compact_sort_unstable();
    kinds
}

/// Strictly valid, and its mesh closed and manifold.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh"
    );
}

/// The points of `vertices`, each matched to one of `others` within
/// `TOL`, one to one.
fn assert_same_points(points: &[Point3], others: &[Point3], what: &str) {
    assert_eq!(points.len(), others.len(), "{what}: vertex count");
    let mut unused: Vec<Point3> = others.to_vec();
    for point in points {
        let at = unused
            .iter()
            .position(|other| (*other - *point).length() < TOL)
            .unwrap_or_else(|| panic!("{what}: vertex {point:?} has no match in {unused:?}"));
        unused.swap_remove(at);
    }
}

fn vertex_points(topo: &Topology, solid: SolidId) -> Vec<Point3> {
    solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .map(|vertex| topo.vertex(vertex).unwrap().point())
        .collect()
}

fn face_points(topo: &Topology, face: FaceId) -> Vec<Point3> {
    face_vertices(topo, face)
        .unwrap()
        .into_iter()
        .map(|vertex| topo.vertex(vertex).unwrap().point())
        .collect()
}

/// The foot torus's restored sharp arc: the r`radius` circle round the
/// boss axis at the block top, ending on the block's left (`x = 0`) and
/// front (`y = 0`) sides.
fn assert_torus_sharp_ends(topo: &Topology, solid: SolidId, radius: f64, label: &str) {
    let wall = boss_wall(topo, solid, radius);
    let cluster = recognize_blend_cluster(topo, solid, wall)
        .unwrap_or_else(|error| panic!("{label}: the boss's group is recognized: {error}"));
    let [torus] = foot_torus(topo, solid, radius)[..] else {
        panic!("{label}: one foot torus");
    };
    let member = cluster
        .member_of(torus)
        .unwrap_or_else(|| panic!("{label}: the foot torus is a member"));
    assert_eq!(
        cluster.members[member].form,
        BlendMemberForm::Torus,
        "{label}"
    );
    let sharp = cluster
        .sharp_edges
        .iter()
        .find(|sharp| sharp.member == member)
        .unwrap_or_else(|| panic!("{label}: the torus restores a sharp edge"));
    let SharpCarrier::Circle {
        center,
        axis,
        radius: sharp_radius,
    } = sharp.carrier
    else {
        panic!("{label}: the torus restores a circle: {sharp:?}");
    };
    assert!(near(sharp_radius, radius), "{label}: {sharp:?}");
    assert!(
        (center - Point3::new(0.0, 0.0, TOP)).length() < TOL,
        "{label}: {sharp:?}"
    );
    assert!(
        axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() < TOL,
        "{label}: {sharp:?}"
    );
    let ends = sharp
        .ends
        .unwrap_or_else(|| panic!("{label}: an arc, not a closed circle"));
    let mut points: Vec<Point3> = ends
        .iter()
        .map(|&end| cluster.sharp_vertices[end].point)
        .collect();
    points.compact_sort_by(|a, b| a.x().total_cmp(&b.x()));
    assert!(
        (points[0] - Point3::new(0.0, radius, TOP)).length() < TOL
            && (points[1] - Point3::new(radius, 0.0, TOP)).length() < TOL,
        "{label}: the sharp arc ends on the block's left and front sides: {points:?}"
    );
    // The quarter between those ends, not the three-quarter arc round the
    // other side of the boss.
    let middle = sharp.midpoint;
    let half = std::f64::consts::FRAC_1_SQRT_2 * radius;
    assert!(
        (middle - Point3::new(half, half, TOP)).length() < 1e-3 * radius,
        "{label}: the sharp arc is the quarter inside the block: midpoint {middle:?}"
    );
}

/// The later round lies along the block's far top edge `x = WIDTH`: one
/// cylinder of its radius centred `later` in from the far side and the top,
/// its axis along `y`, every vertex on that corner's quarter; and none
/// centred `later` in from `y = WIDTH`, where a part mirrored across
/// `x = y` would put it.
fn assert_later_band_on_far_side(topo: &Topology, solid: SolidId, later: f64, label: &str) {
    let rounds: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if near(cylinder.radius(), later)
                        && near(cylinder.origin().z(), TOP - later)
                        && cylinder.axis().z().abs() < TOL)
        })
        .collect();
    let at = |face: FaceId, coordinate: fn(Point3) -> f64| {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface() else {
            unreachable!();
        };
        near(coordinate(cylinder.origin()), WIDTH - later)
    };
    assert!(
        !rounds.iter().any(|&face| at(face, Point3::y)),
        "{label}: an R{later} top round centred at y = {}",
        WIDTH - later
    );
    let bands: Vec<FaceId> = rounds
        .into_iter()
        .filter(|&face| at(face, Point3::x))
        .collect();
    let [band] = bands[..] else {
        panic!(
            "{label}: one R{later} band on the far top edge, found {}",
            bands.len()
        );
    };
    let FaceSurface::Cylinder(cylinder) = topo.face(band).unwrap().surface() else {
        unreachable!();
    };
    assert!(
        cylinder.axis().cross(Vec3::new(0.0, 1.0, 0.0)).length() < TOL,
        "{label}: the R{later} band runs along y: {cylinder:?}"
    );
    assert!(
        near(cylinder.origin().x(), WIDTH - later) && near(cylinder.origin().z(), TOP - later),
        "{label}: the R{later} band rounds the edge x = {WIDTH}, z = {TOP}: {cylinder:?}"
    );
    for point in face_points(topo, band) {
        assert!(
            point.x() > WIDTH - later - TOL
                && point.x() < WIDTH + TOL
                && point.z() > TOP - later - TOL
                && point.z() < TOP + TOL,
            "{label}: R{later} band vertex {point:?} off the far top edge"
        );
    }
}

/// `resized` (in `topo`) against the part built from scratch at `to`: the
/// same face kinds, volume and vertices in world space, the foot torus
/// trimmed where the fresh part's is, its restored sharp arc ending on the
/// block's sides, and the later round on the far top edge.
fn assert_matches_fresh(topo: &Topology, resized: SolidId, to: f64, later: Option<f64>) {
    let label = format!("later {later:?}, r{RADIUS} -> r{to}");
    assert_sound(topo, resized, &label);
    boss_wall(topo, resized, to);
    let [torus] = foot_torus(topo, resized, to)[..] else {
        panic!("{label}: the foot torus is carried to the new radius");
    };

    let mut fresh_topo = Topology::new();
    let fresh = part(&mut fresh_topo, to, later);
    assert_eq!(
        census(topo, resized),
        census(&fresh_topo, fresh),
        "{label}: face census"
    );
    let volume = solid_volume(topo, resized, 0.01).unwrap();
    let expected = solid_volume(&fresh_topo, fresh, 0.01).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{label}: volume {volume}, built at r{to} {expected}"
    );

    // Placement, which the census and the volume cannot see (a part
    // mirrored across x = y has both).
    assert_same_points(
        &vertex_points(topo, resized),
        &vertex_points(&fresh_topo, fresh),
        &format!("{label}: body"),
    );
    let [fresh_torus] = foot_torus(&fresh_topo, fresh, to)[..] else {
        panic!("{label}: one foot torus on the fresh part");
    };
    assert_same_points(
        &face_points(topo, torus),
        &face_points(&fresh_topo, fresh_torus),
        &format!("{label}: foot torus trim"),
    );
    assert_torus_sharp_ends(topo, resized, to, &label);
    if let Some(later) = later {
        assert_later_band_on_far_side(topo, resized, later, &label);
    }
}

/// The configuration this file is about: in the stored part, a NURBS face
/// of the boss's blend group borders both the foot torus and the R4 band.
#[test]
fn the_stored_part_holds_the_band_refit_whole_as_nurbs() {
    let mut topo = Topology::new();
    let source = stored_part(&mut topo);
    assert_sound(&topo, source, "source");
    assert_later_band_on_far_side(&topo, source, LATER, "source");
    let [torus] = foot_torus(&topo, source, RADIUS)[..] else {
        panic!("one foot torus");
    };
    let later_band = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder) if near(cylinder.radius(), LATER))
        })
        .expect("the R4 band is an exact cylinder");
    let adjacency = topo.build_adjacency(source).unwrap();
    let refit = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_)) && {
                let neighbours = adjacency.neighbors_of_face(face);
                neighbours.contains(&torus) && neighbours.contains(&later_band)
            }
        });
    assert!(
        refit.is_some(),
        "the stored part has no NURBS face reaching from the boss to the R4 band"
    );
}

/// Recognition reads the group with the NURBS face as a member, and the
/// foot torus's sharp circle ends on the block's front and left sides,
/// where the boss wall meets the block top.
#[test]
fn the_foot_torus_ends_where_the_wall_meets_the_block_sides() {
    let mut topo = Topology::new();
    let source = stored_part(&mut topo);
    let wall = boss_wall(&topo, source, RADIUS);
    let cluster = recognize_blend_cluster(&topo, source, wall)
        .unwrap_or_else(|error| panic!("the boss's group is recognized: {error}"));
    assert!(
        cluster.members.iter().any(|member| {
            member.kind == BlendMemberKind::Band
                && matches!(member.form, BlendMemberForm::SampledSections { .. })
                && member.faces.iter().any(|&face| {
                    matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_))
                })
        }),
        "the refit band is a member: {cluster:?}"
    );
    assert_torus_sharp_ends(&topo, source, RADIUS, "source");
}

/// The wall grown (Ø45 → Ø46) and shrunk (Ø45 → Ø44) with the R4 fillet in
/// place: the foot torus is carried through the blend group.
#[test]
fn a_wall_resize_carries_its_foot_torus_beside_the_refit_band() {
    for to in [23.0, 22.0] {
        let mut topo = Topology::new();
        let source = stored_part(&mut topo);
        let wall = boss_wall(&topo, source, RADIUS);
        let resized = resize_cylindrical_face(&mut topo, source, wall, to)
            .unwrap_or_else(|error| panic!("r{RADIUS} -> r{to} refused: {error}"));
        assert_matches_fresh(&topo, resized, to, Some(LATER));
    }
}

/// The journaled resize takes the same route and builds the same body.
#[test]
fn the_journaled_resize_carries_the_foot_torus_too() {
    let to = 23.0;
    let mut topo = Topology::new();
    let source = stored_part(&mut topo);
    let wall = boss_wall(&topo, source, RADIUS);
    let resized = resize_cylindrical_face_journaled(&mut topo, source, wall, to)
        .unwrap_or_else(|error| panic!("journaled r{RADIUS} -> r{to} refused: {error}"));
    assert_matches_fresh(&topo, resized.solid, to, Some(LATER));
}

/// The issue's controls: the later fillet equal to the band it meets, and
/// no later fillet at all, both still build.
#[test]
fn the_equal_radius_and_unfilleted_controls_still_build() {
    for later in [Some(JUNCTION), None] {
        let to = 23.0;
        let mut topo = Topology::new();
        let source = part(&mut topo, RADIUS, later);
        let wall = boss_wall(&topo, source, RADIUS);
        let resized = resize_cylindrical_face(&mut topo, source, wall, to)
            .unwrap_or_else(|error| panic!("later {later:?}: r{RADIUS} -> r{to} refused: {error}"));
        assert_matches_fresh(&topo, resized, to, later);
    }
}
