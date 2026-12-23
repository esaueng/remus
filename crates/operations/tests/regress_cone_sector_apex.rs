//! Pointed cones of less than a turn: a triangle with one corner on the axis,
//! revolved about it. Its outer and its inner conical wall each come to the
//! apex along two rulings.
//!
//! The apex has no longitude, and a boundary read by projection took the one
//! angle the kernel answers there. A wall whose rim is one arc was read as a
//! sector; one of more than half a turn has two or three arcs, and was not.
//! Two thirds of a turn measured the area of the whole cone, and its display
//! mesh folded over the missing part or left it open.
//!
//! Its flat faces end on arcs stored as rational splines, which the boolean's
//! ray classifier read by a few chords: a ray through the sliver between an
//! arc and its chord crossed a face that is not there, and two such rays put
//! a point of the material outside.
//!
//! Oracles: a sector `θ` of a cone holds `θ R² H / 6` and its wall has the
//! area `θ R √(R² + H²) / 2`; likewise for a frustum.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_algo::FaceClass;
use remus_algo::classifier::classify_ray_cast;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::mat::Mat4;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{face_area, mass_properties, solid_volume};
use remus_operations::revolve::revolve;
use remus_operations::tessellate::{
    TriangleMesh, edge_census, tessellate, tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

/// Radius and height of the cone, and the radius of the hollow under it,
/// before scaling.
const R: f64 = 6.0;
const H: f64 = 8.0;
const HOLLOW: f64 = 2.0;

/// The profile `(r, z)` in the half plane at longitude `turn`, revolved by
/// `sweep` about the upright axis.
fn revolved(topo: &mut Topology, profile: &[(f64, f64)], turn: f64, sweep: f64) -> SolidId {
    let (sin, cos) = turn.sin_cos();
    let points: Vec<_> = profile
        .iter()
        .map(|&(r, z)| Point3::new(r * cos, r * sin, z))
        .collect();
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(sin, -cos, 0.0),
            d: 0.0,
        },
    ));
    let origin = Point3::new(0.0, 0.0, 0.0);
    revolve(topo, face, origin, Vec3::new(0.0, 0.0, 1.0), sweep).unwrap()
}

fn walls(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    let faces = solid_faces(topo, solid).unwrap();
    let cone = |&f: &FaceId| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cone(_));
    faces.into_iter().filter(cone).collect()
}

/// Signed volume and area of the triangles, about their first vertex.
fn volume_and_area(mesh: &TriangleMesh) -> (f64, f64) {
    let origin = mesh.positions[0];
    let (mut six, mut twice) = (0.0, 0.0);
    for tri in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize] - origin);
        six += a.dot(b.cross(c));
        twice += (b - a).cross(c - a).length();
    }
    (six / 6.0, twice / 2.0)
}

struct Expected {
    volume: f64,
    /// Area of the conical walls, and of the whole boundary.
    wall: f64,
    boundary: f64,
    /// The largest radius.
    radius: f64,
}

/// The body's measures against the closed forms, and its display meshes and
/// its wall's own mesh against them within the chords of `deflection`.
fn check(label: &str, topo: &Topology, solid: SolidId, want: &Expected) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let close = |name: &str, got: f64, want: f64, slack: f64| {
        assert!(
            (got - want).abs() <= slack,
            "{label}: {name} {got}, not {want}"
        );
    };
    let coarse = 0.05 * want.radius;
    let volume = solid_volume(topo, solid, coarse).unwrap();
    close("solid_volume", volume, want.volume, 1e-9 * want.volume);
    let mass = mass_properties(topo, solid).unwrap().mass;
    close("mass", mass, want.volume, 1e-9 * want.volume);
    let walls = walls(topo, solid);
    let area: f64 = walls
        .iter()
        .map(|&f| face_area(topo, f, coarse).unwrap())
        .sum();
    close("wall area", area, want.wall, 1e-9 * want.wall);
    for deflection in [coarse, 0.002 * want.radius] {
        let (mesh, _) =
            tessellate_solid_grouped_with_tolerance(topo, solid, deflection, 0.5).unwrap();
        let census = edge_census(&mesh);
        assert_eq!(
            (census.boundary_edges, census.non_manifold_edges),
            (0, 0),
            "{label}: mesh"
        );
        let (volume, _) = volume_and_area(&mesh);
        close(
            "mesh volume",
            volume,
            want.volume,
            deflection * want.boundary,
        );
        // A chord fan of sagitta `d` on a rim of radius `r` loses `4 d / 3 r`.
        let chords = 2.0 * deflection / want.radius * want.wall;
        let alone = |&f: &FaceId| volume_and_area(&tessellate(topo, f, deflection).unwrap()).1;
        let area = walls.iter().map(alone).sum();
        close("wall's own mesh", area, want.wall, chords);
    }
}

/// Sweeps cut into one, two and three arcs, two thirds of a turn among them,
/// from three first rulings.
fn sectors() -> impl Iterator<Item = (f64, f64)> {
    let sweeps = [60.0_f64, 170.0, 200.0, 240.0, 300.0, 350.0];
    sweeps
        .into_iter()
        .flat_map(|sweep| [0.0, 1.0, 4.0].map(|turn| (sweep.to_radians(), turn)))
}

fn pointed(s: f64, sweep: f64) -> Expected {
    let wall = sweep / 2.0 * (R * R.hypot(H) + HOLLOW * HOLLOW.hypot(H));
    let ring = R.mul_add(R, -HOLLOW * HOLLOW);
    let caps = (R - HOLLOW) * H;
    Expected {
        volume: sweep / 6.0 * ring * H * s.powi(3),
        wall: wall * s * s,
        boundary: (sweep / 2.0).mul_add(ring, wall + caps) * s * s,
        radius: R * s,
    }
}

fn check_pointed(s: f64, placement: Mat4) {
    for (sweep, turn) in sectors() {
        let mut topo = Topology::new();
        let profile = [(HOLLOW * s, 0.0), (R * s, 0.0), (0.0, H * s)];
        let solid = revolved(&mut topo, &profile, turn, sweep);
        transform_solid(&mut topo, solid, &placement).unwrap();
        let label = format!("scale {s}, {:.0} deg from {turn}", sweep.to_degrees());
        check(&label, &topo, solid, &pointed(s, sweep));
    }
}

#[test]
fn a_pointed_sector_keeps_its_own_wall() {
    check_pointed(1.0, Mat4::identity());
}

#[test]
fn a_small_sector_keeps_its_own_wall() {
    check_pointed(0.01, Mat4::rotation_x(0.7));
}

#[test]
fn a_large_sector_turned_and_moved_keeps_its_own_wall() {
    let turned = Mat4::rotation_x(2.0) * Mat4::rotation_z(0.4);
    check_pointed(100.0, Mat4::translation(4e3, -7e3, 1e3) * turned);
}

/// A wall of exactly two thirds of a turn leaves a gap of one third, where
/// the angular range once guessed from its vertices tips over to a full turn.
#[test]
fn a_frustum_sector_keeps_its_own_wall() {
    let (top, bore) = (2.5, 1.0);
    for (sweep, turn) in sectors() {
        let mut topo = Topology::new();
        let profile = [(bore, 0.0), (R, 0.0), (top, H), (bore, H)];
        let solid = revolved(&mut topo, &profile, turn, sweep);
        let wall = sweep / 2.0 * (R + top) * (R - top).hypot(H);
        let ends = R.mul_add(R, top * top) - 2.0 * bore * bore;
        let caps = (R + top - 2.0 * bore) * H;
        let want = Expected {
            volume: sweep / 6.0 * H * (R * R + R * top + top * top - 3.0 * bore * bore),
            wall,
            boundary: sweep.mul_add(ends / 2.0 + bore * H, wall + caps),
            radius: R,
        };
        let label = format!("{:.0} deg from {turn}", sweep.to_degrees());
        check(&label, &topo, solid, &want);
    }
}

/// The wall of the cone of radius 1 and height 1, its base `up` from the
/// origin, over `sweep` from longitude `from`, on its own: its three vertices
/// and the face.
fn lone_wall(
    topo: &mut Topology,
    up: f64,
    from: f64,
    sweep: f64,
    elliptic: bool,
) -> ([VertexId; 3], FaceId) {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let (base, apex) = (Point3::new(0.0, 0.0, up), Point3::new(0.0, 0.0, up + 1.0));
    let mut vertex = |point| topo.add_vertex(Vertex::new(point, 1e-7));
    let on_rim = |turn: f64| Point3::new(turn.cos(), turn.sin(), up);
    let ends = [on_rim(from), on_rim(from + sweep), apex].map(&mut vertex);
    let circle = Circle3D::new(base, z, 1.0).unwrap();
    let start = circle.project(on_rim(from));
    let axis = circle.u_axis();
    let curve = if elliptic {
        EdgeCurve::Ellipse(Ellipse3D::new_with_ref(base, z, 1.0, 1.0, axis).unwrap())
    } else {
        EdgeCurve::Circle(circle)
    };
    let mut rim = Edge::new(ends[0], ends[1], curve);
    rim.set_trim(Some((start, start + sweep)));
    let edges = [
        rim,
        Edge::new(ends[1], ends[2], EdgeCurve::Line),
        Edge::new(ends[2], ends[0], EdgeCurve::Line),
    ];
    let uses = edges.map(|edge| OrientedEdge::new(topo.add_edge(edge), true));
    let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
    let cone = ConicalSurface::new(apex, -z, std::f64::consts::FRAC_PI_4).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(cone)));
    (ends, face)
}

/// A wall of `θ` on its own has the area `θ / √2`, however thin it or the gap
/// it leaves is, whichever of its vertices is loose enough to reach the apex,
/// and however far out it stands.
#[test]
fn a_lone_wall_meshes_between_its_own_rulings() {
    let deflection = 0.002;
    for (up, sweep, tolerance) in [
        (0.0, 5e-8, 1e-7),
        (0.0, TAU - 5e-8, 1e-7),
        (0.0, TAU, 1e-7),
        (0.0, 0.4, 1e-7),
        (0.0, 0.4, 2.0),
        (0.0, 3.9, 2.0),
        // Rulings nearer to each other than the roundings of the height.
        (1e8, 5e-7, 1e-7),
        (1e8, TAU - 5e-7, 1e-7),
        (1e8, 5e-8, 1e-7),
        (1e8, TAU - 5e-8, 1e-7),
    ] {
        for (from, loose, elliptic) in [0.7, 2.7]
            .into_iter()
            .flat_map(|from| (0..3).map(move |loose| (from, loose)))
            .flat_map(|(from, loose)| [false, true].map(|elliptic| (from, loose, elliptic)))
        {
            let label = format!("{sweep} from {from}, {up} up, {tolerance} at {loose}, {elliptic}");
            let mut topo = Topology::new();
            let (ends, face) = lone_wall(&mut topo, up, from, sweep, elliptic);
            let vertex = topo.vertex_mut(ends[loose]).unwrap();
            vertex.set_tolerance(tolerance).unwrap();
            let want = sweep / 2.0_f64.sqrt();
            let area = face_area(&topo, face, deflection).unwrap();
            assert!((area - want).abs() < 1e-7 * want, "{label}: area {area}");
            let mesh = tessellate(&topo, face, deflection).unwrap();
            let (_, area) = volume_and_area(&mesh);
            let slack = 2.0 * deflection * want;
            assert!(
                (area - want).abs() < slack,
                "{label}: mesh {area}, not {want}"
            );
        }
    }
}

/// A ring with a square section but for its bore, which narrows to a point
/// halfway up, over a sector. Points beside its round edges, over and under
/// the arcs' chords, and all over it are in it where their own radius, height
/// and longitude say.
fn check_points(s: f64, placement: Mat4) {
    let profile = [(0.0, 4.0), (2.0, 0.0), (R, 0.0), (R, H), (2.0, H)];
    let place = placement * Mat4::scale(s, s, s);
    let mut state = 1_u64;
    let mut random = || {
        state = state.wrapping_mul(6_364_136_223_846_793_005) ^ 0x2F;
        state = state.wrapping_add(1_442_695_040_888_963_407);
        f64::from(u32::try_from(state >> 32).unwrap()) / f64::from(u32::MAX)
    };
    for (sweep, turn) in sectors().step_by(4) {
        let mut topo = Topology::new();
        let solid = revolved(&mut topo, &profile, turn, sweep);
        transform_solid(&mut topo, solid, &place).unwrap();
        let (mut held, mut empty) = (0, 0);
        let mut misread = Vec::new();
        for i in 0..400 {
            let r = match i % 5 {
                0 | 1 => 0.05f64.mul_add(random() - 0.6, 2.0),
                2 | 3 => 0.1f64.mul_add(random() - 0.8, R),
                _ => 1.1 * R * random(),
            };
            let z = 1.2f64.mul_add(random(), -0.1) * H;
            // Half of them over the sector itself, however narrow.
            let angle = random() * if i % 2 == 0 { sweep } else { TAU };
            let bore = (z - 4.0).abs() / 2.0;
            let sides = [angle, angle - sweep, TAU - angle].map(|t| r * t.abs());
            let clear = [z, z - H, r - R, r - bore, r].map(f64::abs);
            if sides.iter().chain(&clear).any(|&gap| gap < 2e-3) {
                continue;
            }
            let within = 0.0 < z && z < H && bore < r && r < R && angle < sweep;
            let (sin, cos) = (turn + angle).sin_cos();
            let point = place.mul_point(Point3::new(r * cos, r * sin, z));
            let want = if within {
                held += 1;
                FaceClass::Inside
            } else {
                empty += 1;
                FaceClass::Outside
            };
            if classify_ray_cast(&topo, solid, point).unwrap() != want {
                misread.push((r, z, angle, want));
            }
        }
        let label = format!("scale {s}, {:.0} deg from {turn}", sweep.to_degrees());
        assert!(held > 40 && empty > 40, "{label}: {held} {empty}");
        assert!(misread.is_empty(), "{label}: {misread:?}");
    }
}

#[test]
fn points_beside_a_sectors_round_edges_are_read_by_the_arcs() {
    check_points(1.0, Mat4::identity());
    check_points(1.0, Mat4::rotation_x(0.7) * Mat4::rotation_z(1.1));
}

#[test]
fn points_beside_a_small_sectors_round_edges_are_read_by_the_arcs() {
    let turned = Mat4::rotation_x(0.7) * Mat4::rotation_z(1.1);
    check_points(0.01, Mat4::translation(40.0, -70.0, 25.0) * turned);
}

#[test]
fn points_beside_a_large_sectors_round_edges_are_read_by_the_arcs() {
    let turned = Mat4::rotation_x(2.0) * Mat4::rotation_z(0.4);
    check_points(100.0, Mat4::translation(4e3, -7e3, 1e3) * turned);
}
