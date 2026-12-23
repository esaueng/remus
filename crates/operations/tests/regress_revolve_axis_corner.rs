//! Partial turns of a profile that meets the axis: pie slices, cone sectors,
//! posts, and rings that touch the axis at a point.
//!
//! A corner on the axis stays put through the sweep. The sweep gave every
//! ring its own copy of it, joined by arcs of no length, and swept an edge
//! along the axis into NURBS bands of no area. Cutting or fusing the body then
//! failed on the arcs. A wall that starts on the axis was also turned inside
//! out, as the outward direction was read where it has none.
//!
//! With one vertex at the apex, a cone's wall comes to it along one ruling and
//! leaves it along another. The boolean engine read the apex at the one angle
//! its projection answers, so the wall seemed to reach round to it: a hole
//! beside the wall was cut into it too.
//!
//! Oracles: a polygon with first moment `M` about the axis and area `A` sweeps
//! `θ M` (Pappus), bounded by its two copies and by `θ ρ l` for each edge of
//! length `l` with its middle `ρ` from the axis. The volume a drill takes from
//! a cone's wall is integrated over the hole's section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, TAU};

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{mass_properties, solid_surface_area, solid_volume};
use remus_operations::primitives::make_cylinder;
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve_with_options};
use remus_operations::tessellate::{
    TriangleMesh, edge_census, tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

type Profile = &'static [(f64, f64)];

/// One vertex per corner on the axis, which the caller asks for. What a
/// revolve builds without it is pinned in `regress_revolve_corner_layout.rs`.
const SHARED: RevolveOptions = RevolveOptions::new().with_axis_corners(AxisCorners::Shared);

/// Closed profiles `(r, z)`, counter-clockwise, and how many of their edges
/// lie on the axis.
const PROFILES: [(&str, Profile, usize); 7] = [
    ("cone", &[(0.0, 0.0), (6.0, 0.0), (0.0, 8.0)], 1),
    ("pie", &[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)], 1),
    ("post", &[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 8.0)], 1),
    ("funnel", &[(2.0, 0.0), (6.0, 0.0), (0.0, 8.0)], 0),
    ("top", &[(0.0, 0.0), (3.0, 2.0), (0.0, 5.0)], 1),
    (
        "countersunk",
        &[(0.0, 2.0), (3.0, 0.0), (6.0, 0.0), (6.0, 8.0), (0.0, 8.0)],
        1,
    ),
    (
        "clamp",
        &[
            (0.0, 0.0),
            (6.0, 0.0),
            (6.0, 8.0),
            (0.0, 8.0),
            (0.0, 6.0),
            (2.0, 5.0),
            (2.0, 3.0),
            (0.0, 2.0),
        ],
        2,
    ),
];

const SWEEPS: [f64; 7] = [20.0, 90.0, 137.0, 180.0, 240.0, 300.0, 350.0];

/// The profile, scaled by `s` and placed by `place`, revolved by `sweep`
/// about the placed `z` axis.
fn revolved(topo: &mut Topology, profile: Profile, s: f64, place: &Mat4, sweep: f64) -> SolidId {
    let points: Vec<_> = profile
        .iter()
        .map(|&(r, z)| place.mul_point(Point3::new(r * s, 0.0, z * s)))
        .collect();
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let origin = place.mul_point(Point3::new(0.0, 0.0, 0.0));
    let normal = place.mul_point(Point3::new(0.0, -1.0, 0.0)) - origin;
    let d = normal.dot(points[0] - Point3::new(0.0, 0.0, 0.0));
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    let axis = place.mul_point(Point3::new(0.0, 0.0, 1.0)) - origin;
    revolve_with_options(topo, face, origin, axis, sweep, SHARED).unwrap()
}

/// Volume and boundary area of the swept profile, at scale 1.
fn pappus(profile: Profile, sweep: f64) -> (f64, f64) {
    let (mut area, mut moment, mut walls) = (0.0, 0.0, 0.0);
    for (i, &(r0, z0)) in profile.iter().enumerate() {
        let (r1, z1) = profile[(i + 1) % profile.len()];
        let cross = r0.mul_add(z1, -(r1 * z0));
        area += cross / 2.0;
        moment += (r0 + r1) * cross / 6.0;
        walls += f64::midpoint(r0, r1) * (r1 - r0).hypot(z1 - z0);
    }
    (sweep * moment, 2.0f64.mul_add(area, sweep * walls))
}

/// Signed volume of the triangles, about their first vertex.
fn mesh_volume(mesh: &TriangleMesh) -> f64 {
    let origin = mesh.positions[0];
    let six: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|tri| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize] - origin);
            a.dot(b.cross(c))
        })
        .sum();
    six / 6.0
}

/// The body against its closed forms, and its display mesh, closed, against
/// them within `deflection` over the boundary. `coarse` admits the reading of
/// a sector too small for the exact one, taken on its mesh.
fn check(
    label: &str,
    topo: &Topology,
    solid: SolidId,
    want: (f64, f64),
    deflection: f64,
    coarse: bool,
) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let close = |name: &str, got: f64, want: f64, slack: f64| {
        assert!(
            (got - want).abs() <= slack,
            "{label}: {name} {got}, not {want}"
        );
    };
    let volume = solid_volume(topo, solid, deflection).unwrap();
    close(
        "volume",
        volume,
        want.0,
        if coarse { 1e-4 } else { 1e-9 } * want.0,
    );
    let mass = mass_properties(topo, solid).unwrap().mass;
    close("mass", mass, want.0, 1e-9 * want.0);
    let area = solid_surface_area(topo, solid, deflection).unwrap();
    close("area", area, want.1, 1e-9 * want.1);
    let (mesh, _) = tessellate_solid_grouped_with_tolerance(topo, solid, deflection, 0.5).unwrap();
    let census = edge_census(&mesh);
    let open = (census.boundary_edges, census.non_manifold_edges);
    assert_eq!(open, (0, 0), "{label}: mesh");
    close("mesh", mesh_volume(&mesh), want.0, deflection * want.1);
}

#[test]
fn a_partial_turn_keeps_the_axis_in_one_piece() {
    let turned = Mat4::translation(40.0, -70.0, 25.0)
        * Mat4::rotation_x(0.7)
        * Mat4::rotation_z(1.1)
        * Mat4::rotation_y(-0.4);
    let sizes = [
        (1.0, Mat4::identity()),
        (0.01, turned),
        (1.0, turned),
        (100.0, turned),
    ];
    for (at, (name, profile, on_axis)) in PROFILES.into_iter().enumerate() {
        for (by, sweep) in SWEEPS.into_iter().enumerate() {
            let (s, place) = sizes[(at + by) % sizes.len()];
            let label = format!("{name}, {sweep} deg at {s}");
            let sweep = sweep.to_radians();
            let mut topo = Topology::new();
            let solid = revolved(&mut topo, profile, s, &place, sweep);
            let (volume, area) = pappus(profile, sweep);
            let want = (volume * s.powi(3), area * s * s);
            // A thin sector a few hundredths across is measured on its mesh,
            // wherever its profile lies.
            let coarse = s < 0.1 && sweep < 0.4;
            check(&label, &topo, solid, want, 0.05 * s, coarse);

            // One face per swept edge and arc, and two caps.
            let faces = solid_faces(&topo, solid).unwrap();
            let swept = profile.len() - on_axis;
            assert_eq!((faces.len() - 2) % swept, 0, "{label}: faces");
            for face in faces {
                let surface = topo.face(face).unwrap().surface();
                let tag = surface.type_tag();
                assert!(
                    surface.is_planar() || surface.is_analytic(),
                    "{label}: {tag}"
                );
            }
            for edge in solid_edges(&topo, solid).unwrap() {
                let edge = topo.edge(edge).unwrap();
                let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
                assert!((ends[0] - ends[1]).length() > 0.1 * s, "{label}: {ends:?}");
            }
            // A corner on the axis is one vertex.
            let back = place.inverse().unwrap();
            let vertices = solid_vertices(&topo, solid).unwrap();
            let axial = |&v: &_| {
                let p = back.mul_point(topo.vertex(v).unwrap().point());
                p.x().hypot(p.y()) < 1e-6 * s
            };
            let corners = profile.iter().filter(|corner| corner.0 == 0.0).count();
            let found = vertices.iter().filter(|&v| axial(v)).count();
            assert_eq!(found, corners, "{label}: corners on the axis");
        }
    }
}

/// The two parts of a turn make the whole body again, and share nothing.
#[test]
fn complementary_sectors_make_the_whole_turn() {
    for (name, profile, _) in &PROFILES[..3] {
        for part in [60.0_f64, 120.0, 180.0] {
            let (part, rest) = (part.to_radians(), TAU - part.to_radians());
            let label = format!("{name}, {:.0} deg", part.to_degrees());
            let mut topo = Topology::new();
            let first = revolved(&mut topo, profile, 1.0, &Mat4::identity(), part);
            let second = revolved(&mut topo, profile, 1.0, &Mat4::rotation_z(part), rest);
            let whole = boolean(&mut topo, BooleanOp::Fuse, first, second).unwrap();
            let (volume, area) = pappus(profile, TAU);
            let caps = pappus(profile, 0.0).1;
            check(&label, &topo, whole, (volume, area - caps), 0.02, false);
        }
    }
}

/// The volume a drill of `radius`, square to the axis at `height` and ending
/// `floor` from it, takes from the wall of the cone of radius 6 and height 8.
fn drilled(radius: f64, floor: f64, height: f64) -> f64 {
    // The wall's distance from the axis at a height, less the hole's floor,
    // over the hole's section. In polar coordinates the integrand is smooth.
    let mut removed = 0.0;
    for ring in remus_math::quadrature::gauss_legendre_points(16) {
        let from = radius * 0.5 * (1.0 + ring.x);
        for step in 0..64 {
            let (sin, cos) = (f64::from(step) * TAU / 64.0).sin_cos();
            let wall = 6.0 * (1.0 - from.mul_add(sin, height) / 8.0);
            let depth = wall.mul_add(wall, -(from * cos).powi(2)).sqrt() - floor;
            removed += ring.w * radius * 0.5 * from * TAU / 64.0 * depth;
        }
    }
    removed
}

/// A blind hole drilled into a sector's wall `at` radians from its first cap,
/// or the engine's refusal.
fn drill(
    topo: &mut Topology,
    profile: Profile,
    turn: f64,
    sweep: f64,
    at: f64,
) -> Result<(SolidId, Mat4), remus_operations::OperationsError> {
    let solid = revolved(topo, profile, 1.0, &Mat4::rotation_z(turn), sweep);
    let place = Mat4::rotation_z(turn + at);
    Ok((cut_blind_hole(topo, solid, &place)?, place))
}

/// The hole of radius 0.6 square to the axis at height 2.4, from 2.5 out along
/// the placed `x` axis.
fn cut_blind_hole(
    topo: &mut Topology,
    solid: SolidId,
    place: &Mat4,
) -> Result<SolidId, remus_operations::OperationsError> {
    let drill = make_cylinder(topo, 0.6, 6.0).unwrap();
    let across = Mat4::translation(2.5, 0.0, 2.4) * Mat4::rotation_y(FRAC_PI_2);
    transform_solid(topo, drill, &(*place * across)).unwrap();
    boolean(topo, BooleanOp::Cut, solid, drill)
}

/// The hole lies in one wall of the sector, clear of its rulings, and is cut
/// into that wall alone, wherever the cone's own first angle falls.
#[test]
fn a_drilled_cone_sector_keeps_its_own_wall() {
    let removed = drilled(0.6, 2.5, 2.4);
    for (name, profile, _) in [&PROFILES[0], &PROFILES[3]] {
        for sweep in SWEEPS.into_iter().filter(|&sweep| sweep >= 90.0) {
            // Each wall spans at most a quarter turn. In the middle of the
            // first, and past the middle of the last.
            let walls = (sweep / 90.0).ceil();
            let wall = sweep / walls;
            for (turn, at) in [(0.0, 0.5), (1.0, walls - 0.4), (4.0, 0.5)] {
                let label = format!("{name}, {sweep} deg from {turn}, at {at}");
                let (sweep, at) = (sweep.to_radians(), (at * wall).to_radians());
                let mut topo = Topology::new();
                let (solid, place) = drill(&mut topo, profile, turn, sweep, at).unwrap();
                let report = validate_solid(&topo, solid).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let faces = solid_faces(&topo, solid).unwrap();
                let holed = |&&face: &&_| !topo.face(face).unwrap().inner_wires().is_empty();
                assert_eq!(faces.iter().filter(holed).count(), 1, "{label}: walls cut");
                let (whole, area) = pappus(profile, sweep);
                let want = whole - removed;
                let volume = solid_volume(&topo, solid, 0.05).unwrap();
                assert!(
                    (volume - want).abs() < 1e-7 * want,
                    "{label}: {volume}, not {want}"
                );
                let (mesh, _) =
                    tessellate_solid_grouped_with_tolerance(&topo, solid, 0.02, 0.5).unwrap();
                let census = edge_census(&mesh);
                let open = (census.boundary_edges, census.non_manifold_edges);
                assert_eq!(open, (0, 0), "{label}: mesh");
                let meshed = mesh_volume(&mesh);
                assert!(
                    (meshed - want).abs() < 0.02 * (area + 40.0),
                    "{label}: mesh {meshed}, not {want}"
                );
                for (x, inside) in [(3.0, false), (2.4, true)] {
                    let p = place.mul_point(Point3::new(x, 0.0, 2.4));
                    let class = classify_point(&topo, solid, p, 0.01, 1e-7).unwrap();
                    assert_eq!(class == PointClassification::Inside, inside, "{label}: {x}");
                }
            }
        }
    }
}

/// A profile whose edges are stored against the way its wire runs them gives
/// the same body: one apex, and a wall a hole can be drilled into.
#[test]
fn the_way_an_edge_is_stored_changes_nothing() {
    let funnel = PROFILES[3].1;
    let sweep = FRAC_PI_2;
    for reversed in 0..8_u32 {
        let mut topo = Topology::new();
        let ends: Vec<_> = funnel
            .iter()
            .map(|&(r, z)| topo.add_vertex(Vertex::new(Point3::new(r, 0.0, z), 1e-7)))
            .collect();
        let uses = (0..3)
            .map(|i| {
                let (from, to) = (ends[i], ends[(i + 1) % 3]);
                let forward = reversed >> i & 1 == 0;
                let (start, end) = if forward { (from, to) } else { (to, from) };
                let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
                OrientedEdge::new(edge, forward)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, -1.0, 0.0),
            d: 0.0,
        };
        let face = topo.add_face(Face::new(wire, vec![], plane));
        let origin = Point3::new(0.0, 0.0, 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let solid = revolve_with_options(&mut topo, face, origin, up, sweep, SHARED).unwrap();
        let label = format!("edges {reversed:03b} reversed");
        check(&label, &topo, solid, pappus(funnel, sweep), 0.05, false);
        assert_eq!(solid_vertices(&topo, solid).unwrap().len(), 5, "{label}");
        let part = cut_blind_hole(&mut topo, solid, &Mat4::rotation_z(0.8)).unwrap();
        let volume = solid_volume(&topo, part, 0.05).unwrap();
        let want = pappus(funnel, sweep).0 - drilled(0.6, 2.5, 2.4);
        assert!(
            (volume - want).abs() < 1e-7 * want,
            "{label}: {volume}, not {want}"
        );
    }
}

/// The hole's edge crosses the ruling between two walls by a quarter of a
/// degree. The engine refuses the cut.
#[test]
#[ignore = "ready repro: a hole's edge barely across the ruling between two walls"]
fn a_hole_barely_across_a_ruling_is_cut() {
    let (sweep, at) = (240.0_f64.to_radians(), 72.0_f64.to_radians());
    let mut topo = Topology::new();
    let (solid, _) = drill(&mut topo, PROFILES[0].1, 0.0, sweep, at).unwrap();
    let want = pappus(PROFILES[0].1, sweep).0 - drilled(0.6, 2.5, 2.4);
    let volume = solid_volume(&topo, solid, 0.05).unwrap();
    assert!((volume - want).abs() < 1e-7 * want, "{volume}, not {want}");
}
