//! Display meshes of walls other systems write as splines.
//!
//! - A round wall whose carrier is a spline has a row of points along its
//!   straight direction for every step around it: 68 000 triangles on the
//!   shank of a bolt that a few hundred describe. The default mesh keeps them,
//!   since it is measured too; the sparse display mesh does not.
//! - A wall from an arc to its own chord needs those rows: the straight rim
//!   has two samples, and each fans over half the wall. With a few rows only,
//!   the sparse mesh's fans stood up to 14 times the deflection off it.
//! - A quarter of a ball between two meridians, one of them a spline that
//!   stands a few hundredths of a micrometre off it, was charted through both
//!   poles of its own axis: 344 open edges, and 60 % of the ball's quarter.
//!
//! Every volume is a closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::curves::Circle3D;
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::fitting::interpolate;
use remus_math::nurbs::projection::project_point_to_surface;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::extrude::extrude;
use remus_operations::tessellate::{
    TriangleMesh, edge_census, tessellate_solid_grouped_sparse_display,
    tessellate_solid_grouped_with_tolerance, tessellate_solid_with_tolerance,
};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

fn volume(mesh: &TriangleMesh) -> f64 {
    let origin = Point3::new(0.0, 0.0, 0.0);
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|v| mesh.positions[v as usize] - origin);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn assert_closed(mesh: &TriangleMesh, what: &str) {
    let census = edge_census(mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: {census:?}"
    );
}

/// The farthest a side's middle or a triangle's centre lies off `distance`.
fn farthest(mesh: &TriangleMesh, off: impl Fn(Point3) -> f64) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .flat_map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|v| mesh.positions[v as usize]);
            [
                a + (b - a) * 0.5,
                b + (c - b) * 0.5,
                c + (a - c) * 0.5,
                a + ((b - a) + (c - a)) * (1.0 / 3.0),
            ]
        })
        .map(off)
        .fold(0.0, f64::max)
}

/// An elliptic shank of half axes 5 and 3 and height 80 in two halves, each
/// half ellipse one rational cubic. (A round one is recognized as a cylinder
/// and does not reach the mesher of spline walls.)
#[test]
fn a_shank_of_two_spline_halves_takes_triangles_for_its_curvature_only() {
    let (r, b, height) = (5.0, 3.0, 80.0);
    let mut topo = Topology::new();
    let ends = [r, -r].map(|x| topo.add_vertex(Vertex::new(Point3::new(x, 0.0, 0.0), 1e-7)));
    let halves = [(0, 1, 1.0), (1, 0, -1.0)].map(|(from, to, side)| {
        let poles = [
            (side * r, 0.0),
            (side * r, side * 2.0 * b),
            (-side * r, side * 2.0 * b),
            (-side * r, 0.0),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.0));
        let third = 1.0 / 3.0;
        let curve = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            poles.to_vec(),
            vec![1.0, third, third, 1.0],
        )
        .unwrap();
        let mut edge = Edge::new(ends[from], ends[to], EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0.0, 1.0)));
        OrientedEdge::new(topo.add_edge(edge), true)
    });
    let wire = topo.add_wire(Wire::new(halves.to_vec(), true).unwrap());
    let up = Vec3::new(0.0, 0.0, 1.0);
    let profile = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: up, d: 0.0 },
    ));
    let shank = extrude(&mut topo, profile, up, height).unwrap();

    let default = |deflection: f64| {
        tessellate_solid_grouped_with_tolerance(&topo, shank, deflection, 0.12).unwrap()
    };
    let sparse = |deflection: f64| {
        tessellate_solid_grouped_sparse_display(&topo, shank, deflection, 0.12).unwrap()
    };
    for (deflection, (mesh, _), most) in [
        (0.01, sparse(0.01), 3000),
        (0.0025, sparse(0.0025), 4500),
        (0.01, default(0.01), usize::MAX),
        (0.0025, default(0.0025), usize::MAX),
    ] {
        assert_closed(&mesh, "shank");
        let off = farthest(&mesh, |p| {
            // The ends are flat: only the wall's own points count.
            if p.z() < 1e-9 || p.z() > height - 1e-9 {
                0.0
            } else {
                // To first order; the points lie within a hundredth of it.
                let (x, y) = (p.x() / r, p.y() / b);
                (1.0 - x.hypot(y)) * x.hypot(y) / (x / r).hypot(y / b)
            }
        });
        assert!(off <= 1.01 * deflection, "{deflection}: {off} off the wall");
        let expected = PI * r * b * height;
        let got = volume(&mesh);
        assert!(
            (got - expected).abs() <= deflection * 2.0 * PI * r * height,
            "{deflection}: volume {got} for {expected}"
        );
        let triangles = mesh.indices.len() / 3;
        assert!(triangles <= most, "{deflection}: {triangles} triangles");
    }
}

/// A wall ruled from a quarter arc of radius `r` up to its chord `h` above it,
/// closed by the plane through the chord and the arc's own segment. The wall is
/// the first face.
fn arc_to_chord(r: f64, h: f64) -> (Topology, SolidId, NurbsSurface) {
    let mut topo = Topology::new();
    let q = std::f64::consts::FRAC_1_SQRT_2;
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let arc = [(q, -q), (2.0 * q, 0.0), (q, q)].map(|(x, y)| Point3::new(r * x, r * y, 0.0));
    let chord = [-q, 0.0, q].map(|y| Point3::new(r * q, r * y, h));
    let weights = [1.0, q, 1.0];
    let wall = NurbsSurface::new(
        2,
        1,
        knots.clone(),
        vec![0.0, 0.0, 1.0, 1.0],
        arc.iter().zip(&chord).map(|(&a, &b)| vec![a, b]).collect(),
        weights.map(|w| vec![w; 2]).to_vec(),
    )
    .unwrap();
    let [a, b, c, d] =
        [arc[0], arc[2], chord[0], chord[2]].map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
    let curve = NurbsCurve::new(2, knots, arc.to_vec(), weights.to_vec()).unwrap();
    let mut rim = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
    rim.set_trim(Some((0.0, 1.0)));
    let rim = topo.add_edge(rim);
    let [low, high, left, right] = [(a, b), (c, d), (a, c), (b, d)]
        .map(|(from, to)| topo.add_edge(Edge::new(from, to, EdgeCurve::Line)));
    let mut face = |edges: &[(remus_topology::edge::EdgeId, bool)], surface: FaceSurface| {
        let edges = edges
            .iter()
            .map(|&(edge, forward)| OrientedEdge::new(edge, forward));
        let wire = topo.add_wire(Wire::new(edges.collect(), true).unwrap());
        topo.add_face(Face::new(wire, vec![], surface))
    };
    let back = FaceSurface::Plane {
        normal: Vec3::new(-1.0, 0.0, 0.0),
        d: -r * q,
    };
    let bottom = FaceSurface::Plane {
        normal: Vec3::new(0.0, 0.0, -1.0),
        d: 0.0,
    };
    let faces = vec![
        face(
            &[(rim, true), (right, true), (high, false), (left, false)],
            FaceSurface::Nurbs(wall.clone()),
        ),
        face(
            &[(low, false), (left, true), (high, true), (right, false)],
            back,
        ),
        face(&[(rim, false), (low, true)], bottom),
    ];
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid, wall)
}

/// A square-to-round piece. Its section at any height is the arc's segment
/// shrunk towards the chord in proportion, so it holds half the prism of it.
///
/// A few rows more or less change how far the fans at the straight rim lie off
/// the wall, not that they do: with a row for every column that is up to six
/// times the deflection. No mesh may have it worse.
#[test]
fn a_wall_from_an_arc_to_its_chord_keeps_the_rows_its_straight_rim_needs() {
    for (r, h, deflection) in [(50.0, 80.0, 0.02), (50.0, 80.0, 0.01), (20.0, 100.0, 0.01)] {
        let (topo, solid, wall) = arc_to_chord(r, h);
        let expected = 0.5 * h * r * r * (0.25 * PI - 0.5);
        for sparse in [false, true] {
            let what = format!("r {r}, h {h}, {deflection}, sparse {sparse}");
            let mesher = if sparse {
                tessellate_solid_grouped_sparse_display
            } else {
                tessellate_solid_grouped_with_tolerance
            };
            let (mesh, offsets) = mesher(&topo, solid, deflection, 0.12).unwrap();
            assert_closed(&mesh, &what);
            let only_wall = TriangleMesh {
                indices: mesh.indices[..offsets[1] as usize].to_vec(),
                ..mesh.clone()
            };
            let off = farthest(&only_wall, |p| {
                let foot = project_point_to_surface(&wall, p, 1e-9).unwrap();
                (foot.point - p).length()
            });
            assert!(off <= 6.0 * deflection, "{what}: {off} off the wall");
            let got = volume(&mesh);
            assert!(
                (got - expected).abs() <= 3e-4 * expected,
                "{what}: volume {got} for {expected}"
            );
        }
    }
}

/// A quarter ball of radius 60 between two half discs that share its axis. The
/// second half disc's rim is a spline through points of its meridian.
#[test]
fn a_quarter_ball_between_its_poles_is_closed() {
    let r = 60.0;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let out = |a: f64| Vec3::new(a.cos(), a.sin(), 0.0);
    // The wedge stands anywhere about the axis its ball's frame starts from.
    for start in [0.0, 0.7, 0.5 * PI, 2.5, PI, 5.0] {
        let end = start + 0.5 * PI;
        let mut topo = Topology::new();
        let [south, north] =
            [-r, r].map(|z| topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, z), 1e-7)));
        // Both rims run from the south pole to the north.
        let rim = Circle3D::with_axes(origin, out(start).cross(up), r, out(start), up).unwrap();
        let mut first = Edge::new(south, north, EdgeCurve::Circle(rim));
        first.set_trim(Some((-0.5 * PI, 0.5 * PI)));
        let first = topo.add_edge(first);
        let samples: Vec<Point3> = (0..=24)
            .map(|i| {
                let v = PI * (f64::from(i) / 24.0 - 0.5);
                origin + (out(end) * v.cos() + up * v.sin()) * r
            })
            .collect();
        let spline = interpolate(&samples, 3).unwrap();
        let domain = spline.domain();
        let mut second = Edge::new(south, north, EdgeCurve::NurbsCurve(spline));
        second.set_trim(Some(domain));
        second.set_tolerance(Some(1e-4)).unwrap();
        let second = topo.add_edge(second);
        let axis = topo.add_edge(Edge::new(south, north, EdgeCurve::Line));
        let mut face = |edges: [(remus_topology::edge::EdgeId, bool); 2], surface: FaceSurface| {
            let edges = edges.map(|(edge, forward)| OrientedEdge::new(edge, forward));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            topo.add_face(Face::new(wire, vec![], surface))
        };
        let faces = vec![
            face(
                [(first, false), (second, true)],
                FaceSurface::Sphere(SphericalSurface::new(origin, r).unwrap()),
            ),
            face(
                [(first, true), (axis, false)],
                FaceSurface::Plane {
                    normal: out(start).cross(up),
                    d: 0.0,
                },
            ),
            face(
                [(second, false), (axis, true)],
                FaceSurface::Plane {
                    normal: up.cross(out(end)),
                    d: 0.0,
                },
            ),
        ];
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let wedge = topo.add_solid(Solid::new(shell, vec![]));
        for deflection in [0.05, 0.01] {
            let what = format!("wedge at {start}, {deflection}");
            let mesh = tessellate_solid_with_tolerance(&topo, wedge, deflection, 0.12).unwrap();
            assert_closed(&mesh, &what);
            let expected = PI * r * r * r / 3.0;
            let got = volume(&mesh);
            let surface = PI * r * r;
            assert!(
                (got - expected).abs() <= 2.0 * deflection * surface,
                "{what}: volume {got} for {expected}"
            );
        }
    }
}
