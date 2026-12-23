//! Display meshes of trimmed sphere faces that hold a pole of their stored
//! frame, or whose loops go round one: balls with bites taken out, their
//! area and volume in closed form (Gauss-Bonnet over the sphere face, circle
//! segments and triangles on the planes).
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cylinder, make_sphere};
use crate::tessellate::mesh_audit::audit_display_mesh;
use crate::tessellate::sphere_region_patch::{fill_sphere_region_patch, test_hooks};
use crate::tessellate::{
    MERGE_GRID, PointMergeMap, TriangleMesh, point_merge_key,
    tessellate_solid_grouped_with_tolerance, tessellate_with_tolerance,
};
use crate::transform::{rotation_degrees, transform_solid};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const ANGULAR: f64 = remus_math::chord::DEFAULT_ANGULAR_TOL;

/// Where and how large a ball stands, and the axis its surface is stored
/// about.
#[derive(Clone, Copy, Debug)]
struct Ball {
    center: Point3,
    radius: f64,
    axis: Vec3,
}

/// A bite out of the unit ball: the part of the sphere about `axis` within
/// the polar angle `corners[i]` at azimuth `phase + TAU i / n`, between
/// circle arcs, dug down to an apex on the axis (two corners: to the chord
/// between them; one: flat, a whole circle).
#[derive(Clone, Debug)]
struct Bite {
    axis: Vec3,
    phase: f64,
    corners: Vec<f64>,
    /// Edges each arc is stored as.
    pieces: usize,
}

impl Bite {
    fn round(axis: Vec3, angle: f64) -> Self {
        Self {
            axis,
            phase: 0.0,
            corners: vec![angle],
            pieces: 1,
        }
    }

    fn arcs(axis: Vec3, angle: f64, count: usize) -> Self {
        Self {
            axis,
            phase: 0.3,
            corners: vec![angle; count],
            pieces: 1,
        }
    }

    fn frame(&self) -> (Vec3, Vec3, Vec3) {
        let g = self.axis.normalize().unwrap();
        let other = if g.x().abs() < 0.7 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let u = g.cross(other).normalize().unwrap();
        (g, u, g.cross(u))
    }

    fn direction(&self, polar: f64, azimuth: f64) -> Vec3 {
        let (g, u, v) = self.frame();
        g * polar.cos() + (u * azimuth.cos() + v * azimuth.sin()) * polar.sin()
    }

    fn reach(&self) -> f64 {
        self.corners.iter().copied().fold(0.0, f64::max)
    }

    /// Height of the dug apex along the axis.
    fn apex(&self) -> f64 {
        let low = self.reach().cos();
        low - 0.15 * (1.0 - low).min(1.0 + low)
    }
}

/// One arc of a bite, on the unit sphere, run with the face on its left.
struct Arc {
    center: Vec3,
    normal: Vec3,
    radius: f64,
    from: Vec3,
    to: Vec3,
    sweep: f64,
}

impl Arc {
    fn through(from: Vec3, middle: Vec3, to: Vec3) -> Self {
        let normal = (middle - from).cross(to - middle).normalize().unwrap();
        let center = normal * normal.dot(from);
        let (a, b) = (from - center, to - center);
        let sweep = a.cross(b).dot(normal).atan2(a.dot(b)).rem_euclid(TAU);
        Self {
            center,
            normal,
            radius: a.length(),
            from,
            to,
            sweep,
        }
    }

    fn tangent(&self, at: Vec3) -> Vec3 {
        self.normal.cross(at - self.center).normalize().unwrap()
    }
}

struct Bitten {
    topo: Topology,
    center: Point3,
    radius: f64,
    solid: SolidId,
    sphere: FaceId,
    /// Closed forms.
    sphere_area: f64,
    boundary: f64,
    volume: f64,
}

/// The ball less its bites, as one trimmed sphere face and the planar faces
/// of the bites, built by hand. The first bite's wire is stored as the outer
/// one. `reversed` turns every face over, as a cavity's wall.
#[allow(clippy::too_many_lines)]
fn bitten(ball: Ball, bites: &[Bite], reversed: bool) -> Bitten {
    let mut topo = Topology::new();
    let r = ball.radius;
    let at = |d: Vec3| ball.center + d * r;
    let tolerance = 1e-7;
    let mut faces: Vec<FaceId> = Vec::new();
    let mut wires = Vec::new();
    // Gauss-Bonnet over the sphere face.
    #[allow(clippy::cast_precision_loss)]
    let mut omega = TAU * (2.0 - bites.len() as f64);
    let mut boundary = 0.0;
    let mut volume = 0.0;
    for bite in bites {
        let n = bite.corners.len();
        let mut arcs: Vec<Arc> = Vec::new();
        let corner = |i: usize| {
            // Clockwise about the bite's axis: the face stays on the left.
            #[allow(clippy::cast_precision_loss)]
            let azimuth = bite.phase - TAU * (i % n) as f64 / n as f64;
            bite.direction(bite.corners[i % n], azimuth)
        };
        let apex = bite.frame().0 * bite.apex();
        match n {
            1 => {
                let axis = bite.frame().0;
                let from = corner(0);
                let center = axis * axis.dot(from);
                arcs.push(Arc {
                    center,
                    normal: -axis,
                    radius: (from - center).length(),
                    from,
                    to: from,
                    sweep: TAU,
                });
            }
            2 => {
                for i in 0..2 {
                    let polar = 0.7 * bite.reach();
                    #[allow(clippy::cast_precision_loss)]
                    let azimuth = bite.phase - PI * (i as f64 + 0.5);
                    arcs.push(Arc::through(
                        corner(i),
                        bite.direction(polar, azimuth),
                        corner(i + 1),
                    ));
                }
            }
            _ => {
                for i in 0..n {
                    let (a, b) = (corner(i), corner(i + 1));
                    let normal = (a - apex).cross(b - apex).normalize().unwrap();
                    let center = normal * normal.dot(a);
                    let middle = (a + b) * 0.5 - center;
                    let middle = center + middle.normalize().unwrap() * (a - center).length();
                    arcs.push(Arc::through(a, middle, b));
                }
            }
        }
        for i in 0..arcs.len() {
            let arc = &arcs[i];
            omega -= arc.sweep * arc.center.dot(arc.normal);
            boundary += arc.sweep * arc.radius;
            if arcs.len() > 1 {
                let next = &arcs[(i + 1) % arcs.len()];
                let (a, b) = (arc.tangent(arc.to), next.tangent(arc.to));
                omega -= a.cross(b).dot(arc.to).atan2(a.dot(b));
            }
        }
        // Vertices, arcs as edges, legs down to the apex.
        let corners: Vec<VertexId> = arcs
            .iter()
            .map(|arc| topo.add_vertex(Vertex::new(at(arc.from), tolerance)))
            .collect();
        let mut arc_edges: Vec<Vec<EdgeId>> = Vec::new();
        for (i, arc) in arcs.iter().enumerate() {
            let u = (arc.from - arc.center).normalize().unwrap();
            let circle = Circle3D::with_axes(
                at(arc.center),
                arc.normal,
                arc.radius * r,
                u,
                arc.normal.cross(u),
            )
            .unwrap();
            let mut start = corners[i];
            let mut edges = Vec::new();
            for piece in 0..bite.pieces {
                #[allow(clippy::cast_precision_loss)]
                let angle = |k: usize| arc.sweep * k as f64 / bite.pieces as f64;
                let end = if piece + 1 == bite.pieces {
                    corners[(i + 1) % corners.len()]
                } else {
                    topo.add_vertex(Vertex::new(circle.evaluate(angle(piece + 1)), tolerance))
                };
                let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
                edge.set_trim(Some((angle(piece), angle(piece + 1))));
                edges.push(topo.add_edge(edge));
                start = end;
            }
            arc_edges.push(edges);
        }
        wires.push(
            topo.add_wire(
                Wire::new(
                    arc_edges
                        .iter()
                        .flatten()
                        .map(|&edge| OrientedEdge::new(edge, true))
                        .collect(),
                    true,
                )
                .unwrap(),
            ),
        );
        let legs: Vec<EdgeId> = match n {
            1 => Vec::new(),
            2 => vec![topo.add_edge(Edge::new(corners[0], corners[1], EdgeCurve::Line))],
            _ => {
                let tip = topo.add_vertex(Vertex::new(at(apex), tolerance));
                corners
                    .iter()
                    .map(|&c| topo.add_edge(Edge::new(c, tip, EdgeCurve::Line)))
                    .collect()
            }
        };
        for (i, arc) in arcs.iter().enumerate() {
            let mut uses: Vec<OrientedEdge> = arc_edges[i]
                .iter()
                .rev()
                .map(|&edge| OrientedEdge::new(edge, false))
                .collect();
            match n {
                1 => {}
                2 => uses.push(OrientedEdge::new(legs[0], i == 0)),
                _ => {
                    uses.push(OrientedEdge::new(legs[i], true));
                    uses.push(OrientedEdge::new(legs[(i + 1) % n], false));
                }
            }
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            let outward = -arc.normal;
            let segment = 0.5 * arc.radius * arc.radius * (arc.sweep - arc.sweep.sin());
            let below = if n > 2 {
                0.5 * (arc.to - arc.from).cross(apex - arc.to).dot(arc.normal)
            } else {
                0.0
            };
            volume += outward.dot(arc.center) * (segment + below) / 3.0;
            let d = outward.dot(at(arc.center) - ORIGIN);
            let mut face = Face::new(wire, vec![], FaceSurface::Plane { normal: outward, d });
            face.set_reversed(reversed);
            faces.push(topo.add_face(face));
        }
    }
    let surface = SphericalSurface::with_axis(ball.center, r, ball.axis).unwrap();
    let mut face = Face::new(wires[0], wires[1..].to_vec(), FaceSurface::Sphere(surface));
    face.set_reversed(reversed);
    let sphere = topo.add_face(face);
    faces.push(sphere);
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    volume += omega / 3.0;
    Bitten {
        topo,
        center: ball.center,
        radius: r,
        solid,
        sphere,
        sphere_area: omega * r * r,
        boundary: boundary * r,
        volume: if reversed { -volume } else { volume } * r.powi(3),
    }
}

/// Area of the mesh of the body's sphere faces.
fn sphere_mesh_area(topo: &Topology, solid: SolidId, deflection: f64) -> f64 {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, ANGULAR).unwrap();
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .enumerate()
        .filter(|&(_, face)| is_sphere(topo, face))
        .map(|(i, _)| mesh_area(&mesh, offsets[i] as usize..offsets[i + 1] as usize))
        .sum()
}

fn is_sphere(topo: &Topology, face: FaceId) -> bool {
    matches!(topo.face(face).unwrap().surface(), FaceSurface::Sphere(_))
}

fn mesh_area(mesh: &TriangleMesh, range: std::ops::Range<usize>) -> f64 {
    mesh.indices[range]
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).length()
        })
        .sum()
}

fn volume_about(mesh: &TriangleMesh, center: Point3) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize] - center);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// The solid's mesh closed, manifold, wound outward and of its volume, and
/// the sphere's share of it, in the solid's mesh and on its own, of its area.
///
/// Facets inscribed in a sphere fall short of its area by twice the
/// deflection over the radius, and pass it only beside the boundary, whose
/// chords cut into the bites.
fn check(body: &Bitten, deflection: f64) -> Result<(), String> {
    let audit = audit_display_mesh(&body.topo, body.solid, deflection, ANGULAR);
    let beside = deflection * body.boundary + 1e-9 * body.sphere_area;
    let bounds = body.sphere_area - 2.0 * deflection / body.radius * body.sphere_area - beside
        ..=body.sphere_area + beside;
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(&body.topo, body.solid, deflection, ANGULAR)
            .unwrap();
    // About the ball's centre: about a far origin rounding swamps a small ball.
    let volume = volume_about(&mesh, body.center);
    let shared = sphere_mesh_area(&body.topo, body.solid, deflection);
    let alone = tessellate_with_tolerance(&body.topo, body.sphere, deflection, ANGULAR)
        .map_or(f64::NAN, |mesh| mesh_area(&mesh, 0..mesh.indices.len()));
    if (
        audit.boundary_edges,
        audit.non_manifold_edges,
        audit.inverted,
    ) == (0, 0, 0)
        && (volume - body.volume).abs() <= deflection * audit.area
        && bounds.contains(&shared)
        && bounds.contains(&alone)
    {
        return Ok(());
    }
    Err(format!(
        "area {shared} in the solid, {alone} alone, expected {}; volume {volume}, expected {}: {audit:?}",
        body.sphere_area, body.volume
    ))
}

const DEFLECTIONS: [f64; 3] = [0.05, 0.01, 0.002];

/// A direction off every coordinate axis.
fn aslant() -> Vec3 {
    Vec3::new(0.3, -0.5, 0.8).normalize().unwrap()
}

/// Bites out of one ball, the stored outer wire's first.
fn layouts() -> [(&'static str, Vec<Bite>); 5] {
    let a = aslant();
    let b = (-a + Vec3::new(0.1, 0.2, 0.0)).normalize().unwrap();
    let c = a.cross(Vec3::new(0.0, 0.0, 1.0)).normalize().unwrap();
    let d = a.cross(c);
    [
        (
            "four arcs round a circle",
            vec![Bite::arcs(a, 1.0, 4), Bite::round(b, 0.5)],
        ),
        (
            "a circle round four arcs",
            vec![Bite::round(a, 2.0), Bite::arcs(b, 0.5, 4)],
        ),
        (
            "thirty-two arcs round two",
            vec![
                Bite {
                    axis: a,
                    phase: 0.1,
                    corners: vec![1.2, 1.0, 1.15, 0.95, 1.2, 1.1, 1.0, 1.1],
                    pieces: 4,
                },
                Bite::arcs(b, 0.4, 2),
            ],
        ),
        (
            "six bites",
            vec![
                Bite::arcs(c, 0.6, 5),
                Bite::round(a, 0.4),
                Bite::arcs(b, 0.3, 3),
                Bite::round(d, 0.5),
                Bite::arcs(-c, 0.6, 4),
                Bite::arcs(-d, 0.45, 2),
            ],
        ),
        (
            "all but two small bites",
            vec![Bite::arcs(a, 0.4, 2), Bite::arcs(-a, 0.45, 3)],
        ),
    ]
}

/// Stored axes that put a pole in the first bite, in the second, in the
/// material, beside a loop, and on one.
fn stored_axes(bites: &[Bite]) -> [(&'static str, Vec3); 5] {
    let (first, second) = (&bites[0], &bites[1]);
    [
        ("in the outer wire", first.axis),
        ("in a hole", second.direction(0.5 * second.reach(), 0.2)),
        (
            "in the material",
            second.direction(1.3 * second.reach(), 0.9),
        ),
        (
            "beside the outer wire",
            first.direction(first.corners[0] + 0.01, first.phase + 0.3),
        ),
        (
            "on the outer wire",
            first.direction(first.corners[0], first.phase),
        ),
    ]
}

/// Balls of three sizes, at the origin and far out.
fn placement(k: usize) -> (Point3, f64) {
    let radius = [0.01, 1.0, 100.0][k % 3];
    let center = [ORIGIN, Point3::new(6e3, -7e3, 4e3)][k % 2];
    (center, radius)
}

#[test]
fn holed_faces_mesh_whole_wherever_the_pole_lies() {
    let mut k = 0;
    for (layout, bites) in layouts() {
        for (pole, axis) in stored_axes(&bites) {
            let (center, radius) = placement(k);
            let ball = Ball {
                center,
                radius,
                axis,
            };
            let body = bitten(ball, &bites, k % 4 == 1);
            for relative in DEFLECTIONS {
                let deflection = relative * radius;
                let (found, reached) = test_hooks::counting(|| check(&body, deflection));
                assert!(
                    found.is_ok() && reached > 0,
                    "{layout}, pole {pole}, {ball:?}, deflection {deflection}, reached {reached}: {found:?}"
                );
                assert!(
                    test_hooks::without_fill(|| check(&body, deflection)).is_err(),
                    "{layout}, pole {pole}: sound without the fill"
                );
            }
            k += 1;
        }
    }
}

/// Every size at every place, for one layout and one axis.
#[test]
fn holed_faces_mesh_whole_at_every_scale_and_place() {
    let bites = &layouts()[2].1;
    for k in 0..6 {
        let (center, radius) = placement(k);
        let ball = Ball {
            center,
            radius,
            axis: bites[1].direction(0.7, 0.9),
        };
        for reversed in [false, true] {
            let body = bitten(ball, bites, reversed);
            for relative in DEFLECTIONS {
                let found = check(&body, relative * radius);
                assert!(found.is_ok(), "{ball:?}, {reversed}, {relative}: {found:?}");
            }
        }
    }
}

/// One loop with the face outside it: the fillers for a cap take the side
/// that fits a hemisphere.
#[test]
fn a_ball_with_one_bite_meshes_as_the_ball() {
    for (k, bite) in [
        Bite::arcs(aslant(), 0.8, 4),
        Bite::arcs(aslant(), 0.05, 3),
        Bite::arcs(aslant(), 0.4, 2),
        Bite {
            axis: aslant(),
            phase: 0.1,
            corners: vec![1.3, 1.1, 1.25, 1.0, 1.3, 1.2],
            pieces: 2,
        },
    ]
    .into_iter()
    .enumerate()
    {
        for axis in [
            bite.axis,
            bite.direction(bite.corners[0], bite.phase),
            bite.direction(bite.reach() + 0.3, 1.0),
        ] {
            let (center, radius) = placement(k);
            let ball = Ball {
                center,
                radius,
                axis,
            };
            let body = bitten(ball, std::slice::from_ref(&bite), k % 2 == 1);
            for relative in DEFLECTIONS {
                let found = check(&body, relative * radius);
                assert!(found.is_ok(), "{bite:?}, {ball:?}, {relative}: {found:?}");
            }
        }
    }
}

/// `SplitMix64`.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        #[allow(clippy::cast_precision_loss)]
        let unit = ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64;
        unit
    }

    fn below(&mut self, count: usize) -> usize {
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let k = (self.next() * count as f64) as usize;
        k
    }

    fn direction(&mut self) -> Vec3 {
        let z = 2.0f64.mul_add(self.next(), -1.0);
        let azimuth = TAU * self.next();
        let s = (1.0 - z * z).sqrt();
        Vec3::new(s * azimuth.cos(), s * azimuth.sin(), z)
    }
}

/// Two to six bites clear of each other, some down to 1e-3 rad, some past a
/// hemisphere.
fn random_bites(rng: &mut Rng) -> Vec<Bite> {
    let want = 2 + rng.below(5);
    let mut bites: Vec<Bite> = Vec::new();
    while bites.len() < want {
        let axis = rng.direction();
        let reach = match rng.below(6) {
            0 if bites.is_empty() => 1.9f64.mul_add(rng.next(), 0.5),
            1 => 10f64.powf(2.0f64.mul_add(rng.next(), -3.0)),
            _ => 0.45f64.mul_add(rng.next(), 0.05),
        };
        if bites
            .iter()
            .any(|b| b.axis.dot(axis).clamp(-1.0, 1.0).acos() < 1.15 * (b.reach() + reach) + 0.02)
        {
            continue;
        }
        let count = [1, 1, 2, 3, 4, 5, 8][rng.below(7)];
        bites.push(Bite {
            axis,
            phase: TAU * rng.next(),
            corners: (0..if reach > 0.8 { count.max(4) } else { count })
                .map(|_| reach * 0.25f64.mul_add(-rng.next(), 1.0))
                .collect(),
            pieces: 1 + rng.below(4),
        });
    }
    bites
}

#[test]
fn random_bites_mesh_whole() {
    for seed in 0..60 {
        let mut rng = Rng(seed);
        let bites = random_bites(&mut rng);
        let (center, radius) = placement(rng.below(6));
        let ball = Ball {
            center,
            radius,
            axis: rng.direction(),
        };
        let body = bitten(ball, &bites, rng.below(3) == 0);
        let found = check(&body, DEFLECTIONS[rng.below(3)] * radius);
        assert!(found.is_ok(), "seed {seed}, {ball:?}, {bites:?}: {found:?}");
    }
}

/// A holed patch clear of both poles, which its chart could bound.
#[test]
fn a_holed_patch_clear_of_the_poles_meshes_whole() {
    for toward in [Vec3::new(-0.6, 0.7, 0.1), Vec3::new(1.0, 0.05, -0.1)] {
        let toward = toward.normalize().unwrap();
        for bites in [
            [Bite::round(-toward, 2.3), Bite::arcs(toward, 0.3, 4)],
            [Bite::arcs(-toward, 2.2, 8), Bite::round(toward, 0.25)],
        ] {
            let ball = Ball {
                center: ORIGIN,
                radius: 1.0,
                axis: Vec3::new(0.0, 0.0, 1.0),
            };
            let body = bitten(ball, &bites, false);
            for deflection in DEFLECTIONS {
                let found = check(&body, deflection);
                assert!(found.is_ok(), "{bites:?}, {deflection}: {found:?}");
            }
        }
    }
}

/// Loops that bound no region, and a patch with no room to project from,
/// leave the mesh and the merge map as they were.
#[test]
fn a_declined_fill_leaves_the_mesh_as_it_was() {
    let sphere = SphericalSurface::new(ORIGIN, 1.0).unwrap();
    let ring = |bite: &Bite, reversed: bool| -> Vec<Point3> {
        let mut points: Vec<Point3> = (0..24)
            .map(|i| ORIGIN + bite.direction(bite.reach(), -TAU * f64::from(i) / 24.0))
            .collect();
        if reversed {
            points.reverse();
        }
        points
    };
    let a = Bite::round(aslant(), 0.5);
    let b = Bite::round(-aslant(), 0.5);
    let crossing = Bite::round(a.direction(0.5, 1.0), 0.5);
    let pinhole = Bite::round(aslant(), 1e-7);
    for (what, rings) in [
        (
            "both wound the other way",
            vec![ring(&a, true), ring(&b, true)],
        ),
        (
            "one wound the other way",
            vec![ring(&a, false), ring(&b, true)],
        ),
        ("crossing", vec![ring(&a, false), ring(&crossing, false)]),
        ("no room off the face", vec![ring(&pinhole, false)]),
    ] {
        let mut mesh = TriangleMesh::default();
        let mut map = PointMergeMap::default();
        let mut loops: Vec<Vec<u32>> = Vec::new();
        for points in rings {
            let mut ids = Vec::new();
            for point in points {
                let id = u32::try_from(mesh.positions.len()).unwrap();
                map.insert(point_merge_key(point, MERGE_GRID), id);
                mesh.positions.push(point);
                mesh.normals.push(point - ORIGIN);
                ids.push(id);
            }
            loops.push(ids);
        }
        mesh.indices.extend_from_slice(&[0, 1, 2]);
        let before = (mesh.positions.len(), mesh.normals.len(), map.len());
        assert!(
            !fill_sphere_region_patch(&sphere, &loops, 0.01, ANGULAR, &mut mesh, &mut map),
            "{what}: filled"
        );
        assert_eq!(
            (mesh.positions.len(), mesh.normals.len(), map.len()),
            before,
            "{what}"
        );
        assert_eq!(mesh.indices, [0, 1, 2], "{what}");
    }
}

/// A unit ball turned about `(1, 2, 3)` by `degrees`, so its stored poles lie
/// clear of the tools' axes.
fn turned_ball(topo: &mut Topology, degrees: f64) -> SolidId {
    let ball = make_sphere(topo, 1.0, 24).unwrap();
    let turn = rotation_degrees(Vec3::new(1.0, 2.0, 3.0), degrees, ORIGIN).unwrap();
    transform_solid(topo, ball, &turn).unwrap();
    ball
}

/// A body cut by booleans, and the closed forms of its volume, of the area of
/// its sphere faces and of the length of their boundary.
struct Cut {
    topo: Topology,
    solid: SolidId,
    volume: f64,
    sphere_area: f64,
    boundary: f64,
}

/// Height of the six caps a cube of half width `1 - CAP` leaves of the ball.
const CAP: f64 = 0.2;

/// The ball and that cube, combined.
fn ball_and_cube(op: BooleanOp, degrees: f64) -> Cut {
    let half = 1.0 - CAP;
    let mut topo = Topology::new();
    let ball = turned_ball(&mut topo, degrees);
    let cube = make_box(&mut topo, 2.0 * half, 2.0 * half, 2.0 * half).unwrap();
    transform_solid(&mut topo, cube, &Mat4::translation(-half, -half, -half)).unwrap();
    let solid = boolean(&mut topo, op, cube, ball).unwrap();
    let common = 4.0 / 3.0 * PI - 6.0 * PI * CAP * CAP * (3.0 - CAP) / 3.0;
    Cut {
        topo,
        solid,
        volume: match op {
            BooleanOp::Intersect => common,
            BooleanOp::Cut => (2.0 * half).powi(3) - common,
            BooleanOp::Fuse => unreachable!(),
        },
        sphere_area: 4.0 * PI - 6.0 * TAU * CAP,
        boundary: 6.0 * TAU * (CAP * (2.0 - CAP)).sqrt(),
    }
}

/// The ball drilled through its centre along `z`.
fn drilled_ball(degrees: f64) -> Cut {
    let drill_radius: f64 = 0.3;
    let mut topo = Topology::new();
    let ball = turned_ball(&mut topo, degrees);
    let drill = make_cylinder(&mut topo, drill_radius, 4.0).unwrap();
    transform_solid(&mut topo, drill, &Mat4::translation(0.0, 0.0, -2.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, ball, drill).unwrap();
    let half = drill_radius.mul_add(-drill_radius, 1.0).sqrt();
    Cut {
        topo,
        solid,
        volume: 4.0 / 3.0 * PI * half.powi(3),
        sphere_area: 2.0 * TAU * half,
        boundary: 2.0 * TAU * drill_radius,
    }
}

fn sound_cut(cut: &Cut, deflection: f64) -> bool {
    let area = sphere_mesh_area(&cut.topo, cut.solid, deflection);
    let beside = deflection * cut.boundary;
    audit_display_mesh(&cut.topo, cut.solid, deflection, ANGULAR).sound(deflection, cut.volume)
        && area <= cut.sphere_area + beside
        && area >= cut.sphere_area * (1.0 - 2.0 * deflection) - beside
}

/// A cube hollowed by a turned ball that breaks through its six sides, the
/// ball's halves unified into one reversed face with six holes.
#[test]
fn a_unified_ball_face_with_six_holes_meshes_whole() {
    for degrees in [7.0, 20.0, 75.0] {
        let mut cut = ball_and_cube(BooleanOp::Cut, degrees);
        crate::heal::unify_faces(&mut cut.topo, cut.solid).unwrap();
        let spheres: Vec<FaceId> = solid_faces(&cut.topo, cut.solid)
            .unwrap()
            .into_iter()
            .filter(|&face| is_sphere(&cut.topo, face))
            .collect();
        let [face] = spheres[..] else {
            panic!("{degrees}: {} sphere faces", spheres.len());
        };
        assert_eq!(cut.topo.face(face).unwrap().inner_wires().len(), 5);
        for deflection in DEFLECTIONS {
            assert!(sound_cut(&cut, deflection), "{degrees}, {deflection}");
            assert!(
                !test_hooks::without_fill(|| sound_cut(&cut, deflection)),
                "{degrees}, {deflection}: sound without the fill"
            );
        }
    }
}

/// Halves of a ball with holes in them, whole and cut into by a neighbour's,
/// keep the meshes of the hemisphere and band fillers.
#[test]
fn holed_halves_of_a_ball_never_reach_the_fill() {
    for (what, cut) in [
        ("cube", ball_and_cube(BooleanOp::Intersect, 20.0)),
        ("hollow", ball_and_cube(BooleanOp::Cut, 100.0)),
        ("drilled on the axis", drilled_ball(0.0)),
        ("drilled off the axis", drilled_ball(45.0)),
    ] {
        for deflection in DEFLECTIONS {
            let (sound, reached) = test_hooks::counting(|| sound_cut(&cut, deflection));
            assert!(
                sound && reached == 0,
                "{what}, {deflection}: {sound}, {reached}"
            );
        }
    }
}
