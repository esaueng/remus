//! Display meshes of trimmed sphere faces that hold a pole of their stored
//! frame, or whose loops go round one: balls with bites taken out, their
//! area and volume in closed form (Gauss-Bonnet over the sphere face, circle
//! segments and triangles on the planes).
#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::HashSet;
use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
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
    BodyShells, MERGE_GRID, PointMergeMap, TriangleMesh, is_watertight, point_merge_key,
    tessellate, tessellate_face_of, tessellate_solid, tessellate_solid_for_analysis,
    tessellate_solid_for_boolean, tessellate_solid_grouped_with_tolerance,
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

/// Area of the mesh of the body's sphere faces, and how far its triangles
/// sag from the sphere (see [`sag`]).
fn sphere_mesh(topo: &Topology, solid: SolidId, deflection: f64) -> (f64, f64) {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, ANGULAR).unwrap();
    let mut found: (f64, f64) = (0.0, 0.0);
    for (i, face) in solid_faces(topo, solid).unwrap().into_iter().enumerate() {
        if let FaceSurface::Sphere(sphere) = topo.face(face).unwrap().surface() {
            let range = offsets[i] as usize..offsets[i + 1] as usize;
            found.0 += mesh_area(&mesh, range.clone());
            found.1 = found.1.max(sag(&mesh, range, sphere, deflection));
        }
    }
    found
}

/// How far inside the sphere the triangles reach at most, over `deflection`
/// or, where that is more, over what their own sides on the boundary do.
fn sag(
    mesh: &TriangleMesh,
    range: std::ops::Range<usize>,
    sphere: &SphericalSurface,
    deflection: f64,
) -> f64 {
    let at = |i: u32| mesh.positions[i as usize] - sphere.center();
    let below = |p: Vec3| sphere.radius() - p.length();
    let triangles = || mesh.indices[range.clone()].chunks_exact(3);
    let sides = |t: &[u32]| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])];
    let used: HashSet<(u32, u32)> = triangles().flat_map(sides).collect();
    triangles()
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(at);
            // The nearest point of the plane when the triangle holds it, of a
            // side otherwise.
            let (ab, ac) = (b - a, c - a);
            let normal = ab.cross(ac);
            let area = normal.length_squared();
            let v = -a.cross(ac).dot(normal) / area;
            let w = a.cross(ab).dot(normal) / area;
            let middles = sides(t).map(|(p, q)| ((p, q), below((at(p) + at(q)) * 0.5)));
            let own = middles
                .iter()
                .filter(|&&((p, q), _)| !used.contains(&(q, p)))
                .fold(deflection, |most, &(_, sag)| most.max(sag));
            let most = if v >= 0.0 && w >= 0.0 && v + w <= 1.0 {
                sphere.radius() - normal.dot(a).abs() / area.sqrt()
            } else {
                middles
                    .iter()
                    .fold(0.0_f64, |most, &(_, sag)| most.max(sag))
            };
            most / own
        })
        .fold(0.0, f64::max)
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
/// the sphere's share of it, in the solid's mesh and on its own, of its area
/// and as near the sphere as the deflection, or the shared samples of its own
/// boundary, allow.
///
/// The structured fillers that take some of these faces before the region
/// fill does place their rows by their own rules and may sag a little farther,
/// so in the solid's mesh the sag is held where the region fill was reached.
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
    let ((shared, shared_sag), filled) =
        test_hooks::counting(|| sphere_mesh(&body.topo, body.solid, deflection));
    let FaceSurface::Sphere(sphere) = body.topo.face(body.sphere).unwrap().surface() else {
        unreachable!();
    };
    let (alone, alone_sag) = tessellate_face_of(
        &body.topo,
        &BodyShells::of_solid(body.solid),
        body.sphere,
        deflection,
    )
    .map_or((f64::NAN, f64::NAN), |mesh| {
        let all = 0..mesh.indices.len();
        (
            mesh_area(&mesh, all.clone()),
            sag(&mesh, all, sphere, deflection),
        )
    });
    if (
        audit.boundary_edges,
        audit.non_manifold_edges,
        audit.inverted,
    ) == (0, 0, 0)
        && (volume - body.volume).abs() <= deflection * audit.area
        && bounds.contains(&shared)
        && bounds.contains(&alone)
        && (filled == 0 || shared_sag <= 1.0 + 1e-6)
        && alone_sag <= 1.0 + 1e-6
    {
        return Ok(());
    }
    Err(format!(
        "area {shared} in the solid, {alone} alone, expected {}; volume {volume}, expected {}; sag {shared_sag} and {alone_sag} times the allowed: {audit:?}",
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
                // Declined, the solid's mesh is not made up for by the fill on
                // samples of the face's own: `check` meshes the solid three
                // times and the face once, and each asks for the fill once.
                let (found, reached) =
                    test_hooks::counting(|| test_hooks::without_fill(|| check(&body, deflection)));
                assert!(
                    found.is_err(),
                    "{layout}, pole {pole}: sound without the fill"
                );
                assert!(reached <= 4, "{layout}, pole {pole}: reached {reached}");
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

/// Two round bites with a neck of the sphere between them, narrower than the
/// distance their segments' chart images stand off their arcs.
#[test]
fn a_neck_between_two_bites_meshes_whole() {
    let a = aslant();
    let side = a.cross(Vec3::new(0.0, 0.0, 1.0)).normalize().unwrap();
    for neck in [5e-4_f64, 1e-2, 1e-3, 1e-4, 1e-5] {
        let apart = 0.55 + neck;
        let bites = [
            Bite::round(a, 0.35),
            Bite::round(a * apart.cos() + side * apart.sin(), 0.20),
        ];
        for k in 0..6 {
            let (center, radius) = placement(k);
            let ball = Ball {
                center,
                radius,
                axis: bites[0].direction(0.2, 0.4),
            };
            let body = bitten(ball, &bites, k % 2 == 1);
            for relative in DEFLECTIONS {
                let found = check(&body, relative * radius);
                assert!(found.is_ok(), "{neck}, {ball:?}, {relative}: {found:?}");
            }
        }
    }
}

/// A round bite with twelve round it, each a hair from the next.
#[test]
fn bites_packed_to_a_hair_mesh_whole() {
    for neck in [1e-2, 1e-4, 1e-5] {
        // Twelve equal caps about the corners of an icosahedron.
        let golden = 0.5 * (1.0 + 5.0_f64.sqrt());
        let reach = 0.5
            * (golden / (1.0 + golden * golden).sqrt())
                .acos()
                .mul_add(2.0, -neck);
        let mut bites = Vec::new();
        for (x, y) in [
            (1.0, golden),
            (1.0, -golden),
            (-1.0, golden),
            (-1.0, -golden),
        ] {
            for axis in [
                Vec3::new(0.0, x, y),
                Vec3::new(x, y, 0.0),
                Vec3::new(y, 0.0, x),
            ] {
                bites.push(Bite::round(axis, reach));
            }
        }
        for (k, relative) in [0.05, 0.01, 0.002, 0.1, 0.06].into_iter().enumerate() {
            let (center, radius) = placement(k);
            let ball = Ball {
                center,
                radius,
                axis: aslant(),
            };
            let found = check(&bitten(ball, &bites, false), relative * radius);
            assert!(found.is_ok(), "{neck}, {relative}: {found:?}");
        }
    }
}

/// Six to thirty-five bites of up to 0.23 rad, each 0.1 to 1e-5 rad from one
/// before it.
fn packed_bites(rng: &mut Rng) -> Vec<Bite> {
    let want = 6 + rng.below(30);
    let mut bites: Vec<Bite> = Vec::new();
    for _ in 0..want * 40 {
        if bites.len() >= want {
            break;
        }
        let reach = 0.2_f64.mul_add(rng.next(), 0.03);
        let neck = 10f64.powf(4.0_f64.mul_add(-rng.next(), -1.0));
        let axis = if bites.is_empty() {
            rng.direction()
        } else {
            let to = &bites[rng.below(bites.len())];
            to.direction(to.reach() + reach + neck, TAU * rng.next())
        };
        let apart = |b: &Bite| {
            let along = b.axis.normalize().unwrap().dot(axis);
            along.clamp(-1.0, 1.0).acos() - b.reach() - reach
        };
        if bites.iter().any(|b| apart(b) < 0.999 * neck) {
            continue;
        }
        let mut bite = Bite::round(axis, reach);
        bite.pieces = 1 + rng.below(4);
        if rng.below(3) == 0 {
            bite.corners = vec![reach; 3 + rng.below(6)];
            bite.phase = rng.next();
        }
        bites.push(bite);
    }
    bites
}

/// Coarse rims a hair apart: some of the bent segments cut off no more than
/// one triangle.
#[test]
fn random_packed_bites_mesh_whole() {
    for seed in [300_261_u64, 300_373, 301_165, 5, 17, 29] {
        let mut rng = Rng(seed.wrapping_mul(7_777_777));
        let bites = packed_bites(&mut rng);
        let (center, radius) = placement(rng.below(6));
        let ball = Ball {
            center,
            radius,
            axis: rng.direction(),
        };
        let relative = 10f64.powf(2.5_f64.mul_add(-rng.next(), -1.0));
        let body = bitten(ball, &bites, rng.below(2) == 0);
        let found = check(&body, relative * radius);
        assert!(found.is_ok(), "{seed}, {ball:?}, {relative}: {found:?}");
    }
}

/// The band two nearly parallel planes leave, narrower than a facet: the
/// samples of its rims alone make triangles that sag past the deflection.
#[test]
fn a_band_narrower_than_a_facet_keeps_to_the_deflection() {
    let a = aslant();
    let side = a.cross(Vec3::new(0.0, 0.0, 1.0)).normalize().unwrap();
    for (angle, tilt) in [(1.603_645_32, 0.003_162_28_f64), (1.55, 0.01), (1.62, 1e-3)] {
        let bites = [
            Bite::round(a, 1.5),
            Bite::round(-a * tilt.cos() + side * tilt.sin(), angle),
        ];
        for axis in [Vec3::new(0.0, 0.0, 1.0), a, side] {
            let ball = Ball {
                center: ORIGIN,
                radius: 1.0,
                axis,
            };
            let body = bitten(ball, &bites, false);
            for deflection in [0.05, 0.01, 0.001, 1e-4] {
                let found = check(&body, deflection);
                assert!(
                    found.is_ok(),
                    "{angle}, {tilt}, {axis:?}, {deflection}: {found:?}"
                );
            }
        }
    }
}

/// `count` equal bites spread evenly over the sphere.
fn even_bites(count: u32, angle: f64) -> Vec<Bite> {
    (0..count)
        .map(|i| {
            let z = 1.0 - (2.0 * f64::from(i) + 1.0) / f64::from(count);
            let turn = f64::from(i) * PI * (3.0 - 5.0_f64.sqrt());
            let s = (1.0 - z * z).sqrt();
            Bite::round(Vec3::new(s * turn.cos(), s * turn.sin(), z), angle)
        })
        .collect()
}

/// Telling the face from its holes takes one pass over the triangles, not one
/// over every loop's segments for each of them.
#[test]
fn scaling_many_holes_are_told_from_the_face_in_one_pass() {
    for (count, angle) in [(6, 0.13), (48, 0.13), (200, 0.08)] {
        let ball = Ball {
            center: ORIGIN,
            radius: 100.0,
            axis: aslant(),
        };
        let body = bitten(ball, &even_bites(count, angle), false);
        let (mesh, spent) = test_hooks::spending(|| {
            tessellate_face_of(
                &body.topo,
                &BodyShells::of_solid(body.solid),
                body.sphere,
                0.015,
            )
            .unwrap()
        });
        let facets = mesh.indices.len() / 3;
        assert!(
            facets > 200_000 && spent <= 10 * facets,
            "{count}: {spent} for {facets}"
        );
    }
}

/// Give a body new wires on its old edges, each run the other way, and new
/// faces on them; the old ones stay in the arena.
fn wind_the_other_way(body: &mut Bitten) {
    let mut faces = Vec::new();
    for face in solid_faces(&body.topo, body.solid).unwrap() {
        let data = body.topo.face(face).unwrap().clone();
        let mut turned = Vec::new();
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            let mut uses = body.topo.wire(wire).unwrap().edges().to_vec();
            uses.reverse();
            for use_ in &mut uses {
                *use_ = OrientedEdge::new(use_.edge(), !use_.is_forward());
            }
            turned.push(body.topo.add_wire(Wire::new(uses, true).unwrap()));
        }
        let inner = turned.split_off(1);
        let copy = Face::new(turned[0], inner, data.surface().clone());
        faces.push(body.topo.add_face(copy));
        if face == body.sphere {
            body.sphere = *faces.last().unwrap();
        }
    }
    let shell = body.topo.add_shell(Shell::new(faces).unwrap());
    body.solid = body.topo.add_solid(Solid::new(shell, vec![]));
}

/// The same bodies with every wire run the other way: the face is still the
/// side its neighbours leave it.
#[test]
fn a_shell_that_winds_its_wires_the_other_way_meshes_alike() {
    for bites in [
        // One loop round less than a hemisphere, stored as if round the rest.
        vec![Bite::round(aslant(), 2.0)],
        vec![Bite::arcs(aslant(), 2.2, 6)],
        layouts()[2].1.clone(),
        layouts()[3].1.clone(),
    ] {
        let ball = Ball {
            center: ORIGIN,
            radius: 1.0,
            axis: bites[0].direction(2.6, 0.7),
        };
        let mut body = bitten(ball, &bites, false);
        wind_the_other_way(&mut body);
        for deflection in DEFLECTIONS {
            let found = check(&body, deflection);
            assert!(found.is_ok(), "{bites:?}, {deflection}: {found:?}");
        }
    }
}

/// A loop's edges, each with whether it runs forward.
type Uses = Vec<(EdgeId, bool)>;

/// The boundary of one part of a ball cut in two: the uses its sphere face and
/// its flat ones have of the shared edges, wound with the faces on the left,
/// and the flat faces' outward normals and offsets.
struct Parting {
    sphere: Uses,
    flats: Vec<(Uses, Vec3, f64)>,
}

/// One of the two parts of a cut unit ball, on wires of its own. `left` winds
/// its shell the usual way, faces left of their loops.
fn cut_part(topo: &mut Topology, cut: &Parting, first: bool, left: bool) -> (SolidId, FaceId) {
    part_on(topo, cut, (first, left), None, Flat::Plane)
}

/// [`cut_part`] with its planes stored as `how`, and on the sphere face `round`
/// of another body if one is given.
fn part_on(
    topo: &mut Topology,
    cut: &Parting,
    (first, left): (bool, bool),
    round: Option<FaceId>,
    how: Flat,
) -> (SolidId, FaceId) {
    let mut wire = |uses: &[(EdgeId, bool)]| {
        let along = first == left;
        let mut uses: Vec<OrientedEdge> = uses
            .iter()
            .map(|&(edge, forward)| OrientedEdge::new(edge, forward == along))
            .collect();
        if !along {
            uses.reverse();
        }
        topo.add_wire(Wire::new(uses, true).unwrap())
    };
    let own = wire(&cut.sphere);
    let flats: Vec<_> = cut.flats.iter().map(|flat| wire(&flat.0)).collect();
    let round = round.unwrap_or_else(|| {
        let sphere = SphericalSurface::new(ORIGIN, 1.0).unwrap();
        topo.add_face(Face::new(own, vec![], FaceSurface::Sphere(sphere)))
    });
    let mut faces = vec![round];
    let side = if first { 1.0 } else { -1.0 };
    for (wire, &(_, normal, d)) in flats.into_iter().zip(&cut.flats) {
        let plane = how.surface(normal * side, d * side);
        faces.push(topo.add_face(Face::new(wire, vec![], plane)));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    (topo.add_solid(Solid::new(shell, vec![])), round)
}

/// The arc of the unit sphere's circle `n . x = d` that runs left round `n`
/// from one vertex to another.
fn arc_between(topo: &mut Topology, n: Vec3, d: f64, from: VertexId, to: VertexId) -> EdgeId {
    let [a, b] = [from, to].map(|v| topo.vertex(v).unwrap().point());
    let centre = ORIGIN + n * d;
    let x = (a - centre).normalize().unwrap();
    let radius = (a - centre).length();
    let circle = Circle3D::with_axes(centre, n, radius, x, n.cross(x)).unwrap();
    let turn = (b - centre).dot(n.cross(x)).atan2((b - centre).dot(x));
    let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
    edge.set_trim(Some((0.0, turn.rem_euclid(TAU))));
    topo.add_edge(edge)
}

/// The cap above `z = 0.5`, its rim in four arcs.
fn cut_by_a_plane(topo: &mut Topology) -> Parting {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let r = 0.75_f64.sqrt();
    let corners = [(r, 0.0), (0.0, r), (-r, 0.0), (0.0, -r)]
        .map(|(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.5), 1e-7)));
    let rim = [0, 1, 2, 3].map(|k| arc_between(topo, up, 0.5, corners[k], corners[(k + 1) % 4]));
    Parting {
        sphere: rim.map(|edge| (edge, true)).to_vec(),
        flats: vec![(
            [3, 2, 1, 0].map(|k| (rim[k], false)).to_vec(),
            Vec3::new(0.0, 0.0, -1.0),
            -0.5,
        )],
    }
}

/// The wedge with `x` and `z` over 0.3, its sphere face between two arcs.
fn cut_by_a_corner(topo: &mut Topology) -> Parting {
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let y = 0.82_f64.sqrt();
    let [low, high] = [-y, y].map(|y| topo.add_vertex(Vertex::new(Point3::new(0.3, y, 0.3), 1e-7)));
    let level = arc_between(topo, z, 0.3, low, high);
    let upright = arc_between(topo, x, 0.3, high, low);
    let crease = topo.add_edge(Edge::new(low, high, EdgeCurve::Line));
    Parting {
        sphere: vec![(level, true), (upright, true)],
        flats: vec![
            (vec![(level, false), (crease, true)], -z, -0.3),
            (vec![(upright, false), (crease, false)], -x, -0.3),
        ],
    }
}

/// Which side of its loop a face lies on is told by its own shell, never by
/// another body's faces on the same edges.
#[test]
fn another_body_on_the_same_edges_does_not_turn_a_face() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    for (k, small) in [PI * 0.25 * 2.5 / 3.0, wedge_volume()]
        .into_iter()
        .enumerate()
    {
        for (small_first, small_left, large_left) in [
            (true, false, true),
            (false, false, true),
            (true, true, false),
            (false, true, false),
            (true, true, true),
            (true, false, false),
        ] {
            let mut topo = Topology::new();
            let cut = if k == 0 {
                cut_by_a_plane(&mut topo)
            } else {
                cut_by_a_corner(&mut topo)
            };
            let mut part = |first: bool| {
                let left = if first { small_left } else { large_left };
                let (solid, face) = cut_part(&mut topo, &cut, first, left);
                let volume = if first { small } else { 4.0 * PI / 3.0 - small };
                (solid, face, left, volume, first)
            };
            let parts = [part(small_first), part(!small_first)];
            for (solid, face, left, volume, is_small) in parts {
                let what = format!("cut {k}, {small_first} {small_left} {large_left}, {volume}");
                let body = BodyShells::of_solid(solid);
                assert_eq!(body.winds_left(&topo, face).unwrap(), left, "{what}");
                // A lone loop with less than half the ball on its left is never
                // doubted, other bodies or not: this one meshes as the cap.
                if !is_small && !left {
                    continue;
                }
                for deflection in [0.05, 0.002] {
                    let analysis = tessellate_solid_for_analysis(&topo, solid, deflection, ANGULAR);
                    let meshes = [
                        tessellate_solid(&topo, solid, deflection).unwrap(),
                        analysis.unwrap(),
                        tessellate_solid_for_boolean(&topo, solid, deflection, ANGULAR).unwrap(),
                    ];
                    for (kind, mesh) in meshes.iter().enumerate() {
                        let found = volume_about(mesh, ORIGIN);
                        assert!(
                            is_watertight(mesh) && (found - volume).abs() < 4.0 * PI * deflection,
                            "{what}, {deflection}, mesh {kind}: volume {found}"
                        );
                    }
                }
                // A cap on one plane is read by the plane, and only where its
                // shell winds left; the wedge's arcs by the shell's winding.
                if k == 0 && !left {
                    continue;
                }
                for (x, y, z, in_small) in [
                    (0.62, 0.02, 0.66, true),
                    (0.05, 0.02, -0.9, false),
                    (-0.6, 0.11, 0.1, false),
                    (0.55, -0.3, -0.4, false),
                ] {
                    let at = Point3::new(x, y, z);
                    let found = classify_point(&topo, solid, at, &ClassifyOptions::default());
                    let expected = if in_small == is_small {
                        PointClassification::Inside
                    } else {
                        PointClassification::Outside
                    };
                    assert_eq!(found.unwrap(), expected, "{what}, at {at:?}");
                }
            }
        }
    }
}

/// The volume of the wedge with `x` and `z` over 0.3, slice by slice: a disc's
/// segment past a chord.
fn wedge_volume() -> f64 {
    let steps = 4000;
    let width = (0.91_f64.sqrt() - 0.3) / f64::from(steps);
    (0..steps)
        .map(|k| {
            let x = (f64::from(k) + 0.5).mul_add(width, 0.3);
            let r = (1.0 - x * x).sqrt();
            width * (r * r * (0.3 / r).acos() - 0.3 * (r * r - 0.09).sqrt())
        })
        .sum()
}

/// How a face's plane is stored.
#[derive(Clone, Copy, Debug)]
enum Flat {
    Plane,
    /// A bilinear spline on a parallelogram: exactly a plane.
    Bilinear,
    /// A bilinear spline on a crooked quadrilateral: flat, but no affine map.
    Crooked,
}

impl Flat {
    /// The plane's surface over the unit ball, `u` across `v` along its normal.
    fn surface(self, normal: Vec3, d: f64) -> FaceSurface {
        let far = match self {
            Self::Plane => return FaceSurface::Plane { normal, d },
            Self::Bilinear => 2.0,
            Self::Crooked => 2.5,
        };
        let across = Vec3::new(0.0, 1.0, 0.0);
        let along = normal.cross(across);
        let at = |u: f64, v: f64| ORIGIN + normal * d + across * u + along * v;
        let poles = vec![
            vec![at(-2.0, -2.0), at(-2.0, 2.0)],
            vec![at(2.0, -2.0), at(far, far)],
        ];
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let weights = vec![vec![1.0; 2]; 2];
        let spline = NurbsSurface::new(1, 1, knots.clone(), knots, poles, weights).unwrap();
        FaceSurface::Nurbs(spline)
    }
}

/// A body of one sphere face with others on the wires of `flats`, their planes
/// stored as `how`.
fn restored(topo: &mut Topology, sphere: FaceId, flats: &[FaceId], how: Flat) -> SolidId {
    let mut faces = vec![sphere];
    for &flat in flats {
        let data = topo.face(flat).unwrap().clone();
        let &FaceSurface::Plane { normal, d } = data.surface() else {
            panic!("not a plane");
        };
        let surface = how.surface(normal, d);
        faces.push(topo.add_face(Face::new(data.outer_wire(), vec![], surface)));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// The same sphere face again on its old wires, in no shell.
fn face_again(topo: &mut Topology, face: FaceId) -> FaceId {
    let copy = topo.face(face).unwrap().clone();
    topo.add_face(Face::new(copy.outer_wire(), vec![], copy.surface().clone()))
}

/// Points of the unit ball, and whether they lie in the wedge.
const BALL_POINTS: [(f64, f64, f64, bool); 4] = [
    (0.62, 0.02, 0.66, true),
    (0.05, 0.02, -0.9, false),
    (-0.6, 0.11, 0.1, false),
    (0.55, -0.3, -0.4, false),
];

/// Check a body that is the wedge, or the rest of the ball: its meshes, the
/// points it holds by every classifier, its rays and its distances.
fn assert_part(topo: &Topology, solid: SolidId, is_wedge: bool, what: &str) {
    use crate::classify::classify_points;
    use remus_check::classify::{
        ClassificationCache, ClassifyOptions, PointClassification, PreparedSolid, classify_point,
        solid_ray_distances, surface_point_in_face_of,
    };
    let wedge = wedge_volume();
    let volume = if is_wedge {
        wedge
    } else {
        4.0 * PI / 3.0 - wedge
    };
    for deflection in [0.05, 0.002] {
        for mesh in [
            tessellate_solid(topo, solid, deflection).unwrap(),
            tessellate_solid_for_analysis(topo, solid, deflection, ANGULAR).unwrap(),
        ] {
            let found = volume_about(&mesh, ORIGIN);
            assert!(
                is_watertight(&mesh) && (found - volume).abs() < 4.0 * PI * deflection,
                "{what}, {deflection}: volume {found}"
            );
        }
    }
    let options = ClassifyOptions::default();
    let prepared = PreparedSolid::prepare(topo, solid).unwrap();
    let mut cache = ClassificationCache::new();
    let body = BodyShells::of_solid(solid);
    let round = solid_faces(topo, solid).unwrap()[0];
    for (x, y, z, in_wedge) in BALL_POINTS {
        let at = Point3::new(x, y, z);
        let inside = in_wedge == is_wedge;
        let expected = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        let near = classify_points(topo, solid, &[at], 0.01, 1e-7).unwrap();
        assert_eq!(
            format!("{near:?}"),
            format!("[{expected:?}]"),
            "{what}, robust, at {at:?}"
        );
        for (how, found) in [
            ("one shot", classify_point(topo, solid, at, &options)),
            ("prepared", prepared.classify_point(at, &options)),
            ("cached", cache.classify_point(topo, solid, at, &options)),
        ] {
            assert_eq!(found.unwrap(), expected, "{what}, {how}, at {at:?}");
        }
        // Straight out of the ball from there.
        let out = at - ORIGIN;
        let foot = ORIGIN + out.normalize().unwrap();
        let on_wedge = foot.x() > 0.3 && foot.z() > 0.3;
        assert_eq!(
            surface_point_in_face_of(topo, &body, round, foot).unwrap(),
            on_wedge == is_wedge,
            "{what}, on the sphere at {foot:?}"
        );
        if on_wedge == is_wedge {
            let beyond = ORIGIN + out.normalize().unwrap() * 1.5;
            let found = remus_check::distance::point_to_solid(topo, beyond, solid).unwrap();
            assert!((found.distance - 0.5).abs() < 1e-9, "{what}: {found:?}");
        }
    }
    // Up from inside the wedge: out through the sphere; into it from the rest.
    let start = Point3::new(0.62, 0.02, 0.66);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let hits = solid_ray_distances(topo, solid, &[(start, up)]);
    // Rays do not read a crooked spline plane.
    if let Ok(hits) = hits {
        let height = 0.784_346_862;
        let expected: &[f64] = if is_wedge { &[height - 0.66] } else { &[] };
        assert_eq!(hits[0].len(), expected.len(), "{what}: {hits:?}");
        for (found, expected) in hits[0].iter().zip(expected) {
            assert!((found - expected).abs() < 1e-8, "{what}: {hits:?}");
        }
    }
}

/// A shell that says nothing of its winding, or says the same in splines, does
/// not turn a face it shares with a body that tells.
#[test]
fn a_shell_that_says_nothing_does_not_turn_a_shared_face() {
    for left in [false, true] {
        for other in [
            None,
            Some(Flat::Plane),
            Some(Flat::Bilinear),
            Some(Flat::Crooked),
        ] {
            let mut topo = Topology::new();
            let cut = cut_by_a_corner(&mut topo);
            let (solid, round) = cut_part(&mut topo, &cut, true, left);
            let flats = solid_faces(&topo, solid).unwrap()[1..].to_vec();
            let what = format!("left {left}, beside {other:?}");
            if let Some(how) = other {
                let twin = restored(&mut topo, round, &flats, how);
                assert_part(&topo, twin, true, &format!("{what}, the other"));
            } else {
                topo.add_shell(Shell::new(vec![round]).unwrap());
            }
            let body = BodyShells::of_solid(solid);
            assert_eq!(body.winds_left(&topo, round).unwrap(), left, "{what}");
            assert_part(&topo, solid, true, &what);
        }
    }
}

/// Planes stored as splines tell the side as planes do, with the planes they
/// were made from in the arena and without.
#[test]
fn spline_planes_tell_which_side_a_face_lies_on() {
    for how in [Flat::Bilinear, Flat::Crooked] {
        for (first, left) in [(true, false), (true, true), (false, false), (false, true)] {
            for fresh in [false, true] {
                let mut topo = Topology::new();
                let cut = cut_by_a_corner(&mut topo);
                let what = format!("{how:?}, {first} {left}, fresh {fresh}");
                let solid = if fresh {
                    part_on(&mut topo, &cut, (first, left), None, how).0
                } else {
                    let (old, round) = cut_part(&mut topo, &cut, first, left);
                    let flats = solid_faces(&topo, old).unwrap()[1..].to_vec();
                    let round = face_again(&mut topo, round);
                    restored(&mut topo, round, &flats, how)
                };
                let round = solid_faces(&topo, solid).unwrap()[0];
                let body = BodyShells::of_solid(solid);
                assert_eq!(body.winds_left(&topo, round).unwrap(), left, "{what}");
                // A lone loop with less than half the ball on its left is never
                // doubted in a mesh.
                if first || left {
                    assert_part(&topo, solid, first, &what);
                }
            }
        }
    }
}

/// The two parts of a ball on the one sphere face, wound opposite ways: each
/// is read as itself.
#[test]
fn two_bodies_on_one_face_each_lie_on_their_own_side() {
    for how in [Flat::Plane, Flat::Bilinear, Flat::Crooked] {
        for wedge_first in [true, false] {
            let mut topo = Topology::new();
            let cut = cut_by_a_corner(&mut topo);
            // Wound right, the wedge has its sphere loop as the rest has it
            // wound left.
            let (one, round) = part_on(&mut topo, &cut, (wedge_first, !wedge_first), None, how);
            let (other, same) = part_on(
                &mut topo,
                &cut,
                (!wedge_first, wedge_first),
                Some(round),
                Flat::Plane,
            );
            assert_eq!(round, same);
            for (solid, is_wedge) in [(one, wedge_first), (other, !wedge_first)] {
                let body = BodyShells::of_solid(solid);
                assert_eq!(body.winds_left(&topo, round).unwrap(), !is_wedge);
                assert_part(&topo, solid, is_wedge, &format!("{how:?}, {is_wedge}"));
            }
        }
    }
}

/// Seen along `x`, a unit ball's outline is the circle at `x = 0`. The wedge
/// past `x = 0.3` has none of it, though the one sphere face it shares with the
/// rest of the ball, made first, does on that body's side of its loop.
#[test]
fn a_wedge_that_shares_its_sphere_face_shows_its_own_outline() {
    use crate::projection::project_silhouettes;
    let mut topo = Topology::new();
    let cut = cut_by_a_corner(&mut topo);
    let (rest, round) = part_on(&mut topo, &cut, (false, true), None, Flat::Plane);
    let (wedge, _) = part_on(&mut topo, &cut, (true, false), Some(round), Flat::Plane);
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let outline = |solid: SolidId, along: Vec3| -> f64 {
        let across = if along == x { y } else { x };
        let seen = project_silhouettes(&topo, solid, ORIGIN, along, across, true, 0.005).unwrap();
        seen.visible
            .iter()
            .chain(&seen.hidden)
            .flat_map(|line| line.windows(2))
            .map(|ends| (ends[1] - ends[0]).length())
            .sum()
    };
    assert!(outline(wedge, x) == 0.0, "{}", outline(wedge, x));
    assert!((outline(rest, x) - TAU).abs() < 0.02);
    // Along `y` the arc of the circle at `y = 0` past both cuts, and its rest.
    let arc = 0.3_f64.acos() - 0.3_f64.asin();
    assert!((outline(wedge, y) - arc).abs() < 0.02);
    assert!((outline(rest, y) - (TAU - arc)).abs() < 0.02);
}

/// A sphere face asked about alone is read off a plane on its edges, whatever
/// body that belongs to.
#[test]
fn a_face_asked_about_alone_is_read_off_a_plane_on_its_edges() {
    use remus_check::classify::{PreparedFaceTrim, surface_point_in_face};
    let at = |x: f64, y: f64, z: f64| ORIGIN + Vec3::new(x, y, z).normalize().unwrap();
    for (left, sheet) in [(false, false), (false, true), (true, false), (true, true)] {
        let mut topo = Topology::new();
        let cut = cut_by_a_corner(&mut topo);
        let (_, round) = part_on(&mut topo, &cut, (true, left), None, Flat::Plane);
        let copy = face_again(&mut topo, round);
        if sheet {
            topo.add_shell(Shell::new(vec![copy]).unwrap());
        }
        let trim = PreparedFaceTrim::new(&topo, copy).unwrap();
        for (point, inside) in [
            (at(1.0, 0.0, 1.0), true),
            (at(0.62, 0.02, 0.66), true),
            (at(0.05, 0.02, -0.9), false),
            (at(-0.6, 0.11, 0.1), false),
        ] {
            let found = surface_point_in_face(&topo, copy, point).unwrap();
            assert_eq!(found, inside, "{left} {sheet}, {point:?}");
            assert_eq!(trim.contains(point).unwrap(), inside);
        }
    }
}

/// Remembered ray crossings of a sphere face belong to the side it lies on:
/// the wedge's and the rest's are the same face, number for number.
#[test]
fn remembered_crossings_do_not_cross_over_to_the_other_side() {
    use crate::measure::face_content_digest;
    use crate::query::{
        EdgeConcavity, disable_thread_crossing_memo, enable_thread_crossing_memo,
        solid_edge_relations, solid_edge_relations_subset, thread_crossing_memo_stats,
    };
    /// Leaves no memo behind, whatever fails.
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            disable_thread_crossing_memo();
        }
    }
    let _reset = Reset;
    disable_thread_crossing_memo();
    let (low, high) = (
        Point3::new(0.44, -0.055, 0.46),
        Point3::new(0.52, 0.035, 0.56),
    );
    // The wedge wound right, hollow in the middle.
    let hollow = |topo: &mut Topology, how: Flat, round: Option<(FaceId, Vec<FaceId>)>| {
        let solid = if let Some((round, flats)) = round {
            let round = face_again(topo, round);
            restored(topo, round, &flats, how)
        } else {
            let cut = cut_by_a_corner(topo);
            part_on(topo, &cut, (true, false), None, how).0
        };
        let size = high - low;
        let hole = make_box(topo, size.x(), size.y(), size.z()).unwrap();
        transform_solid(topo, hole, &Mat4::translation(low.x(), low.y(), low.z())).unwrap();
        for face in solid_faces(topo, hole).unwrap() {
            topo.face_mut(face).unwrap().set_reversed(true);
        }
        let outer = topo.solid(solid).unwrap().outer_shell();
        let inner = topo.solid(hole).unwrap().outer_shell();
        topo.add_solid(Solid::new(outer, vec![inner]))
    };
    // The cavity's edge along `y` at its low `x` and `z`.
    let front = |topo: &Topology, solid: SolidId| {
        remus_topology::explorer::solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| {
                let edge = topo.edge(edge).unwrap();
                [edge.start(), edge.end()].iter().all(|&v| {
                    let p = topo.vertex(v).unwrap().point();
                    (p.x() - low.x()).abs() < 1e-9 && (p.z() - low.z()).abs() < 1e-9
                })
            })
            .unwrap()
    };
    let concave = |topo: &Topology, solid: SolidId, what: &str| {
        let edge = front(topo, solid);
        let found = solid_edge_relations_subset(topo, solid, &[edge], Some(0.002)).unwrap();
        assert_eq!(found[0].concavity, EdgeConcavity::Concave, "{what}");
        let angle = found[0].dihedral_angle.unwrap();
        assert!((angle + PI / 2.0).abs() < 1e-9, "{what}: {angle}");
    };

    let mut topo = Topology::new();
    let solid = hollow(&mut topo, Flat::Plane, None);
    let faces = solid_faces(&topo, solid).unwrap();
    let spline = hollow(
        &mut topo,
        Flat::Bilinear,
        Some((faces[0], faces[1..3].to_vec())),
    );
    concave(&topo, solid, "with no memo");
    enable_thread_crossing_memo();
    concave(&topo, spline, "the spline version");
    concave(&topo, solid, "after the spline version");

    // The rest of the ball, wound left, on a sphere face of the same content.
    let mut rest = Topology::new();
    let cut = cut_by_a_corner(&mut rest);
    let (rest_solid, rest_round) = cut_part(&mut rest, &cut, false, true);
    // The very edges and rays, by a cavity in the same place.
    let hole = make_box(&mut rest, 0.08, 0.09, 0.1).unwrap();
    transform_solid(
        &mut rest,
        hole,
        &Mat4::translation(low.x(), low.y(), low.z()),
    )
    .unwrap();
    let outer = rest.solid(rest_solid).unwrap().outer_shell();
    let inner = rest.solid(hole).unwrap().outer_shell();
    let both = rest.add_solid(Solid::new(outer, vec![inner]));
    disable_thread_crossing_memo();
    let fresh = solid_edge_relations(&rest, both, Some(0.002)).unwrap();
    enable_thread_crossing_memo();
    concave(&topo, solid, "with a memo of its own");
    let own = thread_crossing_memo_stats().unwrap();
    let warm = solid_edge_relations(&rest, both, Some(0.002)).unwrap();
    assert!(thread_crossing_memo_stats().unwrap().misses > own.misses);
    assert_eq!(format!("{warm:?}"), format!("{fresh:?}"));
    concave(&topo, solid, "after the rest of the ball");
    // The digest is of the face's own content, which does not tell them apart.
    assert_eq!(
        face_content_digest(&topo, faces[0]).unwrap(),
        face_content_digest(&rest, rest_round).unwrap()
    );
}

/// The union of two unit balls a unit apart along `z`: two sphere faces, and
/// nothing flat to tell which side of their loops they lie on.
fn two_balls() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let [low, high] = [0.0, 1.0].map(|z| {
        let ball = make_sphere(&mut topo, 1.0, 24).unwrap();
        transform_solid(&mut topo, ball, &Mat4::translation(0.0, 0.0, z)).unwrap();
        ball
    });
    let both = boolean(&mut topo, BooleanOp::Fuse, low, high).unwrap();
    let both = crate::heal::unify_faces_with_history_impl(&mut topo, both).map_or(both, |_| both);
    (topo, both)
}

/// Faces of other bodies beside a sphere face: for every arc of its loops the
/// segment of the arc's plane between the arc and its chord, wound to tell that
/// what is beside it lies left of its loops, or right of them.
fn segments_beside(topo: &mut Topology, sphere: FaceId, tell_left: bool) -> Vec<FaceId> {
    let data = topo.face(sphere).unwrap().clone();
    let mut uses = Vec::new();
    for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
        uses.extend_from_slice(topo.wire(wire).unwrap().edges());
    }
    let mut faces = Vec::new();
    for used in uses {
        let edge = topo.edge(used.edge()).unwrap().clone();
        let EdgeCurve::Circle(circle) = edge.curve() else {
            continue;
        };
        let mut boundary = vec![OrientedEdge::new(used.edge(), true)];
        if edge.start() != edge.end() {
            let chord = Edge::new(edge.end(), edge.start(), EdgeCurve::Line);
            boundary.push(OrientedEdge::new(topo.add_edge(chord), true));
        }
        // Along the circle, the segment is on the left looking down the
        // circle's normal.
        let normal = circle.normal() * if tell_left { 1.0 } else { -1.0 };
        let d = normal.dot(circle.center() - ORIGIN);
        let wire = topo.add_wire(Wire::new(boundary, true).unwrap());
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d })));
    }
    faces
}

/// The bits of a mesh, or its refusal.
fn mesh_bits(mesh: Result<TriangleMesh, crate::OperationsError>) -> String {
    use std::hash::{Hash, Hasher};
    let mesh = match mesh {
        Ok(mesh) => mesh,
        Err(refused) => return format!("{refused:?}"),
    };
    let mut hash = std::hash::DefaultHasher::new();
    for p in &mesh.positions {
        [p.x(), p.y(), p.z()].map(f64::to_bits).hash(&mut hash);
    }
    for n in &mesh.normals {
        [n.x(), n.y(), n.z()].map(f64::to_bits).hash(&mut hash);
    }
    mesh.indices.hash(&mut hash);
    let volume = volume_about(&mesh, ORIGIN);
    format!("{volume} {:x}", hash.finish())
}

/// Everything read of a body that depends on which side of its loops a sphere
/// face lies, each with its name. `measured` adds its volume and area, whose
/// meshes are fine.
fn readings(topo: &Topology, solid: SolidId, measured: bool) -> Vec<(String, String)> {
    use crate::distance::solid_boundary_normals;
    use crate::measure::{solid_surface_area, solid_volume};
    use crate::projection::project_silhouettes;
    use crate::section::section;
    use crate::split::split;
    use crate::tessellate::tessellate_solid_for_measurement;
    use remus_check::classify::{ClassificationCache, ClassifyOptions, PreparedSolid};
    use remus_check::classify::{classify_point, solid_ray_distances, surface_point_in_face_of};
    let mut found = Vec::new();
    let mut add = |name: String, reading: String| found.push((name, reading));
    let deflection = 0.02;
    add(
        "display mesh".into(),
        mesh_bits(tessellate_solid(topo, solid, deflection)),
    );
    add(
        "analysis mesh".into(),
        mesh_bits(tessellate_solid_for_analysis(
            topo, solid, deflection, ANGULAR,
        )),
    );
    add(
        "boolean mesh".into(),
        mesh_bits(tessellate_solid_for_boolean(
            topo, solid, deflection, ANGULAR,
        )),
    );
    add(
        "measuring mesh".into(),
        mesh_bits(tessellate_solid_for_measurement(topo, solid, deflection)),
    );
    if measured {
        add(
            "volume".into(),
            format!("{:?}", solid_volume(topo, solid, 0.05)),
        );
        add(
            "area".into(),
            format!("{:?}", solid_surface_area(topo, solid, 0.05)),
        );
    }
    let body = BodyShells::of_solid(solid);
    let faces = solid_faces(topo, solid).unwrap();
    for (k, &face) in faces.iter().enumerate() {
        add(
            format!("mesh of face {k}"),
            mesh_bits(tessellate_face_of(topo, &body, face, deflection)),
        );
        add(
            format!("side of face {k}"),
            format!("{:?}", body.winds_left(topo, face)),
        );
    }
    let options = ClassifyOptions::default();
    let prepared = PreparedSolid::prepare(topo, solid);
    let mut cache = ClassificationCache::new();
    let (across, up) = (Vec3::new(0.31, 0.17, 0.9), Vec3::new(-0.2, 0.93, 0.13));
    for k in 0..12 {
        let turn = f64::from(k) * 2.4;
        let z = f64::from(k).mul_add(2.4 / 11.0, -1.0);
        let r = if k % 3 == 0 { 1.2 } else { 0.35 };
        let at = Point3::new(r * turn.cos(), r * turn.sin(), z);
        add(
            format!("{at:?}, one shot"),
            format!("{:?}", classify_point(topo, solid, at, &options)),
        );
        add(
            format!("{at:?}, prepared"),
            format!(
                "{:?}",
                prepared.as_ref().map(|p| p.classify_point(at, &options))
            ),
        );
        add(
            format!("{at:?}, cached"),
            format!("{:?}", cache.classify_point(topo, solid, at, &options)),
        );
        add(
            format!("{at:?}, distance"),
            format!(
                "{:?}",
                remus_check::distance::point_to_solid(topo, at, solid)
            ),
        );
        add(
            format!("{at:?}, rays"),
            format!(
                "{:?}",
                solid_ray_distances(topo, solid, &[(at, across), (at, up)])
            ),
        );
        for (k, &face) in faces.iter().enumerate() {
            if let FaceSurface::Sphere(sphere) = topo.face(face).unwrap().surface() {
                let foot = sphere.evaluate(turn, (z - 0.2) * 1.1);
                add(
                    format!("{foot:?} in face {k}"),
                    format!("{:?}", surface_point_in_face_of(topo, &body, face, foot)),
                );
            }
        }
    }
    for (k, along) in [across, up].into_iter().enumerate() {
        let x_axis = along.cross(Vec3::new(0.0, 0.0, 1.0));
        let seen = project_silhouettes(topo, solid, ORIGIN, along, x_axis, true, 0.05);
        add(format!("outline {k}"), format!("{seen:?}"));
        add(
            format!("normals {k}"),
            format!(
                "{:?}",
                // Which free edge an open shell is refused for is left open.
                solid_boundary_normals(topo, &[ORIGIN + along], solid).map_err(|_| "refused")
            ),
        );
        let mut topo = topo.clone();
        let cut = section(&mut topo, solid, ORIGIN + along * 0.2, along);
        add(
            format!("section {k}"),
            format!("{:?}", cut.map(|cut| cut.faces.len())),
        );
        let parts = split(&mut topo, solid, ORIGIN + along * 0.2, along);
        add(format!("split {k}"), format!("{:?}", parts.map(|_| ())));
    }
    found
}

/// Bodies of every kind these tests build, each alone in its arena or with what
/// it was made from.
fn bodies_with_sphere_faces() -> Vec<(String, Topology, SolidId)> {
    let mut bodies = Vec::new();
    let (topo, solid) = two_balls();
    bodies.push(("two balls".to_string(), topo, solid));
    for how in [Flat::Plane, Flat::Bilinear, Flat::Crooked] {
        for (first, left) in [(true, false), (true, true), (false, false), (false, true)] {
            for corner in [false, true] {
                let mut topo = Topology::new();
                let cut = if corner {
                    cut_by_a_corner(&mut topo)
                } else {
                    cut_by_a_plane(&mut topo)
                };
                let (solid, _) = part_on(&mut topo, &cut, (first, left), None, how);
                bodies.push((format!("{how:?} {first} {left} {corner}"), topo, solid));
            }
        }
    }
    // A shell that says nothing.
    for corner in [false, true] {
        let mut topo = Topology::new();
        let cut = if corner {
            cut_by_a_corner(&mut topo)
        } else {
            cut_by_a_plane(&mut topo)
        };
        let (_, round) = cut_part(&mut topo, &cut, true, false);
        let round = face_again(&mut topo, round);
        let shell = topo.add_shell(Shell::new(vec![round]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        bodies.push((format!("a lone face {corner}"), topo, solid));
    }
    for (name, bites) in layouts() {
        for (reversed, turned) in [(false, false), (true, false), (false, true)] {
            let ball = Ball {
                center: ORIGIN,
                radius: 1.0,
                axis: aslant(),
            };
            let mut body = bitten(ball, &bites, reversed);
            if turned {
                wind_the_other_way(&mut body);
            }
            bodies.push((format!("{name} {reversed} {turned}"), body.topo, body.solid));
        }
    }
    let cut = ball_and_cube(BooleanOp::Cut, 20.0);
    bodies.push(("hollow cube".to_string(), cut.topo, cut.solid));
    let cut = ball_and_cube(BooleanOp::Intersect, 20.0);
    bodies.push(("ball in a cube".to_string(), cut.topo, cut.solid));
    bodies
}

/// A body is read by its own shells and nothing else: another body on one of its
/// faces, or on its edges only, changes no reading of it by a bit, whichever
/// side that body's faces tell.
#[test]
fn another_body_leaves_every_reading_of_a_body_as_it_was() {
    use crate::measure::volume_memo::solid_content_key;
    let (mut told, mut shared) = (0, 0);
    for (k, (name, topo, solid)) in bodies_with_sphere_faces().into_iter().enumerate() {
        let measured = k % 6 == 0;
        let before = readings(&topo, solid, measured);
        let key = solid_content_key(&topo, solid).unwrap();
        let faces = solid_faces(&topo, solid).unwrap();
        let spheres: Vec<_> = faces.iter().filter(|&&f| is_sphere(&topo, f)).collect();
        for &&sphere in spheres.iter().take(2) {
            for (tell_left, share) in [(true, true), (false, true), (true, false), (false, false)] {
                let mut topo = topo.clone();
                let mut other = segments_beside(&mut topo, sphere, tell_left);
                told += usize::from(!other.is_empty());
                if share {
                    other.insert(0, sphere);
                }
                if !other.is_empty() {
                    let shell = topo.add_shell(Shell::new(other).unwrap());
                    topo.add_solid(Solid::new(shell, vec![]));
                }
                shared += usize::from(share);
                assert!(solid_content_key(&topo, solid).unwrap() == key, "{name}");
                let after = readings(&topo, solid, measured);
                assert_eq!(after.len(), before.len());
                for ((what, after), (_, before)) in after.iter().zip(&before) {
                    assert_eq!(
                        after, before,
                        "{name}, {what}, beside a body that tells {tell_left}, sharing the \
                         face: {share}"
                    );
                }
            }
        }
    }
    assert!(told > 100 && shared > 50, "{told}, {shared}");
}

/// What is read of a sphere face asked about with no body: whether it holds each
/// of a few points of its sphere (`?` where that is refused), and its mesh, as
/// counts of triangles and of open edges.
fn lone_reading(topo: &Topology, face: FaceId) -> String {
    use remus_check::classify::surface_point_in_face;
    let data = topo.face(face).unwrap();
    let FaceSurface::Sphere(sphere) = data.surface() else {
        panic!("not a sphere");
    };
    let held: String = (0..24)
        .map(|k| {
            let z = f64::from(k).mul_add(2.0 / 24.0, -0.97);
            let r = (1.0 - z * z).sqrt();
            let turn = f64::from(k) * 2.4;
            let out = Vec3::new(r * turn.cos(), r * turn.sin(), z);
            let at = sphere.center() + out * sphere.radius();
            surface_point_in_face(topo, face, at).map_or('?', |held| if held { '1' } else { '0' })
        })
        .collect();
    let mesh = tessellate(topo, face, 0.02).map_or_else(
        |_| "refused".to_string(),
        |mesh| {
            let mut sides: HashSet<(u32, u32)> = HashSet::new();
            for t in mesh.indices.chunks_exact(3) {
                for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    if !sides.remove(&(b, a)) {
                        sides.insert((a, b));
                    }
                }
            }
            format!("{} triangles, {} open", mesh.indices.len() / 3, sides.len())
        },
    );
    format!("{held} {mesh}")
}

/// A sphere face asked about with no body reads as it did before a body could
/// be named: `lone_sphere_faces.txt` is what [`lone_reading`] gave at
/// 7ec9801fb, by itself and beside another body on the face.
#[test]
fn lone_sphere_faces_read_as_before_bodies_were_named() {
    use std::fmt::Write as _;
    let mut found = String::new();
    for (name, topo, solid) in bodies_with_sphere_faces() {
        let faces = solid_faces(&topo, solid).unwrap();
        for (k, &face) in faces.iter().enumerate() {
            if !is_sphere(&topo, face) {
                continue;
            }
            writeln!(found, "{name}, face {k}: {}", lone_reading(&topo, face)).unwrap();
            let mut topo = topo.clone();
            let mut other = segments_beside(&mut topo, face, false);
            other.insert(0, face);
            let shell = topo.add_shell(Shell::new(other).unwrap());
            topo.add_solid(Solid::new(shell, vec![]));
            let beside = lone_reading(&topo, face);
            writeln!(found, "{name}, face {k}, beside: {beside}").unwrap();
        }
    }
    let recorded = include_str!("lone_sphere_faces.txt");
    for (found, recorded) in found.lines().zip(recorded.lines()) {
        assert_eq!(found, recorded);
    }
    assert_eq!(found.lines().count(), recorded.lines().count());
}

/// The union of two balls says nothing of its sides, and keeps to the left of
/// its loops when a cap is built on one of its faces.
#[test]
fn a_cap_on_a_face_of_two_balls_leaves_them_whole() {
    let (mut topo, both) = two_balls();
    let faces = solid_faces(&topo, both).unwrap();
    let volume = 2.0 * 4.0 * PI / 3.0 - 5.0 * PI / 12.0;
    let whole = |topo: &Topology, what: &str| {
        for deflection in [0.05, 0.002] {
            let mesh = tessellate_solid(topo, both, deflection).unwrap();
            let found = volume_about(&mesh, ORIGIN);
            assert!(
                is_watertight(&mesh) && (found - volume).abs() < 8.0 * PI * deflection,
                "{what}, {deflection}: {found}"
            );
        }
    };
    whole(&topo, "alone");
    let mut cap = segments_beside(&mut topo, faces[0], false);
    assert!(!cap.is_empty());
    cap.push(faces[0]);
    let shell = topo.add_shell(Shell::new(cap).unwrap());
    topo.add_solid(Solid::new(shell, vec![]));
    whole(&topo, "beside the cap");
}

/// An edit of an unrelated body costs neither the digest of a sphere face nor
/// any reading of the body it is on more in a larger document: a digest reads
/// the face alone, and a body its own shells.
#[cfg(feature = "perf-counters")]
#[test]
fn scaling_an_edit_of_another_body_costs_a_sphere_face_nothing() {
    use crate::classify::classify_points;
    use crate::measure::face_content_digest;
    use remus_check::perf::take_shell_side_steps;
    let steps = |boxes: u32| {
        let mut topo = Topology::new();
        let cut = cut_by_a_corner(&mut topo);
        let (solid, round) = part_on(&mut topo, &cut, (true, false), None, Flat::Plane);
        let brick = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        for k in 1..boxes {
            let other = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            let place = Mat4::translation(3.0 * f64::from(k), 5.0, 0.0);
            transform_solid(&mut topo, other, &place).unwrap();
        }
        let mut digests = 0;
        let mut readings = 0;
        for _ in 0..3 {
            transform_solid(&mut topo, brick, &Mat4::translation(0.0, 0.0, 0.1)).unwrap();
            let _ = take_shell_side_steps();
            face_content_digest(&topo, round).unwrap();
            digests += take_shell_side_steps();
            let at = Point3::new(0.62, 0.02, 0.66);
            tessellate_solid(&topo, solid, 0.02).unwrap();
            classify_points(&topo, solid, &[at], 0.01, 1e-7).unwrap();
            remus_check::distance::point_to_solid(&topo, at, solid).unwrap();
            let (along, across) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
            crate::projection::project_silhouettes(&topo, solid, ORIGIN, along, across, true, 0.05)
                .unwrap();
            readings += take_shell_side_steps();
        }
        (digests, readings)
    };
    let few = steps(10);
    assert!(few.0 == 0 && few.1 > 0, "{few:?}");
    assert_eq!(steps(1000), few);
}

/// The unit block with `side` by `side` hemispheres standing on its top.
#[cfg(feature = "perf-counters")]
fn bossed_block(side: u32) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let step = 1.0 / f64::from(side);
    let radius = 0.37 * step;
    let (mut faces, mut holes) = (Vec::new(), Vec::new());
    for k in 0..side * side {
        let [x, y] = [k % side, k / side].map(|k| (f64::from(k) + 0.5) * step);
        let center = Point3::new(x, y, 1.0);
        let at = topo.add_vertex(Vertex::new(center + Vec3::new(radius, 0.0, 0.0), 1e-7));
        let mut rim = Edge::new(
            at,
            at,
            EdgeCurve::Circle(
                Circle3D::new_with_ref(center, up, radius, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            ),
        );
        rim.set_trim(Some((0.0, TAU)));
        let rim = topo.add_edge(rim);
        let [hole, foot] = [false, true]
            .map(|on| topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, on)], true).unwrap()));
        holes.push(hole);
        let ball = FaceSurface::Sphere(SphericalSurface::new(center, radius).unwrap());
        faces.push(topo.add_face(Face::new(foot, vec![], ball)));
    }
    let mut holes = Some(holes);
    for face in solid_faces(&topo, block).unwrap() {
        let face = topo.face(face).unwrap();
        let (wire, surface) = (face.outer_wire(), face.surface().clone());
        let top = matches!(surface, FaceSurface::Plane { normal, .. } if normal.dot(up) > 0.5);
        let inner = holes.take_if(|_| top).unwrap_or_default();
        faces.push(topo.add_face(Face::new(wire, inner, surface)));
    }
    assert!(holes.is_none());
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid)
}

/// A flat sheet with `n` half discs out of one side, and on each half circle a
/// piece of a ball.
#[cfg(feature = "perf-counters")]
fn scalloped_sheet(n: u32) -> (Topology, Vec<FaceId>) {
    let mut topo = Topology::new();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let mut vertex = |x: f64, y: f64| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7));
    let last = f64::from(4 * n);
    let corners = [(last, 0.0), (0.0, 0.0), (0.0, -2.0), (last, -2.0)].map(|(x, y)| vertex(x, y));
    let feet: Vec<_> = (0..n)
        .rev()
        .map(|k| f64::from(4 * k) + 2.0)
        .map(|x| (x, vertex(x + 1.0, 0.0), vertex(x - 1.0, 0.0)))
        .collect();
    let mut uses = Vec::new();
    let mut faces = Vec::new();
    let mut from = corners[0];
    let mut line = |topo: &mut Topology, from, to| {
        let edge = topo.add_edge(Edge::new(from, to, EdgeCurve::Line));
        uses.push(OrientedEdge::new(edge, true));
    };
    let mut dips = Vec::new();
    for (x, right, left) in feet {
        line(&mut topo, from, right);
        let center = Point3::new(x, 0.0, 0.0);
        // Clockwise about `up` below the side, and over the top of the ball.
        let [dip, over] = [up * -1.0, Vec3::new(0.0, -1.0, 0.0)].map(|axis| {
            let circle =
                Circle3D::new_with_ref(center, axis, 1.0, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let mut edge = Edge::new(right, left, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, PI)));
            topo.add_edge(edge)
        });
        dips.push(dip);
        let piece = vec![OrientedEdge::new(dip, false), OrientedEdge::new(over, true)];
        let piece = topo.add_wire(Wire::new(piece, true).unwrap());
        let ball = FaceSurface::Sphere(SphericalSurface::new(center, 1.0).unwrap());
        faces.push(topo.add_face(Face::new(piece, vec![], ball)));
        from = left;
    }
    for to in [corners[1], corners[2], corners[3], corners[0]] {
        line(&mut topo, from, to);
        from = to;
    }
    for (k, dip) in dips.into_iter().enumerate() {
        uses.insert(2 * k + 1, OrientedEdge::new(dip, true));
    }
    let outline = topo.add_wire(Wire::new(uses, true).unwrap());
    let sheet = FaceSurface::Plane { normal: up, d: 0.0 };
    faces.push(topo.add_face(Face::new(outline, vec![], sheet)));
    (topo, faces)
}

/// The sides of many sphere faces are told off one plane by reading each of its
/// loops once, not once a face: neither when each stands in a hole of its own
/// nor when all lie along its outline.
#[cfg(feature = "perf-counters")]
#[test]
fn scaling_sphere_faces_on_one_plane_are_told_in_one_pass_over_its_loops() {
    use remus_check::classify::{ClassificationCache, ClassifyOptions, PointClassification};
    use remus_check::perf::take_shell_side_steps;
    let bosses = |side: u32| {
        let (topo, solid) = bossed_block(side);
        let _ = take_shell_side_steps();
        let mut cache = ClassificationCache::with_capacity(1);
        let step = 1.0 / f64::from(side);
        for (above, expected) in [
            (0.3_f64, PointClassification::Inside),
            (0.4, PointClassification::Outside),
        ] {
            let at = Point3::new(0.5 * step, 0.5 * step, above.mul_add(step, 1.0));
            let found = cache.classify_point(&topo, solid, at, &ClassifyOptions::default());
            assert_eq!(found.unwrap(), expected, "{side}, {above}");
        }
        take_shell_side_steps()
    };
    let scallops = |n: u32| {
        let (topo, faces) = scalloped_sheet(n);
        let body = BodyShells::of_faces(&faces);
        let _ = take_shell_side_steps();
        for &face in &faces {
            assert!(body.winds_left(&topo, face).unwrap());
        }
        take_shell_side_steps()
    };
    for (what, few, many) in [
        ("in holes", bosses(8), bosses(16)),
        ("along the outline", scallops(64), scallops(256)),
    ] {
        assert!(few > 0 && many <= 5 * few, "{what}: {few} and {many}");
    }
}

/// Loops that bound no region, a patch with no room to project from, and one
/// past the work limit leave the mesh and the merge map as they were.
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
    let within = Bite::round(aslant(), 0.2);
    for (what, rings, deflection) in [
        (
            "one inside another inside a third",
            vec![ring(&b, false), ring(&a, false), ring(&within, false)],
            0.01,
        ),
        (
            "crossing",
            vec![ring(&a, false), ring(&crossing, false)],
            0.01,
        ),
        // Closing over it would hide that the face is wrong.
        (
            "one of two the wrong way round",
            vec![ring(&a, false), ring(&b, true)],
            0.01,
        ),
        ("no room off the face", vec![ring(&pinhole, false)], 0.01),
        (
            "past the work limit",
            vec![ring(&a, false), ring(&b, false)],
            1e-7,
        ),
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
        let (filled, spent) = test_hooks::spending(|| {
            fill_sphere_region_patch(&sphere, &loops, deflection, ANGULAR, &mut mesh, &mut map)
        });
        assert!(!filled, "{what}: filled");
        // Turned away on its area, before anything is looked at.
        assert!(what != "past the work limit" || spent == 0, "{spent}");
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
    let (area, sag) = sphere_mesh(&cut.topo, cut.solid, deflection);
    let beside = deflection * cut.boundary;
    audit_display_mesh(&cut.topo, cut.solid, deflection, ANGULAR).sound(deflection, cut.volume)
        && area <= cut.sphere_area + beside
        && area >= cut.sphere_area * (1.0 - 2.0 * deflection) - beside
        && sag <= 1.0 + 1e-6
}

/// A cube hollowed by a turned ball that breaks through its six sides, the
/// ball's halves merged into one reversed face with six holes. Merged without
/// the validation that would undo it: that check reads the winding of a
/// sphere's loops in longitude and latitude, where a loop round a pole has none.
#[test]
fn a_unified_ball_face_with_six_holes_meshes_whole() {
    for degrees in [7.0, 20.0, 75.0] {
        let mut cut = ball_and_cube(BooleanOp::Cut, degrees);
        crate::heal::unify_faces_with_history_impl(&mut cut.topo, cut.solid).unwrap();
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

/// Every edge of a body made a straight line between its ends, as older STEP
/// exports wrote the rims of a ball's halves.
fn straighten(topo: &mut Topology, solid: SolidId) {
    for edge in solid_edges(topo, solid).unwrap() {
        topo.edge_mut(edge).unwrap().set_curve(EdgeCurve::Line);
    }
}

/// A ball whose halves meet in straight edges keeps the analytic mesh of one
/// whose halves meet in arcs: the edges would cut a flat facet each into both
/// halves, and the fill takes several times the triangles.
#[test]
fn a_whole_ball_with_straight_rims_meshes_as_the_ball() {
    for count in [4, 5, 8, 32] {
        for degrees in [0.0, 75.0] {
            let mesh = |straight: bool| {
                let mut topo = Topology::new();
                let ball = make_sphere(&mut topo, 6.0, count).unwrap();
                let turn = rotation_degrees(Vec3::new(1.0, 2.0, 3.0), degrees, ORIGIN).unwrap();
                transform_solid(&mut topo, ball, &turn).unwrap();
                if straight {
                    straighten(&mut topo, ball);
                }
                let (mesh, reached) =
                    test_hooks::counting(|| tessellate_solid(&topo, ball, 0.0024).unwrap());
                assert_eq!(reached, 0, "{count}, {degrees}, {straight}");
                assert!(is_watertight(&mesh), "{count}, {degrees}, {straight}");
                (mesh.positions, mesh.indices)
            };
            let (arcs, straight) = (mesh(false), mesh(true));
            assert_eq!(arcs.1, straight.1, "{count}, {degrees}");
            let apart = arcs.0.iter().zip(&straight.0);
            assert!(
                arcs.0.len() == straight.0.len()
                    && apart.map(|(&p, &q)| (p - q).length()).fold(0.0, f64::max) < 1e-9,
                "{count}, {degrees}"
            );
        }
    }
}

/// Straight-rimmed balls the analytic grid does not suit stay with the region
/// fill: corners it would not read a full turn from, and a ball so small that
/// the grid's vertices about the poles merge.
#[test]
fn straight_rims_the_analytic_grid_cannot_sweep_mesh_whole() {
    let mut topo = Topology::new();
    let corners = [0.0, 5e-8, TAU / 3.0 + 1e-8, 3.3, 4.3, 5.3];
    let uneven = halves_meeting_at(&mut topo, 6.0, &corners);
    let tiny = make_sphere(&mut topo, 6e-5, 8).unwrap();
    let turn = rotation_degrees(Vec3::new(1.0, 2.0, 3.0), 75.0, ORIGIN).unwrap();
    transform_solid(&mut topo, tiny, &turn).unwrap();
    straighten(&mut topo, tiny);
    for (what, ball, deflection) in [("uneven", uneven, 0.0024), ("tiny", tiny, 2.4e-8)] {
        let mesh = tessellate_solid(&topo, ball, deflection).unwrap();
        assert!(is_watertight(&mesh), "{what}");
    }
}

/// A ball of two halves that meet in straight edges between the corners at
/// these azimuths of its equator.
fn halves_meeting_at(topo: &mut Topology, radius: f64, azimuths: &[f64]) -> SolidId {
    let at = |t: f64| ORIGIN + Vec3::new(t.cos(), t.sin(), 0.0) * radius;
    let corners: Vec<VertexId> = azimuths
        .iter()
        .map(|&t| topo.add_vertex(Vertex::new(at(t), 1e-7)))
        .collect();
    let next = corners.iter().cycle().skip(1);
    let edges: Vec<EdgeId> = corners
        .iter()
        .zip(next)
        .map(|(&from, &to)| topo.add_edge(Edge::new(from, to, EdgeCurve::Line)))
        .collect();
    let sphere = SphericalSurface::new(ORIGIN, radius).unwrap();
    let faces = [true, false].map(|forward| {
        let mut run: Vec<OrientedEdge> = edges
            .iter()
            .map(|&edge| OrientedEdge::new(edge, forward))
            .collect();
        if !forward {
            run.reverse();
        }
        let wire = topo.add_wire(Wire::new(run, true).unwrap());
        topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(sphere.clone())))
    });
    let shell = topo.add_shell(Shell::new(faces.to_vec()).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// A straight edge between points of the sphere sags past a fine deflection
/// however the face beside it is meshed. Its triangles are let off by as much,
/// and the ones beside them step by step less, where refinement used to go on
/// to its limit from every projection point and leave the face, holes and all,
/// to the mesh that ignores holes.
#[test]
fn a_drilled_ball_with_straight_rims_meshes_whole_in_a_few_passes() {
    let (radius, drill_radius) = (6.0, 1.0);
    let across = f64::sqrt(radius * radius - drill_radius * drill_radius);
    let volume = 4.0 / 3.0 * PI * across.powi(3);
    for degrees in [30.0, 60.0] {
        let mut topo = Topology::new();
        let ball = make_sphere(&mut topo, radius, 32).unwrap();
        straighten(&mut topo, ball);
        let drill = make_cylinder(&mut topo, drill_radius, 20.0).unwrap();
        transform_solid(&mut topo, drill, &Mat4::translation(0.0, 0.0, -10.0)).unwrap();
        let turn = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), degrees, ORIGIN).unwrap();
        transform_solid(&mut topo, drill, &turn).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Cut, ball, drill).unwrap();
        for deflection in [0.1, 0.01, 0.0024] {
            let ((audit, passes), faces) = test_hooks::counting(|| {
                test_hooks::refining(|| audit_display_mesh(&topo, solid, deflection, ANGULAR))
            });
            assert!(
                audit.sound(deflection, volume),
                "{degrees}, {deflection}: {audit:?}"
            );
            assert!(
                faces > 0 && passes <= 4 * faces,
                "{degrees}, {deflection}: {passes} passes for {faces} faces"
            );
        }
    }
}

/// Straight rims of few segments and many, round a hemisphere, less and more
/// of the ball, wherever the stored poles lie, alone and beside another.
#[test]
fn bites_with_straight_rims_mesh_whole() {
    let a = aslant();
    for count in [5, 8, 16, 32] {
        for (what, bites) in [
            ("half", vec![Bite::arcs(a, 0.5 * PI, count)]),
            ("most", vec![Bite::arcs(a, 0.7, count)]),
            (
                "two",
                vec![Bite::arcs(a, 0.9, count), Bite::arcs(-a, 0.4, count)],
            ),
        ] {
            for axis in [a, Vec3::new(0.0, 0.0, 1.0), bites[0].direction(1.1, 2.0)] {
                for reversed in [false, true] {
                    let ball = Ball {
                        center: ORIGIN,
                        radius: 1.0,
                        axis,
                    };
                    let mut body = bitten(ball, &bites, reversed);
                    straighten(&mut body.topo, body.solid);
                    for deflection in DEFLECTIONS {
                        let audit = audit_display_mesh(&body.topo, body.solid, deflection, ANGULAR);
                        assert_eq!(
                            (
                                audit.boundary_edges,
                                audit.non_manifold_edges,
                                audit.inverted
                            ),
                            (0, 0, 0),
                            "{what} of {count}, {axis:?}, {reversed}, {deflection}: {audit:?}"
                        );
                    }
                }
            }
        }
    }
}
