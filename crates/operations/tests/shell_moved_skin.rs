//! Shells whose cavity is the solid with every face moved in: solids the
//! construction from offset vertices refuses. A stepped prism open on its
//! tread, rounded pucks, pointed cones, a box open on two faces that share an
//! edge, and a rounded L whose inside corner runs down to a rounded foot.
//!
//! Oracle: closed forms. Every cavity here is a body of the same kind with
//! its sizes changed by the thickness, so the shell holds the difference of
//! the two volumes, and points either side of each wall classify by it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::extrude::extrude;
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::revolve::revolve;
use remus_operations::shell_op::{shell, shell_with_evolution};
use remus_operations::tessellate::{edge_census, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

mod dimpled_box;
use dimpled_box::{dimpled, dimpled_box};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const O: Point3 = Point3::new(0.0, 0.0, 0.0);

/// A planar face through `corners`, `(x, y)` along `u` and `v`, each corner
/// rounded by its radius.
fn outline(topo: &mut Topology, corners: &[[f64; 2]], radii: &[f64], u: Vec3, v: Vec3) -> FaceId {
    let n = corners.len();
    let normal = u.cross(v);
    let at = |p: [f64; 2]| O + u * p[0] + v * p[1];
    // The points where each corner's arc starts and ends, and its circle.
    let rounds: Vec<_> = (0..n)
        .map(|i| {
            let [p, q, r] = [(i + n - 1) % n, i, (i + 1) % n].map(|k| at(corners[k]));
            let into = (q - p).normalize().unwrap();
            let out = (r - q).normalize().unwrap();
            let turn = into.cross(out).dot(normal).atan2(into.dot(out));
            let back = radii[i] * (0.5 * turn.abs()).tan();
            let (a, b) = (q - into * back, q + out * back);
            let axis = normal * turn.signum();
            let circle = (radii[i] > 0.0).then(|| {
                let centre = a + axis.cross(into) * radii[i];
                let from = (a - centre).normalize().unwrap();
                Circle3D::new_with_ref(centre, axis, radii[i], from).unwrap()
            });
            (a, b, circle, turn.abs())
        })
        .collect();
    let mut stops = Vec::new();
    for (a, b, circle, turn) in rounds {
        let from = topo.add_vertex(Vertex::new(a, 1e-7));
        if let Some(circle) = circle {
            stops.push((from, EdgeCurve::Circle(circle), Some((0.0, turn))));
            let to = topo.add_vertex(Vertex::new(b, 1e-7));
            stops.push((to, EdgeCurve::Line, None));
        } else {
            stops.push((from, EdgeCurve::Line, None));
        }
    }
    let uses = (0..stops.len())
        .map(|i| {
            let (from, curve, trim) = stops[i].clone();
            let mut edge = Edge::new(from, stops[(i + 1) % stops.len()].0, curve);
            edge.set_trim(trim);
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal, d: 0.0 },
    ))
}

/// An outline in the plane `y = 0`, turned about `z`.
fn turned(topo: &mut Topology, corners: &[[f64; 2]], radii: &[f64]) -> SolidId {
    let face = outline(topo, corners, radii, X, Z);
    revolve(topo, face, O, Z, TAU).unwrap()
}

/// The planar face with the outward normal `normal` that holds `p`.
fn facing(topo: &Topology, body: SolidId, normal: Vec3, p: Point3) -> FaceId {
    let faces = solid_faces(topo, body).unwrap();
    let found = faces.into_iter().find(|&id| {
        let face = topo.face(id).unwrap();
        let sign = if face.is_reversed() { -1.0 } else { 1.0 };
        matches!(face.surface(), FaceSurface::Plane { normal: n, d }
            if (*n * sign - normal).length() < 1e-9 && ((p - O).dot(*n) - d).abs() < 1e-7)
    });
    found.unwrap()
}

/// Shells the solid and holds the result to `volume`, valid, with a closed
/// mesh and a history that names every face; `probes` are points and whether
/// they lie in the material.
fn hold(
    label: &str,
    topo: &mut Topology,
    source: SolidId,
    thickness: f64,
    open: &[FaceId],
    volume: f64,
    probes: &[(Point3, bool)],
) -> SolidId {
    let (body, evolution) = shell_with_evolution(topo, source, thickness, open)
        .unwrap_or_else(|e| panic!("{label}: {e}"));
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass / volume - 1.0).abs() < 1e-9,
        "{label}: mass {mass} for {volume}"
    );
    let size = volume.cbrt();
    let read = solid_volume(topo, body, 1e-3 * size).unwrap();
    assert!(
        (read / volume - 1.0).abs() < 1e-8,
        "{label}: volume {read} for {volume}"
    );
    let mesh = tessellate_solid(topo, body, 5e-3 * size).unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{label}: mesh"
    );
    for &(p, material) in probes {
        let wanted = if material {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        let found = classify_point(topo, body, p, 1e-3 * size, 1e-9).unwrap();
        assert_eq!(found, wanted, "{label}: {p:?}");
    }
    let faces = solid_faces(topo, body).unwrap();
    assert!(
        evolution.accounts_for_result(faces.iter().map(|f| f.index())),
        "{label}: a result face with no history"
    );
    // Every wall keeps its outer face and has one inside it.
    for face in solid_faces(topo, source).unwrap() {
        let index = face.index();
        if open.contains(&face) {
            assert!(evolution.deleted.contains(&index), "{label}");
        } else {
            assert!(evolution.modified.contains_key(&index), "{label}: {index}");
        }
    }
    body
}

/// A refusal that leaves the source as it was.
fn refused(label: &str, topo: &mut Topology, source: SolidId, thickness: f64, open: &[FaceId]) {
    let before = remus_io::arena_io::serialize_solid(topo, source).unwrap();
    let error = shell(topo, source, thickness, open).expect_err(label);
    assert!(
        matches!(
            error,
            OperationsError::Unsupported { .. } | OperationsError::InvalidInput { .. }
        ),
        "{label}: {error}"
    );
    let after = remus_io::arena_io::serialize_solid(topo, source).unwrap();
    assert_eq!(before, after, "{label}");
}

/// A solid as built, and at `small` and a hundred times the size, turned
/// and moved: the map, and the factor lengths grow by.
fn placements(small: f64) -> [(Mat4, f64); 3] {
    let placed = |s: f64| {
        Mat4::translation(7.0 * s, -4.0 * s, 9.0 * s)
            * Mat4::rotation_x(0.6)
            * Mat4::rotation_z(1.1)
            * Mat4::scale(s, s, s)
    };
    [
        (Mat4::identity(), 1.0),
        (placed(small), small),
        (placed(100.0), 100.0),
    ]
}

/// Builds, places and shells: `open` are outward normals and points of the
/// faces to open, before the placement.
fn hold_placed(
    label: &str,
    build: impl Fn(&mut Topology) -> SolidId,
    thickness: f64,
    open: &[(Vec3, Point3)],
    volume: f64,
    probes: &[(Point3, bool)],
) {
    hold_down_to(0.01, label, build, thickness, open, volume, probes);
}

/// [`hold_placed`] with its smallest size named.
fn hold_down_to(
    small: f64,
    label: &str,
    build: impl Fn(&mut Topology) -> SolidId,
    thickness: f64,
    open: &[(Vec3, Point3)],
    volume: f64,
    probes: &[(Point3, bool)],
) {
    for (map, scale) in placements(small) {
        let label = format!("{label}, scale {scale}");
        let mut topo = Topology::new();
        let source = build(&mut topo);
        let open: Vec<_> = open
            .iter()
            .map(|&(n, p)| facing(&topo, source, n, p))
            .collect();
        transform_solid(&mut topo, source, &map).unwrap();
        let probes: Vec<_> = probes
            .iter()
            .map(|&(p, inside)| (map.mul_point(p), inside))
            .collect();
        hold(
            &label,
            &mut topo,
            source,
            thickness * scale,
            &open,
            volume * scale.powi(3),
            &probes,
        );
    }
}

fn area(corners: &[[f64; 2]]) -> f64 {
    let n = corners.len();
    let twice = |i: usize| {
        let ([a, b], [c, d]) = (corners[i], corners[(i + 1) % n]);
        a.mul_add(d, -(b * c))
    };
    (0..n).map(twice).sum::<f64>() / 2.0
}

/// A step open on its tread, its riser upright or leaning either way: the
/// cavity runs under the upper step, whose wall ends on the opening.
#[test]
fn a_stepped_prism_opens_on_its_tread() {
    let (long, step, low, high, wide, k) = (10.0, 5.0, 3.0_f64, 7.0_f64, 6.0, 0.5);
    for lean in [0.0, 1.0, -1.0] {
        let profile = [
            [0.0, 0.0],
            [long, 0.0],
            [long, low],
            [step, low],
            [step + lean, high],
            [0.0, high],
        ];
        let angle = (high - low).atan2(lean);
        let foot = step - k / angle.sin();
        let head = foot + (high - k - low) / angle.tan();
        let cavity = [
            [k, k],
            [long - k, k],
            [long - k, low],
            [foot, low],
            [head, high - k],
            [k, high - k],
        ];
        let at = |x: f64, z: f64| Point3::new(x, -0.5 * wide, z);
        // At a hundredth of the size the exact cut turns the face under the
        // riser inside out, and the shell is refused.
        hold_down_to(
            0.05,
            &format!("step leaning {lean}"),
            |topo| {
                let face = outline(topo, &profile, &[0.0; 6], X, Z);
                extrude(topo, face, -Y, wide).unwrap()
            },
            k,
            &[(Z, Point3::new(0.0, 0.0, low))],
            area(&profile).mul_add(wide, -(area(&cavity) * (wide - 2.0 * k))),
            &[
                (at(7.0, 2.9), false),
                (at(6.5, 0.4), true),
                (at(9.6, 2.0), true),
                (at(2.0, 6.4), false),
                (at(2.0, 6.6), true),
                (at(foot + 0.1, low + 0.1), true),
                (at(foot - 0.1, low + 0.1), false),
            ],
        );
    }
}

/// The volume of a puck of radius `r` and height `h`, its rims rounded by `q`.
fn puck(r: f64, h: f64, q: f64) -> f64 {
    let a = r - q;
    let rim = q.mul_add(a * a, FRAC_PI_2 * a * q * q) + 2.0 / 3.0 * q.powi(3);
    PI * 2.0f64.mul_add(rim, r * r * (h - 2.0 * q))
}

/// Closed, a puck's cavity keeps a smaller round, or none once the wall is as
/// thick as the round.
#[test]
fn a_rounded_puck_hollows_within_and_past_its_rounds() {
    for k in [0.5_f64, 1.0, 1.4] {
        let round = (1.0 - k).max(0.0);
        let at = |x: f64, z: f64| Point3::new(x * 0.6, x * 0.8, z);
        hold_placed(
            &format!("puck {k}"),
            |topo| {
                let corners = [[0.0, 0.0], [5.0, 0.0], [5.0, 6.0], [0.0, 6.0]];
                turned(topo, &corners, &[0.0, 1.0, 1.0, 0.0])
            },
            k,
            &[],
            puck(5.0, 6.0, 1.0) - puck(5.0 - k, 2.0f64.mul_add(-k, 6.0), round),
            &[
                (at(0.1, 3.0), false),
                (at(5.0 - k - 0.05, 3.0), false),
                (at(5.0 - k + 0.05, 3.0), true),
                (at(1.0, k - 0.05), true),
                (at(1.0, k + 0.05), false),
            ],
        );
    }
}

/// Open on top, the wall runs straight on up past the round there: what is
/// left of the round is the source's, down to nothing where the wall passes it.
#[test]
fn a_rounded_puck_opens_on_its_flat_top() {
    for k in [0.5_f64, 1.0, 1.4] {
        let bore = 5.0 - k;
        // Below the top round the cavity is a puck rounded at its foot alone;
        // beside the round it is as wide as the narrower of bore and source.
        let round = (1.0 - k).max(0.0);
        let a = bore - round;
        let foot = PI
            * (round.mul_add(a * a, FRAC_PI_2 * a * round * round) + 2.0 / 3.0 * round.powi(3)
                - bore * bore * round);
        let straight = PI * bore * bore * (5.0 - k);
        // The round's radius `4 + cos t` at height `5 + sin t`.
        let meets = (bore - 4.0).clamp(0.0, 1.0).acos();
        let primitive = |t: f64| {
            let (s, c) = t.sin_cos();
            // The integral of (4 + cos t)² cos t.
            16.0f64.mul_add(s, 4.0 * (t + s * c)) + s - s.powi(3) / 3.0
        };
        let beside = PI
            * (bore * bore).mul_add(
                meets.sin(),
                if meets < FRAC_PI_2 {
                    primitive(FRAC_PI_2) - primitive(meets)
                } else {
                    0.0
                },
            );
        hold_placed(
            &format!("open puck {k}"),
            |topo| {
                let corners = [[0.0, 0.0], [5.0, 0.0], [5.0, 6.0], [0.0, 6.0]];
                turned(topo, &corners, &[0.0, 1.0, 1.0, 0.0])
            },
            k,
            &[(Z, Point3::new(0.0, 0.0, 6.0))],
            puck(5.0, 6.0, 1.0) - (foot + straight + beside),
            &[
                (Point3::new(1.0, 1.0, 5.9), false),
                (Point3::new(1.0, 1.0, k - 0.05), true),
                (Point3::new(bore + 0.05, 0.0, 3.0), true),
                (Point3::new(bore - 0.05, 0.0, 3.0), false),
            ],
        );
    }
}

/// A pointed cone, closed and open at its base: the apex moves down its axis.
#[test]
fn a_pointed_cone_hollows() {
    let (r, h, k) = (5.0_f64, 7.0_f64, 0.6);
    let cone = |h2: f64| PI * (h2 * r / h).powi(2) * h2 / 3.0;
    let top = h - k * r.hypot(h) / r;
    let build = |topo: &mut Topology| turned(topo, &[[0.0, 0.0], [r, 0.0], [0.0, h]], &[0.0; 3]);
    let tip = [
        (Point3::new(0.0, 1e-3, top - 0.05), false),
        (Point3::new(0.0, 1e-3, top + 0.05), true),
    ];
    hold_placed("closed", build, k, &[], cone(h) - cone(top - k), &tip);
    let base = [(-Z, O)];
    hold_placed("open", build, k, &base, cone(h) - cone(top), &tip);
}

/// Two openings that share an edge, and three round a corner.
#[test]
fn a_box_opens_at_faces_that_share_an_edge() {
    let build = |topo: &mut Topology| make_box(topo, 10.0, 8.0, 6.0).unwrap();
    let top = (Z, Point3::new(0.0, 0.0, 6.0));
    let end = (X, Point3::new(10.0, 0.0, 0.0));
    let back = (Y, Point3::new(0.0, 8.0, 0.0));
    let probes = [
        (Point3::new(9.9, 4.0, 5.9), false),
        (Point3::new(9.9, 4.0, 0.9), true),
        (Point3::new(0.9, 4.0, 5.9), true),
    ];
    let whole = 480.0;
    hold_placed(
        "two",
        build,
        1.0,
        &[top, end],
        whole - 9.0 * 6.0 * 5.0,
        &probes,
    );
    hold_placed(
        "three",
        build,
        1.0,
        &[top, end, back],
        whole - 9.0 * 7.0 * 5.0,
        &probes,
    );
}

/// The volume of a rounded L, `w` by `d` with arms `a` and `b` thick, rounded
/// by `r` at its five outside corners and `q` at the inside one, `h` high and
/// rounded by `rim` all round its foot, by Pappus.
fn rounded_l([w, d, a, b, r, q, h, rim]: [f64; 8]) -> f64 {
    let g = 1.0 - PI / 4.0;
    let flat = g.mul_add(q * q - 5.0 * r * r, w.mul_add(a, b * (d - a)));
    let straight = 2.0 * (w + d) - 10.0 * r - 2.0 * q;
    // The foot's spandrel, and how far its centroid lies from the wall.
    let spandrel = g * rim * rim;
    let near = rim * (1.0 - 1.0 / (6.0 * g));
    let round = FRAC_PI_2 * 5.0f64.mul_add(r - near, q + near);
    flat.mul_add(h, -(spandrel * (straight + round)))
}

/// A rounded L with a round all round its foot, open on top. Its inside
/// corner's torus and wall grow while the others shrink.
#[test]
fn a_rounded_l_keeps_its_wall_round_the_inside_corner() {
    for ([w, d, b, a, r, q, h, rim], k) in [
        (
            [
                32.5671, 34.0725, 14.4853, 15.2365, 4.3101, 4.6825, 17.7650, 3.2637,
            ],
            1.6402,
        ),
        ([30.0, 28.0, 14.0, 14.0, 4.0, 4.0, 17.0, 3.0], 1.5),
    ] {
        let mut topo = Topology::new();
        let corners = [[0.0, 0.0], [w, 0.0], [w, a], [b, a], [b, d], [0.0, d]];
        let face = outline(&mut topo, &corners, &[r, r, r, q, r, r], X, Y);
        let block = extrude(&mut topo, face, Z, h).unwrap();
        let foot = solid_edges(&topo, block)
            .unwrap()
            .into_iter()
            .find(|&id| {
                let edge = topo.edge(id).unwrap();
                [edge.start(), edge.end()].iter().all(|&v| {
                    let p = topo.vertex(v).unwrap().point();
                    p.z().abs() < 1e-9 && p.y().abs() < 1e-9
                })
            })
            .unwrap();
        let source = fillet_cascade(&mut topo, block, &[foot], rim)
            .unwrap()
            .solid;
        let whole = rounded_l([w, d, a, b, r, q, h, rim]);
        let read = solid_volume(&topo, source, 0.01).unwrap();
        assert!((read / whole - 1.0).abs() < 1e-9, "source {read} {whole}");
        let two = 2.0 * k;
        let hollow = rounded_l([
            w - two,
            d - two,
            a - two,
            b - two,
            r - k,
            q + k,
            h - k,
            rim - k,
        ]);
        let top = facing(&topo, source, Z, Point3::new(0.0, 0.0, h));
        // Beside the inside corner, along its diagonal, whose round lies
        // `q (√2 − 1)` from the sharp corner.
        let out = |by: f64| {
            let by = q.mul_add(2.0_f64.sqrt() - 1.0, -by) * 0.5_f64.sqrt();
            Point3::new(b + by, a + by, 0.6 * h)
        };
        let probes = [
            (out(0.05), true),
            (out(k - 0.05), true),
            (out(k + 0.05), false),
            (Point3::new(0.5 * w, 0.5 * a, k - 0.05), true),
            (Point3::new(0.5 * w, 0.5 * a, k + 0.05), false),
        ];
        hold(
            "rounded L",
            &mut topo,
            source,
            k,
            &[top],
            whole - hollow,
            &probes,
        );
    }
}

/// A box with a ball cut from its corner, whose faces meet in arcs off the
/// ball's great circles; past half the box's width nothing is left inside.
#[test]
fn a_box_dimpled_by_a_ball_hollows_until_its_walls_meet() {
    let mut topo = Topology::new();
    let source = dimpled_box(&mut topo);
    let read = solid_volume(&topo, source, 1e-3).unwrap();
    assert!((read / dimpled(0.0, false) - 1.0).abs() < 1e-9, "{read}");
    let centre = Point3::new(1.5, 2.5, -0.5);
    for k in [0.05, 0.1, 0.2, 0.3, 0.4] {
        let toward = (Point3::new(0.5, 0.75, 0.75) - centre).normalize().unwrap();
        let mut probes = vec![(Point3::new(0.5, 0.45, 1.05), false)];
        if k < 0.25 {
            probes.push((centre + toward * (1.5 + k - 0.01), true));
            probes.push((centre + toward * (1.5 + k + 0.01), false));
        }
        hold_placed(
            &format!("dimpled {k}"),
            dimpled_box,
            k,
            &[],
            dimpled(0.0, false) - dimpled(k, false),
            &probes,
        );
    }
    for k in [0.5, 0.6] {
        refused(&format!("dimpled {k}"), &mut topo, source, k, &[]);
    }
}

/// A shell that has no cavity, or whose walls would run into each other or
/// through one, is refused; so is one of a source that is not sound.
#[test]
fn shells_that_cannot_keep_their_wall_are_refused() {
    // Steps too thin for two walls.
    let profile = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 1.0],
        [5.0, 1.0],
        [5.0, 7.0],
        [0.0, 7.0],
    ];
    let mut topo = Topology::new();
    let face = outline(&mut topo, &profile, &[0.0; 6], X, Z);
    let step = extrude(&mut topo, face, -Y, 6.0).unwrap();
    let tread = facing(&topo, step, Z, Point3::new(0.0, 0.0, 1.0));
    for k in [1.0, 2.5, 3.0] {
        refused(&format!("step {k}"), &mut topo, step, k, &[tread]);
    }

    // A cone whose inscribed ball is no larger than the wall.
    let mut topo = Topology::new();
    let cone = turned(&mut topo, &[[0.0, 0.0], [3.0, 0.0], [0.0, 4.0]], &[0.0; 3]);
    for k in [1.5, 2.0] {
        refused(&format!("cone {k}"), &mut topo, cone, k, &[]);
    }

    // A bore that leaves less than two walls beside it.
    let mut topo = Topology::new();
    let stock = make_box(&mut topo, 10.0, 10.0, 4.0).unwrap();
    let drill = make_cylinder(&mut topo, 2.0, 6.0).unwrap();
    transform_solid(&mut topo, drill, &Mat4::translation(7.2, 5.0, -1.0)).unwrap();
    let plate = boolean(&mut topo, BooleanOp::Cut, stock, drill).unwrap();
    let top = facing(&topo, plate, Z, Point3::new(0.0, 0.0, 4.0));
    let end = facing(&topo, plate, -Y, O);
    refused("thin web", &mut topo, plate, 0.5, &[]);
    refused("thin web, open", &mut topo, plate, 0.5, &[top, end]);

    // A face stored a thousandth off its edges.
    let mut topo = Topology::new();
    let cone = turned(&mut topo, &[[0.0, 0.0], [5.0, 0.0], [0.0, 7.0]], &[0.0; 3]);
    let base = facing(&topo, cone, -Z, O);
    let sign = if topo.face(base).unwrap().is_reversed() {
        1.0
    } else {
        -1.0
    };
    topo.face_mut(base)
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: Z * sign,
            d: 1e-3,
        });
    refused("unsound cone", &mut topo, cone, 0.6, &[]);
}

/// The volume of a body turned about `z`, waisted halfway up: `half` its
/// height, `waist` the radius its flanks would meet at, `slope` their run,
/// the waist rounded by `round`.
fn waisted(half: f64, waist: f64, slope: f64, round: f64) -> f64 {
    let angle = slope.atan();
    let centre = waist + round / angle.cos();
    let s = round * angle.sin();
    let chord = round * angle.cos();
    let arc = (centre * centre + round * round).mul_add(s, -(s.powi(3) / 3.0))
        - centre * s.mul_add(chord, round * round * angle);
    let (a, b) = (slope.mul_add(s, waist), slope.mul_add(half, waist));
    let flank = (half - s) * (a * a + a * b + b * b) / 3.0;
    2.0 * PI * (arc + flank)
}

/// A hole beside the waist of a body whose flanks are cones, sharp at the
/// waist or rounded by a torus. The cavity's hole wall passes the waist by
/// `gap` thicknesses, or crosses it: then the skin cuts through itself and
/// the shell is refused, however little it does.
#[test]
fn a_waist_beside_a_hole_is_cleared_or_refused() {
    let (r, h, t, hole) = (8.0, 12.0, 0.5, 1.0);
    let slope = 0.5_f64;
    let slant = slope.atan().cos();
    for (name, q) in [("cones", 0.0), ("torus", 2.0)] {
        let corners = [[0.0, 0.0], [r, 0.0], [r - 3.0, h / 2.0], [r, h], [0.0, h]];
        let inner = (r - 3.0) + q * (1.0 / slant - 1.0) - if q > 0.0 { t } else { t / slant };
        for phi in [0.0, 0.4, 2.2] {
            for gap in [-0.3, -0.03, -1e-3, -1e-5, 1e-5, 0.03] {
                let label = format!("{name}, turned {phi}, gap {gap}");
                let x = inner - gap * t - hole - t;
                let mut topo = Topology::new();
                let body = turned(&mut topo, &corners, &[0.0, 0.0, q, 0.0, 0.0]);
                let tool = make_cylinder(&mut topo, hole, h + 2.0).unwrap();
                let place = Mat4::rotation_z(phi) * Mat4::translation(x, 0.0, -1.0);
                transform_solid(&mut topo, tool, &place).unwrap();
                let source = boolean(&mut topo, BooleanOp::Cut, body, tool).unwrap();
                if gap < 0.0 {
                    refused(&label, &mut topo, source, t, &[]);
                    continue;
                }
                let outer = waisted(h / 2.0, r - 3.0, slope, q) - PI * hole * hole * h;
                let round = if q > 0.0 { q + t } else { 0.0 };
                let cavity = waisted(h / 2.0 - t, r - 3.0 - t / slant, slope, round)
                    - PI * (hole + t).powi(2) * (h - 2.0 * t);
                let at = |x: f64, z: f64| Point3::new(x * phi.cos(), x * phi.sin(), z);
                hold(
                    &label,
                    &mut topo,
                    source,
                    t,
                    &[],
                    outer - cavity,
                    &[
                        (at(x, 6.0), false),
                        (at(x + hole + 0.5 * t, 6.0), true),
                        (at(x - hole - 0.5 * t, 6.0), true),
                        (at(x - hole - 1.5 * t, 6.0), false),
                        (at(6.5, 1.0), false),
                        (at(6.5, 0.4), true),
                    ],
                );
            }
        }
    }
}

/// A square pocket cut across an L's inside round, one of its walls meeting
/// a face of the L just beside the round: 0.0076 of that face is left between
/// them. Moved in by 0.845 the two ends of that edge pass each other, and the
/// face it bounds would cross itself, with a wall 0.175 too thin.
#[test]
fn an_edge_whose_ends_pass_each_other_is_refused() {
    let (w, d, h) = (
        9.316_850_499_502_378,
        7.295_119_191_607_287,
        7.461_763_805_368_43,
    );
    let (a, b, q) = (
        3.671_183_809_189_938,
        3.114_580_771_221_09,
        0.896_499_954_394_810_6,
    );
    let side = 2.0 * 0.819_689_394_652_528_7;
    let place = Mat4::translation(
        3.990_500_747_473_462,
        4.169_994_694_940_108,
        3.291_205_818_681_882,
    ) * Mat4::rotation_z(5.218_345_465_631_859);
    let mut topo = Topology::new();
    let corners = [[0.0, 0.0], [w, 0.0], [w, b], [a, b], [a, d], [0.0, d]];
    let face = outline(&mut topo, &corners, &[0.0, 0.0, 0.0, q, 0.0, 0.0], X, Y);
    let body = extrude(&mut topo, face, Z, h).unwrap();
    let tool = make_box(&mut topo, side, side, h + 2.0).unwrap();
    transform_solid(&mut topo, tool, &place).unwrap();
    let source = boolean(&mut topo, BooleanOp::Cut, body, tool).unwrap();
    refused("pocket", &mut topo, source, 0.845_070_715_988_526_9, &[]);
}
