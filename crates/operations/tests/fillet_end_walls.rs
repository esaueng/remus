//! Rounds that end at a corner where walls stand beside them, or across them.
//!
//! The foot of a post standing flush with a drafted plate's side: the round
//! ends square on the post's upright side. The plate's side leans out below
//! it and only touches the round at the plate's top edge, but its plane,
//! carried on above the plate, runs across the round's end; the walking
//! engine's end patch once read that carrier as a wall cutting the round and
//! refused it. Straight posts, with the plate's top a plane and a flat spline
//! as a STEP file writes it, and a quarter-round one, whose foot is an arc.
//!
//! Walls that do cut a round: a pair that meets along a crease, and a wall a
//! hair off the square section of an arc, which once took the arc's own end
//! `5e-4` off its plane.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use remus_math::curves::Circle3D;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::{BlendResult, fillet_cascade, fillet_cascade_mitered, fillet_v2};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::distance::point_to_edge;
use remus_operations::extrude::extrude;
use remus_operations::loft::loft;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::tessellate_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

type Engine = fn(&mut Topology, SolidId, &[EdgeId], f64) -> Result<BlendResult, OperationsError>;
const ENGINES: [(&str, Engine); 3] = [
    ("walking", fillet_v2),
    ("cascade", fillet_cascade),
    ("mitred cascade", fillet_cascade_mitered),
];

fn polygon(topo: &mut Topology, points: &[Point3]) -> FaceId {
    let wire = make_polygon_wire(topo, points, 1e-7).unwrap();
    let normal = (points[1] - points[0])
        .cross(points[2] - points[1])
        .normalize()
        .unwrap();
    let d = normal.dot(points[0] - Point3::new(0.0, 0.0, 0.0));
    topo.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Plane { normal, d },
    ))
}

fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for edge in solid_edges(topo, solid).unwrap() {
        let distance = point_to_edge(topo, p, edge).unwrap().distance;
        if distance < best.0 {
            best = (distance, Some(edge));
        }
    }
    assert!(best.0 < 1e-6, "no edge at {p:?}");
    best.1.unwrap()
}

fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mesh = tessellate_solid(topo, solid, 1e-2).unwrap();
    let mut uses: BTreeMap<(u32, u32), (u32, i32)> = BTreeMap::new();
    for triangle in mesh.indices.chunks(3) {
        for i in 0..3 {
            let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    let open = uses
        .values()
        .filter(|&&(n, turn)| n != 2 || turn != 0)
        .count();
    assert_eq!(open, 0, "{label}: open mesh edges");
}

/// The area between a square corner and its round of radius `r`.
fn spandrel(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r
}

/// A plate 4 high and 30 deep, `0..20` wide at its top and `lean` wider each
/// side at its foot, with a post `0..20 × 0..8 × 0..30` at its front that is
/// `flare` wider each side at `y = 0`.
fn tab_on_plate(topo: &mut Topology, lean: f64, flare: f64) -> SolidId {
    let section = polygon(
        topo,
        &[
            Point3::new(-lean, 0.0, 0.0),
            Point3::new(0.0, 0.0, 4.0),
            Point3::new(20.0, 0.0, 4.0),
            Point3::new(20.0 + lean, 0.0, 0.0),
        ],
    );
    let plate = extrude(topo, section, Vec3::new(0.0, 1.0, 0.0), 30.0).unwrap();
    let plan = polygon(
        topo,
        &[
            Point3::new(-flare, 0.0, 0.0),
            Point3::new(20.0 + flare, 0.0, 0.0),
            Point3::new(20.0, 8.0, 0.0),
            Point3::new(0.0, 8.0, 0.0),
        ],
    );
    let post = extrude(topo, plan, Vec3::new(0.0, 0.0, 1.0), 30.0).unwrap();
    boolean(topo, BooleanOp::Fuse, plate, post).unwrap()
}

/// The plate's top as a STEP file writes a flat patch: a bilinear spline,
/// its sides straight lines with no p-curves.
fn as_bilinear_top(topo: &mut Topology, solid: SolidId) {
    let top = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| match topo.face(f).unwrap().surface() {
            FaceSurface::Plane { normal, d } => {
                normal.z().abs() > 0.99 && (d * normal.z() - 4.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap();
    let face = topo.face(top).unwrap();
    let up = matches!(face.surface(), FaceSurface::Plane { normal, .. } if normal.z() > 0.0);
    let sides: Vec<EdgeId> = topo
        .wire(face.outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .collect();
    let at = |x: f64, y: f64| Point3::new(x, y, 4.0);
    let mut poles = vec![
        vec![at(0.0, 8.0), at(0.0, 30.0)],
        vec![at(20.0, 8.0), at(20.0, 30.0)],
    ];
    if !up {
        poles.reverse();
    }
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let net = NurbsSurface::new(1, 1, knots.clone(), knots, poles, vec![vec![1.0; 2]; 2]).unwrap();
    topo.face_mut(top)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(net));
    for side in sides {
        let uses: Vec<_> = topo
            .pcurves_for_edge(side)
            .into_iter()
            .map(|(face, forward, _)| (face, forward))
            .collect();
        for (face, forward) in uses {
            topo.remove_pcurve_oriented(side, face, forward).unwrap();
        }
        let edge = topo.edge_mut(side).unwrap();
        edge.set_curve(EdgeCurve::Line);
        edge.set_trim(None);
    }
}

/// What a refused round must leave as it was.
fn state(topo: &Topology, solid: SolidId) -> (Vec<FaceId>, Vec<EdgeId>, u64) {
    (
        solid_faces(topo, solid).unwrap(),
        solid_edges(topo, solid).unwrap(),
        mass_properties(topo, solid).unwrap().mass.to_bits(),
    )
}

fn assert_probes(topo: &Topology, solid: SolidId, probes: &[(Point3, bool)], label: &str) {
    for &(p, inside) in probes {
        let got = classify_point(topo, solid, p, 1e-3, 1e-7).unwrap();
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{label}: {p:?}");
    }
}

#[test]
fn a_straight_foot_ends_square_beside_a_drafted_plate_side() {
    let r = 3.0;
    // The last post's sides are not square to its foot either: upright, they
    // hold the round's leg up the post, and stand clear of the round.
    for (lean, flare) in [(0.4, 0.0), (-0.4, 0.0), (3.0, 0.0), (0.4, 1.0)] {
        for bilinear in [false, true] {
            let mut source = Topology::new();
            let part = tab_on_plate(&mut source, lean, flare);
            if bilinear {
                as_bilinear_top(&mut source, part);
            }
            assert_sound(&source, part, "the sharp part");
            assert_sound(&source, part, "the sharp part");
            let before = mass_properties(&source, part).unwrap().mass;
            // The post outside the plate: above it, and beside a plate that
            // narrows towards its foot.
            let beside = if lean < 0.0 { -lean * 4.0 * 8.0 } else { 0.0 };
            let sharp = (20.0 + lean) * 4.0 * 30.0 + 20.0 * 8.0 * 26.0 + beside;
            let sharp = if flare == 0.0 { sharp } else { before };
            assert!((before - sharp).abs() < 1e-8, "{lean}: {before}, {sharp}");
            let foot = edge_at(&source, part, Point3::new(10.0, 8.0, 4.0));
            let want = sharp + spandrel(r) * 20.0;
            if (lean, flare) == (0.4, 0.0) {
                assert!((want - 6_646.628_330_588_46).abs() < 1e-8);
            }
            for (name, engine) in ENGINES {
                let label = format!("lean {lean}, flare {flare}, bilinear {bilinear}, {name}");
                let mut topo = source.clone();
                let solid = engine(&mut topo, part, &[foot], r)
                    .unwrap_or_else(|e| panic!("{label}: {e}"))
                    .solid;
                assert_sound(&topo, solid, &label);
                let got = mass_properties(&topo, solid).unwrap().mass;
                assert!((got - want).abs() < 1e-7, "{label}: {got}, not {want}");
                let mut probes = Vec::new();
                for (x, inside) in [(-0.02, false), (0.02, true), (19.98, true), (20.02, false)] {
                    probes.push((Point3::new(x, 8.5, 4.5), inside));
                    probes.push((Point3::new(x, 10.0, 6.0), false));
                }
                assert_probes(&topo, solid, &probes, &label);
            }
        }
    }
}

/// A quarter of a round post at the corner of a plate drafted on all sides:
/// its foot is an arc that meets both of the post's flat sides squarely. Right
/// or refused.
#[test]
fn an_arc_foot_beside_a_drafted_plate_side_is_right_or_refused() {
    let (big, r) = (8.0, 3.0);
    let mut source = Topology::new();
    let ring = |topo: &mut Topology, out: f64, z: f64| {
        polygon(
            topo,
            &[
                Point3::new(-out, -out, z),
                Point3::new(30.0 + out, -out, z),
                Point3::new(30.0 + out, 30.0 + out, z),
                Point3::new(-out, 30.0 + out, z),
            ],
        )
    };
    let sections = [ring(&mut source, 0.4, 0.0), ring(&mut source, 0.0, 4.0)];
    let plate = loft(&mut source, &sections).unwrap();
    let round = make_cylinder(&mut source, big, 30.0).unwrap();
    let keep = make_box(&mut source, 10.0, 10.0, 30.0).unwrap();
    let post = boolean(&mut source, BooleanOp::Intersect, round, keep).unwrap();
    let part = boolean(&mut source, BooleanOp::Fuse, plate, post).unwrap();
    let before = mass_properties(&source, part).unwrap().mass;
    let plate_volume = 4.0 / 3.0 * (900.0 + 30.8 * 30.8 + 30.0 * 30.8);
    let sharp = plate_volume + PI / 4.0 * big * big * 26.0;
    assert!((before - sharp).abs() < 1e-7, "{before}, {sharp}");
    // Pappus: the spandrel's centroid stands r (5/6 − π/4) / (1 − π/4) off
    // the post's side.
    let out = r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let want = sharp + spandrel(r) * FRAC_PI_2 * (big + out);
    let diagonal = big * FRAC_PI_4.cos();
    let foot = edge_at(&source, part, Point3::new(diagonal, diagonal, 4.0));
    let was = state(&source, part);
    for (name, engine) in ENGINES {
        let mut topo = source.clone();
        let Ok(result) = engine(&mut topo, part, &[foot], r) else {
            assert_eq!(state(&topo, part), was, "{name}");
            continue;
        };
        let solid = result.solid;
        assert_sound(&topo, solid, name);
        let got = mass_properties(&topo, solid).unwrap().mass;
        assert!((got - want).abs() < 1e-6, "{name}: {got}, not {want}");
        assert_probes(
            &topo,
            solid,
            &[
                (Point3::new(-0.02, 8.5, 4.5), false),
                (Point3::new(0.02, 8.5, 4.5), true),
                (Point3::new(8.5, -0.02, 4.5), false),
                (Point3::new(8.5, 0.02, 4.5), true),
                (Point3::new(0.02, 10.0, 6.0), false),
            ],
            name,
        );
    }
}

/// Two walls close the end of a block's top edge, one beside each support,
/// and meet along a crease that stands out of the square section through the
/// corner, or behind it: each holds its own support's leg of a flat end face,
/// and the pair still cuts the round. Right or refused, never ended flat.
#[test]
fn a_round_ending_on_two_creased_walls_is_right_or_refused() {
    let r = 3.0;
    for out in [true, false] {
        let mut source = Topology::new();
        let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        // `x + z <= 30` or `x - z <= 10`, a section swept along y; and
        // `x - y <= 20` or `x + y <= 20`, one swept along z.
        let (low, far) = if out { (30.0, 30.0) } else { (10.0, 10.0) };
        let side = polygon(
            &mut source,
            &[
                at(0.0, 0.0, 0.0),
                at(0.0, 0.0, 10.0),
                at(20.0, 0.0, 10.0),
                at(low, 0.0, 0.0),
            ],
        );
        let side = extrude(&mut source, side, Vec3::new(0.0, 1.0, 0.0), 10.0).unwrap();
        let plan = polygon(
            &mut source,
            &[
                at(0.0, 0.0, 0.0),
                at(20.0, 0.0, 0.0),
                at(far, 10.0, 0.0),
                at(0.0, 10.0, 0.0),
            ],
        );
        let plan = extrude(&mut source, plan, Vec3::new(0.0, 0.0, 1.0), 10.0).unwrap();
        let op = if out {
            BooleanOp::Intersect
        } else {
            BooleanOp::Fuse
        };
        let part = boolean(&mut source, op, side, plan).unwrap();
        assert_sound(&source, part, "the sharp part");
        let before = mass_properties(&source, part).unwrap().mass;
        // The round takes the spandrel off out to the walls, `min(a, b)` past
        // or short of the corner at depths `a` and `b` below the two faces.
        let steps = 400_000;
        let step = r / f64::from(steps);
        let mut lean = 0.0;
        for i in 0..steps {
            let a = (f64::from(i) + 0.5) * step;
            let g = r - (r * r - (r - a) * (r - a)).sqrt();
            lean += step
                * if g <= a {
                    g * g / 2.0
                } else {
                    a * a / 2.0 + a * (g - a)
                };
        }
        let want = before - spandrel(r) * 20.0 - if out { lean } else { -lean };
        let edge = edge_at(&source, part, at(10.0, 0.0, 10.0));
        let was = state(&source, part);
        for (name, engine) in ENGINES {
            let label = format!("crease out {out}, {name}");
            let mut topo = source.clone();
            let Ok(result) = engine(&mut topo, part, &[edge], r) else {
                assert_eq!(state(&topo, part), was, "{label}");
                continue;
            };
            assert_sound(&topo, result.solid, &label);
            let got = mass_properties(&topo, result.solid).unwrap().mass;
            assert!((got - want).abs() < 1e-7, "{label}: {got}, not {want}");
        }
    }
}

/// The farthest any edge of a flat face of `solid` strays from its plane.
fn off_planes(topo: &Topology, solid: SolidId) -> f64 {
    let mut worst = 0.0_f64;
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap();
        let FaceSurface::Plane { normal, d } = face.surface() else {
            continue;
        };
        for used in topo.wire(face.outer_wire()).unwrap().edges() {
            let edge = topo.edge(used.edge()).unwrap();
            let start = topo.vertex(edge.start()).unwrap().point();
            let end = topo.vertex(edge.end()).unwrap().point();
            let (t0, t1) = edge.strict_domain().unwrap();
            for i in 0..=16 {
                let t = t0 + (t1 - t0) * f64::from(i) / 16.0;
                let p = edge.curve().evaluate_with_endpoints(t, start, end);
                worst = worst.max((normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs());
            }
        }
    }
    worst
}

/// A sector's outer arc rounded where both end walls lean a hair off the
/// arc's radii: the round's square end circle stands off them by up to
/// `lean / 2` of its radius, and no wall may carry it there. The mitred
/// cascade ends the round on the walls themselves; the engines that only
/// know the square end refuse.
#[test]
fn an_arc_round_never_ends_off_a_wall_that_leans_a_hair() {
    let (outer, inner, turn, r) = (240.0, 80.0, 1.3, 100.0);
    for lean in [0.0, 1e-7, 1e-5, 1e-4] {
        let mut source = Topology::new();
        let at =
            |radius: f64, angle: f64| Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0);
        let corners = [
            at(outer, 0.0),
            at(outer, turn),
            at(inner, turn - lean),
            at(inner, lean),
        ]
        .map(|p| source.add_vertex(Vertex::new(p, 1e-7)));
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            outer,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut arc = Edge::new(corners[0], corners[1], EdgeCurve::Circle(circle));
        arc.set_trim(Some((0.0, turn)));
        let mut edges = vec![OrientedEdge::new(source.add_edge(arc), true)];
        for i in 1..4 {
            let line = Edge::new(corners[i], corners[(i + 1) % 4], EdgeCurve::Line);
            edges.push(OrientedEdge::new(source.add_edge(line), true));
        }
        let wire = source.add_wire(Wire::new(edges, true).unwrap());
        let section = source.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let part = extrude(&mut source, section, Vec3::new(0.0, 0.0, 1.0), 180.0).unwrap();
        assert_sound(&source, part, "the sharp part");
        let before = mass_properties(&source, part).unwrap().mass;
        // Pappus over the turn, less the slivers the walls lean in by: at a
        // depth `w` inside the arc each stands `lean w / 2` off its radius
        // (to first order), and the spandrel's centroid lies `out` deep.
        let out = r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
        let want = before - spandrel(r) * (turn * (outer - out) - lean * out);
        let top = at(outer, turn / 2.0) + Vec3::new(0.0, 0.0, 180.0);
        let edge = edge_at(&source, part, top);
        let was = state(&source, part);
        for (name, engine) in ENGINES {
            let label = format!("lean {lean:e}, {name}");
            let mut topo = source.clone();
            let solid = match engine(&mut topo, part, &[edge], r) {
                Ok(result) => result.solid,
                Err(e) => {
                    assert!(lean > 0.0 && name != "mitred cascade", "{label}: {e}");
                    assert_eq!(state(&topo, part), was, "{label}");
                    continue;
                }
            };
            assert_sound(&topo, solid, &label);
            let off = off_planes(&topo, solid);
            assert!(off < 1e-9, "{label}: an edge {off:e} off its flat face");
            let got = mass_properties(&topo, solid).unwrap().mass;
            assert!((got - want).abs() < 1e-2, "{label}: {got}, not {want}");
        }
    }
}
