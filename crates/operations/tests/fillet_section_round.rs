//! Rounds whose section never changes, where the ball leaves a face it
//! started on: along straight edges of prisms and round whole circles of
//! turned parts (conformance families `onto-an-earlier-round`,
//! `rides-a-rim-along-its-edge`, `round-swallowing-a-tiny-face`,
//! `every-edge-of-a-curved-solid`, `turned-rim-on-a-sphere-spheroid-or-torus`
//! and `analytic-pairs-off-axis`).
//!
//! Every part is an outline of lines and arcs, extruded or turned, and every
//! result is another such outline worked out by hand below. The oracle knows
//! nothing of how the round is built: the volume is the outline's by Green's
//! theorem (Pappus for a turned one), and material is probed against the
//! outline by winding.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::distance::point_to_edge;
use remus_operations::extrude::extrude;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder, make_torus};
use remus_operations::revolve::revolve;
use remus_operations::tessellate::tessellate_solid;
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{face_wires, solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::topology::live_state;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

type P = (f64, f64);

#[derive(Clone, Copy, Debug)]
enum Seg {
    Line(P, P),
    Arc {
        c: P,
        r: f64,
        start: f64,
        sweep: f64,
    },
}

fn on(c: P, r: f64, t: f64) -> P {
    (r.mul_add(t.cos(), c.0), r.mul_add(t.sin(), c.1))
}

fn angle(c: P, p: P) -> f64 {
    (p.1 - c.1).atan2(p.0 - c.0)
}

impl Seg {
    fn at(&self, f: f64) -> P {
        match *self {
            Self::Line(a, b) => (f.mul_add(b.0 - a.0, a.0), f.mul_add(b.1 - a.1, a.1)),
            Self::Arc { c, r, start, sweep } => on(c, r, f.mul_add(sweep, start)),
        }
    }

    fn scaled(&self, s: f64) -> Self {
        let by = |p: P| (p.0 * s, p.1 * s);
        match *self {
            Self::Line(a, b) => Self::Line(by(a), by(b)),
            Self::Arc { c, r, start, sweep } => Self::Arc {
                c: by(c),
                r: r * s,
                start,
                sweep,
            },
        }
    }

    /// `∫ (x dy − y dx) / 2`.
    fn area(&self) -> f64 {
        match *self {
            Self::Line(a, b) => 0.5 * a.0.mul_add(b.1, -(b.0 * a.1)),
            Self::Arc { c, r, start, sweep } => {
                let end = start + sweep;
                0.5 * (r * r).mul_add(
                    sweep,
                    r * c
                        .0
                        .mul_add(end.sin() - start.sin(), -(c.1 * (end.cos() - start.cos()))),
                )
            }
        }
    }

    /// `π ∫ x² dy`, the volume turned about the `y` axis.
    fn turned(&self) -> f64 {
        match *self {
            Self::Line(a, b) => PI * (b.1 - a.1) * (a.0 * a.0 + a.0 * b.0 + b.0 * b.0) / 3.0,
            Self::Arc { c, r, start, sweep } => {
                // (c + r cos t)² r cos t, term by term.
                let f = |t: f64| {
                    let (s, k) = t.sin_cos();
                    let one = c.0 * c.0 * s;
                    let two = c.0 * r * (t + s * k);
                    let three = r * r * (s - s * s * s / 3.0);
                    r * (one + two + three)
                };
                PI * (f(start + sweep) - f(start))
            }
        }
    }
}

/// The arc about `c` from `a` to `b`, the short way.
fn arc(c: P, a: P, b: P) -> Seg {
    let start = angle(c, a);
    let turn = (angle(c, b) - start + PI).rem_euclid(TAU) - PI;
    Seg::Arc {
        c,
        r: (a.0 - c.0).hypot(a.1 - c.1),
        start,
        sweep: turn,
    }
}

fn line(a: P, b: P) -> Seg {
    Seg::Line(a, b)
}

/// The outline through `corners`, straight between them.
fn polygon(corners: &[P]) -> Vec<Seg> {
    (0..corners.len())
        .map(|i| line(corners[i], corners[(i + 1) % corners.len()]))
        .collect()
}

/// The point `r` from `c` toward `to`.
fn toward(c: P, r: f64, to: P) -> P {
    on(c, r, angle(c, to))
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// The outline in `z = 0`, `HEIGHT` high.
    Prism,
    /// The outline in the half plane `x ≥ 0`, turned about the `y` axis (the
    /// part's `z`).
    Turned,
}

const HEIGHT: f64 = 3.0;

struct Case {
    name: &'static str,
    kind: Kind,
    /// Counter-clockwise; further loops are holes, clockwise.
    before: Vec<Vec<Seg>>,
    picks: Vec<P>,
    radius: f64,
    after: Vec<Vec<Seg>>,
}

impl Case {
    fn volume(&self, loops: &[Vec<Seg>], scale: f64) -> f64 {
        let sum: f64 = loops
            .iter()
            .flatten()
            .map(|seg| match self.kind {
                Kind::Prism => seg.area() * HEIGHT,
                Kind::Turned => seg.turned(),
            })
            .sum();
        sum * scale.powi(3)
    }
}

fn wire(topo: &mut Topology, segs: &[Seg], kind: Kind) -> WireId {
    let place = |p: P| match kind {
        Kind::Prism => Point3::new(p.0, p.1, 0.0),
        Kind::Turned => Point3::new(p.0, 0.0, p.1),
    };
    let vertices: Vec<_> = segs
        .iter()
        .map(|seg| topo.add_vertex(Vertex::new(place(seg.at(0.0)), 1e-7)))
        .collect();
    let normal = match kind {
        Kind::Prism => Vec3::new(0.0, 0.0, 1.0),
        Kind::Turned => Vec3::new(0.0, -1.0, 0.0),
    };
    let uses = segs
        .iter()
        .enumerate()
        .map(|(i, seg)| {
            let (a, b) = (vertices[i], vertices[(i + 1) % segs.len()]);
            let edge = match *seg {
                Seg::Line(..) => Edge::new(a, b, EdgeCurve::Line),
                Seg::Arc { c, r, start, sweep } => {
                    let from = place(on(c, r, start)) - place(c);
                    let turn = if sweep > 0.0 { normal } else { -normal };
                    let circle = Circle3D::new_with_ref(place(c), turn, r, from).unwrap();
                    let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle));
                    edge.set_trim(Some((0.0, sweep.abs())));
                    edge
                }
            };
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    topo.add_wire(Wire::new(uses, true).unwrap())
}

fn built(topo: &mut Topology, loops: &[Vec<Seg>], kind: Kind, scale: f64) -> SolidId {
    let mut wires: Vec<WireId> = loops
        .iter()
        .map(|segs| {
            let segs: Vec<Seg> = segs.iter().map(|seg| seg.scaled(scale)).collect();
            wire(topo, &segs, kind)
        })
        .collect();
    let outer = wires.remove(0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    match kind {
        Kind::Prism => {
            let plane = FaceSurface::Plane { normal: up, d: 0.0 };
            let face = topo.add_face(Face::new(outer, wires, plane));
            extrude(topo, face, up, HEIGHT * scale).unwrap()
        }
        Kind::Turned => {
            let normal = Vec3::new(0.0, -1.0, 0.0);
            let plane = FaceSurface::Plane { normal, d: 0.0 };
            let face = topo.add_face(Face::new(outer, wires, plane));
            revolve(topo, face, Point3::new(0.0, 0.0, 0.0), up, TAU).unwrap()
        }
    }
}

/// `p` of the outline as a point of the part: part of the way up a prism, or
/// `turn` round a turned part.
fn lifted(kind: Kind, p: P, scale: f64, up: f64, turn: f64) -> Point3 {
    match kind {
        Kind::Prism => Point3::new(p.0 * scale, p.1 * scale, up * HEIGHT * scale),
        Kind::Turned => Point3::new(
            p.0 * scale * turn.cos(),
            p.0 * scale * turn.sin(),
            p.1 * scale,
        ),
    }
}

fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for edge in solid_edges(topo, solid).unwrap() {
        let distance = point_to_edge(topo, p, edge).unwrap().distance;
        if distance < best.0 {
            best = (distance, Some(edge));
        }
    }
    best.1.unwrap()
}

/// Whether the outline winds round `p`, and how far `p` is from it.
fn winds(loops: &[Vec<Seg>], p: P) -> (bool, f64) {
    let (mut turned, mut near) = (0.0, f64::INFINITY);
    for seg in loops.iter().flatten() {
        let steps = 400_u32;
        let mut last = seg.at(0.0);
        for i in 1..=steps {
            let next = seg.at(f64::from(i) / f64::from(steps));
            let (a, b) = ((last.0 - p.0, last.1 - p.1), (next.0 - p.0, next.1 - p.1));
            turned += (a.0 * b.1 - a.1 * b.0).atan2(a.0 * b.0 + a.1 * b.1);
            near = near.min(b.0.hypot(b.1));
            last = next;
        }
    }
    (turned > PI, near)
}

fn fitted(topo: &Topology, solid: SolidId) -> bool {
    let faces = solid_faces(topo, solid).unwrap();
    let edges = solid_edges(topo, solid).unwrap();
    faces
        .iter()
        .any(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_)))
        || edges
            .iter()
            .any(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
}

/// Whether the stricter of the two validators finds no error.
fn strictly_valid(topo: &Topology, solid: SolidId) -> bool {
    let options = remus_check::validate::ValidateOptions::default();
    remus_check::validate::validate_solid(topo, solid, &options)
        .unwrap()
        .is_valid()
}

/// Valid, on analytic carriers, with a closed and consistently wound mesh.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str, scale: f64) {
    assert!(strictly_valid(topo, solid), "{label}: not strictly valid");
    assert_closed(topo, solid, label, scale);
}

fn assert_closed(topo: &Topology, solid: SolidId, label: &str, scale: f64) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    assert!(!fitted(topo, solid), "{label}: fitted geometry");
    let mesh = tessellate_solid(topo, solid, 0.01 * scale).unwrap();
    let mut uses: BTreeMap<(u32, u32), (u32, i32)> = BTreeMap::new();
    for triangle in mesh.indices.chunks(3) {
        for i in 0..3 {
            let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    let open = uses.values().filter(|&&use_| use_ != (2, 0)).count();
    assert_eq!(open, 0, "{label}: mesh edges not shared once each way");
}

/// How a part is moved, and what its rounding there leaves of a volume,
/// relative to the size of the part.
fn placements(scale: f64) -> Vec<(&'static str, Mat4, f64)> {
    let turn =
        rotation_degrees(Vec3::new(1.0, 2.0, 3.0), 37.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    let out = |far: f64| Mat4::translation(far, -0.7 * far, 0.4 * far) * turn;
    let mut all = vec![
        ("as drawn", Mat4::identity(), 1e-9),
        ("turned", turn, 1e-9),
        ("mirrored", turn * Mat4::scale(-1.0, 1.0, 1.0), 1e-9),
        ("turned and moved", out(100.0 * scale), 1e-9),
    ];
    if scale >= 1.0 {
        all.push(("turned, 1e4 out", out(1e4), 1e-8));
        all.push(("turned, 1e6 out", out(1e6), 1e-6));
    }
    all
}

fn check(case: &Case) {
    let removed = case.volume(&case.before, 1.0) - case.volume(&case.after, 1.0);
    assert!(removed.abs() > 1e-6, "{}: nothing to round", case.name);
    for scale in [1e-2, 1.0, 1e2] {
        for (place, matrix, loose) in placements(scale) {
            let label = format!("{} at {scale}, {place}", case.name);
            let mut topo = Topology::new();
            let base = built(&mut topo, &case.before, case.kind, scale);
            transform_solid(&mut topo, base, &matrix).unwrap();
            let mut picks: Vec<EdgeId> = case
                .picks
                .iter()
                .map(|&p| {
                    let p = lifted(case.kind, p, scale, 0.37, 1.1);
                    edge_at(&topo, base, matrix.mul_point(p))
                })
                .collect();
            // The order the edges are named in decides nothing.
            if scale > 1.0 {
                picks.reverse();
            }
            let result = fillet_cascade(&mut topo, base, &picks, case.radius * scale)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            if case.name == "cusp" && place != "as drawn" && fitted(&topo, result.solid) {
                // The walker rounds a cusp itself on some placements.
                continue;
            }
            assert_sound(&topo, result.solid, &label, scale);
            // The input keeps its volume, and its record accounts for every
            // face either side.
            let whole = case.volume(&case.before, scale);
            let size = scale.powi(3) * 1e3;
            let before = mass_properties(&topo, base).unwrap().mass;
            assert!((before - whole).abs() <= loose * size, "{label}: {before}");
            let origins = result.face_origins.expect("a face record");
            let mut from: Vec<_> = origins.survived.iter().map(|&(a, _)| a).collect();
            from.extend(&origins.deleted);
            from.compact_sort_unstable();
            let mut faces = solid_faces(&topo, base).unwrap();
            faces.compact_sort_unstable();
            assert_eq!(from, faces, "{label}: input faces");
            let mut to: Vec<_> = origins.survived.iter().map(|&(_, b)| b).collect();
            to.extend(origins.created.iter().map(|&(face, _)| face));
            to.compact_sort_unstable();
            let mut faces = solid_faces(&topo, result.solid).unwrap();
            faces.compact_sort_unstable();
            assert_eq!(to, faces, "{label}: result faces");

            let expected = case.volume(&case.after, scale);
            let volume = mass_properties(&topo, result.solid).unwrap().mass;
            assert!(
                (volume - expected).abs() <= loose * size,
                "{label}: volume {volume} against {expected}"
            );
            // Material on a grid over the outline, clear of its boundary.
            let mut points = Vec::new();
            let mut inside = Vec::new();
            let (low, high) = case.before.iter().flatten().map(|seg| seg.at(0.0)).fold(
                ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN)),
                |(low, high), p| {
                    (
                        (low.0.min(p.0), low.1.min(p.1)),
                        (high.0.max(p.0), high.1.max(p.1)),
                    )
                },
            );
            let steps = 23_u32;
            for i in 0..steps {
                for j in 0..steps {
                    let at = |low: f64, high: f64, i: u32| {
                        let f = (f64::from(i) + 0.413) / f64::from(steps);
                        (high - low + 0.4).mul_add(f, low - 0.2)
                    };
                    let p = (at(low.0, high.0, i), at(low.1, high.1, j));
                    if case.kind == Kind::Turned && p.0 < 0.05 {
                        continue;
                    }
                    let (held, near) = winds(&case.after, p);
                    if near < 0.02 {
                        continue;
                    }
                    let turn = f64::from(i * steps + j) * 0.7;
                    let p = lifted(case.kind, p, scale, 0.61, turn);
                    points.push(matrix.mul_point(p));
                    inside.push(held);
                }
            }
            let read = classify_points(&topo, result.solid, &points, 1e-3 * scale, 1e-9).unwrap();
            for ((read, held), p) in read.iter().zip(inside).zip(points) {
                let want = if held {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(*read, want, "{label}: {p:?}");
            }
        }
    }
}

/// An L-shaped outline: a floor `t` high out to `w`, a wall back at `arm`.
const STEP: [P; 6] = [
    (0.0, 0.0),
    (8.0, 0.0),
    (8.0, 5.0),
    (5.0, 5.0),
    (5.0, 9.0),
    (0.0, 9.0),
];

/// The step's foot rounded at `ri` first, then its nose at `ro`, whose
/// contact on the tread runs onto the foot round and rolls onto it.
#[test]
fn a_convex_round_rolls_onto_the_concave_one_before_it() {
    let (ri, ro) = (2.4, 1.0);
    let foot = (5.0 + ri, 5.0 + ri);
    let mut before = polygon(&STEP);
    before[2] = line((8.0, 5.0), (foot.0, 5.0));
    before[3] = arc(foot, (foot.0, 5.0), (5.0, foot.1));
    before.insert(4, line((5.0, foot.1), (5.0, 9.0)));
    let x = 8.0 - ro;
    let y = foot.1 - ((ri + ro).powi(2) - (x - foot.0).powi(2)).sqrt();
    let meet = toward(foot, ri, (x, y));
    let after = vec![
        line((0.0, 0.0), (8.0, 0.0)),
        line((8.0, 0.0), (8.0, y)),
        arc((x, y), (8.0, y), meet),
        arc(foot, meet, (5.0, foot.1)),
        line((5.0, foot.1), (5.0, 9.0)),
        line((5.0, 9.0), (0.0, 9.0)),
        line((0.0, 9.0), (0.0, 0.0)),
    ];
    for kind in [Kind::Prism, Kind::Turned] {
        check(&Case {
            name: "nose onto foot round",
            kind,
            before: vec![before.clone()],
            picks: vec![(8.0, 5.0)],
            radius: ro,
            after: vec![after.clone()],
        });
    }
}

/// The other order: the nose first, then the foot, which rolls out onto it.
/// `ri = 2` only just reaches the nose round, and the two meet end to end.
#[test]
fn a_concave_round_rolls_onto_the_convex_one_before_it() {
    let ro = 1.0;
    let nose = (8.0 - ro, 5.0 - ro);
    let mut before = polygon(&STEP);
    before[1] = line((8.0, 0.0), (8.0, nose.1));
    before[2] = arc(nose, (8.0, nose.1), (nose.0, 5.0));
    before.insert(3, line((nose.0, 5.0), (5.0, 5.0)));
    for ri in [2.0, 2.5] {
        let x = 5.0 + ri;
        let y = nose.1 + ((ri + ro).powi(2) - (x - nose.0).powi(2)).sqrt();
        let meet = toward(nose, ro, (x, y));
        let after = vec![
            line((0.0, 0.0), (8.0, 0.0)),
            line((8.0, 0.0), (8.0, nose.1)),
            arc(nose, (8.0, nose.1), meet),
            arc((x, y), meet, (5.0, y)),
            line((5.0, y), (5.0, 9.0)),
            line((5.0, 9.0), (0.0, 9.0)),
            line((0.0, 9.0), (0.0, 0.0)),
        ];
        for kind in [Kind::Prism, Kind::Turned] {
            check(&Case {
                name: "foot onto nose round",
                kind,
                before: vec![before.clone()],
                picks: vec![(5.0, 5.0)],
                radius: ri,
                after: vec![after.clone()],
            });
        }
    }
}

/// Where circles `r` about `a` and `s` about `b` cross, on the right of the
/// way from `a` to `b`.
fn crossing(a: P, r: f64, b: P, s: f64) -> P {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let d = dx.hypot(dy);
    let along = (d * d + r * r - s * s) / (2.0 * d);
    let off = (r * r - along * along).sqrt();
    let (ux, uy) = (dx / d, dy / d);
    (a.0 + along * ux + off * uy, a.1 + along * uy - off * ux)
}

/// Both corners of a short side, one after the other: the second keeps its
/// radius as if the side ran on, and is trimmed against the first along a
/// crease. In a pocket of the same outline the ball stands in the first round,
/// and the fillet refuses.
#[test]
fn a_second_convex_round_is_trimmed_against_the_first() {
    let (len, r1, r2) = (2.0, 1.4, 1.0);
    let first = (r1, r1);
    let before = vec![
        line((r1, 0.0), (len, 0.0)),
        line((len, 0.0), (len, 7.0)),
        line((len, 7.0), (0.0, 7.0)),
        line((0.0, 7.0), (0.0, r1)),
        arc(first, (0.0, r1), (r1, 0.0)),
    ];
    let second = (len - r2, r2);
    let crease = crossing(second, r2, first, r1);
    // The crossing below both centres: on the round's own part of each.
    assert!(crease.1 < 0.1 && crease.0 > second.0, "{crease:?}");
    let after = vec![
        arc(second, crease, (len, r2)),
        line((len, r2), (len, 7.0)),
        line((len, 7.0), (0.0, 7.0)),
        line((0.0, 7.0), (0.0, r1)),
        arc(first, (0.0, r1), crease),
    ];
    check(&Case {
        name: "short side",
        kind: Kind::Prism,
        before: vec![before.clone()],
        picks: vec![(len, 0.0)],
        radius: r2,
        after: vec![after],
    });
    let reversed = |segs: &[Seg]| -> Vec<Seg> {
        segs.iter()
            .rev()
            .map(|seg| match *seg {
                Seg::Line(a, b) => Seg::Line(b, a),
                Seg::Arc { c, r, start, sweep } => Seg::Arc {
                    c,
                    r,
                    start: start + sweep,
                    sweep: -sweep,
                },
            })
            .collect()
    };
    // The same corner of a pocket is a fillet of the air: the ball would have
    // to stand in the first round.
    let block = polygon(&[(-3.0, -3.0), (5.0, -3.0), (5.0, 10.0), (-3.0, 10.0)]);
    assert_refused(&(
        "short side of a pocket",
        Kind::Prism,
        vec![block, reversed(&before)],
        vec![(len, 0.0)],
        r2,
    ));
}

/// A corner cut by a narrow face, both of the face's edges named: one round
/// bridges it, the same as the sharp corner's. A hair of a face; and one wide
/// enough for either contact but not for both.
#[test]
fn a_round_swallows_a_face_too_narrow_for_it() {
    for (cut, radius) in [(0.01, 0.6), (1.0, 2.0)] {
        let before = polygon(&[
            (9.0, 0.0),
            (9.0, 6.0),
            (cut, 6.0),
            (0.0, 6.0 - cut),
            (0.0, 0.0),
        ]);
        let centre = (radius, 6.0 - radius);
        let after = vec![
            line((9.0, 0.0), (9.0, 6.0)),
            line((9.0, 6.0), (radius, 6.0)),
            arc(centre, (radius, 6.0), (0.0, 6.0 - radius)),
            line((0.0, 6.0 - radius), (0.0, 0.0)),
            line((0.0, 0.0), (9.0, 0.0)),
        ];
        check(&Case {
            name: "swallowed face",
            kind: Kind::Prism,
            before: vec![before],
            picks: vec![(cut, 6.0), (0.0, 6.0 - cut)],
            radius,
            after: vec![after],
        });
    }
}

/// A foot round on a ledge narrower than its radius: the ball stands on the
/// ledge's rim. A millionth of the radius under it, the ledge is still a
/// ledge.
#[test]
fn a_foot_round_rides_the_rim_of_a_narrow_ledge() {
    let radius = 2.0;
    let near = [1e-9, 1e-7, 1e-6].map(|hair| radius * (1.0 - hair));
    for ledge in [0.9, 1.4, near[0], near[1], near[2]] {
        let (disc, boss) = (9.0, 9.0 - ledge);
        let before = polygon(&[
            (0.0, 0.0),
            (disc, 0.0),
            (disc, 4.0),
            (boss, 4.0),
            (boss, 10.0),
            (0.0, 10.0),
        ]);
        let centre = (
            boss + radius,
            4.0 + (radius * radius - (radius - ledge).powi(2)).sqrt(),
        );
        let after = vec![
            line((0.0, 0.0), (disc, 0.0)),
            line((disc, 0.0), (disc, 4.0)),
            arc(centre, (disc, 4.0), (boss, centre.1)),
            line((boss, centre.1), (boss, 10.0)),
            line((boss, 10.0), (0.0, 10.0)),
            line((0.0, 10.0), (0.0, 0.0)),
        ];
        for kind in [Kind::Prism, Kind::Turned] {
            check(&Case {
                name: "ridden rim",
                kind,
                before: vec![before.clone()],
                picks: vec![(boss, 4.0)],
                radius,
                after: vec![after.clone()],
            });
        }
    }
}

/// The same with the ball inside: the top of a step lower than the radius,
/// where the ball rides the step's concave foot.
#[test]
fn a_top_round_rides_the_foot_of_a_low_step() {
    let radius = 2.0;
    for step in [0.8, 1.5] {
        let (out, boss, top) = (11.0, 8.0, 6.0 + step);
        let before = polygon(&[
            (0.0, 0.0),
            (out, 0.0),
            (out, 6.0),
            (boss, 6.0),
            (boss, top),
            (0.0, top),
        ]);
        let centre = (
            boss - (radius * radius - (radius - step).powi(2)).sqrt(),
            top - radius,
        );
        let after = vec![
            line((0.0, 0.0), (out, 0.0)),
            line((out, 0.0), (out, 6.0)),
            line((out, 6.0), (boss, 6.0)),
            arc(centre, (boss, 6.0), (centre.0, top)),
            line((centre.0, top), (0.0, top)),
            line((0.0, top), (0.0, 0.0)),
        ];
        for kind in [Kind::Prism, Kind::Turned] {
            check(&Case {
                name: "ridden foot",
                kind,
                before: vec![before.clone()],
                picks: vec![(boss, top)],
                radius,
                after: vec![after.clone()],
            });
        }
    }
}

/// A ledge of 1.5 under a wall that comes back out `under` over it, and the
/// corner at its foot. A ball of 2 rides the ledge's rim at 4, its centre
/// over it by `√(2² − 0.5²)`, and reaches up to 7.94.
fn overhung(under: f64) -> (Vec<Seg>, P) {
    let outline = polygon(&[
        (0.0, 0.0),
        (9.0, 0.0),
        (9.0, 4.0),
        (7.5, 4.0),
        (7.5, under),
        (10.0, under),
        (10.0, under + 1.5),
        (0.0, under + 1.5),
    ]);
    (outline, (7.5, 4.0))
}

/// The top of a step of 0.8 over a tread, with a groove up to `top` in the
/// material below, and the edge along it. A ball of 2 rides the step's foot
/// at `(8, 6)` from inside, its centre at `(6.4, 4.8)`, and reaches down to
/// 2.8.
fn grooved(top: f64) -> (Vec<Seg>, P) {
    let outline = polygon(&[
        (0.0, 0.0),
        (5.5, 0.0),
        (5.5, top),
        (7.0, top),
        (7.0, 0.0),
        (11.0, 0.0),
        (11.0, 6.0),
        (8.0, 6.0),
        (8.0, 6.8),
        (0.0, 6.8),
    ]);
    (outline, (8.0, 6.8))
}

/// A ball that rides the end of a face must fit there whole: what stands in
/// it stops it even where the round's own fill or cut does not reach. Clear
/// of the ball by a little, the same thing stops nothing.
#[test]
fn a_ridden_end_needs_room_for_the_whole_ball() {
    let radius = 2.0;
    for kind in [Kind::Prism, Kind::Turned] {
        let rise = (radius * radius - 0.25_f64).sqrt();
        let (before, foot) = overhung(8.5);
        let centre = (9.5, 4.0 + rise);
        let mut after = before.clone();
        after[2] = arc(centre, (9.0, 4.0), (7.5, centre.1));
        after[3] = line((7.5, centre.1), (7.5, 8.5));
        check(&Case {
            name: "under a clear overhang",
            kind,
            before: vec![before],
            picks: vec![foot],
            radius,
            after: vec![after],
        });

        let (before, top) = grooved(2.5);
        let centre = (6.4, 4.8);
        let mut after = before.clone();
        after[7] = arc(centre, (8.0, 6.0), (centre.0, 6.8));
        after[8] = line((centre.0, 6.8), (0.0, 6.8));
        check(&Case {
            name: "over a clear groove",
            kind,
            before: vec![before],
            picks: vec![top],
            radius,
            after: vec![after],
        });
    }
}

/// A bore within the ball of a convex round that rests against both its
/// faces is no obstacle: the round takes only what lies outside the ball.
#[test]
fn a_bore_within_the_ball_of_a_convex_round_changes_nothing() {
    let first = (14.0, 14.0);
    let bore = |c: P| {
        vec![
            Seg::Arc {
                c,
                r: 1.0,
                start: 0.0,
                sweep: -PI,
            },
            Seg::Arc {
                c,
                r: 1.0,
                start: PI,
                sweep: -PI,
            },
        ]
    };
    // The short side of 6 between a round of 14 and one of 10.
    let centre = (10.0, 10.0);
    let meet = crossing(centre, 10.0, first, 14.0);
    let before = vec![
        line((14.0, 0.0), (20.0, 0.0)),
        line((20.0, 0.0), (20.0, 70.0)),
        line((20.0, 70.0), (0.0, 70.0)),
        line((0.0, 70.0), (0.0, 14.0)),
        arc(first, (0.0, 14.0), (14.0, 0.0)),
    ];
    let after = vec![
        arc(centre, meet, (20.0, 10.0)),
        line((20.0, 10.0), (20.0, 70.0)),
        line((20.0, 70.0), (0.0, 70.0)),
        line((0.0, 70.0), (0.0, 14.0)),
        arc(first, (0.0, 14.0), meet),
    ];
    check(&Case {
        name: "bore in the ball",
        kind: Kind::Prism,
        before: vec![before, bore((13.0, 8.0))],
        picks: vec![(20.0, 0.0)],
        radius: 10.0,
        after: vec![after, bore((13.0, 8.0))],
    });
}

/// A bar over part of the length only stops the ball as well, and one just
/// past the ball does not.
#[test]
fn a_bar_across_part_of_the_stretch_stops_a_ridden_round() {
    for (low, builds) in [(6.5, false), (7.9, false), (7.95, true)] {
        let mut topo = Topology::new();
        let base = built(&mut topo, &[overhung(12.0).0], Kind::Prism, 1.0);
        let bar = make_box(&mut topo, 3.0, 1.0, 1.0).unwrap();
        transform_solid(&mut topo, bar, &Mat4::translation(7.0, low, 1.0)).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Fuse, base, bar).unwrap();
        let edge = edge_at(&topo, solid, Point3::new(7.5, 4.0, 1.5));
        let before = live_state(&topo);
        let result = fillet_cascade(&mut topo, solid, &[edge], 2.0);
        assert_eq!(result.is_ok(), builds, "bar at {low}");
        match result {
            Ok(result) => assert_sound(&topo, result.solid, "past the bar", 1.0),
            Err(_) => assert_eq!(live_state(&topo), before, "bar at {low}: changed"),
        }
    }
}

/// A boss across the middle of a wider plate, its top edge rounded wider than
/// it is high: the plate's top runs past both ends of the boss and is wider
/// there, under the ball, but not beside it.
#[test]
fn a_ridden_step_ends_before_the_tread_widens() {
    let (radius, high): (f64, f64) = (2.0, 1.5);
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 12.0, 30.0, 6.0).unwrap();
    let boss = make_box(&mut topo, 8.0, 20.0, 1.0 + high).unwrap();
    transform_solid(&mut topo, boss, &Mat4::translation(0.0, 5.0, 5.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, plate, boss).unwrap();
    let edge = edge_at(&topo, solid, Point3::new(8.0, 15.0, 6.0 + high));
    let result = fillet_cascade(&mut topo, solid, &[edge], radius).unwrap();
    assert_sound(&topo, result.solid, "boss on a plate", 1.0);
    // From the step's foot to the top, about the centre `run` in and
    // `radius` under the top: the corner's box less what the ball keeps.
    let run = (radius * radius - (radius - high).powi(2)).sqrt();
    let centre = (8.0 - run, 6.0 + high - radius);
    let taken = [
        line((8.0, 6.0), (8.0, 6.0 + high)),
        line((8.0, 6.0 + high), (centre.0, 6.0 + high)),
        arc(centre, (centre.0, 6.0 + high), (8.0, 6.0)),
    ];
    let taken: f64 = taken.iter().map(Seg::area).sum();
    let expected = 20.0_f64.mul_add(-taken, 12.0 * 30.0 * 6.0 + 8.0 * 20.0 * high);
    let volume = mass_properties(&topo, result.solid).unwrap().mass;
    assert!(
        (volume - expected).abs() < 1e-9 * expected,
        "{volume} against {expected}"
    );
}

/// [`overhung`] at 8.8, reaching to `x = 12`, with a round bead of 0.5 about
/// `centre` on a neck under it: one arc of 340°, or cut in two at `cut`.
fn beaded(centre: P, cut: Option<f64>) -> (Vec<Seg>, P) {
    let (r, open) = (0.5, 10.0_f64.to_radians());
    let half = r * open.sin();
    let start = PI / 2.0 + open;
    let sweep = TAU - 2.0 * open;
    let bead = |start: f64, sweep: f64| Seg::Arc {
        c: centre,
        r,
        start,
        sweep,
    };
    let foot = |x: f64| (x, r.mul_add(open.cos(), centre.1));
    let (left, right) = (centre.0 - half, centre.0 + half);
    let mut outline = vec![
        line((0.0, 0.0), (9.0, 0.0)),
        line((9.0, 0.0), (9.0, 4.0)),
        line((9.0, 4.0), (7.5, 4.0)),
        line((7.5, 4.0), (7.5, 8.8)),
        line((7.5, 8.8), (left, 8.8)),
        line((left, 8.8), foot(left)),
    ];
    match cut {
        Some(at) => {
            let first = at.to_radians() - start;
            outline.extend([bead(start, first), bead(start + first, sweep - first)]);
        }
        None => outline.push(bead(start, sweep)),
    }
    outline.extend([
        line(foot(right), (right, 8.8)),
        line((right, 8.8), (12.0, 8.8)),
        line((12.0, 8.8), (12.0, 10.3)),
        line((12.0, 10.3), (0.0, 10.3)),
        line((0.0, 10.3), (0.0, 0.0)),
    ]);
    (outline, (7.5, 4.0))
}

/// The outline with the ledge's foot rounded at 2, the ball riding its rim:
/// `outline` runs `(9, 4)`, `(7.5, 4)`, and on up the wall.
fn foot_rounded(outline: &[Seg]) -> Vec<Seg> {
    let centre = (9.5, 4.0 + 3.75_f64.sqrt());
    let mut after = outline.to_vec();
    after[2] = arc(centre, (9.0, 4.0), (7.5, centre.1));
    after[3] = line((7.5, centre.1), outline[3].at(1.0));
    after
}

/// A bead of more than half a turn hung clear of the ball stops nothing, on
/// either side of it and wherever its face is cut; nor does a hollow of the
/// same shape under a ball that rides inside the material.
#[test]
fn a_bead_clear_of_a_ridden_ball_changes_nothing() {
    for (centre, cut) in [
        ((8.2, 8.2), None),
        ((8.2, 8.2), Some(280.0)),
        ((10.8, 8.2), None),
    ] {
        let (before, foot) = beaded(centre, cut);
        let after = foot_rounded(&before);
        for kind in [Kind::Prism, Kind::Turned] {
            check(&Case {
                name: "bead clear of the ball",
                kind,
                before: vec![before.clone()],
                picks: vec![foot],
                radius: 2.0,
                after: vec![after.clone()],
            });
        }
    }
    let (before, top) = keyhole(2.53);
    let mut after = before.clone();
    after[7] = arc((6.4, 4.8), (8.0, 6.0), (6.4, 6.8));
    after[8] = line((6.4, 6.8), (0.0, 6.8));
    for kind in [Kind::Prism, Kind::Turned] {
        check(&Case {
            name: "hollow clear of the ball",
            kind,
            before: vec![before.clone()],
            picks: vec![top],
            radius: 2.0,
            after: vec![after.clone()],
        });
    }
}

/// The step of [`grooved`] over a keyhole: a round hollow of 0.5 about
/// `(5.1, y)`, open to the bottom through a slot. A ball of 2 riding the
/// step's foot from inside has its centre at `(6.4, 4.8)`.
fn keyhole(y: f64) -> (Vec<Seg>, P) {
    let (x, r, open) = (5.1, 0.5, 10.0_f64.to_radians());
    let half = r * open.sin();
    let head = r.mul_add(-open.cos(), y);
    let outline = vec![
        line((0.0, 0.0), (x - half, 0.0)),
        line((x - half, 0.0), (x - half, head)),
        Seg::Arc {
            c: (x, y),
            r,
            start: -PI / 2.0 - open,
            sweep: 2.0 * open - TAU,
        },
        line((x + half, head), (x + half, 0.0)),
        line((x + half, 0.0), (11.0, 0.0)),
        line((11.0, 0.0), (11.0, 6.0)),
        line((11.0, 6.0), (8.0, 6.0)),
        line((8.0, 6.0), (8.0, 6.8)),
        line((8.0, 6.8), (0.0, 6.8)),
        line((0.0, 6.8), (0.0, 0.0)),
    ];
    (outline, (8.0, 6.8))
}

/// A bead fused on as a whole torus keeps the torus's own seams inside its
/// arc: they are not where its face ends.
#[test]
fn a_bead_with_its_seams_in_it_is_read_whole() {
    // Under `(9.5, 5.94)`, the ball's centre: the first bead stands in the
    // ball by 0.004, on the far side of its own seam.
    for (x, z, builds) in [
        (8.2, 8.066_051_49, false),
        (10.8, 8.066_051_49, false),
        (8.2, 8.2, true),
        (10.8, 8.2, true),
    ] {
        let mut topo = Topology::new();
        let mut drum = |radius: f64, low: f64, high: f64| {
            let drum = make_cylinder(&mut topo, radius, high - low).unwrap();
            transform_solid(&mut topo, drum, &Mat4::translation(0.0, 0.0, low)).unwrap();
            drum
        };
        let (roof, plate) = (drum(12.0, z + 0.45, 10.3), drum(9.0, 0.0, 4.0));
        let boss = drum(7.5, 3.0, 9.0);
        let bead = make_torus(&mut topo, x, 0.5, 32).unwrap();
        transform_solid(&mut topo, bead, &Mat4::translation(0.0, 0.0, z)).unwrap();
        let solid = [bead, boss, plate].into_iter().fold(roof, |body, part| {
            boolean(&mut topo, BooleanOp::Fuse, body, part).unwrap()
        });
        refused_or_filled(&mut topo, solid, builds, &format!("bead at ({x}, {z})"));
    }
}

/// Round the foot at `(7.5, 4)` of a turned part by 2: refused with nothing
/// changed, or built with what the ball leaves under it filled.
fn refused_or_filled(topo: &mut Topology, solid: SolidId, builds: bool, label: &str) {
    let edge = edge_at(topo, solid, Point3::new(0.0, 7.5, 4.0));
    let source = mass_properties(topo, solid).unwrap().mass;
    // The strict validator reads a band's ring of three arcs or more as
    // crossing its own seam, before any fillet.
    let strict = strictly_valid(topo, solid);
    let before = live_state(topo);
    let result = fillet_cascade(topo, solid, &[edge], 2.0);
    assert_eq!(result.is_ok(), builds, "{label}");
    let Ok(result) = result else {
        assert_eq!(live_state(topo), before, "{label}: changed");
        return;
    };
    assert_closed(topo, result.solid, label, 1.0);
    assert_eq!(strictly_valid(topo, result.solid), strict, "{label}");
    let (outline, _) = overhung(8.5);
    let turned = |segs: &[Seg]| segs.iter().map(Seg::turned).sum::<f64>();
    let expected = source + turned(&foot_rounded(&outline)) - turned(&outline);
    let volume = mass_properties(topo, result.solid).unwrap().mass;
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{label}: volume {volume} against {expected}"
    );
}

/// A tab hung beside the ball, near enough for a box about the ball to hold
/// it, stops nothing; one that reaches into the ball does.
#[test]
fn a_tab_beside_a_ridden_ball_stops_it_only_from_inside() {
    for (x, builds) in [
        (7.65, true),
        (11.05, true),
        (8.4, false),
        (9.5, false),
        (10.4, false),
    ] {
        for turn in [0.0, 40.0] {
            let mut topo = Topology::new();
            let base = built(&mut topo, &[roofed()], Kind::Turned, 1.0);
            let tab = make_box(&mut topo, 0.2, 0.4, 1.5).unwrap();
            let spin = rotation_degrees(Vec3::new(0.0, 0.0, 1.0), turn, Point3::new(0.0, 0.0, 0.0));
            let place = spin.unwrap() * Mat4::translation(x, -0.2, 7.3);
            transform_solid(&mut topo, tab, &place).unwrap();
            let solid = boolean(&mut topo, BooleanOp::Fuse, base, tab).unwrap();
            refused_or_filled(&mut topo, solid, builds, &format!("tab at {x}, {turn}°"));
        }
    }
}

/// The overhung ledge with its roof run out to `x = 12`.
fn roofed() -> Vec<Seg> {
    let mut roof = overhung(8.5).0;
    roof[4] = line((7.5, 8.5), (12.0, 8.5));
    roof[5] = line((12.0, 8.5), (12.0, 10.0));
    roof[6] = line((12.0, 10.0), (0.0, 10.0));
    roof
}

/// A square cover over the part, wider than the ball's ring: its top is
/// centred on the axis and its underside runs round it, and neither lies to
/// one side of the ball. Only their height clears it.
#[test]
fn a_cover_across_the_axis_above_a_ridden_ball_changes_nothing() {
    // The ball reaches up to 7.9365.
    for (x, low, builds) in [
        (0.0, 9.5, true),
        (0.0, 7.95, true),
        (0.0, 7.9, false),
        (14.0, 9.5, true),
        (3.0, 9.5, true),
    ] {
        for turn in [0.0, 25.0] {
            let mut topo = Topology::new();
            let base = built(&mut topo, &[roofed()], Kind::Turned, 1.0);
            let cover = make_box(&mut topo, 26.0, 26.0, 12.5 - low).unwrap();
            let spin = rotation_degrees(Vec3::new(0.0, 0.0, 1.0), turn, Point3::new(0.0, 0.0, 0.0));
            let place = spin.unwrap() * Mat4::translation(x - 13.0, -13.0, low);
            transform_solid(&mut topo, cover, &place).unwrap();
            // The wide one off the axis hangs past the ball's far side.
            let trimmed = if x > 13.0 {
                let bore = make_cylinder(&mut topo, 11.75, 20.0).unwrap();
                boolean(&mut topo, BooleanOp::Cut, cover, bore).unwrap()
            } else {
                cover
            };
            let solid = boolean(&mut topo, BooleanOp::Fuse, base, trimmed).unwrap();
            refused_or_filled(
                &mut topo,
                solid,
                builds,
                &format!("cover at {x}, {low}, {turn}°"),
            );
        }
    }
}

/// `solid` with every whole circle at `at` of its section, or everywhere,
/// split into `parts` arcs.
fn rings_split(topo: &mut Topology, solid: SolidId, at: Option<P>, parts: u32) -> u32 {
    let mut split = 0;
    let rings: Vec<(EdgeId, Circle3D)> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|id| {
            let edge = topo.edge(id).unwrap();
            let EdgeCurve::Circle(circle) = edge.curve() else {
                return None;
            };
            let here = (circle.radius(), circle.center().z());
            let on = at.is_none_or(|at| (here.0 - at.0).hypot(here.1 - at.1) < 1e-6);
            let about = circle.center().x().hypot(circle.center().y()) < 1e-9;
            (edge.is_closed() && on && about && circle.normal().z().abs() > 0.5)
                .then(|| (id, circle.clone()))
        })
        .collect();
    for (id, circle) in rings {
        let edge = topo.edge(id).unwrap();
        let (first, (t0, t1)) = (edge.start(), edge.strict_domain().unwrap());
        let step = (t1 - t0) / f64::from(parts);
        let mut from = first;
        let mut pieces = Vec::new();
        for i in 0..parts {
            let end = f64::from(i + 1).mul_add(step, t0);
            let to = if i + 1 == parts {
                first
            } else {
                topo.add_vertex(Vertex::new(circle.evaluate(end), 1e-7))
            };
            let mut arc = Edge::new(from, to, EdgeCurve::Circle(circle.clone()));
            arc.set_trim(Some((f64::from(i).mul_add(step, t0), end)));
            pieces.push(topo.add_edge(arc));
            from = to;
        }
        for face in solid_faces(topo, solid).unwrap() {
            for wire in face_wires(topo, face).unwrap() {
                let uses = topo.wire(wire).unwrap().edges().to_vec();
                if uses.iter().all(|use_| use_.edge() != id) {
                    continue;
                }
                let uses = uses
                    .into_iter()
                    .flat_map(|use_| {
                        if use_.edge() != id {
                            return vec![use_];
                        }
                        let ahead = use_.is_forward();
                        let mut own: Vec<_> = pieces
                            .iter()
                            .map(|&piece| OrientedEdge::new(piece, ahead))
                            .collect();
                        if !ahead {
                            own.reverse();
                        }
                        own
                    })
                    .collect();
                topo.replace_boundary_wire(wire, Wire::new(uses, true).unwrap())
                    .unwrap();
            }
        }
        split += 1;
    }
    split
}

/// A ring is where a face ends whether it is one edge or several arcs that
/// go round once: beads clear of the ball stop nothing and beads in it stop
/// it, with either ring of the bead split, or every ring but the named one.
#[test]
fn a_ring_split_into_arcs_still_ends_a_face() {
    let neck = |centre: P, side: f64| {
        let open = 10.0_f64.to_radians();
        (
            (0.5 * side).mul_add(open.sin(), centre.0),
            0.5_f64.mul_add(open.cos(), centre.1),
        )
    };
    for (z, builds) in [(8.2, true), (8.066_051_49, false)] {
        for x in [8.2, 10.8] {
            let centre = (x, z);
            let (inner, outer) = (neck(centre, -1.0), neck(centre, 1.0));
            for (rings, parts) in [
                (vec![outer], 2),
                (vec![inner], 3),
                (vec![inner, outer], 2),
                (vec![(9.0, 0.0), (7.5, 8.8), inner, outer, (12.0, 8.8)], 5),
            ] {
                let mut topo = Topology::new();
                let solid = built(&mut topo, &[beaded(centre, None).0], Kind::Turned, 1.0);
                for &ring in &rings {
                    assert_eq!(rings_split(&mut topo, solid, Some(ring), parts), 1);
                }
                let report = validate_solid(&topo, solid).unwrap();
                assert!(report.is_valid(), "{:?}", report.issues);
                let label = format!("bead at {centre:?}, {} rings in {parts}", rings.len());
                refused_or_filled(&mut topo, solid, builds, &label);
            }
        }
    }
}

/// Both tips of a lens between two arcs, in one call.
#[test]
fn both_tips_of_a_lens_round_between_its_arcs() {
    let (r, off, radius): (f64, f64, f64) = (5.0, 3.0, 0.5);
    let tip = 4.0;
    let (left, right) = ((-off, 0.0), (off, 0.0));
    // The arc about `left` bounds the lens on its right.
    let before = vec![
        arc(left, (0.0, -tip), (0.0, tip)),
        arc(right, (0.0, tip), (0.0, -tip)),
    ];
    let y = ((r - radius).powi(2) - off * off).sqrt();
    let touch = |centre: P, y: f64| toward(centre, r, (0.0, y));
    let after = vec![
        arc(left, touch(left, -y), touch(left, y)),
        arc((0.0, y), touch(left, y), touch(right, y)),
        arc(right, touch(right, y), touch(right, -y)),
        arc((0.0, -y), touch(right, -y), touch(left, -y)),
    ];
    check(&Case {
        name: "lens tips",
        kind: Kind::Prism,
        before: vec![before],
        picks: vec![(0.0, tip), (0.0, -tip)],
        radius,
        after: vec![after],
    });
}

/// Two spheres meeting round a circle, and a plane meeting a torus: turned
/// rims whose rounds are exact tori.
#[test]
fn turned_rims_between_spheres_and_on_a_torus_round_to_a_torus() {
    let (r, off, radius): (f64, f64, f64) = (5.0, 3.0, 0.5);
    let (low, high) = ((0.0, -off), (0.0, off));
    let rim = (4.0, 0.0);
    let before = vec![
        arc(high, (0.0, off - r), rim),
        arc(low, rim, (0.0, r - off)),
        line((0.0, r - off), (0.0, off - r)),
    ];
    let centre = (((r - radius).powi(2) - off * off).sqrt(), 0.0);
    let after = vec![
        arc(high, (0.0, off - r), toward(high, r, centre)),
        arc(centre, toward(high, r, centre), toward(low, r, centre)),
        arc(low, toward(low, r, centre), (0.0, r - off)),
        line((0.0, r - off), (0.0, off - r)),
    ];
    check(&Case {
        name: "sphere on sphere",
        kind: Kind::Turned,
        before: vec![before],
        picks: vec![rim],
        radius,
        after: vec![after],
    });

    let tube = (8.0, 0.0);
    let before = vec![
        line(tube, (10.0, 0.0)),
        arc(tube, (10.0, 0.0), (8.0, 2.0)),
        line((8.0, 2.0), tube),
    ];
    let centre = (
        8.0 + ((2.0 - radius).powi(2) - radius * radius).sqrt(),
        radius,
    );
    let after = vec![
        line(tube, (centre.0, 0.0)),
        arc(centre, (centre.0, 0.0), toward(tube, 2.0, centre)),
        arc(tube, toward(tube, 2.0, centre), (8.0, 2.0)),
        line((8.0, 2.0), tube),
    ];
    check(&Case {
        name: "plane on torus",
        kind: Kind::Turned,
        before: vec![before],
        picks: vec![(10.0, 0.0)],
        radius,
        after: vec![after],
    });
}

/// A knife edge of no angle at all: a plane and a cylinder tangent to it
/// along the edge, the material between them.
#[test]
fn a_cusp_between_a_plane_and_a_tangent_cylinder_rounds() {
    let (r, radius) = (4.0, 0.25);
    let hollow = (0.0, r);
    let before = vec![
        line((0.0, 0.0), (6.0, 0.0)),
        line((6.0, 0.0), (6.0, r)),
        line((6.0, r), (r, r)),
        arc(hollow, (r, r), (0.0, 0.0)),
    ];
    // (r + ρ)² − (r − ρ)² = 4 r ρ.
    let centre = ((4.0 * r * radius).sqrt(), radius);
    let after = vec![
        line((centre.0, 0.0), (6.0, 0.0)),
        line((6.0, 0.0), (6.0, r)),
        line((6.0, r), (r, r)),
        arc(hollow, (r, r), toward(hollow, r, centre)),
        arc(centre, toward(hollow, r, centre), (centre.0, 0.0)),
    ];
    check(&Case {
        name: "cusp",
        kind: Kind::Prism,
        before: vec![before],
        picks: vec![(0.0, 0.0)],
        radius,
        after: vec![after],
    });
}

/// A name, the outline, the edges picked and the radius.
type Refused = (&'static str, Kind, Vec<Vec<Seg>>, Vec<P>, f64);

/// Refused at every size and placement, with the arena as it was.
fn assert_refused((name, kind, loops, picks, radius): &Refused) {
    for scale in [1e-2, 1.0, 1e2] {
        // A hair of a hundredth of the size is within the tolerance.
        if name.starts_with("a hair") && scale < 1.0 {
            continue;
        }
        for (place, matrix, _) in placements(scale) {
            let label = format!("{name} at {scale}, {place}");
            let mut topo = Topology::new();
            let base = built(&mut topo, loops, *kind, scale);
            transform_solid(&mut topo, base, &matrix).unwrap();
            let edges: Vec<EdgeId> = picks
                .iter()
                .map(|&p| {
                    let p = lifted(*kind, p, scale, 0.37, 1.1);
                    edge_at(&topo, base, matrix.mul_point(p))
                })
                .collect();
            let before = live_state(&topo);
            let result = fillet_cascade(&mut topo, base, &edges, radius * scale);
            assert!(result.is_err(), "{label}: built");
            assert_eq!(live_state(&topo), before, "{label}: changed");
        }
    }
}

/// Fillets no ball fits, or whose reach something else of the body stands
/// in, refuse with the body as it was.
#[test]
fn a_round_that_does_not_fit_refuses_and_changes_nothing() {
    let hole = |c: P, r: f64| -> Vec<Seg> {
        // Clockwise, in two halves.
        vec![
            Seg::Arc {
                c,
                r,
                start: 0.0,
                sweep: -PI,
            },
            Seg::Arc {
                c,
                r,
                start: PI,
                sweep: -PI,
            },
        ]
    };
    let short = {
        // The short side of `a_second_convex_round_is_trimmed…`, wide enough
        // for a hole in what the round would take.
        let first = (14.0, 14.0);
        vec![
            line((14.0, 0.0), (20.0, 0.0)),
            line((20.0, 0.0), (20.0, 70.0)),
            line((20.0, 70.0), (0.0, 70.0)),
            line((0.0, 70.0), (0.0, 14.0)),
            arc(first, (0.0, 14.0), (14.0, 0.0)),
        ]
    };
    let narrow = polygon(&[(0.0, 0.0), (9.0, 0.0), (9.0, 1.0), (0.0, 1.0)]);
    let mut cases: Vec<Refused> = vec![
        (
            "wider than the face beside it",
            Kind::Prism,
            vec![narrow.clone()],
            vec![(9.0, 1.0)],
            1.2,
        ),
        (
            "a hair wider than the face beside it",
            Kind::Prism,
            vec![narrow.clone()],
            vec![(9.0, 1.0)],
            1.0 + 1e-6,
        ),
        (
            "both edges of a face between parallel ones",
            Kind::Prism,
            vec![narrow],
            vec![(9.0, 0.0), (9.0, 1.0)],
            0.6,
        ),
        (
            "both edges of a face its neighbours open away from",
            Kind::Prism,
            vec![polygon(&[(0.0, 0.0), (9.0, -1.0), (9.0, 2.0), (0.0, 1.0)])],
            vec![(9.0, -1.0), (9.0, 2.0)],
            1.9,
        ),
        (
            "a hole in what a trimmed round takes",
            Kind::Prism,
            vec![short.clone(), hole((19.0, 1.0), 0.4)],
            vec![(20.0, 0.0)],
            10.0,
        ),
        (
            "a hole across what a trimmed round leaves",
            Kind::Prism,
            vec![short, hole((16.5, 2.5), 0.8)],
            vec![(20.0, 0.0)],
            10.0,
        ),
        (
            // The ledge ends at a convex rim, which a ball inside cannot ride.
            "a turned rim wider than its flange",
            Kind::Turned,
            vec![polygon(&[
                (0.0, 0.0),
                (9.0, 0.0),
                (9.0, 1.0),
                (4.0, 1.0),
                (4.0, 6.0),
                (0.0, 6.0),
            ])],
            vec![(9.0, 1.0)],
            1.3,
        ),
        (
            // The ball would stand on the rim over a wall lower than it.
            "a foot round over a rim, higher than its wall",
            Kind::Turned,
            vec![polygon(&[
                (0.0, 0.0),
                (9.0, 0.0),
                (9.0, 4.0),
                (7.5, 4.0),
                (7.5, 5.0),
                (0.0, 5.0),
            ])],
            vec![(7.5, 4.0)],
            2.0,
        ),
    ];
    for kind in [Kind::Prism, Kind::Turned] {
        let (outline, foot) = overhung(6.5);
        cases.push((
            "an overhang in the ball",
            kind,
            vec![outline],
            vec![foot],
            2.0,
        ));
        // A bead's lowest side stands 1.996 from the ball's centre, on the
        // stretch of its arc past three quarters of a turn from one end.
        for (x, cut) in [(8.2, None), (8.2, Some(280.0)), (10.8, None)] {
            let (outline, foot) = beaded((x, 8.066_051_49), cut);
            cases.push(("a bead in the ball", kind, vec![outline], vec![foot], 2.0));
        }
        let (outline, top) = keyhole(2.670_394_85);
        cases.push(("a hollow in the ball", kind, vec![outline], vec![top], 2.0));
        let (outline, top) = grooved(4.0);
        cases.push(("a groove in the ball", kind, vec![outline], vec![top], 2.0));
    }
    for case in &cases {
        assert_refused(case);
    }
}

/// The step's nose rounded onto its foot round, on faces cut in two along
/// the way: the ball rolls over a seam between coplanar faces.
#[test]
fn a_round_rolls_over_a_face_split_in_two() {
    let (ri, ro, cut): (f64, f64, f64) = (2.4, 1.0, 7.6);
    let foot = (5.0 + ri, 5.0 + ri);
    let split = |after: bool| {
        let x = 8.0 - ro;
        let y = foot.1 - ((ri + ro).powi(2) - (x - foot.0).powi(2)).sqrt();
        let meet = toward(foot, ri, (x, y));
        let mut outline = vec![line((0.0, 0.0), (8.0, 0.0))];
        if after {
            outline.push(line((8.0, 0.0), (8.0, y)));
            outline.push(arc((x, y), (8.0, y), meet));
            outline.push(arc(foot, meet, (5.0, foot.1)));
        } else {
            outline.push(line((8.0, 0.0), (8.0, 5.0)));
            outline.push(line((8.0, 5.0), (cut, 5.0)));
            outline.push(line((cut, 5.0), (foot.0, 5.0)));
            outline.push(arc(foot, (foot.0, 5.0), (5.0, foot.1)));
        }
        outline.push(line((5.0, foot.1), (5.0, 9.0)));
        outline.push(line((5.0, 9.0), (0.0, 9.0)));
        outline.push(line((0.0, 9.0), (0.0, 0.0)));
        outline
    };
    for kind in [Kind::Prism, Kind::Turned] {
        check(&Case {
            name: "split tread",
            kind,
            before: vec![split(false)],
            picks: vec![(8.0, 5.0)],
            radius: ro,
            after: vec![split(true)],
        });
    }
}

/// A ledge of 0.9 under a wall: a foot round of 2 rides the ledge's rim.
fn ledge() -> (Vec<Seg>, P, f64) {
    let outline = polygon(&[
        (0.0, 0.0),
        (9.0, 0.0),
        (9.0, 4.0),
        (8.1, 4.0),
        (8.1, 10.0),
        (0.0, 10.0),
    ]);
    let (r, w): (f64, f64) = (2.0, 0.9);
    let h = (r * r - (r - w) * (r - w)).sqrt();
    // What the round fills, from the ledge's foot: the ball's centre stands
    // `r` out from the wall and `h` over the ledge.
    let filled = arc((r, h), (w, 0.0), (0.0, h)).area()
        + line((0.0, h), (0.0, 0.0)).area()
        + line((0.0, 0.0), (w, 0.0)).area();
    (outline, (8.1, 4.0), filled)
}

/// Stated tolerances, however loose, are not geometry: the round is the same.
/// A body with a cavity keeps it; one whose cavity stands in what the round
/// takes refuses.
#[test]
fn loose_tolerances_and_cavities_change_no_round() {
    let (outline, pick, filled) = ledge();
    for tolerance in [0.0, 1e-9, 1e-4] {
        let mut topo = Topology::new();
        let base = built(&mut topo, std::slice::from_ref(&outline), Kind::Prism, 1.0);
        for edge in solid_edges(&topo, base).unwrap() {
            let ends = topo.edge(edge).unwrap();
            let ends = [ends.start(), ends.end()];
            topo.edge_mut(edge)
                .unwrap()
                .set_tolerance(Some(tolerance))
                .unwrap();
            for vertex in ends {
                topo.vertex_mut(vertex)
                    .unwrap()
                    .set_tolerance(tolerance)
                    .unwrap();
            }
        }
        let edge = edge_at(&topo, base, lifted(Kind::Prism, pick, 1.0, 0.4, 0.0));
        let result = fillet_cascade(&mut topo, base, &[edge, edge], 2.0).unwrap();
        let label = format!("tolerance {tolerance:e}");
        assert_sound(&topo, result.solid, &label, 1.0);
        let grown = mass_properties(&topo, result.solid).unwrap().mass
            - mass_properties(&topo, base).unwrap().mass;
        assert!(
            (grown - filled * HEIGHT).abs() < 1e-9,
            "{label}: {grown} {filled}"
        );
    }

    // A low step, whose top round of 2 rides its foot, with a cavity either
    // deep inside or in the corner the round takes.
    let step = polygon(&[
        (0.0, 0.0),
        (11.0, 0.0),
        (11.0, 6.0),
        (8.0, 6.0),
        (8.0, 7.2),
        (0.0, 7.2),
    ]);
    for (corner, fits) in [((3.0, 3.0), true), ((7.6, 6.8), false)] {
        let mut topo = Topology::new();
        let base = built(&mut topo, std::slice::from_ref(&step), Kind::Prism, 1.0);
        let tool = make_box(&mut topo, 0.2, 0.2, 0.2).unwrap();
        let to = Mat4::translation(corner.0, corner.1, 1.0);
        transform_solid(&mut topo, tool, &to).unwrap();
        let hollow = boolean(&mut topo, BooleanOp::Cut, base, tool).unwrap();
        assert_eq!(topo.solid(hollow).unwrap().inner_shells().len(), 1);
        let edge = edge_at(&topo, hollow, Point3::new(8.0, 7.2, 1.3));
        let before = live_state(&topo);
        let result = fillet_cascade(&mut topo, hollow, &[edge], 2.0);
        if fits {
            let result = result.unwrap();
            assert_sound(&topo, result.solid, "hollow", 1.0);
            assert_eq!(topo.solid(result.solid).unwrap().inner_shells().len(), 1);
            let cavity = Point3::new(corner.0 + 0.1, corner.1 + 0.1, 1.1);
            let read = classify_points(&topo, result.solid, &[cavity], 1e-3, 1e-9).unwrap();
            assert_eq!(read[0], PointClassification::Outside);
        } else {
            assert!(result.is_err());
            assert_eq!(live_state(&topo), before);
        }
    }
}

/// Seams of a disc and the boss on it at other angles: the round is right or
/// refused, never wrong.
#[test]
fn a_boss_with_its_seam_elsewhere_rounds_right_or_refuses() {
    let (outline, pick, _) = ledge();
    for degrees in [0.0, 1e-7, 30.0, 180.0] {
        let mut topo = Topology::new();
        let disc = make_cylinder(&mut topo, 9.0, 4.0).unwrap();
        let boss = make_cylinder(&mut topo, 8.1, 6.0).unwrap();
        let to = Mat4::translation(0.0, 0.0, 4.0) * Mat4::rotation_z(f64::to_radians(degrees));
        transform_solid(&mut topo, boss, &to).unwrap();
        let part = boolean(&mut topo, BooleanOp::Fuse, disc, boss).unwrap();
        let whole = mass_properties(&topo, part).unwrap().mass;
        let expected: f64 = outline.iter().map(Seg::turned).sum();
        assert!((whole - expected).abs() < 1e-8);
        let edge = edge_at(&topo, part, lifted(Kind::Turned, pick, 1.0, 0.0, 1.1));
        let kept = live_state(&topo);
        if let Ok(result) = fillet_cascade(&mut topo, part, &[edge], 2.0) {
            assert_sound(&topo, result.solid, "seam", 1.0);
            let centre = (10.1, 4.0 + (4.0f64 - 1.1 * 1.1).sqrt());
            let after = [
                line((0.0, 0.0), (9.0, 0.0)),
                line((9.0, 0.0), (9.0, 4.0)),
                arc(centre, (9.0, 4.0), (8.1, centre.1)),
                line((8.1, centre.1), (8.1, 10.0)),
                line((8.1, 10.0), (0.0, 10.0)),
            ];
            let expected: f64 = after.iter().map(Seg::turned).sum();
            let volume = mass_properties(&topo, result.solid).unwrap().mass;
            assert!(
                (volume - expected).abs() < 1e-6,
                "{degrees}: {volume} {expected}"
            );
        } else {
            assert!(degrees != 0.0, "seams in line");
            assert_eq!(live_state(&topo), kept, "{degrees}");
        }
    }
}

/// A wall whose seam is stored in two pieces: the round shortens the piece
/// it ends on, and refuses one it would take whole.
#[test]
fn a_seam_in_two_pieces_is_shortened_only_within_its_first() {
    let (outline, pick, _) = ledge();
    for (level, fits) in [(7.0, true), (4.5, false)] {
        let mut topo = Topology::new();
        let base = built(&mut topo, std::slice::from_ref(&outline), Kind::Turned, 1.0);
        let wall = solid_faces(&topo, base)
            .unwrap()
            .into_iter()
            .find(|&face| match topo.face(face).unwrap().surface() {
                FaceSurface::Cylinder(cylinder) => cylinder.radius() < 8.5,
                _ => false,
            })
            .unwrap();
        let wire = topo.face(wall).unwrap().outer_wire();
        let uses = topo.wire(wire).unwrap().edges().to_vec();
        let seam = uses
            .iter()
            .map(OrientedEdge::edge)
            .find(|&edge| !topo.edge(edge).unwrap().is_closed())
            .unwrap();
        let ends = topo.edge(seam).unwrap();
        let (start, end) = (ends.start(), ends.end());
        let at = topo.vertex(start).unwrap().point();
        let middle = Point3::new(at.x(), at.y(), level);
        let middle = topo.add_vertex(Vertex::new(middle, 1e-7));
        let first = topo.add_edge(Edge::new(start, middle, EdgeCurve::Line));
        let second = topo.add_edge(Edge::new(middle, end, EdgeCurve::Line));
        let mut split = Vec::new();
        for use_ in uses {
            if use_.edge() != seam {
                split.push(use_);
            } else if use_.is_forward() {
                split.push(OrientedEdge::new(first, true));
                split.push(OrientedEdge::new(second, true));
            } else {
                split.push(OrientedEdge::new(second, false));
                split.push(OrientedEdge::new(first, false));
            }
        }
        topo.replace_boundary_wire(wire, Wire::new(split, true).unwrap())
            .unwrap();
        assert_sound(&topo, base, "split seam", 1.0);
        let edge = edge_at(&topo, base, lifted(Kind::Turned, pick, 1.0, 0.0, 1.1));
        let before = live_state(&topo);
        let result = fillet_cascade(&mut topo, base, &[edge], 2.0);
        assert_eq!(result.is_ok(), fits, "{level}");
        if let Ok(result) = result {
            assert_sound(&topo, result.solid, "split seam", 1.0);
        } else {
            assert_eq!(live_state(&topo), before);
        }
    }
}

/// Where a coordinate's own rounding nears the tolerance the round is still
/// right, or refused with the body as it was.
#[test]
fn a_round_far_from_the_origin_is_right_or_refused() {
    let (outline, pick, filled) = ledge();
    for far in [1e5, 1e7, 2e7, 1e8, 1e9] {
        let mut topo = Topology::new();
        let base = built(&mut topo, std::slice::from_ref(&outline), Kind::Prism, 1.0);
        let turn =
            rotation_degrees(Vec3::new(1.0, 2.0, 3.0), 37.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
        let matrix = Mat4::translation(far, -far, 0.5 * far) * turn;
        transform_solid(&mut topo, base, &matrix).unwrap();
        let at = matrix.mul_point(lifted(Kind::Prism, pick, 1.0, 0.4, 0.0));
        let edge = edge_at(&topo, base, at);
        let before = live_state(&topo);
        let Ok(result) = fillet_cascade(&mut topo, base, &[edge], 2.0) else {
            assert!(far > 1e6, "{far:e}: refused");
            assert_eq!(live_state(&topo), before, "{far:e}");
            continue;
        };
        assert_sound(&topo, result.solid, &format!("{far:e} out"), 1.0);
        let grown = mass_properties(&topo, result.solid).unwrap().mass
            - mass_properties(&topo, base).unwrap().mass;
        // Each face stands off by a few roundings of its coordinates.
        let loose = 1e3 * far * f64::EPSILON;
        assert!((grown - filled * HEIGHT).abs() < loose, "{far:e}: {grown}");
    }
}

/// Store every circular edge of `solid` the other way round: its ends
/// exchanged, its trim descending, and each use turned over.
fn turn_arcs_over(topo: &mut Topology, solid: SolidId) {
    let mut turned = BTreeMap::new();
    for id in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(id).unwrap().clone();
        if matches!(edge.curve(), EdgeCurve::Circle(_)) {
            let (t0, t1) = edge.strict_domain().unwrap();
            let mut over = Edge::new(edge.end(), edge.start(), edge.curve().clone());
            over.set_trim(Some((t1, t0)));
            turned.insert(id.index(), topo.add_edge(over));
        }
    }
    for face in solid_faces(topo, solid).unwrap() {
        for wire in face_wires(topo, face).unwrap() {
            let uses = topo.wire(wire).unwrap().edges().to_vec();
            let uses = uses
                .into_iter()
                .map(|use_| match turned.get(&use_.edge().index()) {
                    Some(&over) => OrientedEdge::new(over, !use_.is_forward()),
                    None => use_,
                })
                .collect();
            topo.replace_boundary_wire(wire, Wire::new(uses, true).unwrap())
                .unwrap();
        }
    }
}

/// Which way round an edge is stored decides nothing.
#[test]
fn arcs_stored_the_other_way_round_change_no_round() {
    let (riding, pick, _) = ledge();
    let (ri, ro) = (2.4, 1.0);
    let foot = (5.0 + ri, 5.0 + ri);
    let mut rolling = polygon(&STEP);
    rolling[2] = line((8.0, 5.0), (foot.0, 5.0));
    rolling[3] = arc(foot, (foot.0, 5.0), (5.0, foot.1));
    rolling.insert(4, line((5.0, foot.1), (5.0, 9.0)));
    for (outline, pick, radius) in [(riding, pick, 2.0), (rolling, (8.0, 5.0), ro)] {
        for kind in [Kind::Prism, Kind::Turned] {
            let volumes = [false, true].map(|over| {
                let mut topo = Topology::new();
                let base = built(&mut topo, std::slice::from_ref(&outline), kind, 1.0);
                if over {
                    turn_arcs_over(&mut topo, base);
                    assert_sound(&topo, base, "turned over", 1.0);
                }
                let edge = edge_at(&topo, base, lifted(kind, pick, 1.0, 0.4, 1.1));
                let result = fillet_cascade(&mut topo, base, &[edge], radius)
                    .unwrap_or_else(|e| panic!("{kind:?} {over}: {e}"));
                assert_sound(&topo, result.solid, "arcs over", 1.0);
                mass_properties(&topo, result.solid).unwrap().mass
            });
            assert!((volumes[0] - volumes[1]).abs() < 1e-8, "{volumes:?}");
        }
    }
}
