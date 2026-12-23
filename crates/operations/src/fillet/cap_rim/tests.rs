//! Rounds along the rim of a flat face, joined at corners whose upright edge
//! stays sharp: turns from a hair to nearly a half turn, between lines and
//! arcs, both edges named or one (conformance families
//! `slight-kinks-between-arcs` and `slight-corners-of-a-top-loop`).
//!
//! Every part is a plan of lines and arcs with upright walls. The oracle
//! works in the plan alone and shares nothing with the engine: at a depth the
//! round has bitten `w` into the plan, its boundary is the plan's with each
//! named piece moved in by `w` and the pieces cut where their carriers cross.
//! The volume is that area summed over the depths, and material is probed
//! against the same outlines by winding.
//!
//! The engine is called by itself: the ones before it build some of these
//! parts too, with other corners.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::OperationsError;
use crate::blend_ops::{
    BlendResult, cap_rim_attempt, fillet_cascade, fillet_cascade_mitered, fillet_v2,
};
use crate::boolean::{BooleanOp, boolean};
use crate::classify::{PointClassification, classify_points};
use crate::distance::point_to_edge;
use crate::extrude::extrude;
use crate::measure::mass_properties;
use crate::primitives::{make_box, make_cylinder, make_sphere};
use crate::tessellate::tessellate_solid;
use crate::transform::{rotation_degrees, transform_solid};
use crate::validate::validate_solid;
use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::topology::live_state;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

type P = (f64, f64);

fn add(a: P, b: P, s: f64) -> P {
    (s.mul_add(b.0, a.0), s.mul_add(b.1, a.1))
}

fn apart(a: P, b: P) -> f64 {
    (a.0 - b.0).hypot(a.1 - b.1)
}

/// A piece of the plan's boundary, run with the material on its left.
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

impl Seg {
    fn at(&self, f: f64) -> P {
        match *self {
            Self::Line(a, b) => add(a, (b.0 - a.0, b.1 - a.1), f),
            Self::Arc { c, r, start, sweep } => {
                let t = f.mul_add(sweep, start);
                add(c, (t.cos(), t.sin()), r)
            }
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

    /// The piece moved `w` to its left.
    fn moved(&self, w: f64) -> Self {
        match *self {
            Self::Line(a, b) => {
                let d = apart(a, b);
                let left = ((a.1 - b.1) / d, (b.0 - a.0) / d);
                Self::Line(add(a, left, w), add(b, left, w))
            }
            Self::Arc { c, r, start, sweep } => Self::Arc {
                c,
                r: r - w * sweep.signum(),
                start,
                sweep,
            },
        }
    }

    /// The piece's own carrier between two new ends near its old ones.
    fn between(&self, a: P, b: P) -> Self {
        match *self {
            Self::Line(..) => Self::Line(a, b),
            Self::Arc { c, r, start, sweep } => {
                let near = |p: P, t: f64| {
                    let to = (p.1 - c.1).atan2(p.0 - c.0);
                    t + (to - t + PI).rem_euclid(TAU) - PI
                };
                let from = near(a, start);
                Self::Arc {
                    c,
                    r,
                    start: from,
                    sweep: near(b, start + sweep) - from,
                }
            }
        }
    }
}

/// Where the carriers of two pieces cross, nearest to `by`; not a number
/// where they do not.
fn crossing(a: &Seg, b: &Seg, by: P) -> P {
    let nearest = |points: [P; 2]| {
        if apart(points[0], by) <= apart(points[1], by) {
            points[0]
        } else {
            points[1]
        }
    };
    match (*a, *b) {
        (Seg::Line(p, q), Seg::Line(s, t)) => {
            let (u, v) = ((q.0 - p.0, q.1 - p.1), (t.0 - s.0, t.1 - s.1));
            let f = (s.0 - p.0).mul_add(v.1, -((s.1 - p.1) * v.0)) / u.0.mul_add(v.1, -(u.1 * v.0));
            add(p, u, f)
        }
        (Seg::Line(p, q), Seg::Arc { c, r, .. }) | (Seg::Arc { c, r, .. }, Seg::Line(p, q)) => {
            let d = apart(p, q);
            let u = ((q.0 - p.0) / d, (q.1 - p.1) / d);
            let along = (c.0 - p.0).mul_add(u.0, (c.1 - p.1) * u.1);
            let foot = add(p, u, along);
            let half = (r * r - apart(foot, c).powi(2)).sqrt();
            nearest([add(foot, u, half), add(foot, u, -half)])
        }
        (Seg::Arc { c, r, .. }, Seg::Arc { c: e, r: s, .. }) => {
            let d = apart(c, e);
            let u = ((e.0 - c.0) / d, (e.1 - c.1) / d);
            let along = (r * r - s * s + d * d) / (2.0 * d);
            let half = (r * r - along * along).sqrt();
            let foot = add(c, u, along);
            nearest([add(foot, (-u.1, u.0), half), add(foot, (-u.1, u.0), -half)])
        }
    }
}

/// A closed run of pieces and which of them are rounded.
#[derive(Clone, Debug)]
struct Loop {
    segs: Vec<Seg>,
    named: Vec<bool>,
}

impl Loop {
    /// The boundary once the round has bitten `w` into it.
    fn bitten(&self, w: f64) -> Vec<Seg> {
        const STEPS: u32 = 40;
        let count = self.segs.len();
        let mut corners: Vec<P> = self.segs.iter().map(|seg| seg.at(0.0)).collect();
        for step in 1..=STEPS {
            let w = w * f64::from(step) / f64::from(STEPS);
            for i in 0..count {
                let before = (i + count - 1) % count;
                let inset = |i: usize| if self.named[i] { w } else { 0.0 };
                if inset(i) == 0.0 && inset(before) == 0.0 {
                    continue;
                }
                let (a, b) = (
                    self.segs[before].moved(inset(before)),
                    self.segs[i].moved(inset(i)),
                );
                let (p, q) = (a.at(1.0), b.at(0.0));
                // A turn under a hundred-thousandth leaves the moved ends
                // together, further than their crossing can be read.
                corners[i] = if apart(p, q) < 1e-5 * w {
                    add(p, (q.0 - p.0, q.1 - p.1), 0.5)
                } else {
                    crossing(&a, &b, corners[i])
                };
            }
        }
        (0..count)
            .map(|i| {
                self.segs[i]
                    .moved(if self.named[i] { w } else { 0.0 })
                    .between(corners[i], corners[(i + 1) % count])
            })
            .collect()
    }

    /// How far the boundary turns where piece `i` begins.
    fn turn(&self, i: usize) -> f64 {
        let along = |seg: &Seg, f: f64| match *seg {
            Seg::Line(a, b) => (b.1 - a.1).atan2(b.0 - a.0),
            Seg::Arc { start, sweep, .. } => f.mul_add(sweep, start) + FRAC_PI_2.copysign(sweep),
        };
        let before = &self.segs[(i + self.segs.len() - 1) % self.segs.len()];
        let turn = along(&self.segs[i], 0.0) - along(before, 1.0);
        (turn + PI).rem_euclid(TAU) - PI
    }
}

/// Whether every round runs to the corners it is named to and is cut there.
#[derive(PartialEq, Debug)]
enum Fit {
    Yes,
    /// A wall leaves a round before the round is full, and never cuts it.
    Uncut,
    /// The chain runs on past a corner with one edge named.
    RunsOn,
}

impl Case {
    fn fit(&self) -> Fit {
        for run in &self.loops {
            let count = run.segs.len();
            for i in 0..count {
                let named = [run.named[(i + count - 1) % count], run.named[i]];
                if named[0] != named[1] && run.turn(i).abs() < 0.18 {
                    return Fit::RunsOn;
                }
            }
        }
        // `max` would pass over what is not a number.
        if area(&self.loops, self.radius).is_nan() {
            return Fit::Uncut;
        }
        Fit::Yes
    }
}

fn area(loops: &[Loop], w: f64) -> f64 {
    loops
        .iter()
        .flat_map(|run| run.bitten(w))
        .map(|seg| seg.area())
        .sum()
}

/// What the rounds take from, or give to, the part.
fn bite(loops: &[Loop], radius: f64) -> f64 {
    const STEPS: u32 = 480;
    let whole = area(loops, 0.0);
    let h = FRAC_PI_2 / f64::from(STEPS);
    let at = |i: u32| {
        let (sin, cos) = (f64::from(i) * h).sin_cos();
        let _ = sin;
        (whole - area(loops, radius * (1.0 - cos))) * radius * cos
    };
    let sum: f64 = (0..=STEPS)
        .map(|i| {
            let weight = match i {
                0 | STEPS => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * at(i)
        })
        .sum();
    sum * h / 3.0
}

fn winds(outlines: &[Vec<Seg>], p: P) -> (bool, f64) {
    let (mut turned, mut near) = (0.0, f64::INFINITY);
    for seg in outlines.iter().flatten() {
        let steps = match seg {
            Seg::Line(..) => 40,
            Seg::Arc { .. } => 200,
        };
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

/// What stands on the plan.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// The plan, `HEIGHT` high, rounded along its top.
    Block,
    /// The plan is the floor of a pocket in a block of `POCKET`, or the plate
    /// round a post where it has a hole; rounded along the foot of its walls.
    Floor,
}

const HEIGHT: f64 = 6.0;
/// Where the floor of a `Floor` part lies.
const FLOOR: f64 = 2.0;
/// Its block, from corner to corner.
const POCKET: [P; 2] = [(-14.0, -14.0), (14.0, 14.0)];

#[derive(Clone, Debug)]
struct Case {
    name: String,
    kind: Kind,
    loops: Vec<Loop>,
    radius: f64,
}

fn face_of(topo: &mut Topology, loops: &[Loop], scale: f64) -> remus_topology::face::FaceId {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let mut wires: Vec<WireId> = Vec::new();
    for run in loops {
        let segs: Vec<Seg> = run.segs.iter().map(|seg| seg.scaled(scale)).collect();
        let place = |p: P| Point3::new(p.0, p.1, 0.0);
        let vertices: Vec<_> = segs
            .iter()
            .map(|seg| topo.add_vertex(Vertex::new(place(seg.at(0.0)), 1e-7)))
            .collect();
        let uses = segs
            .iter()
            .enumerate()
            .map(|(i, seg)| {
                let (a, b) = (vertices[i], vertices[(i + 1) % segs.len()]);
                let edge = match *seg {
                    Seg::Line(..) => Edge::new(a, b, EdgeCurve::Line),
                    Seg::Arc { c, r, sweep, .. } => {
                        let from = place(seg.at(0.0)) - place(c);
                        let turn = if sweep > 0.0 { up } else { -up };
                        let circle = Circle3D::new_with_ref(place(c), turn, r, from).unwrap();
                        let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle));
                        edge.set_trim(Some((0.0, sweep.abs())));
                        edge
                    }
                };
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        wires.push(topo.add_wire(Wire::new(uses, true).unwrap()));
    }
    let outer = wires.remove(0);
    topo.add_face(Face::new(
        outer,
        wires,
        FaceSurface::Plane { normal: up, d: 0.0 },
    ))
}

fn built(topo: &mut Topology, case: &Case, scale: f64) -> SolidId {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let face = face_of(topo, &case.loops, scale);
    if case.kind == Kind::Block {
        return extrude(topo, face, up, HEIGHT * scale).unwrap();
    }
    let air = extrude(topo, face, up, HEIGHT * scale).unwrap();
    transform_solid(topo, air, &Mat4::translation(0.0, 0.0, FLOOR * scale)).unwrap();
    let [low, high] = POCKET;
    let block = make_box(
        topo,
        (high.0 - low.0) * scale,
        (high.1 - low.1) * scale,
        HEIGHT * scale,
    )
    .unwrap();
    let to = Mat4::translation(low.0 * scale, low.1 * scale, 0.0);
    transform_solid(topo, block, &to).unwrap();
    boolean(topo, BooleanOp::Cut, block, air).unwrap()
}

/// A point of the plan `t` from the rounded face along its walls.
fn lifted(kind: Kind, p: P, t: f64, scale: f64) -> Point3 {
    let z = match kind {
        Kind::Block => HEIGHT - t,
        Kind::Floor => FLOOR + t,
    };
    Point3::new(p.0 * scale, p.1 * scale, z * scale)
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

/// Valid by both validators, on analytic faces, every edge on both of its
/// faces, with a closed and consistently wound mesh.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str, scale: f64, slack: f64) {
    let options = remus_check::validate::ValidateOptions::default();
    let strict = remus_check::validate::validate_solid(topo, solid, &options).unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let faces = solid_faces(topo, solid).unwrap();
    for &face in &faces {
        let surface = topo.face(face).unwrap().surface();
        assert!(
            !matches!(surface, FaceSurface::Nurbs(_)),
            "{label}: fitted face"
        );
    }
    let beside = edge_to_face_map(topo, solid).unwrap();
    for edge in solid_edges(topo, solid).unwrap() {
        let data = topo.edge(edge).unwrap();
        let ends = [data.start(), data.end()].map(|v| topo.vertex(v).unwrap().point());
        let (t0, t1) = data.strict_domain().unwrap();
        for i in 0..=16 {
            let t = (t1 - t0).mul_add(f64::from(i) / 16.0, t0);
            let p = data.curve().evaluate_with_endpoints(t, ends[0], ends[1]);
            for &face in &beside[&edge.index()] {
                let surface = topo.face(face).unwrap().surface();
                let off = if let FaceSurface::Plane { normal, d } = surface {
                    (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs()
                } else {
                    let (u, v) = surface.project_point(p).unwrap();
                    (surface.evaluate(u, v).unwrap() - p).length()
                };
                assert!(
                    off <= 2e-8 * scale.max(1.0) + slack,
                    "{label}: edge {off} off {}",
                    surface.type_tag()
                );
            }
        }
    }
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

fn picks(topo: &Topology, solid: SolidId, case: &Case, scale: f64, to: &Mat4) -> Vec<EdgeId> {
    let mut picks = Vec::new();
    for run in &case.loops {
        for (seg, _) in run.segs.iter().zip(&run.named).filter(|(_, named)| **named) {
            let p = lifted(case.kind, seg.at(0.43), 0.0, scale);
            picks.push(edge_at(topo, solid, to.mul_point(p)));
        }
    }
    picks
}

/// The result against the oracle, the source being `before` in volume.
fn assert_right(
    topo: &Topology,
    result: &BlendResult,
    case: &Case,
    (scale, to, loose): (f64, &Mat4, f64),
    before: f64,
    label: &str,
) {
    assert_sound(topo, result.solid, label, scale, loose * scale);
    let sign = if case.kind == Kind::Block { -1.0 } else { 1.0 };
    let expected = (sign * bite(&case.loops, case.radius)).mul_add(scale.powi(3), before);
    let volume = mass_properties(topo, result.solid).unwrap().mass;
    // Where a wall cuts a round at a glancing angle, the measurement of the
    // band's long tip leaves a few millionths.
    assert!(
        (volume - expected).abs() <= (loose * 1e3).max(5e-6) * scale.powi(3),
        "{label}: volume {volume} against {expected}, from {before}"
    );
    // Material at three depths of the round, on a grid over the plan.
    let mut points = Vec::new();
    let mut inside = Vec::new();
    for turn in [0.3_f64, 0.8, 1.25] {
        let w = case.radius * (1.0 - turn.cos());
        let t = case.radius * (1.0 - turn.sin());
        let outlines: Vec<Vec<Seg>> = case.loops.iter().map(|run| run.bitten(w)).collect();
        for run in &case.loops {
            for (seg, named) in run.segs.iter().zip(&run.named) {
                if !named {
                    continue;
                }
                // Beside the round's surface at that depth, along each piece
                // and past both of its ends.
                for f in [-0.05, 0.02, 0.1, 0.35, 0.62, 0.9, 0.98, 1.05] {
                    for off in [-0.3, -0.06, 0.06, 0.3] {
                        let p = seg.moved(w + off * case.radius).at(f);
                        let (held, near) = winds(&outlines, p);
                        if near < 0.04 * case.radius {
                            continue;
                        }
                        points.push(to.mul_point(lifted(case.kind, p, t, scale)));
                        inside.push(held == (case.kind == Kind::Block));
                    }
                }
            }
        }
    }
    assert!(points.len() > 20, "{label}: {} probes", points.len());
    let read = classify_points(topo, result.solid, &points, 1e-3 * scale, 1e-9).unwrap();
    for ((read, held), p) in read.iter().zip(inside).zip(points) {
        let want = if held {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(*read, want, "{label}: {p:?}");
    }
}

/// Every face either side of the round accounted for once.
fn assert_recorded(topo: &Topology, base: SolidId, result: &BlendResult, label: &str) {
    let origins = result.face_origins.as_ref().expect("a face record");
    let mut from: Vec<_> = origins.survived.iter().map(|&(a, _)| a).collect();
    from.extend(&origins.deleted);
    from.compact_sort_unstable();
    let mut faces = solid_faces(topo, base).unwrap();
    faces.compact_sort_unstable();
    assert_eq!(from, faces, "{label}: input faces");
    let mut to: Vec<_> = origins.survived.iter().map(|&(_, b)| b).collect();
    to.extend(origins.created.iter().map(|&(face, _)| face));
    to.compact_sort_unstable();
    let mut faces = solid_faces(topo, result.solid).unwrap();
    faces.compact_sort_unstable();
    assert_eq!(to, faces, "{label}: result faces");
}

/// How a part is moved, and what its rounding there leaves of a volume,
/// relative to the size of the part.
fn placements(scale: f64) -> Vec<(&'static str, Mat4, f64)> {
    let zero = Point3::new(0.0, 0.0, 0.0);
    let turn = rotation_degrees(Vec3::new(1.0, 2.0, 3.0), 37.0, zero).unwrap();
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

/// Build and round `case` at each of `scales` and at the placements `at`
/// picks. Where not `all` of them must build, a refusal passes past a
/// hundredth and a hundred times the size.
fn check_at(case: &Case, scales: &[f64], at: impl Fn(&str) -> bool, all: bool) {
    match case.fit() {
        Fit::RunsOn => return,
        Fit::Uncut => {
            assert!(!attempt(case, |_, solid| solid), "{}: built", case.name);
            return;
        }
        Fit::Yes => {}
    }
    let taken = bite(&case.loops, case.radius);
    assert!(taken > 1e-6, "{}: nothing to round", case.name);
    for &scale in scales {
        for (place, matrix, loose) in placements(scale) {
            if !at(place) {
                continue;
            }
            let label = format!("{} at {scale}, {place}", case.name);
            let mut topo = Topology::new();
            let base = built(&mut topo, case, scale);
            transform_solid(&mut topo, base, &matrix).unwrap();
            let mut edges = picks(&topo, base, case, scale, &matrix);
            // The order the edges are named in decides nothing.
            if scale > 1.0 {
                edges.reverse();
            }
            let before = mass_properties(&topo, base).unwrap().mass;
            let state = live_state(&topo);
            let result = cap_rim_attempt(&mut topo, base, &edges, case.radius * scale);
            let result = match result {
                Ok(result) => result,
                Err(e) => {
                    assert_eq!(live_state(&topo), state, "{label}: changed");
                    // A part a thousandth the size, or a million sizes out,
                    // may be past what the tolerances can prove.
                    assert!(!all && !(0.01..=100.0).contains(&scale), "{label}: {e}");
                    continue;
                }
            };
            assert_right(
                &topo,
                &result,
                case,
                (scale, &matrix, loose),
                before,
                &label,
            );
            assert_recorded(&topo, base, &result, &label);
            let after = mass_properties(&topo, base).unwrap().mass;
            assert!((after - before).abs() <= f64::EPSILON * before, "{label}");
        }
    }
}

fn check(case: &Case) {
    check_at(case, &[1e-2, 1.0, 1e2], |_| true, true);
}

/// `case` at its own size, as drawn and turned out of the way.
fn check_once(case: &Case) {
    check_at(case, &[1.0], |place| place == "turned, 1e4 out", true);
}

/// The arc from `a` to `b` whose tangent at `a` leans `lean` off the way to
/// `b`: to the right of it where positive, so the arc bows out of a plan run
/// counter-clockwise.
fn bowed(a: P, b: P, lean: f64) -> Seg {
    if lean == 0.0 {
        return Seg::Line(a, b);
    }
    let d = apart(a, b);
    let r = 0.5 * d / lean.sin().abs();
    let left = ((a.1 - b.1) / d, (b.0 - a.0) / d);
    let middle = add(a, (b.0 - a.0, b.1 - a.1), 0.5);
    let c = add(middle, left, r * lean.cos() * lean.signum());
    Seg::Arc {
        c,
        r,
        start: (a.1 - c.1).atan2(a.0 - c.0),
        sweep: 2.0 * lean,
    }
}

/// A plan through `corners`, each piece bowed by its lean.
fn plan(corners: &[(f64, f64, f64)], named: &[usize]) -> Loop {
    let count = corners.len();
    let segs = (0..count)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % count]);
            bowed((a.0, a.1), (b.0, b.1), a.2)
        })
        .collect();
    Loop {
        segs,
        named: (0..count).map(|i| named.contains(&i)).collect(),
    }
}

/// The same boundary run the other way, as a hole.
fn hole(run: &Loop) -> Loop {
    let segs = run
        .segs
        .iter()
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
        .collect();
    Loop {
        segs,
        named: run.named.iter().rev().copied().collect(),
    }
}

fn frame() -> Loop {
    let (l, h) = (POCKET[0].0, POCKET[1].0);
    plan(&[(l, l, 0.0), (h, l, 0.0), (h, h, 0.0), (l, h, 0.0)], &[])
}

/// A half disc's plan whose arc turns by `kink` half way round: outward where
/// positive.
fn kinked(kink: f64, named: &[usize]) -> Loop {
    // Each arc spans the chord from an end of the diameter to `(0, y)`.
    // They differ, so that no kink makes one circle of them.
    let (long, short, y) = (7.0_f64, 6.0_f64, 5.0_f64);
    let leans = [long, short].map(|x| y.atan2(x) - 0.5 * kink);
    plan(
        &[
            (-short, 0.0, 0.0),
            (long, 0.0, leans[0]),
            (0.0, y, leans[1]),
        ],
        named,
    )
}

const HAIRS: [f64; 7] = [1e-8, 1e-7, 1e-6, 1e-5, 5e-4, 0.017_453_3, 0.261_799];

/// Two arcs of a rim that meet at a slight kink run on through it, whether
/// one or both are named.
#[test]
fn a_round_runs_through_a_slight_kink_between_arcs() {
    for kink in HAIRS {
        for turn in [1.0, -1.0] {
            let case = Case {
                name: format!("kink of {}", kink * turn),
                kind: Kind::Block,
                loops: vec![kinked(kink * turn, &[1, 2])],
                radius: 0.8,
            };
            // Every size and placement of one that is a crease and one that
            // is not.
            if [1e-7, 0.017_453_3].contains(&kink) && turn > 0.0 {
                check(&case);
            } else {
                check_once(&case);
            }
        }
        // One named: under the chain's own limit it runs on all the same.
        if kink > 0.1 {
            continue;
        }
        let case = Case {
            name: format!("kink of {kink}, one named"),
            kind: Kind::Block,
            loops: vec![kinked(kink, &[1, 2])],
            radius: 0.8,
        };
        let mut topo = Topology::new();
        let base = built(&mut topo, &case, 1.0);
        let before = mass_properties(&topo, base).unwrap().mass;
        let edges = picks(&topo, base, &case, 1.0, &Mat4::identity());
        for &edge in &edges {
            let mut topo = topo.clone();
            let result = cap_rim_attempt(&mut topo, base, &[edge], 0.8)
                .unwrap_or_else(|e| panic!("{}: {e}", case.name));
            let how = (1.0, &Mat4::identity(), 1e-9);
            assert_right(&topo, &result, &case, how, before, &case.name);
        }
    }
}

/// A corner at the origin between two edges nine long, the material taking up
/// `inside` of the turn there, both edges bowed. The far side is straight.
fn wedge(inside: f64, leans: [f64; 2], named: &[usize]) -> Loop {
    let at = |r: f64, f: f64| {
        let (sin, cos) = (f * inside).sin_cos();
        (r * cos, r * sin)
    };
    let (a, b) = (at(9.0, 0.0), at(9.0, 1.0));
    let (m, n) = (at(12.0, 1.0 / 3.0), at(12.0, 2.0 / 3.0));
    plan(
        &[
            (0.0, 0.0, leans[0]),
            (a.0, a.1, 0.0),
            (m.0, m.1, 0.0),
            (n.0, n.1, 0.0),
            (b.0, b.1, leans[1]),
        ],
        named,
    )
}

const TURNS: [f64; 10] = [
    0.7,
    1.2,
    FRAC_PI_2,
    2.0,
    2.6,
    3.0,
    3.3,
    3.9,
    4.712_388_980_384_69,
    5.2,
];
const LEANS: [[f64; 2]; 4] = [[0.0, 0.0], [0.3, 0.0], [-0.25, 0.35], [0.2, 0.2]];

/// Two rounds of one height at a corner whose upright stays sharp are
/// trimmed against each other; one alone runs on until the next wall cuts it.
/// Along the top of a block and along the foot of a pocket's walls, material
/// taking up anything from a sharp point to most of the turn.
#[test]
fn rounds_meet_at_corners_of_any_turn() {
    for (i, inside) in TURNS.into_iter().enumerate() {
        for (j, leans) in LEANS.into_iter().enumerate() {
            for named in [&[0, 4][..], &[0], &[4]] {
                let kind = if (i + j) % 2 == 0 {
                    Kind::Block
                } else {
                    Kind::Floor
                };
                check_once(&Case {
                    name: format!("{inside} of {kind:?}, bowed {leans:?}, {named:?} named"),
                    kind,
                    loops: vec![wedge(inside, leans, named)],
                    radius: 0.7,
                });
            }
        }
    }
}

/// The same corners where the cap lies outside them: round the mouth of a
/// hole, and round the foot of a post.
#[test]
fn rounds_meet_round_a_hole_and_a_post() {
    for (i, inside) in TURNS.into_iter().enumerate() {
        let leans = LEANS[i % LEANS.len()];
        for (kind, named) in [
            (Kind::Block, &[0, 4][..]),
            (Kind::Floor, &[0, 4]),
            (Kind::Block, &[4]),
            (Kind::Floor, &[0]),
        ] {
            check_once(&Case {
                name: format!("{inside} out of {kind:?}, bowed {leans:?}, {named:?} named"),
                kind,
                loops: vec![frame(), hole(&wedge(inside, leans, named))],
                radius: 0.7,
            });
        }
    }
}

/// Parts a thousandth and a thousand times the size, right or refused.
#[test]
fn tiny_and_huge_parts_are_right_or_refused() {
    for kind in [Kind::Block, Kind::Floor] {
        for (inside, leans, named) in [
            (2.6, [-0.25, 0.35], &[0, 4][..]),
            (3.9, [0.3, 0.0], &[0]),
            (1.2, [0.0, 0.0], &[0, 4]),
        ] {
            let case = Case {
                name: format!("{inside} of {kind:?}"),
                kind,
                loops: vec![wedge(inside, leans, named)],
                radius: 0.7,
            };
            check_at(&case, &[1e-2, 1e2], |_| true, true);
            check_at(&case, &[1e-3, 1e3], |_| true, false);
        }
    }
}

/// Out where a coordinate rounds to a part of the tolerance and past it, a
/// round is right to that rounding or refused.
#[test]
fn a_round_far_from_the_origin_is_right_or_refused() {
    for (kind, inside, leans, named) in [
        (Kind::Block, 2.6, [-0.25, 0.35], &[0, 4][..]),
        (Kind::Floor, 1.2, [0.0, 0.0], &[4]),
    ] {
        let case = Case {
            name: "far".into(),
            kind,
            loops: vec![wedge(inside, leans, named)],
            radius: 0.7,
        };
        for far in [1e7, 2.5e7, 1e8, 1e9] {
            let to = Mat4::translation(far, -0.7 * far, 0.4 * far);
            let mut topo = Topology::new();
            let base = built(&mut topo, &case, 1.0);
            let before = mass_properties(&topo, base).unwrap().mass;
            transform_solid(&mut topo, base, &to).unwrap();
            let edges = picks(&topo, base, &case, 1.0, &to);
            let state = live_state(&topo);
            let Ok(result) = cap_rim_attempt(&mut topo, base, &edges, case.radius) else {
                assert_eq!(live_state(&topo), state, "{far:e}: changed");
                continue;
            };
            assert!(far < 1e8, "{far:e}: built");
            let loose = 1e2 * far * f64::EPSILON;
            let label = format!("{far:e} out");
            assert_right(&topo, &result, &case, (1.0, &to, loose), before, &label);
        }
    }
}

/// `case` built, changed by `edit`, and rounded: the result right against the
/// plan, or refused with nothing changed. Whether it was built.
fn attempt(case: &Case, edit: impl Fn(&mut Topology, SolidId) -> SolidId) -> bool {
    attempt_at(case, 1.0, edit)
}

fn attempt_at(case: &Case, scale: f64, edit: impl Fn(&mut Topology, SolidId) -> SolidId) -> bool {
    let mut topo = Topology::new();
    let base = built(&mut topo, case, scale);
    let base = edit(&mut topo, base);
    let report = validate_solid(&topo, base).unwrap();
    assert!(report.is_valid(), "{}: {:?}", case.name, report.issues);
    let edges = picks(&topo, base, case, scale, &Mat4::identity());
    let before = mass_properties(&topo, base).unwrap().mass;
    let state = live_state(&topo);
    let result = cap_rim_attempt(&mut topo, base, &edges, case.radius * scale);
    let Ok(result) = result else {
        assert_eq!(live_state(&topo), state, "{}: changed", case.name);
        return false;
    };
    let how = (scale, &Mat4::identity(), 1e-9);
    assert_right(&topo, &result, case, how, before, &case.name);
    true
}

const HAIR: [f64; 6] = [-1e-2, -1e-6, -1e-9, 1e-9, 1e-6, 1e-2];

/// Two rounds from opposite sides of a cap, and one from each side of a
/// narrow wall between them, as they come to touch.
#[test]
fn rounds_that_would_meet_across_the_cap_are_refused() {
    for hair in HAIR {
        // A strip `2 + hair` wide, kinked half way along both sides.
        let half = 1.0 + 0.5 * hair;
        let strip = plan(
            &[
                (-6.0, -half, 0.0),
                (0.0, -half, 0.0),
                (6.0, -half - 0.2, 0.0),
                (6.0, half + 0.2, 0.0),
                (0.0, half, 0.0),
                (-6.0, half, 0.0),
            ],
            &[0, 1, 3, 4],
        );
        let built = attempt(
            &Case {
                name: format!("strip {hair}"),
                kind: Kind::Block,
                loops: vec![strip],
                radius: 1.0,
            },
            |_, solid| solid,
        );
        if hair.abs() > 1e-3 {
            assert_eq!(built, hair > 0.0, "strip {hair}");
        }
        assert!(!built || hair > 0.0, "strip {hair}");
    }
}

/// A short edge shrinks from both ends as the rounds move in, whether it is
/// named itself or cuts the rounds beside it. One that would vanish before
/// the rounds are full stops them, along a block's top and a pocket's floor.
#[test]
fn a_short_edge_between_two_corners_must_outlast_the_round() {
    // Corners of 135°: a mitre takes `w tan(π/8)` from each edge at it, a cut
    // `w / sin(π/4)` from the edge that is not named.
    for (named, gone) in [
        (&[1, 2, 3][..], 2.0 * (PI / 8.0).tan()),
        (&[1, 3], 2.0 * 2.0_f64.sqrt()),
    ] {
        for kind in [Kind::Block, Kind::Floor] {
            for hair in HAIR {
                let half = 0.5 * (gone + hair);
                let run = plan(
                    &[
                        (-half - 5.0, -5.0, 0.0),
                        (half + 5.0, -5.0, 0.0),
                        (half, 0.0, 0.0),
                        (-half, 0.0, 0.0),
                    ],
                    named,
                );
                let name = format!("short {hair} of {kind:?}, {named:?} named");
                let case = Case {
                    name: name.clone(),
                    kind,
                    loops: vec![run],
                    radius: 1.0,
                };
                let built = attempt(&case, |_, solid| solid);
                if hair.abs() > 1e-3 {
                    assert_eq!(built, hair > 0.0, "{name}");
                }
                assert!(!built || hair > 0.0, "{name}");
            }
        }
    }
}

fn drill(topo: &mut Topology, solid: SolidId, radius: f64, to: &Mat4) -> SolidId {
    let bit = make_cylinder(topo, radius, 40.0).unwrap();
    transform_solid(topo, bit, to).unwrap();
    boolean(topo, BooleanOp::Cut, solid, bit).unwrap()
}

/// A hole through the cap beside a round, and one through the wall under it.
/// The round is right while it is clear of both and refused once it is not.
#[test]
fn a_hole_the_round_would_reach_stops_it() {
    let run = kinked(0.017, &[1, 2]);
    let zero = Point3::new(0.0, 0.0, 0.0);
    for hair in HAIR {
        // Straight down at `(0, 5 − 1 − 0.6 − hair)`: the kink's own corner
        // stands furthest from the round.
        let case = |name: &str| Case {
            name: format!("{name} {hair}"),
            kind: Kind::Block,
            loops: vec![run.clone()],
            radius: 1.0,
        };
        let Seg::Arc { c, r, start, sweep } = run.segs[1] else {
            panic!("an arc");
        };
        let middle = 0.5f64.mul_add(sweep, start);
        let at = add(c, (middle.cos(), middle.sin()), r - 1.6 - hair);
        let down = |topo: &mut Topology, solid| {
            drill(topo, solid, 0.6, &Mat4::translation(at.0, at.1, -10.0))
        };
        // The oracle's volume is a difference, so the hole is no part of it;
        // no probe lies in it either.
        let built = attempt(&case("bore"), down);
        if hair.abs() > 1e-3 {
            assert_eq!(built, hair > 0.0, "bore {hair}");
        }
        assert!(!built || hair > 0.0, "bore {hair}");
        // Level, square to the flat side, its top `1 + hair` under the cap.
        let level = |topo: &mut Topology, solid| {
            let lie = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), -90.0, zero).unwrap();
            let to = Mat4::translation(1.5, -5.0, HEIGHT - 1.4 - hair) * lie;
            drill(topo, solid, 0.4, &to)
        };
        let built = attempt(&case("cross"), level);
        if hair.abs() > 1e-3 {
            assert_eq!(built, hair > 0.0, "cross {hair}");
        }
        assert!(!built || hair > 0.0, "cross {hair}");
    }
}

/// A void under the rim, a hair clear of the round or a hair into it: the
/// rounds of a hollow body keep its void, or are refused.
#[test]
fn a_void_the_round_would_open_stops_it() {
    for hair in HAIR {
        let run = wedge(2.6, [0.2, 0.0], &[0, 4]);
        // Under the middle of the straight side, the ball's own centre is one
        // radius from cap and wall; the void lies beyond it on the way out.
        let Seg::Line(a, b) = run.segs[4] else {
            panic!("a line");
        };
        let seg = Seg::Line(a, b);
        let bubble = 0.5;
        let out = (1.0 - 1.0 / 2.0_f64.sqrt()) + (bubble + hair) / 2.0_f64.sqrt();
        let p = seg.moved(out).at(0.5);
        let case = Case {
            name: format!("void {hair}"),
            kind: Kind::Block,
            loops: vec![run],
            radius: 1.0,
        };
        let hollow = |topo: &mut Topology, solid| {
            let void = make_sphere(topo, bubble, 24).unwrap();
            let to = Mat4::translation(p.0, p.1, HEIGHT - out);
            transform_solid(topo, void, &to).unwrap();
            boolean(topo, BooleanOp::Cut, solid, void).unwrap()
        };
        let built = attempt(&case, hollow);
        if hair.abs() > 1e-3 {
            assert_eq!(built, hair > 0.0, "void {hair}");
        }
        assert!(!built || hair > 0.0, "void {hair}");
    }
}

/// A pin beside a post's foot, and a roof over it: in the way of what the
/// round fills, or only of the ball that would roll it.
#[test]
fn a_pin_or_a_roof_in_the_ball_s_way_stops_a_foot_round() {
    let post = plan(
        &[
            (-5.0, -4.0, 0.0),
            (0.0, -4.2, 0.0),
            (5.0, -4.0, 0.0),
            (5.0, 0.0, 0.0),
            (-5.0, 0.0, 0.0),
        ],
        &[0, 1],
    );
    let case = |name: String| Case {
        name,
        kind: Kind::Floor,
        loops: vec![frame(), hole(&post)],
        radius: 1.0,
    };
    for hair in HAIR {
        // The wall's lowest point is at `y = −4.2`; the ball reaches two
        // radii out from it.
        for (x, across) in [(-3.0, 0.5), (1.0, 0.3)] {
            let pin = |topo: &mut Topology, solid| {
                let pin = make_cylinder(topo, across, 3.0).unwrap();
                let wall = -4.2 + 0.2 * f64::abs(x) / 5.0;
                let slope = (1.0_f64 + 0.04 * 0.04).sqrt();
                let y = wall - (2.0 + across + hair) * slope;
                transform_solid(topo, pin, &Mat4::translation(x, y, FLOOR - 1.0)).unwrap();
                boolean(topo, BooleanOp::Fuse, solid, pin).unwrap()
            };
            let built = attempt(&case(format!("pin at {x}, {hair}")), pin);
            if hair.abs() > 1e-3 {
                assert_eq!(built, hair > 0.0, "pin at {x}, {hair}");
            }
            assert!(!built || hair > 0.0, "pin at {x}, {hair}");
        }
        // A slab from the post out over the round, `2 + hair` off the floor.
        let roof = |topo: &mut Topology, solid| {
            let slab = make_box(topo, 2.0, 7.0, 1.0).unwrap();
            let to = Mat4::translation(-3.0, -9.0, FLOOR + 2.0 + hair);
            transform_solid(topo, slab, &to).unwrap();
            boolean(topo, BooleanOp::Fuse, solid, slab).unwrap()
        };
        let built = attempt(&case(format!("roof {hair}")), roof);
        if hair.abs() > 1e-3 {
            assert_eq!(built, hair > 0.0, "roof {hair}");
        }
        assert!(!built || hair > 0.0, "roof {hair}");
    }
}

/// A pocket whose floor is a wide triangle with a bowed base, only the base
/// rounded.
fn tent(radius: f64) -> Case {
    let lean = 2.0 * (0.2_f64 / 3.0).atan();
    Case {
        name: format!("tent, radius {radius}"),
        kind: Kind::Floor,
        loops: vec![plan(
            &[(-3.0, 0.0, lean), (3.0, 0.0, 0.0), (0.0, 2.0, 0.0)],
            &[0],
        )],
        radius,
    }
}

/// The radius of the ball that touches the bowed base and both sides at once:
/// `0.2` under the axis' foot, on `2x + 3y = 6`.
const SNUG: f64 = 6.6 / (3.0 + 3.605_551_275_463_989);

/// A pin on the pocket's floor, in the middle, `near` from the base's lowest
/// point to its own nearest.
fn pin_in_tent(near: f64, scale: f64) -> impl Fn(&mut Topology, SolidId) -> SolidId {
    move |topo, solid| {
        let pin = make_cylinder(topo, 0.1 * scale, 3.0 * scale).unwrap();
        let to = Mat4::translation(0.0, (near - 0.1) * scale, (FLOOR - 1.0) * scale);
        transform_solid(topo, pin, &to).unwrap();
        boolean(topo, BooleanOp::Fuse, solid, pin).unwrap()
    }
}

/// A ball too large to come between the walls either side of a named edge
/// never touches that edge, so there is no round along it, pin or no pin. One
/// that does come between them is stopped by a pin only where it reaches it.
#[test]
fn a_ball_the_next_walls_keep_off_the_edge_rounds_nothing() {
    for scale in [1e-2, 1.0, 1e2] {
        for radius in [1.3, 1.1, 1.01, SNUG + 1e-6, SNUG - 1e-6, 0.99, 0.9, 0.6] {
            let case = tent(radius);
            let built = attempt_at(&case, scale, |_, solid| solid);
            assert!(!built || radius < SNUG, "{} at {scale}", case.name);
            assert!(built || radius > 0.995, "{} at {scale}", case.name);
        }
        // The reviewed part: the ball would stand 0.35 from the pin.
        assert!(!attempt_at(&tent(1.3), scale, pin_in_tent(1.65, scale)));
        for (radius, hair) in [
            (0.75, 1e-2),
            (0.75, -1e-2),
            (0.6, 1e-2),
            (0.6, -1e-2),
            (0.6, 0.3),
        ] {
            let case = tent(radius);
            let pin = pin_in_tent(2.0 * radius + hair, scale);
            let built = attempt_at(&case, scale, pin);
            assert_eq!(built, hair > 0.0, "{}, pin {hair} at {scale}", case.name);
        }
    }
    // Through the public function too.
    let case = tent(1.3);
    let mut topo = Topology::new();
    let base = built(&mut topo, &case, 1.0);
    let base = pin_in_tent(1.65, 1.0)(&mut topo, base);
    let edges = picks(&topo, base, &case, 1.0, &Mat4::identity());
    let state = live_state(&topo);
    assert!(fillet_cascade_mitered(&mut topo, base, &edges, 1.3).is_err());
    assert_eq!(live_state(&topo), state);
}

/// One wall that bends back over the edge from both its ends: the ball fits
/// under it or it does not, though what it fills is clear either way.
#[test]
fn a_wall_that_bends_back_over_the_edge_must_leave_room_for_the_ball() {
    for hair in HAIR {
        // A slice off a circle of five, `2 + hair` high.
        let high = 2.0 + hair;
        let half = (25.0 - (5.0 - high).powi(2)).sqrt();
        let case = Case {
            name: format!("slice {hair}"),
            kind: Kind::Floor,
            loops: vec![plan(
                &[(-half, 0.0, 0.0), (half, 0.0, half.atan2(5.0 - high))],
                &[0],
            )],
            radius: 1.0,
        };
        let built = attempt(&case, |_, solid| solid);
        if hair.abs() > 1e-3 {
            assert_eq!(built, hair > 0.0, "slice {hair}");
        }
        assert!(!built || hair > 0.0, "slice {hair}");
    }
}

/// Where the edge ends at a wall that turns away from it, and then curls on
/// round into the open: right while the wall stays behind the ball, and
/// refused once it has come round in front of it.
#[test]
fn a_wall_that_curls_round_in_front_of_the_ball_stops_it() {
    for (sweep, clear) in [(1.2, true), (2.6, true), (5.2, false)] {
        let end = PI + sweep;
        let end = (1.5 + 1.5 * f64::cos(end), 1.5 * f64::sin(end));
        let mut run = plan(
            &[
                (-6.0, 0.0, 0.0),
                (0.0, 0.0, 0.5 * sweep),
                (end.0, end.1, 0.0),
                (8.0, 8.0, 0.0),
                (-6.0, 8.0, 0.0),
            ],
            &[0],
        );
        // By its chord an arc over half a turn is read as the rest of it.
        run.segs[1] = Seg::Arc {
            c: (1.5, 0.0),
            r: 1.5,
            start: PI,
            sweep,
        };
        let case = Case {
            name: format!("curl of {sweep}"),
            kind: Kind::Floor,
            loops: vec![run],
            radius: 1.0,
        };
        assert_eq!(attempt(&case, |_, solid| solid), clear, "{}", case.name);
    }
}

/// The same boundary seen in a mirror across `x = 0`.
fn mirrored(run: &Loop) -> Loop {
    let flip = |p: P| (-p.0, p.1);
    let segs = run
        .segs
        .iter()
        .rev()
        .map(|seg| match *seg {
            Seg::Line(a, b) => Seg::Line(flip(b), flip(a)),
            Seg::Arc { c, r, start, sweep } => Seg::Arc {
                c: flip(c),
                r,
                start: PI - (start + sweep),
                sweep,
            },
        })
        .collect();
    Loop {
        segs,
        named: run.named.iter().rev().copied().collect(),
    }
}

/// A pocket whose straight edge from `(−6, 0)` ends at the origin, where a
/// circle of three goes on under it and round for `sweep`, then on through
/// `rest`.
fn keyhole(sweep: f64, rest: &[P], named: &[usize]) -> Loop {
    let c = (1.5, 1.5 * 3.0_f64.sqrt());
    let start = 4.0 * PI / 3.0;
    let arc = Seg::Arc {
        c,
        r: 3.0,
        start,
        sweep,
    };
    let mut corners = vec![(-6.0, 0.0, 0.0), (0.0, 0.0, 0.1)];
    corners.push((arc.at(1.0).0, arc.at(1.0).1, 0.0));
    corners.extend(rest.iter().map(|p| (p.0, p.1, 0.0)));
    let mut run = plan(&corners, named);
    run.segs[1] = arc;
    run
}

/// The next wall may cross the edge's line, or come round over the edge
/// itself: it is in the way only where it comes within a radius of a place
/// the ball's centre takes.
#[test]
fn a_wall_the_ball_never_reaches_stops_nothing() {
    let built = |name: String, run: &Loop, radius: f64, scale: f64| {
        let both = [run.clone(), mirrored(run)].map(|run| {
            let case = Case {
                name: name.clone(),
                kind: Kind::Floor,
                loops: vec![run],
                radius,
            };
            attempt_at(&case, scale, |_, solid| solid)
        });
        assert_eq!(both[0], both[1], "{name}: mirrored");
        both[0]
    };
    for scale in [1e-2, 1.0, 1e2] {
        // Up past the edge's line only beyond `x = 3`; the ball reaches one.
        // Rounded with the edge, the arc needs a wall to end at.
        let (open, shut) = ([(8.0, 8.0), (-6.0, 8.0)], [(-6.0, 8.0)]);
        for (rest, named) in [
            (&open[..], &[0][..]),
            (&open, &[4, 0]),
            (&shut, &[0]),
            (&shut, &[0, 1]),
            (&shut, &[3, 0]),
            (&shut, &[3, 0, 1]),
        ] {
            let name = format!("{named:?} of {} at {scale}", rest.len() + 3);
            let run = keyhole(1.8, rest, named);
            assert!(built(name.clone(), &run, 1.0, scale), "{name}");
        }
        // Round until its end stands over the edge, `2 + hair` above it: the
        // ball passes under it, or does not.
        for hair in [1e-2, 1e-4, -1e-4, -1e-2, 0.5, -0.5] {
            let high = (2.0 + hair - 1.5 * 3.0_f64.sqrt()) / 3.0;
            let sweep = (3.0 * PI - high.asin()) - 4.0 * PI / 3.0;
            let run = keyhole(sweep, &[(-6.0, 5.0)], &[0]);
            let name = format!("over the edge by {hair} at {scale}");
            assert_eq!(built(name.clone(), &run, 1.0, scale), hair > 0.0, "{name}");
        }
    }
}

/// A next wall too short for the ball to come to rest against lets it roll on
/// until it touches the wall's end: right where nothing else stops it, and
/// refused where a pin does before it gets there.
#[test]
fn a_ball_rolls_on_past_a_short_wall_to_its_end() {
    // The wall leaves the edge at thirty degrees and ends 2.05 on, past where
    // it cuts the round. The ball would touch its carrier 3.73 along, but
    // rolls on almost a radius further, to the wall's end.
    let (x, y) = (3.0 - 2.05 * 0.75_f64.sqrt(), 1.025);
    let far = [(9.0, 3.0), (9.0, 9.0)];
    let one = |named: &[usize]| {
        plan(
            &[
                (-6.0, 0.0, 0.0),
                (3.0, 0.0, 0.0),
                (x, y, 0.0),
                (far[0].0, far[0].1, 0.0),
                (far[1].0, far[1].1, 0.0),
                (-6.0, 9.0, 0.0),
            ],
            named,
        )
    };
    // The same at both ends of an edge `long`: the ball needs the two walls'
    // ends to stand apart by as much as it is wide there, though between
    // their carriers it would never come down to the edge.
    let two = |long: f64| {
        let half = 0.5 * long;
        let x = half - 2.05 * 0.75_f64.sqrt();
        plan(
            &[
                (-half, 0.0, 0.0),
                (half, 0.0, 0.0),
                (x, y, 0.0),
                (9.0, 3.0, 0.0),
                (9.0, 9.0, 0.0),
                (-9.0, 9.0, 0.0),
                (-9.0, 3.0, 0.0),
                (-x, y, 0.0),
            ],
            &[0],
        )
    };
    let case = |name: String, run: Loop| Case {
        name,
        kind: Kind::Floor,
        loops: vec![run],
        radius: 1.0,
    };
    for scale in [1e-2, 1.0, 1e2] {
        for run in [one(&[0]), mirrored(&one(&[0]))] {
            let case = case(format!("short next wall at {scale}"), run);
            assert!(attempt_at(&case, scale, |_, solid| solid), "{}", case.name);
        }
        let snug = 2.0 * 2.05f64.mul_add(0.75_f64.sqrt(), (1.0_f64 - 0.025 * 0.025).sqrt());
        for hair in [1e-2, 1e-3, -1e-3, -1e-2] {
            let case = case(format!("between short walls, {hair}"), two(snug + hair));
            let built = attempt_at(&case, scale, |_, solid| solid);
            assert_eq!(built, hair > 0.0, "{} at {scale}", case.name);
        }
    }
    // The ball touches the wall's end with its centre at `(0.225, 1)`.
    for (at, clear) in [((0.6, 1.9), false), ((1.4, 2.2), true)] {
        let pin = |topo: &mut Topology, solid| {
            let pin = make_cylinder(topo, 0.1, 3.0).unwrap();
            transform_solid(topo, pin, &Mat4::translation(at.0, at.1, FLOOR - 1.0)).unwrap();
            boolean(topo, BooleanOp::Fuse, solid, pin).unwrap()
        };
        let case = case(format!("pin at {at:?}"), one(&[0]));
        assert_eq!(attempt(&case, pin), clear, "{}", case.name);
    }
}

/// An edge of another body named beside one of this body's is not dropped and
/// reported as rounded with it: nothing is built.
#[test]
fn an_edge_of_another_body_is_not_left_out() {
    let case = tent(0.8);
    for scale in [1e-2, 1.0, 1e2] {
        let mut topo = Topology::new();
        let base = built(&mut topo, &case, scale);
        let other = make_box(&mut topo, 4.0 * scale, 4.0 * scale, 4.0 * scale).unwrap();
        let away = Mat4::translation(20.0 * scale, 0.0, 0.0);
        transform_solid(&mut topo, other, &away).unwrap();
        let own = picks(&topo, base, &case, scale, &Mat4::identity())[0];
        let foreign = solid_edges(&topo, other).unwrap()[0];
        let radius = 0.8 * scale;
        let state = live_state(&topo);
        for edges in [[own, foreign], [foreign, own]] {
            assert!(cap_rim_attempt(&mut topo, base, &edges, radius).is_err());
            assert!(fillet_cascade_mitered(&mut topo, base, &edges, radius).is_err());
            assert_eq!(live_state(&topo), state, "changed at {scale}");
        }
        let result = cap_rim_attempt(&mut topo, base, &[own, own], radius).unwrap();
        assert_eq!(result.succeeded, [own]);
    }
}

/// A wall no higher than the round leaves its uprights nothing to end on.
#[test]
fn walls_must_outlast_the_round() {
    for hair in HAIR {
        let case = Case {
            name: format!("wall {hair}"),
            kind: Kind::Block,
            loops: vec![wedge(2.6, [0.2, 0.0], &[0, 4])],
            radius: 1.0,
        };
        // A ledge under the whole cap.
        let ledge = |topo: &mut Topology, solid| {
            let slab = make_box(topo, 40.0, 40.0, 3.0).unwrap();
            let to = Mat4::translation(-20.0, -20.0, HEIGHT - 4.0 - hair);
            transform_solid(topo, slab, &to).unwrap();
            boolean(topo, BooleanOp::Fuse, solid, slab).unwrap()
        };
        let built = attempt(&case, ledge);
        if hair.abs() > 1e-3 {
            assert_eq!(built, hair > 0.0, "wall {hair}");
        }
        assert!(!built || hair > 0.0, "wall {hair}");
    }
}

/// Every face stored the other way round: its surface's normal turned over
/// where it is a plane, the face marked reversed and its wires run backwards.
fn turn_faces_over(topo: &mut Topology, solid: SolidId) {
    for id in solid_faces(topo, solid).unwrap() {
        let face = topo.face(id).unwrap().clone();
        let FaceSurface::Plane { normal, d } = face.surface() else {
            continue;
        };
        let turned = FaceSurface::Plane {
            normal: -*normal,
            d: -d,
        };
        let reversed = !face.is_reversed();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().to_vec()) {
            let uses = topo.wire(wire).unwrap().edges().to_vec();
            let uses = uses
                .into_iter()
                .rev()
                .map(|used| OrientedEdge::new(used.edge(), !used.is_forward()))
                .collect();
            topo.replace_boundary_wire(wire, Wire::new(uses, true).unwrap())
                .unwrap();
        }
        let data = topo.face_mut(id).unwrap();
        data.set_surface(turned);
        data.set_reversed(reversed);
    }
}

/// Every edge stored the other way round, circles with descending trims.
fn turn_edges_over(topo: &mut Topology, solid: SolidId) {
    let mut turned = BTreeMap::new();
    for id in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(id).unwrap().clone();
        let mut over = Edge::new(edge.end(), edge.start(), edge.curve().clone());
        if !matches!(edge.curve(), EdgeCurve::Line) {
            let (t0, t1) = edge.strict_domain().unwrap();
            over.set_trim(Some((t1, t0)));
        }
        turned.insert(id.index(), topo.add_edge(over));
    }
    swap_uses(topo, solid, |used| {
        vec![OrientedEdge::new(
            turned[&used.edge().index()],
            !used.is_forward(),
        )]
    });
}

fn swap_uses(topo: &mut Topology, solid: SolidId, to: impl Fn(&OrientedEdge) -> Vec<OrientedEdge>) {
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let wires: Vec<_> = std::iter::once(data.outer_wire())
            .chain(data.inner_wires().iter().copied())
            .collect();
        for wire in wires {
            let uses = topo.wire(wire).unwrap().edges().to_vec();
            let uses = uses.iter().flat_map(&to).collect();
            topo.replace_boundary_wire(wire, Wire::new(uses, true).unwrap())
                .unwrap();
        }
    }
}

/// Each edge at `points` split where it passes that point.
fn split_at(topo: &mut Topology, solid: SolidId, points: &[Point3]) {
    for &p in points {
        let id = edge_at(topo, solid, p);
        let edge = topo.edge(id).unwrap().clone();
        let middle = topo.add_vertex(Vertex::new(p, 1e-7));
        let mut halves = [
            Edge::new(edge.start(), middle, edge.curve().clone()),
            Edge::new(middle, edge.end(), edge.curve().clone()),
        ];
        if let EdgeCurve::Circle(circle) = edge.curve() {
            let (t0, t1) = edge.strict_domain().unwrap();
            let t = circle.project(p);
            let t = t0 + (t - t0).rem_euclid(TAU);
            assert!(t > t0 && t < t1, "{t} in {t0}..{t1}");
            halves[0].set_trim(Some((t0, t)));
            halves[1].set_trim(Some((t, t1)));
        }
        let halves = halves.map(|half| topo.add_edge(half));
        swap_uses(topo, solid, |used| {
            if used.edge() != id {
                return vec![*used];
            }
            let ahead = used.is_forward();
            let mut own = halves.map(|half| OrientedEdge::new(half, ahead)).to_vec();
            if !ahead {
                own.reverse();
            }
            own
        });
    }
}

/// How the part is stored decides nothing: faces reversed, edges run the
/// other way, a rim in two pieces along one wall.
#[test]
fn how_the_part_is_stored_changes_no_round() {
    for kind in [Kind::Block, Kind::Floor] {
        for (inside, leans, named) in [
            (2.6, [-0.25, 0.35], &[0, 4][..]),
            (3.9, [0.3, 0.0], &[0]),
            (FRAC_PI_2, [0.0, -0.3], &[0, 4]),
        ] {
            for around in [false, true] {
                let run = wedge(inside, leans, named);
                let loops = if around {
                    vec![frame(), hole(&run)]
                } else {
                    vec![run.clone()]
                };
                let case = Case {
                    name: format!("{inside} of {kind:?}, around {around}"),
                    kind,
                    loops,
                    radius: 0.7,
                };
                assert!(attempt(&case, |topo, solid| {
                    turn_faces_over(topo, solid);
                    solid
                }));
                assert!(attempt(&case, |topo, solid| {
                    turn_edges_over(topo, solid);
                    solid
                }));
                // The first named edge in two pieces, one of them picked.
                let seg = run.segs[0];
                let at = lifted(kind, seg.at(0.6), 0.0, 1.0);
                assert!(attempt(&case, |topo, solid| {
                    split_at(topo, solid, &[at]);
                    solid
                }));
            }
        }
    }
}

/// The rims of both ends of a part, in one call.
#[test]
fn both_ends_of_a_part_round_in_one_call() {
    let case = Case {
        name: "both ends".into(),
        kind: Kind::Block,
        loops: vec![wedge(2.6, [0.2, 0.3], &[0, 4])],
        radius: 0.7,
    };
    let mut topo = Topology::new();
    let base = built(&mut topo, &case, 1.0);
    let mut edges = picks(&topo, base, &case, 1.0, &Mat4::identity());
    let down = Mat4::translation(0.0, 0.0, -HEIGHT);
    edges.extend(picks(&topo, base, &case, 1.0, &down));
    let before = mass_properties(&topo, base).unwrap().mass;
    let result = cap_rim_attempt(&mut topo, base, &edges, 0.7).unwrap();
    assert_sound(&topo, result.solid, "both ends", 1.0, 0.0);
    assert_recorded(&topo, base, &result, "both ends");
    let expected = (-2.0f64).mul_add(bite(&case.loops, 0.7), before);
    let volume = mass_properties(&topo, result.solid).unwrap().mass;
    assert!((volume - expected).abs() < 1e-6, "{volume} {expected}");
}

/// A wall that leans by a hair is no upright wall: its round is not the plan
/// moved in, and is not built as if it were.
#[test]
fn a_leaning_wall_is_not_read_as_upright() {
    for lean in [1e-7, 1e-5, 1e-2] {
        let mut topo = Topology::new();
        let run = wedge(2.6, [0.0, 0.0], &[0, 4]);
        let face = face_of(&mut topo, std::slice::from_ref(&run), 1.0);
        let up = Vec3::new(lean, 0.4 * lean, 1.0);
        let solid = extrude(&mut topo, face, up, HEIGHT).unwrap();
        let rise = HEIGHT / up.length();
        let edges: Vec<_> = [0, 4]
            .map(|i| {
                let p = run.segs[i].at(0.4);
                let p = Point3::new(p.0, p.1, 0.0) + up * rise;
                edge_at(&topo, solid, p)
            })
            .to_vec();
        let state = live_state(&topo);
        match cap_rim_attempt(&mut topo, solid, &edges, 0.7) {
            Ok(result) => {
                let label = format!("lean {lean}");
                assert_sound(&topo, result.solid, &label, 1.0, 0.0);
            }
            Err(error) => {
                assert!(!matches!(error, OperationsError::InvalidInput { .. }));
                assert_eq!(live_state(&topo), state, "lean {lean}: changed");
            }
        }
    }
}

/// The cascade comes to these rounds once its other engines have refused:
/// both arcs named, or either.
#[test]
fn the_cascade_rounds_a_kinked_rim() {
    for kink in [1e-6, 0.017] {
        let case = Case {
            name: format!("cascade over a kink of {kink}"),
            kind: Kind::Block,
            loops: vec![kinked(kink, &[1, 2])],
            radius: 0.8,
        };
        let mut topo = Topology::new();
        let base = built(&mut topo, &case, 1.0);
        let before = mass_properties(&topo, base).unwrap().mass;
        let edges = picks(&topo, base, &case, 1.0, &Mat4::identity());
        for edges in [&edges[..], &edges[..1], &edges[1..]] {
            let mut topo = topo.clone();
            let result = fillet_cascade_mitered(&mut topo, base, edges, 0.8)
                .unwrap_or_else(|e| panic!("{}: {e}", case.name));
            let how = (1.0, &Mat4::identity(), 1e-9);
            assert_right(&topo, &result, &case, how, before, &case.name);
        }
    }
}

/// [`wedge`] with both of its edges bowed by `lean` and the walls across
/// their far ends by `bow`.
fn bowed_wedge(inside: f64, lean: f64, bow: f64, named: &[usize]) -> Loop {
    let at = |r: f64, f: f64| {
        let (sin, cos) = (f * inside).sin_cos();
        (r * cos, r * sin)
    };
    let (a, b) = (at(9.0, 0.0), at(9.0, 1.0));
    let (m, n) = (at(12.0, 1.0 / 3.0), at(12.0, 2.0 / 3.0));
    plan(
        &[
            (0.0, 0.0, lean),
            (a.0, a.1, bow),
            (m.0, m.1, 0.0),
            (n.0, n.1, bow),
            (b.0, b.1, lean),
        ],
        named,
    )
}

/// `case` through each engine: right where it builds, else refused with the
/// part as it was. The mitred cascade must build it. Returns the refusals.
fn check_engines(case: &Case) -> usize {
    type Engine =
        fn(&mut Topology, SolidId, &[EdgeId], f64) -> Result<BlendResult, OperationsError>;
    let (_, place, loose) = placements(1.0).swap_remove(3);
    let mut source = Topology::new();
    let base = built(&mut source, case, 1.0);
    transform_solid(&mut source, base, &place).unwrap();
    let edges = picks(&source, base, case, 1.0, &place);
    let before = mass_properties(&source, base).unwrap().mass;
    let state = live_state(&source);
    let mut refused = 0;
    for (engine, run, must) in [
        ("walking", fillet_v2 as Engine, false),
        ("cascade", fillet_cascade, false),
        ("mitred cascade", fillet_cascade_mitered, true),
    ] {
        let label = format!("{}, {engine}", case.name);
        let mut topo = source.clone();
        match run(&mut topo, base, &edges, case.radius) {
            Ok(result) => {
                assert_right(&topo, &result, case, (1.0, &place, loose), before, &label);
            }
            Err(e) => {
                assert!(!must, "{label}: {e}");
                assert_eq!(live_state(&topo), state, "{label}: changed");
                refused += 1;
            }
        }
    }
    refused
}

/// A round along one edge ends where the wall there cuts it, however that
/// wall leans across the edge. The rolling ball can reach such a wall past
/// the edge's own end; the engines once ended the round on the square section
/// there instead, drawn into a wall whose plane it left (a solid several
/// times too large) or closed by a flat stub. They now build the round or
/// refuse it, and the mitred cascade builds every one.
#[test]
fn a_lone_round_ends_on_a_wall_across_it_at_any_angle() {
    let mut refused = 0;
    for inside in [0.9, FRAC_PI_2, 2.6, 3.9, 5.2] {
        for (lean, bow) in [(0.0, 0.0), (-0.3, 0.3)] {
            for kind in [Kind::Block, Kind::Floor] {
                for post in [false, true] {
                    for named in [0, 4, 2] {
                        let plan = bowed_wedge(inside, lean, bow, &[named]);
                        let case = Case {
                            name: format!(
                                "{inside} of {kind:?}, out of it {post}, bowed {lean} and {bow}, \
                                 {named} named"
                            ),
                            kind,
                            loops: if post {
                                vec![frame(), hole(&plan)]
                            } else {
                                vec![plan]
                            },
                            radius: 0.7,
                        };
                        if matches!(case.fit(), Fit::Yes) {
                            refused += check_engines(&case);
                        }
                    }
                }
            }
        }
    }
    assert!(refused > 0, "no wall was out of the rolling ball's reach");
}

/// The same with both edges of a corner named: at the foot of a post and the
/// mouth of a hole, and along two arcs that meet at a slight kink, which the
/// walking engine runs through as one chain.
#[test]
fn a_pair_of_rounds_ends_on_the_walls_across_it() {
    let mut cases = Vec::new();
    for inside in [2.2, 2.4, 2.6, 3.9, 5.2] {
        for kind in [Kind::Block, Kind::Floor] {
            cases.push(Case {
                name: format!("a pair, {inside} out of {kind:?}"),
                kind,
                loops: vec![frame(), hole(&wedge(inside, [0.0, 0.0], &[0, 4]))],
                radius: 0.7,
            });
        }
    }
    for inside in [2.4, 2.6] {
        cases.push(Case {
            name: format!("a pair of arcs in a pocket, {inside}"),
            kind: Kind::Floor,
            loops: vec![bowed_wedge(inside, 0.3, 0.3, &[0, 4])],
            radius: 0.7,
        });
    }
    for case in cases {
        check_engines(&case);
    }
}
