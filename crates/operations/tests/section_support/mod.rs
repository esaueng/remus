//! Parts of one constant section shared by the tests that blend them: an
//! outline of lines and arcs, extruded or turned, blended, and held to
//! another such outline worked out by hand. The oracle knows nothing of how a
//! blend is built: the volume is the outline's by Green's theorem (Pappus for
//! a turned one), and material is probed against the outline by winding.

#![allow(
    dead_code,
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::{BlendEngine, BlendFaceOrigins, BlendResult};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::distance::point_to_edge;
use remus_operations::extrude::extrude;
use remus_operations::measure::mass_properties;
use remus_operations::revolve::revolve;
use remus_operations::tessellate::tessellate_solid;
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

pub type P = (f64, f64);

#[derive(Clone, Copy, Debug)]
pub enum Seg {
    Line(P, P),
    Arc {
        c: P,
        r: f64,
        start: f64,
        sweep: f64,
    },
}

pub fn on(c: P, r: f64, t: f64) -> P {
    (r.mul_add(t.cos(), c.0), r.mul_add(t.sin(), c.1))
}

pub fn angle(c: P, p: P) -> f64 {
    (p.1 - c.1).atan2(p.0 - c.0)
}

impl Seg {
    pub fn at(&self, f: f64) -> P {
        match *self {
            Self::Line(a, b) => (f.mul_add(b.0 - a.0, a.0), f.mul_add(b.1 - a.1, a.1)),
            Self::Arc { c, r, start, sweep } => on(c, r, f.mul_add(sweep, start)),
        }
    }

    pub fn scaled(&self, s: f64) -> Self {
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
    pub fn area(&self) -> f64 {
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
    pub fn turned(&self) -> f64 {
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
pub fn arc(c: P, a: P, b: P) -> Seg {
    let start = angle(c, a);
    let turn = (angle(c, b) - start + PI).rem_euclid(TAU) - PI;
    Seg::Arc {
        c,
        r: (a.0 - c.0).hypot(a.1 - c.1),
        start,
        sweep: turn,
    }
}

pub fn line(a: P, b: P) -> Seg {
    Seg::Line(a, b)
}

/// The outline through `corners`, straight between them.
pub fn polygon(corners: &[P]) -> Vec<Seg> {
    (0..corners.len())
        .map(|i| line(corners[i], corners[(i + 1) % corners.len()]))
        .collect()
}

/// The point `r` from `c` toward `to`.
pub fn toward(c: P, r: f64, to: P) -> P {
    on(c, r, angle(c, to))
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// The outline in `z = 0`, `HEIGHT` high.
    Prism,
    /// The outline in the half plane `x ≥ 0`, turned about the `y` axis (the
    /// part's `z`).
    Turned,
}

pub const HEIGHT: f64 = 3.0;

pub struct Case {
    pub name: &'static str,
    pub kind: Kind,
    /// Counter-clockwise; further loops are holes, clockwise.
    pub before: Vec<Vec<Seg>>,
    pub picks: Vec<P>,
    pub after: Vec<Vec<Seg>>,
}

impl Case {
    pub fn volume(&self, loops: &[Vec<Seg>], scale: f64) -> f64 {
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

pub fn wire(topo: &mut Topology, segs: &[Seg], kind: Kind) -> WireId {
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

pub fn built(topo: &mut Topology, loops: &[Vec<Seg>], kind: Kind, scale: f64) -> SolidId {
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
pub fn lifted(kind: Kind, p: P, scale: f64, up: f64, turn: f64) -> Point3 {
    match kind {
        Kind::Prism => Point3::new(p.0 * scale, p.1 * scale, up * HEIGHT * scale),
        Kind::Turned => Point3::new(
            p.0 * scale * turn.cos(),
            p.0 * scale * turn.sin(),
            p.1 * scale,
        ),
    }
}

pub fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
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
pub fn winds(loops: &[Vec<Seg>], p: P) -> (bool, f64) {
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

pub fn fitted(topo: &Topology, solid: SolidId) -> bool {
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
pub fn strictly_valid(topo: &Topology, solid: SolidId) -> bool {
    let options = remus_check::validate::ValidateOptions::default();
    remus_check::validate::validate_solid(topo, solid, &options)
        .unwrap()
        .is_valid()
}

/// Valid, on analytic carriers, with a closed and consistently wound mesh.
pub fn assert_sound(topo: &Topology, solid: SolidId, label: &str, scale: f64) {
    assert!(strictly_valid(topo, solid), "{label}: not strictly valid");
    assert_closed(topo, solid, label, scale);
}

pub fn assert_closed(topo: &Topology, solid: SolidId, label: &str, scale: f64) {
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
pub fn placements(scale: f64) -> Vec<(&'static str, Mat4, f64)> {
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

/// The record names every face either side, each once.
fn assert_record(
    topo: &Topology,
    base: SolidId,
    solid: SolidId,
    origins: &BlendFaceOrigins,
    label: &str,
) {
    let sorted = |mut faces: Vec<FaceId>| {
        faces.compact_sort_unstable();
        faces
    };
    let from = origins.survived.iter().map(|&(a, _)| a);
    let from = from.chain(origins.deleted.iter().copied()).collect();
    let faces = sorted(solid_faces(topo, base).unwrap());
    assert_eq!(sorted(from), faces, "{label}: input faces");
    let to = origins.survived.iter().map(|&(_, b)| b);
    let to = to.chain(origins.created.iter().map(|&(face, _)| face));
    let faces = sorted(solid_faces(topo, solid).unwrap());
    assert_eq!(sorted(to.collect()), faces, "{label}: result faces");
}

/// Points on a grid over the outline, clear of its boundary: each with the
/// turn it is probed at on a turned part, and whether the outline holds it.
pub fn probes(case: &Case) -> Vec<(P, f64, bool)> {
    let (low, high) = case
        .before
        .iter()
        .chain(&case.after)
        .flatten()
        .map(|seg| seg.at(0.0))
        .fold(
            ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN)),
            |(low, high), p| {
                (
                    (low.0.min(p.0), low.1.min(p.1)),
                    (high.0.max(p.0), high.1.max(p.1)),
                )
            },
        );
    let steps = 23_u32;
    let at = |low: f64, high: f64, i: u32| {
        let f = (f64::from(i) + 0.413) / f64::from(steps);
        (high - low + 0.4).mul_add(f, low - 0.2)
    };
    let mut probes = Vec::new();
    for i in 0..steps {
        for j in 0..steps {
            let p = (at(low.0, high.0, i), at(low.1, high.1, j));
            if case.kind == Kind::Turned && p.0 < 0.05 {
                continue;
            }
            let (held, near) = winds(&case.after, p);
            if near >= 0.02 {
                probes.push((p, f64::from(i * steps + j) * 0.7, held));
            }
        }
    }
    probes
}

/// How densely [`check_blend`] reads the material of its results.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Probing {
    /// Every probe at every scale and placement, against a fine mesh.
    Dense,
    /// Every probe on the part as drawn and every ninth elsewhere, against a
    /// mesh five times coarser: a quarter of the probes' clearance. For
    /// families that build each case through several calls.
    Thinned,
}

/// Hold `blend` to the outline worked out by hand, at three scales and every
/// placement: volume, material, soundness, the input and the face record.
/// `blend` is given the scale and the placement, `left_out` its name.
pub fn check_blend(
    case: &Case,
    probing: Probing,
    blend: impl Fn(
        &mut Topology,
        SolidId,
        &[EdgeId],
        (f64, &Mat4),
    ) -> Result<BlendResult, OperationsError>,
    left_out: impl Fn(&Topology, SolidId, &str) -> bool,
) {
    let removed = case.volume(&case.before, 1.0) - case.volume(&case.after, 1.0);
    assert!(removed.abs() > 1e-6, "{}: nothing to blend", case.name);
    let probes = probes(case);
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
            let result = blend(&mut topo, base, &picks, (scale, &matrix))
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            if left_out(&topo, result.solid, place) {
                continue;
            }
            assert_sound(&topo, result.solid, &label, scale);
            // The input keeps its volume, and its record accounts for every
            // face either side.
            let whole = case.volume(&case.before, scale);
            let size = scale.powi(3) * 1e3;
            let before = mass_properties(&topo, base).unwrap().mass;
            assert!((before - whole).abs() <= loose * size, "{label}: {before}");
            match &result.face_origins {
                Some(origins) => assert_record(&topo, base, result.solid, origins, &label),
                // Features blended one after another keep no record.
                None => assert_eq!(result.engine, BlendEngine::Mixed, "{label}: no record"),
            }

            let expected = case.volume(&case.after, scale);
            let volume = mass_properties(&topo, result.solid).unwrap().mass;
            assert!(
                (volume - expected).abs() <= loose * size,
                "{label}: volume {volume} against {expected}"
            );
            let drawn = scale.to_bits() == 1.0_f64.to_bits() && place == "as drawn";
            let (step, mesh) = match probing {
                Probing::Dense => (1, 1e-3),
                Probing::Thinned => (if drawn { 1 } else { 9 }, 5e-3),
            };
            let probes: Vec<_> = probes.iter().step_by(step).collect();
            let points: Vec<Point3> = probes
                .iter()
                .map(|&&(p, turn, _)| matrix.mul_point(lifted(case.kind, p, scale, 0.61, turn)))
                .collect();
            let read = classify_points(&topo, result.solid, &points, mesh * scale, 1e-9).unwrap();
            for ((read, &&(_, _, held)), p) in read.iter().zip(&probes).zip(points) {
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
