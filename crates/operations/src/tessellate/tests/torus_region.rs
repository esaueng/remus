//! Meshes of trimmed ring torus faces whose loops the band and chart meshers
//! cannot bound: hand-built faces, their area by Green's theorem on their own
//! boundary, and bodies cut by the public boolean.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::mat::Mat4;
use remus_math::nurbs::fitting::interpolate;
use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::topology::BodyClass;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use crate::blend_ops::fillet_cascade;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_cone, make_cylinder, make_sphere, make_torus};
use crate::tessellate::nonplanar::torus_region::{FaceLoops, open_edges, test_hooks};
use crate::tessellate::{
    BodyShells, TriangleMesh, boundary_edge_count, non_manifold_edge_count, tessellate_face_of,
    tessellate_sheet_with_tolerance, tessellate_solid, tessellate_solid_grouped_with_tolerance,
};
use crate::transform::transform_solid;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const ANGULAR: f64 = remus_math::chord::DEFAULT_ANGULAR_TOL;

/// A closed curve of the `(u, v)` chart: `at`, plus `winding` turns, plus
/// harmonics `(k, a, b, phase)` adding `a cos(k t + phase)` to `u` and
/// `b sin(k t + phase)` to `v`.
#[derive(Clone, Debug)]
struct Loop {
    at: [f64; 2],
    winding: [i32; 2],
    waves: Vec<(f64, f64, f64, f64)>,
    /// Run the other way round, as a hole.
    backward: bool,
    pieces: usize,
}

impl Loop {
    fn oval(at: [f64; 2], a: f64, b: f64) -> Self {
        Self {
            at,
            winding: [0, 0],
            waves: vec![(1.0, a, b, 0.0)],
            backward: false,
            pieces: 1,
        }
    }

    fn hole(at: [f64; 2], a: f64, b: f64) -> Self {
        Self::oval(at, a, b).back()
    }

    fn round(at: [f64; 2], winding: [i32; 2]) -> Self {
        Self {
            at,
            winding,
            waves: Vec::new(),
            backward: false,
            pieces: 1,
        }
    }

    fn back(mut self) -> Self {
        self.backward = !self.backward;
        self
    }

    fn wavy(mut self, k: f64, a: f64, b: f64, phase: f64) -> Self {
        self.waves.push((k, a, b, phase));
        self
    }

    fn cut_in(mut self, pieces: usize) -> Self {
        self.pieces = pieces;
        self
    }

    /// The chart point at `t` of a turn, in the direction the loop is run.
    fn chart(&self, t: f64) -> [f64; 2] {
        let t = TAU * if self.backward { 1.0 - t } else { t };
        let mut p = [
            f64::from(self.winding[0]).mul_add(t, self.at[0]),
            f64::from(self.winding[1]).mul_add(t, self.at[1]),
        ];
        for &(k, a, b, phase) in &self.waves {
            let (sin, cos) = k.mul_add(t, phase).sin_cos();
            p[0] += a * cos;
            p[1] += b * sin;
        }
        p
    }

    fn turns(&self) -> [f64; 2] {
        let sign = if self.backward { -TAU } else { TAU };
        self.winding.map(|w| sign * f64::from(w))
    }
}

struct Trimmed {
    topo: Topology,
    sheet: ShellId,
    face: FaceId,
    torus: ToroidalSurface,
    loops: usize,
    area: f64,
    boundary: f64,
}

/// `integral of G(v) du` along `path`, with `G' = r (R + r cos v)`: minus the
/// area it goes round.
fn swept(torus: &ToroidalSurface, path: impl Fn(f64) -> [f64; 2]) -> f64 {
    let (big, small) = (torus.major_radius(), torus.minor_radius());
    let steps = 4000;
    let g = |v: f64| small * big.mul_add(v, small * v.sin());
    let mut last = path(0.0);
    let mut sum = 0.0;
    for k in 1..=steps {
        let next = path(f64::from(k) / f64::from(steps));
        let middle = path((f64::from(k) - 0.5) / f64::from(steps));
        let mean = (g(last[1]) + 4.0 * g(middle[1]) + g(next[1])) / 6.0;
        sum += mean * (next[0] - last[0]);
        last = next;
    }
    sum
}

/// Area of the face left of `loops`.
fn area_left_of(torus: &ToroidalSurface, loops: &[Loop]) -> f64 {
    let whole = TAU * TAU * torus.major_radius() * torus.minor_radius();
    let (around, closed): (Vec<&Loop>, Vec<&Loop>) =
        loops.iter().partition(|l| l.winding != [0, 0]);
    let mut area: f64 = closed.iter().map(|l| -swept(torus, |t| l.chart(t))).sum();
    if let [a, b] = around[..] {
        // Along the one, straight across to the other, back along it, and
        // across again a turn on.
        let (a0, a1, b0, b1) = (a.chart(0.0), a.chart(1.0), b.chart(0.0), b.chart(1.0));
        let turns = a.turns();
        let straight = |p: [f64; 2], q: [f64; 2]| {
            move |t: f64| {
                [
                    (q[0] - p[0]).mul_add(t, p[0]),
                    (q[1] - p[1]).mul_add(t, p[1]),
                ]
            }
        };
        area -= swept(torus, |t| a.chart(t));
        area -= swept(torus, straight(a1, [b0[0] + turns[0], b0[1] + turns[1]]));
        area -= swept(torus, |t| {
            let p = b.chart(t);
            [p[0] + turns[0], p[1] + turns[1]]
        });
        area -= swept(torus, straight([b1[0] + turns[0], b1[1] + turns[1]], a0));
    }
    area.rem_euclid(whole)
}

/// The torus face left of `loops`, the first its outer wire, as a sheet.
fn trimmed(torus: &ToroidalSurface, loops: &[Loop], reversed: bool) -> Trimmed {
    let mut topo = Topology::new();
    let at = |[u, v]: [f64; 2]| torus.evaluate(u, v);
    let mut boundary = 0.0;
    let mut wires = Vec::new();
    for l in loops {
        let corners: Vec<_> = (0..l.pieces)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let t = k as f64 / l.pieces as f64;
                topo.add_vertex(Vertex::new(at(l.chart(t)), 1e-7))
            })
            .collect();
        let count = 480 / l.pieces;
        let mut uses = Vec::new();
        for k in 0..l.pieces {
            #[allow(clippy::cast_precision_loss)]
            let points: Vec<Point3> = (0..=count)
                .map(|i| at(l.chart((k as f64 + i as f64 / count as f64) / l.pieces as f64)))
                .collect();
            boundary += points
                .windows(2)
                .map(|p| (p[1] - p[0]).length())
                .sum::<f64>();
            let (start, end) = (corners[k], corners[(k + 1) % l.pieces]);
            // Every other edge is stored against the wire.
            let forward = k % 2 == 0;
            let mut points = points;
            if l.pieces == 1 {
                *points.last_mut().unwrap() = points[0];
            }
            if !forward {
                points.reverse();
            }
            let curve = interpolate(&points, 3).unwrap();
            let trim = curve.domain();
            let curve = EdgeCurve::NurbsCurve(curve);
            let mut edge = if forward {
                Edge::new(start, end, curve)
            } else {
                Edge::new(end, start, curve)
            };
            edge.set_trim(Some(trim));
            uses.push(OrientedEdge::new(topo.add_edge(edge), forward));
        }
        wires.push(topo.add_wire(Wire::new(uses, true).unwrap()));
    }
    let mut face = Face::new(
        wires[0],
        wires[1..].to_vec(),
        FaceSurface::Torus(torus.clone()),
    );
    face.set_reversed(reversed);
    let face = topo.add_face(face);
    let sheet = topo.add_shell(Shell::new(vec![face]).unwrap());
    topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();
    Trimmed {
        topo,
        sheet,
        face,
        torus: torus.clone(),
        loops: loops.len(),
        area: area_left_of(torus, loops),
        boundary,
    }
}

/// Distance of a point from the torus, and the outward direction there.
fn off(torus: &ToroidalSurface, p: Point3) -> (f64, Vec3) {
    let d = p - torus.center();
    let height = d.dot(torus.z_axis());
    let flat = d - torus.z_axis() * height;
    let out = d - flat.normalize().unwrap() * torus.major_radius();
    (out.length() - torus.minor_radius(), out)
}

/// The mesh open exactly along the face's loops, every other edge used once
/// each way, every triangle facing out and within the deflection, and the
/// face's area covered once.
fn check_mesh(body: &Trimmed, mesh: &TriangleMesh, deflection: f64) -> Result<(), String> {
    let mut uses: DetHashMap<(u32, u32), usize> = DetHashMap::default();
    let at = |i: u32| mesh.positions[i as usize];
    let sign = if body.topo.face(body.face).unwrap().is_reversed() {
        -1.0
    } else {
        1.0
    };
    let (mut area, mut sag, mut inward) = (0.0, 0.0_f64, 0);
    for t in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [at(t[0]), at(t[1]), at(t[2])];
        let normal = (b - a).cross(c - a) * sign;
        area += 0.5 * normal.length();
        for (i, j) in [
            (0, 0),
            (1, 1),
            (2, 0),
            (0, 2),
            (3, 0),
            (0, 3),
            (3, 3),
            (2, 2),
        ] {
            let p = a + (b - a) * (f64::from(i) / 6.0) + (c - a) * (f64::from(j) / 6.0);
            sag = sag.max(off(&body.torus, p).0.abs());
        }
        inward +=
            usize::from(normal.dot(off(&body.torus, a + (b - a + (c - a)) * (1.0 / 3.0)).1) <= 0.0);
        for edge in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *uses.entry(edge).or_default() += 1;
        }
    }
    let twice = uses.values().filter(|&&n| n > 1).count();
    let open: DetHashMap<u32, u32> = uses
        .keys()
        .filter(|&&(a, b)| !uses.contains_key(&(b, a)))
        .copied()
        .collect();
    let rim: f64 = open.iter().map(|(&a, &b)| (at(b) - at(a)).length()).sum();
    let mut left = open.clone();
    let mut chains = 0;
    while let Some(&start) = left.keys().next() {
        chains += 1;
        let mut here = start;
        while let Some(next) = left.remove(&here) {
            here = next;
        }
        if here != start {
            return Err(format!("boundary does not close: {} open", open.len()));
        }
    }
    let slab =
        2.0 * deflection / body.torus.minor_radius() * body.area + deflection * body.boundary;
    if twice == 0
        && inward == 0
        && chains == body.loops
        && (rim - body.boundary).abs() <= 0.05 * body.boundary
        && (area - body.area).abs() <= slab
        && sag <= deflection * 1.001
    {
        return Ok(());
    }
    Err(format!(
        "{twice} edges reused, {inward} inward, {chains} rims of length {rim} for {}, {}, area {area} for {}, sag {sag}",
        body.loops, body.boundary, body.area
    ))
}

/// The face's mesh in a body and on its own.
fn check(body: &Trimmed, deflection: f64) -> Result<(), String> {
    let mesh = tessellate_sheet_with_tolerance(&body.topo, body.sheet, deflection, ANGULAR)
        .map_err(|e| e.to_string())?;
    check_mesh(body, &mesh, deflection)?;
    let shells = BodyShells::of_faces(body.topo.shell(body.sheet).unwrap().faces());
    let alone = tessellate_face_of(&body.topo, &shells, body.face, deflection)
        .map_err(|e| format!("alone: {e}"))?;
    check_mesh(body, &alone, deflection).map_err(|e| format!("alone: {e}"))
}

/// Two loops that wind `w`, `width` turns apart along `step`, and holes
/// between them, given by how far along and across they lie.
fn band(w: [i32; 2], step: [f64; 2], width: f64, wave: f64, holes: &[[f64; 4]]) -> Vec<Loop> {
    let at = [5.9, 6.1];
    let d = step.map(|s| s * TAU * width);
    let mut loops = vec![
        Loop::round(at, w).wavy(2.0, wave, wave, 0.4).cut_in(4),
        Loop::round([at[0] + d[0], at[1] + d[1]], w)
            .wavy(3.0, wave, -wave, 1.0)
            .cut_in(1)
            .back(),
    ];
    for &[along, across, a, b] in holes {
        let middle =
            [0, 1].map(|k| d[k].mul_add(across, f64::from(w[k]).mul_add(TAU * along, at[k])));
        loops.push(Loop::hole(middle, a, b).cut_in(2));
    }
    loops
}

/// Loops of every kind, their first the face's outer wire, for a torus whose
/// ring is `3` times its tube.
fn layouts() -> Vec<(&'static str, Vec<Loop>)> {
    let bites = |at: &[[f64; 2]]| -> Vec<Loop> {
        at.iter()
            .enumerate()
            .map(|(k, &at)| Loop::hole(at, 0.25, 0.6).cut_in(1 + k % 3))
            .collect()
    };
    let around = [[0.0, 0.5, 0.15, 0.4], [0.5, 0.4, 0.2, 0.5]];
    let along = [
        [0.02, 0.5, 0.2, 0.3],
        [0.4, 0.5, 0.3, 0.4],
        [0.7, 0.4, 0.2, 0.5],
    ];
    vec![
        (
            "a tube with a window",
            band([0, 1], [-1.0, 0.0], 0.2, 0.0, &around[..1]),
        ),
        (
            "a tube with two windows",
            band([0, 1], [-1.0, 0.0], 0.8, 0.1, &around),
        ),
        (
            "a belt with a window",
            band([1, 0], [0.0, 1.0], 0.3, 0.05, &along[..1]),
        ),
        (
            "a belt with three windows",
            band([1, 0], [0.0, 1.0], 0.7, 0.1, &along),
        ),
        (
            "a coil with a window",
            band([1, 1], [0.0, 1.0], 0.6, 0.1, &[[0.3, 0.5, 0.2, 0.3]]),
        ),
        (
            "a coil twice round the tube",
            band([1, -2], [1.0, -1.0], 0.25, 0.05, &[]),
        ),
        (
            "a torus with four bites",
            bites(&[[0.05, 3.0], [1.5, 0.1], [3.0, 1.0], [4.4, 5.0]]),
        ),
        (
            "a patch with holes over both seams",
            vec![
                Loop::oval([0.2, 0.1], 1.2, 2.2)
                    .wavy(3.0, 0.1, 0.1, 1.0)
                    .cut_in(3),
                Loop::hole([0.0, 0.0], 0.3, 0.4),
                Loop::hole([0.7, 0.9], 0.2, 0.3).cut_in(2),
            ],
        ),
    ]
}

/// The torus of unit tube at the origin about `z`, or one of another size,
/// turned and moved.
fn placed(size: f64, center: Point3, ratio: f64) -> ToroidalSurface {
    let axis = if center == ORIGIN && size.total_cmp(&1.0).is_eq() {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(0.4, -0.7, 0.5).normalize().unwrap()
    };
    ToroidalSurface::with_axis(center, ratio * size, size, axis).unwrap()
}

/// The area the tests hold the meshes to, against Pappus.
#[test]
fn the_area_left_of_the_loops_is_pappus() {
    let torus = placed(2.0, ORIGIN, 3.0);
    let near = |loops: &[Loop], area: f64| {
        let found = area_left_of(&torus, loops);
        assert!((found - area).abs() < 1e-9 * area, "{found} for {area}");
    };
    // A piece of tube a fifth of a turn long, and all but it.
    let tube = band([0, 1], [-1.0, 0.0], 0.2, 0.0, &[]);
    let whole = TAU * 2.0 * TAU * 6.0;
    near(&tube, 0.2 * whole);
    near(
        &[tube[0].clone().back(), tube[1].clone().back()],
        0.8 * whole,
    );
    // The outer half of the tube: its centroid lies `2 r / pi` out.
    let belt = [
        Loop::round([0.3, -0.25 * TAU], [1, 0]),
        Loop::round([1.0, 0.25 * TAU], [1, 0]).back(),
    ];
    near(&belt, 0.5 * TAU * 2.0 * TAU * (6.0 + 4.0 * 2.0 / TAU));
}

/// Every kind of loop at three deflections, the face reversed or not. The band
/// and chart meshers alone mesh one of these whole, which stays as it was.
#[test]
fn faces_with_several_loops_mesh_whole() {
    let torus = placed(1.0, ORIGIN, 3.0);
    let mut kept = Vec::new();
    for (name, loops) in layouts() {
        for reversed in [false, true] {
            let body = trimmed(&torus, &loops, reversed);
            for deflection in [0.05, 0.01, 0.002] {
                let found = check(&body, deflection);
                assert!(found.is_ok(), "{name}, {reversed}, {deflection}: {found:?}");
            }
            // One of these is within the chart mesher's reach: left as it was.
            let mesh = || {
                tessellate_sheet_with_tolerance(&body.topo, body.sheet, 0.01, ANGULAR)
                    .map(|m| (m.positions, m.normals, m.indices))
                    .map_err(|e| e.to_string())
            };
            let before = test_hooks::without_region_mesh(|| check(&body, 0.01));
            if before.is_ok() {
                assert_eq!(mesh(), test_hooks::without_region_mesh(mesh), "{name}");
                kept.push(name);
            }
        }
    }
    assert!(kept.len() <= 2, "{kept:?}");
}

/// The same at a hundredth and a hundred times the size, turned and far out,
/// on a ring hardly wider than its tube and a thin one.
#[test]
fn faces_with_several_loops_mesh_whole_at_every_scale_and_place() {
    for (size, center) in [
        (0.01, ORIGIN),
        (1.0, Point3::new(6e3, -7e3, 4e3)),
        (100.0, Point3::new(-7e3, 7e3, 1e3)),
    ] {
        for ratio in [1.1, 3.0, 20.0] {
            let torus = placed(size, center, ratio);
            for (name, loops) in layouts() {
                let body = trimmed(&torus, &loops, false);
                let found = check(&body, 0.01 * size);
                assert!(
                    found.is_ok(),
                    "{name}, {size}, {center:?}, {ratio}: {found:?}"
                );
            }
        }
    }
}

/// Loops with the face on neither side of them all are left as they were.
#[test]
fn loops_that_bound_no_region_are_declined() {
    let torus = placed(1.0, ORIGIN, 3.0);
    let tube = band([0, 1], [-1.0, 0.0], 0.4, 0.0, &[[0.3, 0.5, 0.3, 0.4]]);
    let mut one_turned = tube.clone();
    one_turned[1] = one_turned[1].clone().back();
    let mut hole_turned = tube.clone();
    hole_turned[2] = hole_turned[2].clone().back();
    let across = vec![
        tube[0].clone(),
        tube[1].clone(),
        Loop::hole(tube[0].at, 0.3, 0.4),
    ];
    let crossing = vec![
        tube[0].clone(),
        Loop::round([1.0, 2.0], [1, 0]).back(),
        Loop::hole([3.0, 4.0], 0.2, 0.2),
    ];
    for (name, loops) in [
        ("one band edge turned", one_turned),
        ("a hole turned", hole_turned),
        ("a hole across a band edge", across),
        ("a turn round the tube and one round the ring", crossing),
        ("one turn alone", vec![tube[0].clone()]),
    ] {
        let body = trimmed(&torus, &loops, false);
        let mesh = |topo: &Topology| {
            tessellate_sheet_with_tolerance(topo, body.sheet, 0.02, ANGULAR)
                .map(|m| (m.positions, m.normals, m.indices))
                .map_err(|e| e.to_string())
        };
        let (found, reached) = test_hooks::counting(|| mesh(&body.topo));
        assert_eq!(reached, 1, "{name}");
        let before = test_hooks::without_region_mesh(|| mesh(&body.topo));
        assert_eq!(found, before, "{name}");
    }
}

/// Triangles of the body's torus faces that face into it and are wider than
/// the deflection.
fn inward_on_rings(topo: &Topology, solid: SolidId, deflection: f64) -> usize {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, ANGULAR).unwrap();
    let mut inward = 0;
    for (face, range) in solid_faces(topo, solid)
        .unwrap()
        .iter()
        .zip(offsets.windows(2))
    {
        let face = topo.face(*face).unwrap();
        let FaceSurface::Torus(torus) = face.surface() else {
            continue;
        };
        for t in mesh.indices[range[0] as usize..range[1] as usize].chunks_exact(3) {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            let out = off(torus, a + (b - a + (c - a)) * (1.0 / 3.0)).1;
            let normal = (b - a).cross(c - a);
            let sides = [b - a, c - b, a - c].map(Vec3::length);
            let wide = normal.length() > deflection * sides.into_iter().fold(0.0, f64::max);
            inward += usize::from(wide && (normal.dot(out) < 0.0) != face.is_reversed());
        }
    }
    inward
}

/// Whether the body's mesh is closed, faces out and is of its volume.
fn meshes_whole(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    deflection: f64,
) -> Result<(), String> {
    let mesh = tessellate_solid(topo, solid, deflection).map_err(|e| e.to_string())?;
    let (open, crowded) = (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh));
    let from = mesh.positions[0];
    let (mut found, mut area) = (0.0, 0.0);
    let mut directed: DetHashSet<(u32, u32)> = DetHashSet::default();
    let mut twice = 0;
    for t in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize] - from);
        found += a.dot(b.cross(c)) / 6.0;
        area += 0.5 * (b - a).cross(c - a).length();
        for edge in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            twice += usize::from(!directed.insert(edge));
        }
    }
    let inward = inward_on_rings(topo, solid, deflection);
    if twice == 0
        && inward == 0
        && open == 0
        && crowded == 0
        && (found - volume).abs() <= deflection * area
    {
        return Ok(());
    }
    Err(format!(
        "{open} open, {crowded} crowded, {twice} twice, {inward} inward, {found} for {volume}"
    ))
}

/// The same body on copies of its faces whose wires all run the other way.
fn rewound(topo: &mut Topology, solid: SolidId) -> SolidId {
    let mut faces = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap().clone();
        let mut turned = Vec::new();
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            let uses = topo.wire(wire).unwrap().edges().to_vec();
            let back = uses
                .iter()
                .rev()
                .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
                .collect();
            turned.push(topo.add_wire(Wire::new(back, true).unwrap()));
        }
        let inner = turned.split_off(1);
        let mut copy = Face::new(turned[0], inner, data.surface().clone());
        copy.set_reversed(data.is_reversed());
        faces.push(topo.add_face(copy));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// A primitive about its own middle: its sizes, then a turn about `y`, one
/// about `z` (degrees) and a move.
#[derive(Clone, Copy, Debug)]
struct Placed {
    shape: Shape,
    turns: [f64; 2],
    to: [f64; 3],
}

#[derive(Clone, Copy, Debug)]
enum Shape {
    Cylinder { radius: f64, height: f64 },
    Cone { bottom: f64, top: f64, height: f64 },
    Ring { major: f64, minor: f64 },
    Ball { radius: f64 },
}

impl Placed {
    fn frame(&self) -> Mat4 {
        Mat4::translation(self.to[0], self.to[1], self.to[2])
            * Mat4::rotation_z(self.turns[1].to_radians())
            * Mat4::rotation_y(self.turns[0].to_radians())
    }

    fn build(&self, topo: &mut Topology) -> SolidId {
        let (solid, height) = match self.shape {
            Shape::Cylinder { radius, height } => (make_cylinder(topo, radius, height), height),
            Shape::Cone {
                bottom,
                top,
                height,
            } => (make_cone(topo, bottom, top, height), height),
            Shape::Ring { major, minor } => (make_torus(topo, major, minor, 32), 0.0),
            Shape::Ball { radius } => (make_sphere(topo, radius, 32), 0.0),
        };
        let solid = solid.unwrap();
        let place = self.frame() * Mat4::translation(0.0, 0.0, -0.5 * height);
        transform_solid(topo, solid, &place).unwrap();
        solid
    }

    fn volume(&self) -> f64 {
        match self.shape {
            Shape::Cylinder { radius, height } => 0.5 * TAU * radius * radius * height,
            Shape::Cone {
                bottom,
                top,
                height,
            } => TAU / 6.0 * height * bottom.mul_add(bottom + top, top * top),
            Shape::Ring { major, minor } => TAU * major * 0.5 * TAU * minor * minor,
            Shape::Ball { radius } => TAU * 2.0 / 3.0 * radius.powi(3),
        }
    }

    /// Tells whether a point lies in the primitive.
    fn inside(self) -> impl Fn(Point3) -> bool {
        let back = self.frame().inverse().unwrap();
        move |p| self.holds(back.mul_point(p))
    }

    /// Whether a point of the primitive's own frame lies in it.
    fn holds(&self, p: Point3) -> bool {
        let out = p.x().hypot(p.y());
        match self.shape {
            Shape::Cylinder { radius, height } => p.z().abs() < 0.5 * height && out < radius,
            Shape::Cone {
                bottom,
                top,
                height,
            } => {
                p.z().abs() < 0.5 * height
                    && out < (top - bottom).mul_add(p.z() / height + 0.5, bottom)
            }
            Shape::Ring { major, minor } => (out - major).hypot(p.z()) < minor,
            Shape::Ball { radius } => out.hypot(p.z()) < radius,
        }
    }

    /// The volume of the ring this is where `kept` holds, cell by cell of the
    /// ring.
    fn ring_where(&self, kept: impl Fn(Point3) -> bool) -> f64 {
        let Shape::Ring { major, minor } = self.shape else {
            panic!("not a ring");
        };
        let place = self.frame();
        let (around, across) = (720, 60);
        let mut total = 0.0;
        for i in 0..across {
            let r = (f64::from(i) + 0.5) / f64::from(across) * minor;
            for j in 0..4 * across {
                let (sin, cos) = ((f64::from(j) + 0.5) / f64::from(4 * across) * TAU).sin_cos();
                let out = r.mul_add(cos, major);
                let within = (0..around)
                    .filter(|&k| {
                        let (s, c) = ((f64::from(k) + 0.5) / f64::from(around) * TAU).sin_cos();
                        let p = Point3::new(out * c, out * s, r * sin);
                        kept(place.mul_point(p))
                    })
                    .count();
                #[allow(clippy::cast_precision_loss)]
                let share = within as f64 / f64::from(around);
                total += share * out * r;
            }
        }
        total * TAU * (minor / f64::from(across)) * (TAU / f64::from(4 * across))
    }
}

/// The body `op` makes of a ring and another primitive, in either order, and
/// its volume.
fn combined(op: BooleanOp, a: Placed, b: Placed) -> (Topology, SolidId, f64) {
    let common = if matches!(a.shape, Shape::Ring { .. }) {
        a.ring_where(b.inside())
    } else {
        b.ring_where(a.inside())
    };
    let volume = match op {
        BooleanOp::Cut => a.volume() - common,
        BooleanOp::Fuse => a.volume() + b.volume() - common,
        BooleanOp::Intersect => common,
    };
    let mut topo = Topology::new();
    let [a, b] = [a, b].map(|part| part.build(&mut topo));
    let solid = boolean(&mut topo, op, a, b).unwrap();
    (topo, solid, volume)
}

/// Rings run into cylinders and cones aslant, whose torus face has more loops,
/// or other loops, than the band and chart meshers bound: open or folded
/// meshes, the whole ring kept beside its trimmed face, or a refusal.
#[test]
fn bodies_with_several_loops_on_a_torus_face_mesh_whole() {
    let ring = |major, minor, turns, to| Placed {
        shape: Shape::Ring { major, minor },
        turns,
        to,
    };
    let rod = |radius, height, turns, to| Placed {
        shape: Shape::Cylinder { radius, height },
        turns,
        to,
    };
    let cone = |bottom, top, height, turns, to| Placed {
        shape: Shape::Cone {
            bottom,
            top,
            height,
        },
        turns,
        to,
    };
    let own = ([0.0; 2], [0.0; 3]);
    let bodies = [
        (
            "a cylinder less a ring",
            BooleanOp::Cut,
            rod(4.12, 6.42, [180.0, 90.0], [-1.43, 0.73, -2.94]),
            ring(2.92, 0.57, [9.6, 278.7], [-0.5, 2.46, -0.58]),
        ),
        (
            "a cone and a ring",
            BooleanOp::Fuse,
            cone(4.28, 2.45, 7.2, [74.0, 44.7], [-0.23, 1.56, 0.46]),
            ring(3.27, 0.9, [270.0, 90.0], [1.89, 2.03, 0.75]),
        ),
        (
            "a ring less a rod aslant",
            BooleanOp::Cut,
            ring(4.46, 1.52, own.0, own.1),
            rod(2.64, 10.42, [120.4, 197.6], [-1.98, 2.7, 1.52]),
        ),
        (
            "a ring less a rod through its hole",
            BooleanOp::Cut,
            ring(5.34, 1.48, own.0, own.1),
            rod(2.5, 10.18, [254.6, 303.8], [2.5, 1.41, -0.08]),
        ),
        (
            "a ring and a cone through its side",
            BooleanOp::Fuse,
            ring(5.18, 1.15, [119.6, 16.2], [-2.75, -1.9, -2.0]),
            cone(1.76, 0.64, 11.31, [90.0, 270.0], [-0.71, 0.42, 2.05]),
        ),
    ];
    for (name, op, a, b) in bodies {
        let (mut topo, solid, volume) = combined(op, a, b);
        let mut stored = vec![(solid, "as made")];
        // Told by the flat faces, or in a ring less a rod by the bore's wall.
        stored.push((rewound(&mut topo, solid), "rewound"));
        for (&(solid, how), left) in stored.iter().zip([true, false]) {
            let body = BodyShells::of_solid(solid);
            for face in solid_faces(&topo, solid).unwrap() {
                let side = body.told_left(&topo, face).unwrap();
                assert_eq!(side, Some(left), "{name}, {how}");
            }
        }
        for deflection in [0.1, 0.02] {
            for &(solid, how) in &stored {
                let found = meshes_whole(&topo, solid, volume, deflection);
                assert!(found.is_ok(), "{name}, {how}, {deflection}: {found:?}");
            }
        }
        let before = [0.1, 0.02].map(|deflection| {
            test_hooks::without_region_mesh(|| meshes_whole(&topo, solid, volume, deflection))
        });
        assert!(before.iter().any(Result::is_err), "{name} needs no loops");
    }
}

/// A piece of a ring with a rod run through it: the hole in its torus face
/// runs round the tube, which the chart meshers refuse.
#[test]
fn a_hole_round_the_tube_of_a_torus_face_meshes_whole() {
    let rod = |radius, height, turns, to| Placed {
        shape: Shape::Cylinder { radius, height },
        turns,
        to,
    };
    let block = rod(2.61, 9.29, [0.0; 2], [0.0; 3]);
    let ring = Placed {
        shape: Shape::Ring {
            major: 2.48,
            minor: 0.98,
        },
        turns: [296.2, 65.4],
        to: [-0.9, 1.04, 0.18],
    };
    let drill = rod(1.81, 6.8, [180.0, 90.0], [-0.91, -1.75, -1.84]);
    let (inside, outside) = (block.inside(), drill.inside());
    let volume = ring.ring_where(|p| inside(p) && !outside(p));
    let mut topo = Topology::new();
    let [block, ring, drill] = [block, ring, drill].map(|part| part.build(&mut topo));
    let both = boolean(&mut topo, BooleanOp::Intersect, block, ring).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, both, drill).unwrap();
    for deflection in [0.1, 0.02] {
        let found = meshes_whole(&topo, solid, volume, deflection);
        assert!(found.is_ok(), "{deflection}: {found:?}");
        let before = test_hooks::without_region_mesh(|| tessellate_solid(&topo, solid, deflection));
        assert!(before.is_err(), "{deflection}: meshed without the loops");
    }
}

/// The arc patch's ranges of `u` and `v`.
const PATCH: [(f64, f64); 2] = [(0.4, 1.4), (0.3, 1.2)];

/// The patch [`PATCH`] of a torus, its four sides exact circular arcs, its one
/// loop stored counter-clockwise or clockwise, as the one face of a shell; with
/// `left` beside a flat face on the patch's lower side, wound so that it tells
/// whether the shell's faces lie left of their loops, and the sides round the
/// tube stored as splines, as an outline of circles alone is swept.
fn arc_patch(
    torus: &ToroidalSurface,
    clockwise: bool,
    reversed: bool,
    left: Option<bool>,
) -> (Topology, ShellId, FaceId) {
    let (major, minor, middle) = (torus.major_radius(), torus.minor_radius(), torus.center());
    let mut topo = Topology::new();
    let [(u0, u1), (v0, v1)] = PATCH;
    let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        .map(|(u, v)| topo.add_vertex(Vertex::new(torus.evaluate(u, v), 1e-7)));
    let z = torus.z_axis();
    let parallel = |v: f64| {
        let (sin, cos) = v.sin_cos();
        let (x, y) = (torus.x_axis(), torus.y_axis());
        Circle3D::with_axes(
            middle + z * (minor * sin),
            z,
            minor.mul_add(cos, major),
            x,
            y,
        )
        .unwrap()
    };
    let meridian = |u: f64| {
        let (sin, cos) = u.sin_cos();
        let out = torus.x_axis() * cos + torus.y_axis() * sin;
        Circle3D::with_axes(middle + out * major, out.cross(z), minor, out, z).unwrap()
    };
    let sides = [
        (0, 1, parallel(v0), (u0, u1), true),
        (1, 2, meridian(u1), (v0, v1), true),
        (3, 2, parallel(v1), (u0, u1), false),
        (0, 3, meridian(u0), (v0, v1), false),
    ];
    let mut uses: Vec<OrientedEdge> = sides
        .into_iter()
        .map(|(a, b, circle, trim, forward)| {
            let (curve, trim) = if left.is_some() && trim == (v0, v1) {
                let at = |k: i32| circle.evaluate((v1 - v0).mul_add(f64::from(k) / 200.0, v0));
                let spline = interpolate(&(0..=200).map(at).collect::<Vec<_>>(), 3).unwrap();
                let trim = spline.domain();
                (EdgeCurve::NurbsCurve(spline), trim)
            } else {
                (EdgeCurve::Circle(circle), trim)
            };
            let mut edge = Edge::new(corners[a], corners[b], curve);
            edge.set_trim(Some(trim));
            OrientedEdge::new(topo.add_edge(edge), forward)
        })
        .collect();
    if clockwise {
        uses = uses
            .iter()
            .rev()
            .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
            .collect();
    }
    let ends = |u: &&OrientedEdge| {
        let edge = topo.edge(u.edge()).unwrap();
        (edge.start(), edge.end()) == (corners[0], corners[1])
    };
    let below = *uses.iter().find(ends).unwrap();
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let mut face = Face::new(wire, vec![], FaceSurface::Torus(torus.clone()));
    face.set_reversed(reversed);
    let face = topo.add_face(face);
    let mut faces = vec![face];
    if let Some(left) = left {
        // Between the arc, used the other way, and its chord.
        let chord = topo.add_edge(Edge::new(corners[0], corners[1], EdgeCurve::Line));
        let uses = vec![
            OrientedEdge::new(below.edge(), !below.is_forward()),
            OrientedEdge::new(chord, below.is_forward()),
        ];
        let normal = if below.is_forward() == left { -z } else { z };
        let d = (torus.evaluate(u0, v0) - ORIGIN).dot(normal);
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d })));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    (topo, shell, face)
}

/// A lone patch whose loop nothing tells the winding of keeps the mesh it has
/// from the chart mesher, either way it is stored: as a sheet, as the one face
/// of a solid, and on its own. Review of #3004: stored clockwise it became the
/// rest of the torus, 114.96 for 3.34.
#[test]
fn a_patch_nothing_tells_the_side_of_is_not_turned_inside_out() {
    // `r (R + r cos v)` over the rectangle.
    let area = 3.0_f64.mul_add(0.9, 1.2_f64.sin() - 0.3_f64.sin());
    for (clockwise, reversed) in [(false, false), (false, true), (true, false), (true, true)] {
        let torus = placed(1.0, ORIGIN, 3.0);
        let (mut topo, shell, face) = arc_patch(&torus, clockwise, reversed, None);
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        let of_solid = BodyShells::of_solid(solid);
        let of_sheet = BodyShells::of_faces(&[face]);
        for body in [&of_solid, &of_sheet] {
            assert_eq!(body.told_left(&topo, face).unwrap(), None);
        }
        let mut sheet = topo.clone();
        sheet.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
        for deflection in [0.1, 0.03, 0.005] {
            let meshes = || {
                [
                    tessellate_sheet_with_tolerance(&sheet, shell, deflection, ANGULAR).unwrap(),
                    tessellate_solid(&topo, solid, deflection).unwrap(),
                    tessellate_face_of(&topo, &of_sheet, face, deflection).unwrap(),
                    tessellate_face_of(&topo, &of_solid, face, deflection).unwrap(),
                ]
                .map(|mesh| (mesh.positions, mesh.normals, mesh.indices))
            };
            let found = meshes();
            // On its own the face is swept round the whole tube, as before.
            assert_eq!(found, test_hooks::without_region_mesh(meshes));
            for (positions, _, indices) in &found[..2] {
                let covered: f64 = indices
                    .chunks_exact(3)
                    .map(|t| {
                        let [a, b, c] = [t[0], t[1], t[2]].map(|i| positions[i as usize]);
                        0.5 * (b - a).cross(c - a).length()
                    })
                    .sum();
                assert!(
                    (covered - area).abs() < 3.0 * deflection,
                    "{covered} for {area}: {clockwise}, {reversed}, {deflection}"
                );
            }
        }
    }
}

/// One loop bounds a patch as well as the rest of the ring: a flat face on one
/// of its edges tells which of them the face is.
#[test]
fn a_flat_face_beside_one_loop_tells_its_side() {
    for (size, center, ratio) in [
        (1.0, ORIGIN, 3.0),
        (0.01, ORIGIN, 1.1),
        (1.0, Point3::new(6e3, -7e3, 4e3), 20.0),
        (100.0, Point3::new(-7e3, 7e3, 1e3), 1.1),
    ] {
        let torus = placed(size, center, ratio);
        let (major, minor) = (torus.major_radius(), torus.minor_radius());
        let [(u0, u1), (v0, v1)] = PATCH;
        let patch = minor * (u1 - u0) * major.mul_add(v1 - v0, minor * (v1.sin() - v0.sin()));
        let rims = (u1 - u0) * minor.mul_add(v0.cos() + v1.cos(), 2.0 * major);
        for k in 0..8 {
            let [clockwise, left, reversed] = [k & 1, k & 2, k & 4].map(|bit| bit > 0);
            let (mut topo, sheet, face) = arc_patch(&torus, clockwise, reversed, Some(left));
            topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();
            let shells = BodyShells::of_faces(topo.shell(sheet).unwrap().faces());
            assert_eq!(shells.told_left(&topo, face).unwrap(), Some(left));
            let rest = clockwise == left;
            let area = if rest {
                (TAU * TAU * major).mul_add(minor, -patch)
            } else {
                patch
            };
            let body = Trimmed {
                topo,
                sheet,
                face,
                torus: torus.clone(),
                loops: 1,
                area,
                boundary: 2.0_f64.mul_add(minor * (v1 - v0), rims),
            };
            for deflection in [0.05 * size, 0.01 * size] {
                let mut mesh =
                    tessellate_sheet_with_tolerance(&body.topo, sheet, deflection, ANGULAR)
                        .unwrap();
                // Less the flat face.
                let level = |i: u32| (mesh.positions[i as usize] - center).dot(torus.z_axis());
                let flat = |t: &[u32]| {
                    t.iter()
                        .all(|&i| minor.mul_add(-v0.sin(), level(i)).abs() < 1e-7 * size)
                };
                let round = mesh.indices.chunks_exact(3).filter(|t| !flat(t));
                mesh.indices = round.flatten().copied().collect();
                let alone = tessellate_face_of(&body.topo, &shells, face, deflection).unwrap();
                for mesh in [mesh, alone] {
                    let found = check_mesh(&body, &mesh, deflection);
                    assert_eq!(found, Ok(()), "{size}, {ratio}, {k}, {deflection}");
                }
            }
        }
    }
}

/// Loops tell the side they bound a face on together, whichever way they are
/// stored; one loop, or two round the torus, do not.
#[test]
fn several_loops_tell_their_side() {
    let torus = placed(1.0, ORIGIN, 3.0);
    let untold = ["a coil twice round the tube", "a torus with a bite"];
    let bite = (untold[1], vec![Loop::hole([0.1, 0.2], 0.25, 0.6)]);
    for (name, loops) in layouts().into_iter().chain([bite]) {
        let turned: Vec<Loop> = loops.iter().map(|l| l.clone().back()).collect();
        for (loops, left) in [(loops, true), (turned, false)] {
            let mut positions = Vec::new();
            let ids = loops
                .iter()
                .map(|l| {
                    (0..200_u32)
                        .map(|k| {
                            let [u, v] = l.chart(f64::from(k) / 200.0);
                            positions.push(torus.evaluate(u, v));
                            u32::try_from(positions.len() - 1).unwrap()
                        })
                        .collect()
                })
                .collect();
            let told = FaceLoops::of(ids).told_side(&torus, &positions);
            assert_eq!(told, (!untold.contains(&name)).then_some(left), "{name}");
        }
    }
}

/// The edges a mesh leaves open against a table of them all.
#[test]
fn open_edges_are_those_of_a_table() {
    let mut seed = 7_u64;
    let mut next = |below: u32| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        u32::try_from(seed >> 40).unwrap() % below
    };
    let (mut refused, mut read) = (0, 0);
    for case in 0..4000 {
        let own = [0, 5, 40][case % 3];
        // A fan or strip of a grid, some with a triangle turned or repeated.
        let (wide, high) = (2 + next(4), 2 + next(4));
        let at = |i: u32, j: u32| 30 + i * (high + 1) + j;
        let mut indices = Vec::new();
        for (i, j) in (0..wide).flat_map(|i| (0..high).map(move |j| (i, j))) {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            for t in [[a, b, c], [a, c, d]] {
                if next(6) > 0 {
                    indices.extend(t);
                }
            }
        }
        if next(3) == 0 {
            indices.extend([at(next(2), 0), at(1, 1), at(0, next(3))]);
        }
        let mut uses: DetHashMap<(u32, u32), usize> = DetHashMap::default();
        for t in indices.chunks_exact(3) {
            for edge in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                *uses.entry(edge).or_default() += 1;
            }
        }
        let sound = uses.iter().all(|(&(a, b), &n)| a != b && n == 1);
        let expected: Option<DetHashSet<(u32, u32)>> = sound.then(|| {
            let open = uses.keys().filter(|&&(a, b)| !uses.contains_key(&(b, a)));
            open.copied().collect()
        });
        let found = open_edges(own, &indices);
        read += usize::from(found.is_some());
        refused += usize::from(found.is_none());
        let distinct = found.map(|open| {
            let count = open.len();
            let open: DetHashSet<_> = open.into_iter().collect();
            assert_eq!(open.len(), count);
            open
        });
        assert_eq!(distinct, expected);
    }
    assert!(refused > 200 && read > 2000, "{refused}, {read}");
}

/// An untrimmed torus has no loops to mend, so its triangles are not read.
#[test]
fn an_untrimmed_torus_is_not_audited() {
    let mut topo = Topology::new();
    let ring = make_torus(&mut topo, 5.0, 1.0, 32).unwrap();
    let audits = |topo: &Topology, solid| {
        test_hooks::auditing(|| tessellate_solid(topo, solid, 0.05).unwrap()).1
    };
    assert_eq!(audits(&topo, ring), 0);
    let rod = make_cylinder(&mut topo, 0.5, 9.0).unwrap();
    transform_solid(&mut topo, rod, &Mat4::translation(5.0, 0.0, -4.0)).unwrap();
    let drilled = boolean(&mut topo, BooleanOp::Cut, ring, rod).unwrap();
    assert!(audits(&topo, drilled) > 0);
}

/// A mesh that closes on the loops and folds by less than the deflection is
/// the face; one that folds by more is not. `issue_1833` measured a volume from
/// two deflections, and a sliver of area `1.1e-6` had the face meshed anew at
/// one of them alone.
#[test]
fn a_fold_narrower_than_the_deflection_is_no_flaw() {
    let torus = placed(1.0, ORIGIN, 3.0);
    let (cells, step) = (6_u32, 0.1);
    let at = |i: u32, j: u32| i * (cells + 1) + j;
    let mut flat = Vec::new();
    for i in 0..=cells {
        for j in 0..=cells {
            flat.push([f64::from(i) * step, f64::from(j) * step]);
        }
    }
    let mut indices = Vec::new();
    for (i, j) in (0..cells).flat_map(|i| (0..cells).map(move |j| (i, j))) {
        let [a, b, c, d] = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
        indices.extend([a, b, c, a, c, d]);
    }
    let rim: Vec<u32> = (0..cells)
        .map(|k| at(k, 0))
        .chain((0..cells).map(|k| at(cells, k)))
        .chain((0..cells).map(|k| at(cells - k, cells)))
        .chain((0..cells).map(|k| at(0, cells - k)))
        .collect();
    // The vertex pushed over its neighbour's place by this much folds the
    // triangles between them.
    for (over, narrow) in [(0.001, true), (0.05, false)] {
        let mut flat = flat.clone();
        let moved = flat[at(3, 3) as usize];
        flat[at(3, 3) as usize] = [moved[0] + step + over, moved[1]];
        let points: Vec<Point3> = flat.iter().map(|&[u, v]| torus.evaluate(u, v)).collect();
        for (ids, left) in [
            (rim.clone(), true),
            (rim.iter().rev().copied().collect(), false),
        ] {
            let loops = FaceLoops::of(vec![ids]);
            let side = |fold| loops.covered_side(&torus, &points, 0, &indices, fold);
            assert_eq!(side(0.0), None, "{over}");
            assert_eq!(side(0.02), narrow.then_some(left), "{over}");
        }
    }
}

/// Radii of the annular pipe's rings, where its bands start and end round the
/// tube, and half the way between the rings' centres.
const PIPE: (f64, f64, f64, f64, f64) = (3.0, 1.0, 0.25, 2.7, 2.0);

/// A short pipe of rounded ends: a band of a ring at either end between two
/// full circles, splines, and a cylinder outside and inside. With `descending`
/// each spline is stored reversed and used through a descending trim, which is
/// the same edge.
fn annular_pipe(topo: &mut Topology, descending: bool) -> (SolidId, [FaceId; 2]) {
    let (major, minor, from, to, half) = PIPE;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let ring =
        |height: f64| ToroidalSurface::with_axis(ORIGIN + z * height, major, minor, z).unwrap();
    let (low, high) = (ring(-half), ring(half));
    let mut rim = |torus: &ToroidalSurface, v: f64| {
        let mut points: Vec<Point3> = (0..=240)
            .map(|k| torus.evaluate(TAU * f64::from(k % 240) / 240.0, v))
            .collect();
        let vertex = topo.add_vertex(Vertex::new(points[0], 1e-7));
        if descending {
            points.reverse();
        }
        let curve = interpolate(&points, 3).unwrap();
        let (t0, t1) = curve.domain();
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some(if descending { (t1, t0) } else { (t0, t1) }));
        topo.add_edge(edge)
    };
    let (low_in, low_out) = (rim(&low, -to), rim(&low, -from));
    let (high_out, high_in) = (rim(&high, from), rim(&high, to));
    // Left of the one run round the axis, and of the other run back.
    let bands = [(low, low_in, low_out), (high, high_out, high_in)].map(|(ring, under, over)| {
        let [outer, inner] = [(under, true), (over, false)].map(|(edge, forward)| {
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
        });
        topo.add_face(Face::new(outer, vec![inner], FaceSurface::Torus(ring)))
    });
    let [outside, inside] =
        [(low_out, high_out, from), (low_in, high_in, to)].map(|(under, over, v)| {
            let ends = [under, over].map(|edge| topo.edge(edge).unwrap().start());
            let seam = topo.add_edge(Edge::new(ends[0], ends[1], EdgeCurve::Line));
            let uses = [(under, true), (seam, true), (over, false), (seam, false)]
                .map(|(edge, forward)| OrientedEdge::new(edge, forward));
            let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
            let radius = minor.mul_add(v.cos(), major);
            let wall = CylindricalSurface::new(ORIGIN, z, radius).unwrap();
            let mut face = Face::new(wire, vec![], FaceSurface::Cylinder(wall));
            face.set_reversed(v > 0.25 * TAU);
            topo.add_face(face)
        });
    let shell = topo.add_shell(Shell::new(vec![bands[0], outside, bands[1], inside]).unwrap());
    (topo.add_solid(Solid::new(shell, vec![])), bands)
}

/// The volume of the annular pipe, as shells round its axis.
fn pipe_volume() -> f64 {
    let (major, minor, from, to, half) = PIPE;
    let steps = 2000;
    let slice = |k: u32| {
        let v = (to - from).mul_add(f64::from(k) / f64::from(steps), from);
        2.0 * TAU * minor.mul_add(v.cos(), major) * minor.mul_add(v.sin(), half) * v.sin() * minor
    };
    let sum: f64 = (0..=steps)
        .map(|k| {
            slice(k)
                * if k == 0 || k == steps {
                    1.0
                } else {
                    2.0 + 2.0 * f64::from(k % 2)
                }
        })
        .sum();
    sum * (to - from) / (3.0 * f64::from(steps))
}

/// A spline reversed and used through a descending trim is the same edge, so
/// the walls beside a band tell the same side by it. Review of #3004: both
/// bands turned inward, 224 edges used twice the same way.
#[test]
fn bands_between_reversed_splines_face_out() {
    for descending in [false, true] {
        let mut topo = Topology::new();
        let (pipe, _) = annular_pipe(&mut topo, descending);
        let back = rewound(&mut topo, pipe);
        for (solid, left) in [(pipe, true), (back, false)] {
            let body = BodyShells::of_solid(solid);
            for face in solid_faces(&topo, solid).unwrap() {
                if matches!(topo.face(face).unwrap().surface(), FaceSurface::Torus(_)) {
                    assert_eq!(
                        body.told_left(&topo, face).unwrap(),
                        Some(left),
                        "{descending}"
                    );
                }
            }
            for deflection in [0.05, 0.02, 0.005] {
                if let Err(e) = meshes_whole(&topo, solid, pipe_volume(), deflection) {
                    panic!("{descending}, {left}, {deflection}: {e}");
                }
            }
        }
    }
}

/// A band between two splines as a sheet, which nothing tells the side of and
/// the older meshers refuse, is meshed left of its loops. Review of #3004: it
/// was refused again.
#[test]
fn a_band_no_other_mesher_takes_is_meshed_as_a_sheet() {
    let (major, minor, from, to, _) = PIPE;
    let area = TAU * minor * major.mul_add(to - from, minor * (to.sin() - from.sin()));
    let mut topo = Topology::new();
    let (_, bands) = annular_pipe(&mut topo, false);
    for face in bands {
        let sheet = topo.add_shell(Shell::new(vec![face]).unwrap());
        topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();
        let body = BodyShells::of_faces(&[face]);
        assert_eq!(body.told_left(&topo, face).unwrap(), None);
        for deflection in [0.05, 0.02, 0.005] {
            let meshes = || {
                [
                    tessellate_sheet_with_tolerance(&topo, sheet, deflection, ANGULAR),
                    tessellate_face_of(&topo, &body, face, deflection),
                ]
            };
            assert!(
                test_hooks::without_region_mesh(meshes)
                    .iter()
                    .all(Result::is_err)
            );
            for mesh in meshes() {
                let mesh = mesh.unwrap();
                let at = |i: u32| mesh.positions[i as usize];
                let (mut covered, mut out) = (0.0, 0.0);
                for t in mesh.indices.chunks_exact(3) {
                    let normal = (at(t[1]) - at(t[0])).cross(at(t[2]) - at(t[0])) * 0.5;
                    covered += normal.length();
                    out += normal.dot(mesh.normals[t[0] as usize]);
                }
                assert!(
                    (covered - area).abs() < 4.0 * deflection * area,
                    "{covered}"
                );
                assert!((covered - out).abs() < 0.05 * covered, "{out} of {covered}");
                assert_eq!(non_manifold_edge_count(&mesh), 0);
                let ends = open_edges(0, &mesh.indices).unwrap();
                let rim: f64 = ends.iter().map(|&(a, b)| (at(b) - at(a)).length()).sum();
                let circles = TAU * minor.mul_add(from.cos() + to.cos(), 2.0 * major);
                assert!(
                    (rim - circles).abs() < 0.02 * circles,
                    "{rim} for {circles}"
                );
            }
        }
    }
}

/// The volume of a rod with both rims rounded.
fn rounded_volume(radius: f64, height: f64, round: f64) -> f64 {
    let quarter = TAU / 8.0;
    // What a rim loses: a square less a quarter disc, about its own middle.
    let lost = (1.0 - quarter) * round * round;
    let outward = round / (6.0 * (1.0 - quarter));
    let centre = radius - round;
    2.0_f64.mul_add(
        -(TAU * (centre + outward) * lost),
        0.5 * TAU * radius * radius * height,
    )
}

/// The band of a rounded rim closes on its two circles as it is built, so its
/// triangles are not read again, whichever way its body winds its wires.
#[test]
fn a_band_between_two_circles_is_not_audited() {
    for (radius, height, round) in [
        (5.0, 8.0, 0.8),
        (5.0, 8.0, 0.01),
        (5.0, 9.0, 4.4),
        (500.0, 3.0, 1.2),
        (0.05, 0.08, 0.008),
    ] {
        let mut topo = Topology::new();
        let rod = make_cylinder(&mut topo, radius, height).unwrap();
        let circle =
            |edge: &EdgeId| matches!(topo.edge(*edge).unwrap().curve(), EdgeCurve::Circle(_));
        let mut rims = solid_edges(&topo, rod).unwrap();
        rims.retain(circle);
        let rounded = fillet_cascade(&mut topo, rod, &rims, round).unwrap().solid;
        let back = rewound(&mut topo, rounded);
        for solid in [rounded, back] {
            let mut bands = solid_faces(&topo, solid).unwrap();
            bands.retain(|&face| {
                matches!(topo.face(face).unwrap().surface(), FaceSurface::Torus(_))
            });
            assert_eq!(bands.len(), 2);
            let volume = rounded_volume(radius, height, round);
            for share in [0.3, 0.02, 0.003] {
                let deflection = share * round;
                let (found, audits) =
                    test_hooks::auditing(|| meshes_whole(&topo, solid, volume, deflection));
                assert_eq!(
                    (found, audits),
                    (Ok(()), 0),
                    "{radius}, {round}, {deflection}"
                );
            }
        }
    }
}

/// A ring with a ball let into its tube, or standing on it, has no flat face
/// and no corner of lines to tell how its wires run: the ring's one loop, the
/// bite's, bounds the rest of the ring as well as the bite, and tells nothing.
#[test]
fn a_ring_with_one_bite_keeps_the_rest_of_the_ring() {
    let ring = Placed {
        shape: Shape::Ring {
            major: 3.0,
            minor: 1.0,
        },
        turns: [0.0; 2],
        to: [0.0; 3],
    };
    for (radius, turns, to) in [
        (0.6, [90.0, 10.0], [0.0, -3.0, 1.1]),
        (0.5, [90.0, 10.0], [2.2, 2.0, 1.0]),
    ] {
        let ball = Placed {
            shape: Shape::Ball { radius },
            turns,
            to,
        };
        for op in [BooleanOp::Cut, BooleanOp::Fuse] {
            let (topo, solid, volume) = combined(op, ring, ball);
            let body = BodyShells::of_solid(solid);
            for face in solid_faces(&topo, solid).unwrap() {
                let told = body.told_left(&topo, face).unwrap();
                assert_ne!(told, Some(false), "{op:?}, {ball:?}");
            }
            for deflection in [0.05, 0.01] {
                if let Err(e) = meshes_whole(&topo, solid, volume, deflection) {
                    panic!("{op:?}, {ball:?}, {deflection}: {e}");
                }
            }
        }
    }
}
