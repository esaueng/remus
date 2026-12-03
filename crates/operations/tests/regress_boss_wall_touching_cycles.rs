//! A boss taller than its block, whose axis lies outside the block's
//! footprint, fused and unified the way the direct-edit generator
//! (`tools/edit-qualify`) builds its parts and twins.
//!
//! Unification leaves the boss wall as one cylinder face held by three
//! cycles that meet at the seam's vertices: the part below the block top
//! that stands outside the block, the seam slit below the block top, and
//! the full ring above it (see `remus_topology::touching_cycles`). Before
//! the fix:
//!
//! - the tessellator gave the wall zero triangles without an error, so the
//!   display mesh was open (592 of the generator's 854 `inconclusive`
//!   cases, seeds `0..1000`);
//! - the classifier's trim reader subtracted the ring and the slit from the
//!   outer loop, so the exact distance query read points of the wall above
//!   the block top as off the body;
//! - the classifier's ray BVH boxed the face from its outer wire alone and
//!   pruned the ring, misclassifying points inside the boss above the block;
//! - edge convexity, read with that classifier, took the concave seams for
//!   convex, so a fillet of them was refused for adding material.
//!
//! Cases: generator seed 3 rung 0 (a `y_min` move that leaves the boss axis
//! outside the block; the wall is tangent to the `x_min` side) and seed 102
//! rung 1 (a `y_max` move), and the boss-seam fillet of seed 21.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};
use remus_check::distance::prepared::{DistanceScratch, PreparedDistanceSolid};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::query::{EdgeConcavity, edge_concavity, effective_face_normal};
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count,
    tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::Wire;

/// Block `[x0, x1] × [y0, y1] × [0, top]` and a boss of radius `r` and
/// height `h` standing on `z = 0` at `(cx, cy)`.
#[derive(Debug, Clone, Copy)]
struct Part {
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    top: f64,
    cx: f64,
    cy: f64,
    r: f64,
    h: f64,
}

/// Seed 3, rung 0: the twin of a `y_min` move by −9.25.
const SEED_3: Part = Part {
    x0: -9.0,
    y0: 26.25,
    x1: 47.5,
    y1: 48.0,
    top: 20.5,
    cx: -2.5,
    cy: 23.5,
    r: 6.5,
    h: 33.5,
};

/// Seed 102, rung 1: the twin of a `y_max` move by −5.75.
const SEED_102: Part = Part {
    x0: -18.0,
    y0: 30.5,
    x1: 46.5,
    y1: 82.75,
    top: 34.0,
    cx: -10.0,
    cy: 88.5,
    r: 15.25,
    h: 58.5,
};

impl Part {
    /// Box, cylinder, fuse, unify: the generator's `construct`.
    fn build(&self, topo: &mut Topology) -> SolidId {
        let block = make_box(topo, self.x1 - self.x0, self.y1 - self.y0, self.top).unwrap();
        transform_solid(topo, block, &Mat4::translation(self.x0, self.y0, 0.0)).unwrap();
        let boss = make_cylinder(topo, self.r, self.h).unwrap();
        transform_solid(topo, boss, &Mat4::translation(self.cx, self.cy, 0.0)).unwrap();
        let fused = fuse_solids(topo, &[block, boss]).unwrap();
        unify_faces_checked(topo, fused).unwrap();
        fused
    }

    fn contains(&self, p: [f64; 3]) -> bool {
        let in_block = p[0] > self.x0
            && p[0] < self.x1
            && p[1] > self.y0
            && p[1] < self.y1
            && p[2] > 0.0
            && p[2] < self.top;
        let in_boss =
            (p[0] - self.cx).hypot(p[1] - self.cy) < self.r && p[2] > 0.0 && p[2] < self.h;
        in_block || in_boss
    }

    /// Distance from `p` to the closed-form boundary, a lower bound good
    /// enough to keep classification probes clear of it.
    fn clearance(&self, p: [f64; 3]) -> f64 {
        let radial = ((p[0] - self.cx).hypot(p[1] - self.cy) - self.r).abs();
        [
            (p[0] - self.x0).abs(),
            (p[0] - self.x1).abs(),
            (p[1] - self.y0).abs(),
            (p[1] - self.y1).abs(),
            p[2].abs(),
            (p[2] - self.top).abs(),
            (p[2] - self.h).abs(),
            radial,
        ]
        .into_iter()
        .fold(f64::INFINITY, f64::min)
    }

    /// Exact volume: block plus boss, less the boss's part inside the
    /// block times the block height. That part is the disc beyond the
    /// block side the axis lies outside (`y ≥ y0` or `y ≤ y1`, at distance
    /// `d` from the axis), clipped to the block's `x` range: with
    /// `t = x − cx` and `s(t) = √(r² − t²)`, its chord length is `s(t) − d`
    /// wherever `|t| < w = √(r² − d²)`, so its area is `F(t₁) − F(t₀)` for
    /// `F(t) = ½ (t s(t) + r² asin(t / r)) − d t`. The block's other side is
    /// beyond the disc in both parts.
    fn volume(&self, side: Side) -> f64 {
        let d = match side {
            Side::YMin => {
                assert!(self.y1 > self.cy + self.r);
                self.y0 - self.cy
            }
            Side::YMax => {
                assert!(self.y0 < self.cy - self.r);
                self.cy - self.y1
            }
        };
        let r = self.r;
        assert!(d > 0.0 && d < r, "boss axis must lie outside the block");
        let w = r.mul_add(r, -d * d).sqrt();
        let t0 = (-w).max(self.x0 - self.cx);
        let t1 = w.min(self.x1 - self.cx);
        assert!(t0 < t1);
        let antiderivative = |t: f64| {
            0.5 * t.mul_add(r.mul_add(r, -t * t).max(0.0).sqrt(), r * r * (t / r).asin()) - d * t
        };
        let overlap = antiderivative(t1) - antiderivative(t0);
        let block = (self.x1 - self.x0) * (self.y1 - self.y0) * self.top;
        let boss = std::f64::consts::PI * r * r * self.h;
        block + boss - overlap * self.top
    }

    fn diagonal(&self) -> f64 {
        let dx = self.x1.max(self.cx + self.r) - self.x0.min(self.cx - self.r);
        let dy = self.y1.max(self.cy + self.r) - self.y0.min(self.cy - self.r);
        dx.hypot(dy).hypot(self.top.max(self.h))
    }
}

/// The block side the boss axis lies beyond.
#[derive(Debug, Clone, Copy)]
enum Side {
    YMin,
    YMax,
}

fn wall(topo: &Topology, solid: SolidId) -> FaceId {
    let walls: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect();
    assert_eq!(walls.len(), 1, "one unified boss wall");
    walls[0]
}

/// The fixture is faithful: the wall is one face whose inner cycles share a
/// vertex with its outer wire.
fn assert_touching_cycles(topo: &Topology, face: FaceId) {
    let data = topo.face(face).unwrap();
    assert!(
        !data.inner_wires().is_empty(),
        "the unified wall keeps inner cycles"
    );
    let walks = remus_topology::touching_cycles::chart_walks(topo, data, true).unwrap();
    assert!(walks.spliced, "an inner cycle touches the outer wire");
    assert!(walks.holes.is_empty(), "every cycle touches the outer walk");
}

/// Signed mesh volume about a point on the body (B56: never the origin).
fn mesh_volume_and_area(mesh: &TriangleMesh) -> (f64, f64) {
    let o = mesh.positions[0];
    let (mut volume, mut area) = (0.0, 0.0);
    for tri in mesh.indices.chunks_exact(3) {
        let a = mesh.positions[tri[0] as usize] - o;
        let b = mesh.positions[tri[1] as usize] - o;
        let c = mesh.positions[tri[2] as usize] - o;
        volume += a.dot(b.cross(c)) / 6.0;
        area += 0.5 * (b - a).cross(c - a).length();
    }
    (volume, area)
}

fn check_mesh(topo: &Topology, solid: SolidId, part: &Part, deflection: f64) {
    let (mesh, offsets) = tessellate_solid_grouped_with_tolerance(
        topo,
        solid,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
    .unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "closed at {deflection}");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "manifold at {deflection}"
    );

    let exact = solid_volume(topo, solid, deflection).unwrap();
    let (mesh_volume, area) = mesh_volume_and_area(&mesh);
    // An inscribed mesh lies within one deflection of the surface, so its
    // volume is within a deflection-thick slab over its area.
    assert!(
        (mesh_volume - exact).abs() <= deflection * area,
        "mesh volume {mesh_volume} vs solid_volume {exact} at {deflection} (slab {})",
        deflection * area
    );

    // Every triangle is wound with its face's outward normal, and the wall
    // carries its share of them.
    let faces = solid_faces(topo, solid).unwrap();
    let wall = wall(topo, solid);
    for (index, &face) in faces.iter().enumerate() {
        let triangles = &mesh.indices[offsets[index] as usize..offsets[index + 1] as usize];
        if face == wall {
            assert!(!triangles.is_empty(), "the boss wall is meshed");
        }
        for tri in triangles.chunks_exact(3) {
            let [a, b, c] = [tri[0], tri[1], tri[2]].map(|i| mesh.positions[i as usize]);
            let normal = (b - a).cross(c - a);
            if normal.length() <= 1e-12 * part.diagonal() * part.diagonal() {
                continue;
            }
            let centroid = Point3::new(
                (a.x() + b.x() + c.x()) / 3.0,
                (a.y() + b.y() + c.y()) / 3.0,
                (a.z() + b.z() + c.z()) / 3.0,
            );
            let outward = effective_face_normal(topo, face, centroid).unwrap();
            assert!(
                normal.dot(outward) > 0.0,
                "triangle of face {face:?} at {centroid:?} wound inward"
            );
        }
    }
}

fn check_part(part: &Part, side: Side) {
    let mut topo = Topology::new();
    let solid = part.build(&mut topo);
    assert_eq!(validate_solid(&topo, solid).unwrap().error_count(), 0);
    let wall = wall(&topo, solid);
    assert_touching_cycles(&topo, wall);

    let exact = part.volume(side);
    let diagonal = part.diagonal();
    let volume = solid_volume(&topo, solid, 1e-4 * diagonal).unwrap();
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "solid_volume {volume} vs closed form {exact}"
    );

    // The generator's deflection, and a coarser one.
    for deflection in [1e-4 * diagonal, 1e-3 * diagonal] {
        check_mesh(&topo, solid, part, deflection);
    }

    // Material: a grid clear of the boundary against the closed form, by
    // the one-shot and the prepared ray classifier.
    let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
    let lo = [
        part.x0.min(part.cx - part.r) - 1.0,
        part.y0.min(part.cy - part.r) - 1.0,
        -1.0,
    ];
    let hi = [
        part.x1.max(part.cx + part.r) + 1.0,
        part.y1.max(part.cy + part.r) + 1.0,
        part.top.max(part.h) + 1.0,
    ];
    let n = 13;
    let mut probes = 0;
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                #[allow(clippy::cast_precision_loss)]
                let p = [
                    lo[0] + (hi[0] - lo[0]) * (f64::from(i) + 0.37) / f64::from(n),
                    lo[1] + (hi[1] - lo[1]) * (f64::from(j) + 0.41) / f64::from(n),
                    lo[2] + (hi[2] - lo[2]) * (f64::from(k) + 0.29) / f64::from(n),
                ];
                if part.clearance(p) < 1e-3 * diagonal {
                    continue;
                }
                probes += 1;
                let expected = if part.contains(p) {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                let point = Point3::new(p[0], p[1], p[2]);
                let options = ClassifyOptions::default();
                assert_eq!(
                    prepared.classify_point(point, &options).unwrap(),
                    expected,
                    "prepared classifier at {p:?}"
                );
                assert_eq!(
                    remus_check::classify::classify_point(&topo, solid, point, &options).unwrap(),
                    expected,
                    "one-shot classifier at {p:?}"
                );
            }
        }
    }
    assert!(probes > 1000, "{probes} probes");

    // Surface: points of the wall all round, below and above the block top,
    // lie on the body by the exact distance query, and on the wall by its
    // trim; points off the wall's lower part (inside the block) do not.
    let distance = PreparedDistanceSolid::prepare(&topo, solid).unwrap();
    let mut scratch = DistanceScratch::new();
    for k in 0..24 {
        let angle = std::f64::consts::TAU * (f64::from(k) + 0.5) / 24.0;
        let (x, y) = (
            part.r.mul_add(angle.cos(), part.cx),
            part.r.mul_add(angle.sin(), part.cy),
        );
        let inside_block = x > part.x0 && x < part.x1 && y > part.y0 && y < part.y1;
        for z in [0.5 * part.top, 0.5 * (part.top + part.h)] {
            let point = Point3::new(x, y, z);
            let on_wall = z > part.top || !inside_block;
            assert_eq!(
                remus_check::classify::surface_point_in_face(&topo, wall, point).unwrap(),
                on_wall,
                "wall trim at {point:?}"
            );
            if on_wall {
                let d = distance.query(point, &mut scratch).unwrap().distance;
                assert!(d <= 1e-9 * diagonal, "wall point {point:?} reads {d} off");
            }
        }
    }
}

#[test]
fn seed_3_boss_wall_meshes_classifies_and_measures() {
    check_part(&SEED_3, Side::YMin);
}

#[test]
fn seed_102_boss_wall_meshes_classifies_and_measures() {
    check_part(&SEED_102, Side::YMax);
}

/// The wall read the same wherever its stored outer wire starts: every
/// rotation of the wire meshes closed, wound outward and within the chord
/// slab (an axial edge closing the walk once tripped the tube-angle check
/// and left the wall unmeshed), and its trim answers do not change.
fn check_outer_rotations(part: &Part) {
    let mut topo = Topology::new();
    let solid = part.build(&mut topo);
    let wall = wall(&topo, solid);
    let data = topo.face(wall).unwrap().clone();
    let edges = topo.wire(data.outer_wire()).unwrap().edges().to_vec();
    assert!(edges.len() > 3, "{} outer edges", edges.len());
    let probes: Vec<Point3> = (0..48)
        .flat_map(|k| {
            let angle = std::f64::consts::TAU * (f64::from(k) + 0.5) / 48.0;
            let (x, y) = (
                part.r.mul_add(angle.cos(), part.cx),
                part.r.mul_add(angle.sin(), part.cy),
            );
            [0.25, 0.5, 0.75, 1.25].map(|f| Point3::new(x, y, f * part.top.min(part.h)))
        })
        .chain((0..24).map(|k| {
            let angle = std::f64::consts::TAU * (f64::from(k) + 0.5) / 24.0;
            Point3::new(
                part.r.mul_add(angle.cos(), part.cx),
                part.r.mul_add(angle.sin(), part.cy),
                0.5 * (part.top + part.h),
            )
        }))
        .collect();
    let answers = |topo: &Topology| -> Vec<bool> {
        probes
            .iter()
            .map(|&p| remus_check::classify::surface_point_in_face(topo, wall, p).unwrap())
            .collect()
    };
    let reference = answers(&topo);
    for start in 0..edges.len() {
        let mut rotated = edges.clone();
        rotated.rotate_left(start);
        let mut copy = topo.clone();
        let outer = copy.add_wire(Wire::new(rotated, true).unwrap());
        copy.set_face_boundary_wires(wall, outer, data.inner_wires().to_vec())
            .unwrap();
        check_mesh(&copy, solid, part, 1e-4 * part.diagonal());
        assert_eq!(
            answers(&copy),
            reference,
            "wall trim, outer wire from edge {start}"
        );
    }
}

#[test]
fn seed_3_boss_wall_reads_alike_from_every_outer_start() {
    check_outer_rotations(&SEED_3);
}

#[test]
fn seed_102_boss_wall_reads_alike_from_every_outer_start() {
    check_outer_rotations(&SEED_102);
}

/// Seed 21's boss-seam fillet: block `[31.5, 73] × [10.5, 42] × [0, 25.5]`
/// (the recipe's `x_min` side moved out by 1.5), boss r10.5 at `(70.75, 42)`,
/// 47 high. Both seams are concave; the fillet adds material and builds.
#[test]
fn seed_21_concave_boss_seams_read_concave_and_fillet() {
    let part = Part {
        x0: 31.5,
        y0: 10.5,
        x1: 73.0,
        y1: 42.0,
        top: 25.5,
        cx: 70.75,
        cy: 42.0,
        r: 10.5,
        h: 47.0,
    };
    let radius = 1.5;
    let mut topo = Topology::new();
    let solid = part.build(&mut topo);
    assert_touching_cycles(&topo, wall(&topo, solid));
    let before = solid_volume(&topo, solid, 1e-4 * part.diagonal()).unwrap();

    // The boss seams: vertical lines on the boss wall, as the generator
    // selects them, that run to the `y_max` and `x_max` sides; the wall's
    // own periodic seam is a vertical line on the wall too, but it bounds
    // only the wall.
    let adjacency = remus_topology::adjacency::AdjacencyIndex::build(&topo, solid).unwrap();
    let seams: Vec<_> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            let radial = |p: Point3| (p.x() - part.cx).hypot(p.y() - part.cy);
            matches!(data.curve(), EdgeCurve::Line)
                && (a.x() - b.x()).abs() < 1e-9
                && (a.y() - b.y()).abs() < 1e-9
                && (a.z() - b.z()).abs() > 1e-9
                && (radial(a) - part.r).abs() < 1e-6
                && (radial(b) - part.r).abs() < 1e-6
        })
        .filter(|&edge| {
            let faces = adjacency.faces_for_edge(edge);
            faces.len() == 2 && faces[0] != faces[1]
        })
        .collect();
    assert_eq!(seams.len(), 2, "two boss seams");
    for &edge in &seams {
        // The blend engine's first probe size for this radius.
        assert_eq!(
            edge_concavity(&topo, solid, edge, 0.25 * radius).unwrap(),
            EdgeConcavity::Concave,
            "seam {edge:?}"
        );
    }

    let filleted = fillet_cascade(&mut topo, solid, &seams, radius)
        .unwrap()
        .solid;
    assert_eq!(validate_solid(&topo, filleted).unwrap().error_count(), 0);
    let diagonal = part.diagonal();
    let (mesh, _) = tessellate_solid_grouped_with_tolerance(
        &topo,
        filleted,
        1e-4 * diagonal,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
    .unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
    let after = solid_volume(&topo, filleted, 1e-4 * diagonal).unwrap();
    // A concave round fills at most a right-angle corner's
    // `(1 − π/4) r²` per unit length (both void angles here are at least
    // a right angle), and adds material.
    let ceiling = (1.0 - std::f64::consts::FRAC_PI_4) * radius * radius * part.top * 2.0;
    assert!(
        after > before && after - before <= ceiling,
        "fillet added {} (ceiling {ceiling})",
        after - before
    );
}
