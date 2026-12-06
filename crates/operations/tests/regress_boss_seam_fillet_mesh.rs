//! Boss-seam fillets on a boss that stands at a block corner and rises above
//! the block, built the way the direct-edit generator (`tools/edit-qualify`)
//! builds its twins (esaueng/remus#2115).
//!
//! The fillets' contacts on the boss wall climb the wall along a ruling, at
//! one angle. The wall's lower boundary then runs: the arcs at the block top,
//! down one contact, round the foot outside the block, and up the other
//! contact, a full turn with two vertical runs. The structured revolution
//! band took it for a wavy rim (it winds once and never turns back) and
//! ordered its samples by angle, which has no order along a vertical run.
//! The wall came out partly folded and wound inward against the boss top and
//! the fillet bands: an open display mesh on a valid B-rep. Before the fix,
//! 89 of the generator's 95 open-mesh `inconclusive` cases (seeds `0..1000`)
//! were this wall.
//!
//! Cases are generator twins: seed 34 rung 1 (seam fillet), seed 86 rung 1
//! (top-rim round, then seam fillet), seed 720 rung 0 (seam fillet, then a
//! top-rim chamfer) and seed 502 rung 0's step twin (seam fillet).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::{chamfer_v2, fillet_cascade, planar_chamfer_with_origins};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count,
    tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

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

#[derive(Debug, Clone, Copy)]
enum Blend {
    SeamFillet(f64),
    RimFillet(f64),
    RimChamfer(f64),
}

const SEL: f64 = 1e-6;

impl Part {
    fn diagonal(&self) -> f64 {
        let x = (self.x1.max(self.cx + self.r)) - (self.x0.min(self.cx - self.r));
        let y = (self.y1.max(self.cy + self.r)) - (self.y0.min(self.cy - self.r));
        let z = self.top.max(self.h);
        (x * x + y * y + z * z).sqrt()
    }

    fn build(&self, topo: &mut Topology, blends: &[Blend]) -> SolidId {
        let block = make_box(topo, self.x1 - self.x0, self.y1 - self.y0, self.top).unwrap();
        transform_solid(topo, block, &Mat4::translation(self.x0, self.y0, 0.0)).unwrap();
        let boss = make_cylinder(topo, self.r, self.h).unwrap();
        transform_solid(topo, boss, &Mat4::translation(self.cx, self.cy, 0.0)).unwrap();
        let mut solid = fuse_solids(topo, &[block, boss]).unwrap();
        unify_faces_checked(topo, solid).unwrap();
        for &blend in blends {
            solid = self.blend(topo, solid, blend);
        }
        solid
    }

    /// The generator's selectors: the boss seams are the vertical lines on
    /// the boss circle, the top rim the circle of the boss radius at its top.
    fn edges(&self, topo: &Topology, solid: SolidId, seams: bool) -> Vec<EdgeId> {
        let near = |a: f64, b: f64| (a - b).abs() <= SEL;
        let radial = |p: Point3| (p.x() - self.cx).hypot(p.y() - self.cy);
        solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let data = topo.edge(edge).unwrap();
                let a = topo.vertex(data.start()).unwrap().point();
                let b = topo.vertex(data.end()).unwrap().point();
                match data.curve() {
                    EdgeCurve::Line if seams => {
                        near(a.x(), b.x())
                            && near(a.y(), b.y())
                            && !near(a.z(), b.z())
                            && near(radial(a), self.r)
                            && near(radial(b), self.r)
                    }
                    EdgeCurve::Circle(circle) if !seams => {
                        let c = circle.center();
                        near(circle.radius(), self.r)
                            && near(c.x(), self.cx)
                            && near(c.y(), self.cy)
                            && near(c.z(), self.h)
                    }
                    _ => false,
                }
            })
            .collect()
    }

    fn blend(&self, topo: &mut Topology, solid: SolidId, blend: Blend) -> SolidId {
        match blend {
            Blend::SeamFillet(radius) | Blend::RimFillet(radius) => {
                let edges = self.edges(topo, solid, matches!(blend, Blend::SeamFillet(_)));
                assert!(!edges.is_empty(), "{blend:?} selects no edge");
                let edges = filter_filletable_edges(topo, solid, &edges).unwrap();
                fillet_cascade(topo, solid, &edges, radius).unwrap().solid
            }
            Blend::RimChamfer(distance) => {
                let edges = self.edges(topo, solid, false);
                assert!(!edges.is_empty(), "{blend:?} selects no edge");
                let closed = |topo: &Topology, s: SolidId| {
                    topo.solid(s)
                        .and_then(|data| topo.shell(data.outer_shell()))
                        .is_ok_and(|shell| {
                            remus_topology::validation::validate_shell_closed(shell, topo).is_ok()
                        })
                };
                let snapshot = topo.clone();
                if let Ok((result, _)) = planar_chamfer_with_origins(topo, solid, &edges, distance)
                    && closed(topo, result)
                {
                    return result;
                }
                topo.restore_preserving_handle_slots(&snapshot);
                chamfer_v2(topo, solid, &edges, distance, distance)
                    .unwrap()
                    .solid
            }
        }
    }
}

/// Signed mesh volume, summed about a mesh vertex.
fn mesh_volume_and_area(mesh: &TriangleMesh) -> (f64, f64) {
    let o = mesh.positions[0];
    let (mut volume, mut area) = (0.0, 0.0);
    for t in mesh.indices.chunks_exact(3) {
        let a = mesh.positions[t[0] as usize] - o;
        let b = mesh.positions[t[1] as usize] - o;
        let c = mesh.positions[t[2] as usize] - o;
        volume += a.dot(b.cross(c)) / 6.0;
        area += 0.5 * (b - a).cross(c - a).length();
    }
    (volume, area)
}

fn check(name: &str, part: &Part, blends: &[Blend]) {
    let mut topo = Topology::new();
    let solid = part.build(&mut topo, blends);
    let report = validate_solid(&topo, solid).unwrap();
    assert_eq!(report.error_count(), 0, "{name}: B-rep invalid: {report:?}");

    let faces = solid_faces(&topo, solid).unwrap();
    let wall = faces
        .iter()
        .position(|&f| match topo.face(f).unwrap().surface() {
            FaceSurface::Cylinder(c) => (c.radius() - part.r).abs() <= SEL,
            _ => false,
        })
        .expect("boss wall");

    let exact = solid_volume(&topo, solid, part.diagonal() * 1e-5).unwrap();
    for rel in [1e-4, 1e-3] {
        let deflection = part.diagonal() * rel;
        let (mesh, offsets) = tessellate_solid_grouped_with_tolerance(
            &topo,
            solid,
            deflection,
            remus_math::chord::DEFAULT_ANGULAR_TOL,
        )
        .unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "{name}: open display mesh at {deflection}"
        );
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "{name}: non-manifold display mesh at {deflection}"
        );
        // Every wall facet faces away from the boss axis.
        let (lo, hi) = (offsets[wall] as usize, offsets[wall + 1] as usize);
        assert!(hi > lo, "{name}: boss wall has no triangles");
        for t in mesh.indices[lo..hi].chunks_exact(3) {
            let p: Vec<Point3> = t.iter().map(|&i| mesh.positions[i as usize]).collect();
            let n = (p[1] - p[0]).cross(p[2] - p[0]);
            let centroid_x = (p[0].x() + p[1].x() + p[2].x()) / 3.0 - part.cx;
            let centroid_y = (p[0].y() + p[1].y() + p[2].y()) / 3.0 - part.cy;
            assert!(
                n.x() * centroid_x + n.y() * centroid_y > 0.0,
                "{name}: boss wall facet wound inward at {deflection}: {p:?}"
            );
        }
        // An inscribed mesh of the exact body lies within a
        // deflection-thick slab over its area.
        let (volume, area) = mesh_volume_and_area(&mesh);
        assert!(
            (volume - exact).abs() <= deflection * area,
            "{name}: mesh volume {volume} vs solid_volume {exact} at {deflection} (slab {})",
            deflection * area
        );
    }
}

#[test]
fn seed_34_seam_fillet_wall_meshes_closed() {
    let part = Part {
        x0: 2.0,
        y0: 12.5,
        x1: 59.5,
        y1: 59.5,
        top: 30.5,
        cx: 60.5,
        cy: 14.25,
        r: 9.5,
        h: 45.5,
    };
    check("seed 34", &part, &[Blend::SeamFillet(2.0)]);
}

#[test]
fn seed_86_rim_round_then_seam_fillet_wall_meshes_closed() {
    let part = Part {
        x0: 13.5,
        y0: -30.0,
        x1: 62.0,
        y1: 22.5,
        top: 17.5,
        cx: 66.0,
        cy: -34.75,
        r: 6.75,
        h: 23.0,
    };
    check(
        "seed 86",
        &part,
        &[Blend::RimFillet(0.5), Blend::SeamFillet(1.0)],
    );
}

#[test]
fn seed_720_seam_fillet_then_rim_chamfer_wall_meshes_closed() {
    let part = Part {
        x0: -9.0,
        y0: 27.5,
        x1: 20.0,
        y1: 91.0,
        top: 31.5,
        cx: -9.0,
        cy: 27.5,
        r: 10.75,
        h: 58.0,
    };
    check(
        "seed 720",
        &part,
        &[Blend::SeamFillet(1.5), Blend::RimChamfer(0.5)],
    );
}

#[test]
fn seed_502_step_twin_seam_fillet_wall_meshes_closed() {
    let part = Part {
        x0: 4.5,
        y0: -31.5,
        x1: 46.5,
        y1: 28.5,
        top: 33.0,
        cx: 40.0,
        cy: -30.25,
        r: 12.0,
        h: 57.5,
    };
    check("seed 502", &part, &[Blend::SeamFillet(1.0)]);
}
