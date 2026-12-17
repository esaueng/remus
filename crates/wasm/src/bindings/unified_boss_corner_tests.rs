//! WASM contract test for the equal-radius boss corner on a unified boss
//! (#2408), built the way OpenZCAD builds it: batch primitives, the boss
//! turned about its axis, a `fuse`, `unifyFaces`, then one `fillet` of the
//! convex top edge, the concave ruling below its end and every piece of the
//! concave top arc.
//!
//! With the boss's seam at 180° or −135°, unification leaves the boss's
//! side as one face stored as touching cycles, and the corner fell through
//! to the ruled band: degree (2, 1), no record, and more material than at
//! the block's corner. With the seam just outside the seam band's contact
//! (R1 at −4.41173° and −4.41175°, R2 at −8.213215° and −8.21322°) the
//! band left the seam's foot a hair from its own and the build was refused
//! or meshed with a sliver; the seam is now re-cut clear of the band in the
//! result and these build the same corner. The native suite
//! (`crates/operations/tests/regress_issue_2408_unified_boss_corner.rs`)
//! carries the G1, material, direct-edit and validation evidence; this pins
//! the binding's output against the references built the same way with the
//! seam at the block's corner: unified (the whole census), and not unified
//! (every face but the planes, which unification merges, and the volume).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use remus_math::vec::Point3;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;

use crate::kernel::RemusKernel;

const BOSS: f64 = 12.0;
const TOP: f64 = 24.0;

fn run(kernel: &mut RemusKernel, ops: &serde_json::Value) -> Vec<serde_json::Value> {
    serde_json::from_str(&kernel.execute_batch(&ops.to_string())).unwrap()
}

fn ok_handle(out: &serde_json::Value) -> u32 {
    let handle = out["ok"]
        .as_u64()
        .unwrap_or_else(|| panic!("expected an ok handle, got {out}"));
    u32::try_from(handle).unwrap()
}

/// The block fused with the boss turned `seam_deg` about its axis, unified
/// when `unify`, as a batch handle.
fn body(kernel: &mut RemusKernel, seam_deg: f64, unify: bool) -> u32 {
    let (s, c) = seam_deg.to_radians().sin_cos();
    let mut ops = vec![
        serde_json::json!({"op": "makeCylinder", "args": {"radius": BOSS, "height": 40.0}}),
        serde_json::json!({"op": "transform", "args": {"solid": 0, "matrix": [
            c, -s, 0.0, 0.0,
            s, c, 0.0, 0.0,
            0.0, 0.0, 1.0, 0.0,
            0.0, 0.0, 0.0, 1.0
        ]}}),
        serde_json::json!({"op": "makeBox", "args": {"width": 30.0, "height": 18.0, "depth": TOP}}),
        serde_json::json!({"op": "fuse", "args": {"solidA": 1, "solidB": 0}}),
    ];
    if unify {
        ops.push(serde_json::json!({"op": "unifyFaces", "args": {"solid": 2}}));
    }
    let out = run(kernel, &serde_json::Value::Array(ops));
    ok_handle(out.last().unwrap())
}

/// Batch handles of the selection: the convex top edge along y = 0, the
/// concave ruling below its end and every piece of the concave top arc.
fn selection(kernel: &RemusKernel, solid: u32) -> Vec<u32> {
    let topo = kernel.topo();
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-6;
    let on_arc = |q: Point3| {
        (q.z() - TOP).abs() < 1e-6
            && (q.x().hypot(q.y()) - BOSS).abs() < 1e-6
            && q.x() > -1e-6
            && q.y() > -1e-6
    };
    let corner = Point3::new(BOSS, 0.0, TOP);
    let mut picked = Vec::new();
    for handle in kernel.get_solid_edges(solid).unwrap() {
        let edge = topo.edge(kernel.resolve_edge(handle).unwrap()).unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        let joins = |p: Point3, q: Point3| (near(a, p) && near(b, q)) || (near(a, q) && near(b, p));
        let top_edge = joins(corner, Point3::new(30.0, 0.0, TOP));
        let ruling = joins(corner, Point3::new(BOSS, 0.0, 0.0));
        let arc = matches!(edge.curve(), EdgeCurve::Circle(_)) && on_arc(a) && on_arc(b);
        if top_edge || ruling || arc {
            picked.push(handle);
        }
    }
    picked
}

struct Rounded {
    volume: f64,
    census: BTreeMap<String, usize>,
}

fn round(seam_deg: f64, unify: bool, radius: f64) -> Rounded {
    let label = format!(
        "{} seam {seam_deg}°, R{radius}",
        if unify { "unified" } else { "raw" }
    );
    let mut kernel = RemusKernel::new();
    let fused = body(&mut kernel, seam_deg, unify);
    let edges = selection(&kernel, fused);
    assert!(edges.len() >= 3, "{label}: selection {edges:?}");
    let out = run(
        &mut kernel,
        &serde_json::json!([
            {"op": "fillet", "args": {"solid": fused, "radius": radius, "edges": edges}}
        ]),
    );
    let filleted = ok_handle(&out[0]);
    assert_eq!(
        kernel.validate_solid(filleted).unwrap(),
        0,
        "{label}: validation errors"
    );
    let volume = run(
        &mut kernel,
        &serde_json::json!([{"op": "volume", "args": {"solid": filleted, "deflection": 0.01}}]),
    )[0]["ok"]
        .as_f64()
        .unwrap_or_else(|| panic!("{label}: no volume"));

    let solid = kernel.resolve_solid(filleted).unwrap();
    let topo = kernel.topo();
    if unify && (radius - 1.0).abs() < f64::EPSILON {
        // Near the cylinder wall (#2446) a mesh chord can pass inside
        // the query. Robust classification must follow the solid. The
        // winding-only binding must still measure its mesh.
        let wall = (BOSS * BOSS - 0.96_f64.powi(2)).sqrt();
        for (x, expected) in [
            (11.96, "inside"),
            (wall - 5e-5, "inside"),
            (wall, "boundary"),
            (wall + 5e-5, "outside"),
        ] {
            let robust = kernel
                .classify_point_robust(filleted, x, -0.96, 23.68, 1e-6)
                .unwrap();
            assert_eq!(robust, expected, "{label}: robust at {x}");
            let winding = kernel
                .classify_point_winding(filleted, x, -0.96, 23.68, 1e-6)
                .unwrap();
            let point = Point3::new(x, -0.96, 23.68);
            let mesh_side = if expected == "boundary" {
                "boundary"
            } else if remus_operations::classify::winding_number(topo, solid, point, 0.1).unwrap()
                > 0.5
            {
                "inside"
            } else {
                "outside"
            };
            assert_eq!(winding, mesh_side, "{label}: winding at {x}");
        }
    }
    let mut census = BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        let key = match topo.face(face).unwrap().surface() {
            FaceSurface::Nurbs(nurbs) => {
                assert!(
                    nurbs.generator().is_some(),
                    "{label}: corner without its generating record"
                );
                format!("nurbs ({}, {})", nurbs.degree_u(), nurbs.degree_v())
            }
            FaceSurface::Cylinder(c) => format!("cylinder {:.3}", c.radius()),
            FaceSurface::Torus(t) => format!("torus {:.3}", t.minor_radius()),
            other => other.type_tag().to_owned(),
        };
        *census.entry(key).or_insert(0) += 1;
    }
    assert_eq!(
        census.get("nurbs (2, 3)"),
        Some(&1),
        "{label}: one smooth corner carrier in {census:?}"
    );
    Rounded { volume, census }
}

#[test]
fn unified_boss_corner_through_the_batch_matches_the_corner_seam() {
    let curved = |census: &BTreeMap<String, usize>| {
        let mut census = census.clone();
        census.remove("plane");
        census
    };
    for (radius, witnesses) in [
        (1.0, [-4.411_73, -4.411_75]),
        (2.0, [-8.213_215, -8.213_22]),
    ] {
        let raw = round(0.0, false, radius);
        let unified = round(0.0, true, radius);
        assert_eq!(
            curved(&unified.census),
            curved(&raw.census),
            "unified seam 0°, R{radius}: curved faces"
        );
        for seam in [180.0, -135.0, 135.0].into_iter().chain(witnesses) {
            let built = round(seam, true, radius);
            let label = format!("unified seam {seam}°, R{radius}");
            assert_eq!(built.census, unified.census, "{label}: census");
            for reference in [&raw, &unified] {
                assert!(
                    ((built.volume - reference.volume) / reference.volume).abs() < 1e-7,
                    "{label}: volume {} against {}",
                    built.volume,
                    reference.volume
                );
            }
        }
    }
}
