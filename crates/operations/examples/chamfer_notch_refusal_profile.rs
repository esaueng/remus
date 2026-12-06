//! Time the refused chamfer of a notched block's notch edge.
//!
//! Box 20×10×10, cut by a 10×10×30 box at (15, 5, 0), then either a 4×4×30
//! pocket at (3, 3, 5) cut away or a 4×4×3 lug at (3, 3, 10) fused on. The
//! symmetric chamfer of the line edge at x = 15, z = 10 (y 5..10) is refused;
//! this prints how long each refusal takes, following the WASM kernel's
//! `chamferDetailed` path (planar bevel, then `chamfer_v2`).
//!
//! Run: `cargo run --profile profiling --example chamfer_notch_refusal_profile -p remus-operations`

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::print_stderr
)]

use std::time::Instant;

use remus_math::mat::Mat4;
use remus_operations::blend_ops::{chamfer_v2, planar_chamfer_with_origins};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;

fn placed_box(t: &mut Topology, d: [f64; 3], at: [f64; 3]) -> SolidId {
    let b = make_box(t, d[0], d[1], d[2]).unwrap();
    transform_solid(t, b, &Mat4::translation(at[0], at[1], at[2])).unwrap();
    b
}

fn body(t: &mut Topology, fuse_lug: bool) -> SolidId {
    let a = placed_box(t, [20.0, 10.0, 10.0], [0.0; 3]);
    let notch = placed_box(t, [10.0, 10.0, 30.0], [15.0, 5.0, 0.0]);
    let a = boolean(t, BooleanOp::Cut, a, notch).unwrap();
    if fuse_lug {
        let lug = placed_box(t, [4.0, 4.0, 3.0], [3.0, 3.0, 10.0]);
        boolean(t, BooleanOp::Fuse, a, lug).unwrap()
    } else {
        let pocket = placed_box(t, [4.0, 4.0, 30.0], [3.0, 3.0, 5.0]);
        boolean(t, BooleanOp::Cut, a, pocket).unwrap()
    }
}

fn notch_edge(t: &Topology, s: SolidId) -> EdgeId {
    for e in solid_edges(t, s).unwrap() {
        let edge = t.edge(e).unwrap();
        let p = t.vertex(edge.start()).unwrap().point();
        let q = t.vertex(edge.end()).unwrap().point();
        let on =
            |p: remus_math::vec::Point3| (p.x() - 15.0).abs() < 1e-9 && (p.z() - 10.0).abs() < 1e-9;
        if on(p) && on(q) && ((p.y() - q.y()).abs() - 5.0).abs() < 1e-9 {
            return e;
        }
    }
    panic!("notch edge not found");
}

fn main() {
    let runs: usize = std::env::args()
        .nth(1)
        .and_then(|a| a.parse().ok())
        .unwrap_or(3);
    for fuse_lug in [false, true] {
        for d in [1.0, 0.5, 0.25] {
            for _ in 0..runs {
                let mut t = Topology::new();
                let s = body(&mut t, fuse_lug);
                let e = notch_edge(&t, s);
                let snapshot = t.clone();
                let start = Instant::now();
                let planar = planar_chamfer_with_origins(&mut t, s, &[e], d).map(|_| ());
                let planar_ms = start.elapsed().as_secs_f64() * 1e3;
                t.restore_preserving_handle_slots(&snapshot);
                let v2 = chamfer_v2(&mut t, s, &[e], d, d).map(|_| ());
                let total_ms = start.elapsed().as_secs_f64() * 1e3;
                println!(
                    "{} d={d}: planar {planar_ms:.1} ms ({}), total {total_ms:.1} ms, v2: {}",
                    if fuse_lug { "lug   " } else { "pocket" },
                    if planar.is_ok() { "ok" } else { "refused" },
                    match v2 {
                        Ok(()) => "ok".to_string(),
                        Err(err) => format!("{err}"),
                    }
                );
            }
        }
    }
}
