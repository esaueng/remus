//! Mesh generated shapes, or surface files, and print one line of figures
//! per input.
//!
//! `cargo run --release -p remus-tetra --example measure -- [name ...]`
//! `cargo run --release -p remus-tetra --example measure -- --files DIR`
//!
//! A surface file is `<name>-<target size>.json` with `positions`,
//! `triangles` and `tags`.
#![allow(clippy::print_stdout, clippy::print_stderr, clippy::unwrap_used)]

use std::time::Instant;

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;
use remus_tetra::{TetraOptions, TriangleSurface, tetrahedralize};

#[path = "../tests/support/mod.rs"]
mod support;

/// Read `{"positions": [[x,y,z]..], "triangles": [[a,b,c]..], "tags": [..]}`.
/// A trailing `-<number>` of the file name is the target size.
fn read(path: &std::path::Path) -> (TriangleSurface, Option<f64>) {
    let text = std::fs::read_to_string(path).unwrap();
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    let rows = |key: &str| v[key].as_array().unwrap().clone();
    let s = TriangleSurface {
        positions: rows("positions")
            .iter()
            .map(|p| {
                let c = |k: usize| p[k].as_f64().unwrap();
                Point3::new(c(0), c(1), c(2))
            })
            .collect(),
        triangles: rows("triangles")
            .iter()
            .map(|t| std::array::from_fn(|k| t[k].as_u64().unwrap() as u32))
            .collect(),
        tags: rows("tags")
            .iter()
            .map(|t| t.as_u64().unwrap() as u32)
            .collect(),
    };
    let stem = path.file_stem().unwrap().to_string_lossy().into_owned();
    let size = stem.rsplit('-').next().and_then(|x| x.parse().ok());
    (s, size)
}

fn run(name: &str, s: &TriangleSurface, size: Option<f64>) {
    let options = TetraOptions {
        target_size: size,
        ..TetraOptions::default()
    };
    let start = Instant::now();
    let result = tetrahedralize(s, &options);
    let ms = start.elapsed().as_secs_f64() * 1e3;
    match result {
        Ok(m) => {
            let (r, q) = (&m.report, m.report.quality);
            println!(
                "{name:<34} tri {:>6} tets {:>7} min {:.3} p1 {:.3} med {:.3} | miss e {:>4} f {:>4} pts {:>4} try {} inside {:>6} | {ms:8.1} ms",
                s.triangles.len(),
                m.tets.len(),
                q.min,
                q.first_percentile,
                q.median,
                r.missing_edges,
                r.missing_triangles,
                r.recovery_points,
                r.attempts,
                r.inside_points,
            );
        }
        Err(e) => println!(
            "{name:<34} tri {:>6} REFUSED {e} | {ms:8.1} ms",
            s.triangles.len()
        ),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(String::as_str) == Some("--files") {
        let mut files: Vec<_> = std::fs::read_dir(&args[1])
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|p| p.extension().is_some_and(|x| x == "json"))
            .filter(|p| args.len() < 3 || args[2..].iter().any(|a| p.to_string_lossy().contains(a)))
            .collect();
        files.compact_sort_by(Ord::cmp);
        for f in files {
            let (s, size) = read(&f);
            run(&f.file_stem().unwrap().to_string_lossy(), &s, size);
        }
        return;
    }
    for (name, s, size) in support::shapes() {
        if args.is_empty() || args.iter().any(|a| name.contains(a.as_str())) {
            run(name, &s, Some(size));
        }
    }
}
