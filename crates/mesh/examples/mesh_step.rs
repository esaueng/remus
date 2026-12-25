//! Mesh the single solid in each STEP file and print one JSON line per file.
//!
//! ```text
//! mesh_step --size 5 [--dump DIR] part.step ...
//! ```
//!
//! `--dump` also writes the surface mesh as `DIR/<part>-<size>.json`.

use std::process::ExitCode;
use std::time::Instant;

use remus_mesh::{MeshOptions, mesh_surface};
use remus_topology::Topology;
use serde_json::{Value, json};

fn round(x: f64, digits: i32) -> f64 {
    let f = 10.0_f64.powi(digits);
    (x * f).round() / f
}

fn run(path: &str, size: f64, dump: Option<&str>) -> Value {
    let name = path.rsplit('/').next().unwrap_or(path);
    let refuse = |stage: &str, why: String| json!({"name": name, "size": size, "err": format!("{stage}: {why}")});
    let text = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(e) => return refuse("read", e.to_string()),
    };
    let start = Instant::now();
    let mut topo = Topology::new();
    let solids = match remus_io::step::read_step(&text, &mut topo) {
        Ok(solids) => solids,
        Err(e) => return refuse("import", e.to_string()),
    };
    let [solid] = solids[..] else {
        return refuse("import", format!("{} solids, expected one", solids.len()));
    };
    let import_ms = start.elapsed().as_millis() as u64;
    let start = Instant::now();
    let surface = match mesh_surface(&topo, solid, &MeshOptions::new(size)) {
        Ok(surface) => surface,
        Err(e) => return refuse("surface", e.to_string()),
    };
    let surface_ms = start.elapsed().as_millis() as u64;
    let r = &surface.report;
    let mut shapes: Vec<f64> = surface
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| surface.positions[v as usize]);
            remus_mesh::work::shape(a, b, c)
        })
        .collect();
    shapes.sort_by(f64::total_cmp);
    if let Some(dir) = dump {
        let stem = name.strip_suffix(".step").unwrap_or(name);
        let body = json!({
            "name": name,
            "size": size,
            "exactVolume": r.exact_volume,
            "flatVolume": r.flat_volume,
            "shells": r.shells,
            "positions": surface.positions.iter().map(|p| p.0).collect::<Vec<_>>(),
            "triangles": surface.triangles,
            "tags": surface.tags,
        });
        let file = format!("{dir}/{stem}-{size}.json");
        if let Err(e) = std::fs::write(&file, body.to_string()) {
            return refuse("dump", format!("{file}: {e}"));
        }
    }
    json!({
        "name": name,
        "size": size,
        "faces": surface.faces.len(),
        "nodes": surface.positions.len(),
        "triangles": surface.triangles.len(),
        "shapeMin": round(shapes[0], 3),
        "shapeP1": round(shapes[shapes.len() / 100], 3),
        "shapeMedian": round(shapes[shapes.len() / 2], 3),
        "flatVolErr": (r.flat_volume - r.exact_volume) / r.exact_volume,
        "curvedVolErr": (r.curved_volume - r.exact_volume) / r.exact_volume,
        "offSurface": r.off_surface,
        "shells": r.shells,
        "importMs": import_ms,
        "surfaceMs": surface_ms,
    })
}

fn main() -> ExitCode {
    let mut args = std::env::args().skip(1);
    let mut size = None;
    let mut dump = None;
    let mut files = Vec::new();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--size" => size = args.next().and_then(|s| s.parse::<f64>().ok()),
            "--dump" => dump = args.next(),
            _ => files.push(arg),
        }
    }
    let Some(size) = size else {
        #[allow(clippy::print_stderr)]
        {
            eprintln!("usage: mesh_step --size MM [--dump DIR] FILE...");
        }
        return ExitCode::FAILURE;
    };
    for file in &files {
        #[allow(clippy::print_stdout)]
        {
            println!("{}", run(file, size, dump.as_deref()));
        }
    }
    ExitCode::SUCCESS
}
