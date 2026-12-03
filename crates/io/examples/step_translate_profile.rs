//! STEP translation timing probe: the `importStepWithReport` path natively.
//!
//! Reads a STEP file with production limits, then serializes its solids and
//! sheets to arena documents, timing each phase over `REPS` runs and printing
//! a stable digest of the output bytes so two builds can be compared for
//! byte-identical translation.
//!
//! Run: `cargo run -p remus-io --profile profiling --example step_translate_profile -- <file.step> [reps]`

#![allow(
    clippy::print_stdout,
    clippy::unwrap_used,
    clippy::expect_used,
    missing_docs
)]

use std::hash::{DefaultHasher, Hash, Hasher};
use std::time::Instant;

use remus_io::ImportLimits;
use remus_io::arena_io;
use remus_topology::Topology;

fn main() {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .expect("usage: step_translate_profile <file.step> [reps]");
    let reps: usize = args.next().map_or(1, |r| r.parse().expect("reps"));
    let bytes = std::fs::read(&path).expect("read input");
    let text = std::str::from_utf8(&bytes).expect("utf8");
    let limits = ImportLimits::default();
    for rep in 0..reps {
        let t0 = Instant::now();
        let mut topo = Topology::new();
        let result = match remus_io::step::read_step_with_limits_and_report(text, &mut topo, limits)
        {
            Ok(result) => result,
            Err(error) => {
                let message = error.to_string();
                let mut h = DefaultHasher::new();
                message.hash(&mut h);
                println!(
                    "rep {rep}: refused after {:.3}s digest {:016x}: {message}",
                    t0.elapsed().as_secs_f64(),
                    h.finish()
                );
                continue;
            }
        };
        let t1 = Instant::now();
        let solids = if result.solids().is_empty() {
            Vec::new()
        } else {
            arena_io::serialize_solids_with_limits(&topo, result.solids(), limits).expect("ser")
        };
        let sheets = if result.sheets().is_empty() {
            Vec::new()
        } else {
            arena_io::serialize_sheets_with_limits(&topo, result.sheets(), limits).expect("ser")
        };
        let t2 = Instant::now();
        let mut h = DefaultHasher::new();
        solids.hash(&mut h);
        sheets.hash(&mut h);
        format!("{:?}", result.diagnostics()).hash(&mut h);
        println!(
            "rep {rep}: read {:.3}s serialize {:.3}s total {:.3}s | solids {} sheets {} diags {} | doc {} B digest {:016x}",
            (t1 - t0).as_secs_f64(),
            (t2 - t1).as_secs_f64(),
            (t2 - t0).as_secs_f64(),
            result.solids().len(),
            result.sheets().len(),
            result.diagnostics().len(),
            solids.len() + sheets.len(),
            h.finish()
        );
    }
}
