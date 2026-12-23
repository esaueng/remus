//! Seeded fillet and chamfer qualification for Remus (phase 1 of the blend
//! capability program, `docs/roadmap/blend-capability-program.md`).
//!
//! The tool generates parts from small recipes (a block with a corner boss,
//! a pipe tee), selects edges by geometry, applies one fillet or chamfer
//! through the routes the WASM `fillet` and `chamfer` bindings use, over a
//! ladder of sizes, and judges the result without a twin: it must be valid
//! and watertight, change the volume with the sign the edges' convexity
//! implies (and by the closed form where one is exact), and leave the part
//! unchanged away from the selected edges. Each case runs in its own bounded
//! subprocess; the ledger groups verdicts by refusal class, and a committed
//! baseline gates the nightly run.

pub mod build;
pub mod ledger;
pub mod oracle;
pub mod probe;
pub mod recipe;
pub mod rng;
pub mod runner;

use std::io::Write;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;

static PHASES: AtomicBool = AtomicBool::new(false);
static STARTED: OnceLock<Instant> = OnceLock::new();

/// Turn on phase reporting (the worker subprocess does).
pub fn report_phases() {
    STARTED.get_or_init(Instant::now);
    PHASES.store(true, Ordering::Relaxed);
}

/// Report the phase a worker is in on stderr, so the parent can say what
/// was running when a case ran out of time. The line ends with the
/// milliseconds since the worker started, after a tab.
pub fn phase(label: &str) {
    if PHASES.load(Ordering::Relaxed) {
        let elapsed = STARTED.get_or_init(Instant::now).elapsed().as_millis();
        let mut stderr = std::io::stderr().lock();
        let _ = writeln!(stderr, "phase: {label}\t{elapsed}");
    }
}
