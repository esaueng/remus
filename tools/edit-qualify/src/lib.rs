//! Seeded direct-edit qualification for Remus (Phase 1 of the direct-edit
//! capability program, `docs/roadmap/edit-capability-program.md`).
//!
//! The tool generates parts from small recipes, applies one direct edit over
//! a ladder of values, rebuilds the expected part from scratch at the edited
//! parameters (the twin), and compares the two. Each case runs in its own
//! bounded subprocess. Failing cases are shrunk to a minimal recipe and
//! written out as a replayable bundle; the ledger groups verdicts by refusal
//! kind and code, and a committed baseline gates the nightly run.

pub mod build;
pub mod ledger;
pub mod oracle;
pub mod probe;
pub mod recipe;
pub mod rng;
pub mod runner;
pub mod shrink;

use std::io::Write;
use std::sync::atomic::{AtomicBool, Ordering};

static PHASES: AtomicBool = AtomicBool::new(false);

/// Turn on phase reporting (the worker subprocess does).
pub fn report_phases() {
    PHASES.store(true, Ordering::Relaxed);
}

/// Report the phase a worker is in on stderr, so the parent can say what
/// was running when a case ran out of time.
pub fn phase(label: &str) {
    if PHASES.load(Ordering::Relaxed) {
        let mut stderr = std::io::stderr().lock();
        let _ = writeln!(stderr, "phase: {label}");
    }
}
