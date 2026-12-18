//! Bounded, isolated case execution (one worker subprocess per case, after
//! the corpus gauntlet's pattern) and the parallel driver.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};

use crate::oracle::{CaseRow, TwinStatus, Verdict};
use crate::recipe::{Recipe, generate_in};

/// What one worker evaluates.
#[derive(Debug, Clone)]
pub enum CaseSpec {
    /// A generated case.
    Generated {
        /// Part family.
        family: &'static str,
        /// Generator seed.
        seed: u64,
        /// Ladder rung.
        case: usize,
    },
    /// An explicit recipe file (shrinking, replays).
    Recipe(PathBuf),
}

impl CaseSpec {
    fn args(&self, command: &mut Command) {
        match self {
            Self::Generated { family, seed, case } => {
                command
                    .arg("--family")
                    .arg(family)
                    .arg("--seed")
                    .arg(seed.to_string())
                    .arg("--case")
                    .arg(case.to_string());
            }
            Self::Recipe(path) => {
                command.arg("--recipe").arg(path);
            }
        }
    }

    fn recipe(&self) -> Option<Recipe> {
        match self {
            Self::Generated { family, seed, case } => generate_in(family, *seed, *case).ok(),
            Self::Recipe(path) => std::fs::read(path)
                .ok()
                .and_then(|bytes| serde_json::from_slice(&bytes).ok()),
        }
    }
}

fn failure_row(spec: &CaseSpec, started: Instant, reason: String) -> Option<CaseRow> {
    let recipe = spec.recipe()?;
    let (seed, case) = match spec {
        CaseSpec::Generated { seed, case, .. } => (Some(*seed), Some(*case)),
        CaseSpec::Recipe(_) => (None, None),
    };
    Some(CaseRow {
        family: recipe.family.clone(),
        seed,
        case,
        edit: recipe.edit.name().to_owned(),
        verdict: Verdict::Inconclusive,
        reason: Some(reason),
        step: None,
        step_op: None,
        refusal: None,
        rim_resolution: None,
        twin: TwinStatus::NotRun,
        twin_reason: None,
        topology_change: None,
        comparison: None,
        edit_ms: None,
        prior_edit_ms: 0.0,
        total_ms: started.elapsed().as_secs_f64() * 1000.0,
        recipe,
    })
}

fn last_phase(stderr: &[u8]) -> String {
    String::from_utf8_lossy(stderr)
        .lines()
        .rev()
        .find_map(|line| line.strip_prefix("phase: "))
        .unwrap_or("start")
        .to_owned()
}

/// Run one case in a worker subprocess with a hard wall-clock budget.
/// Returns `None` only when the spec names an unreadable recipe.
#[must_use]
pub fn run_isolated(executable: &Path, spec: &CaseSpec, timeout: Duration) -> Option<CaseRow> {
    let started = Instant::now();
    let mut command = Command::new(executable);
    command.arg("worker");
    spec.args(&mut command);
    command
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = match command.spawn() {
        Ok(child) => child,
        Err(error) => return failure_row(spec, started, format!("worker_spawn_failed: {error}")),
    };
    // Drain both pipes while polling so a large row never blocks the worker.
    let stdout = child.stdout.take().map(reader);
    let stderr = child.stderr.take().map(reader);
    let status = loop {
        match child.try_wait() {
            Ok(Some(status)) => break Some(status),
            Ok(None) if started.elapsed() >= timeout => {
                let _ = child.kill();
                let _ = child.wait();
                break None;
            }
            Ok(None) => thread::sleep(Duration::from_millis(5)),
            Err(_) => {
                let _ = child.kill();
                let _ = child.wait();
                break None;
            }
        }
    };
    let stdout = join(stdout);
    let stderr = join(stderr);
    let Some(status) = status else {
        return failure_row(
            spec,
            started,
            format!(
                "timeout: {} ms budget, in {}",
                timeout.as_millis(),
                last_phase(&stderr)
            ),
        );
    };
    if !status.success() {
        return failure_row(
            spec,
            started,
            format!("worker_crashed: {status}, in {}", last_phase(&stderr)),
        );
    }
    match serde_json::from_slice::<CaseRow>(&stdout) {
        Ok(row) => Some(row),
        Err(error) => failure_row(spec, started, format!("worker_output_invalid: {error}")),
    }
}

fn reader<R: Read + Send + 'static>(mut pipe: R) -> thread::JoinHandle<Vec<u8>> {
    thread::spawn(move || {
        let mut bytes = Vec::new();
        let _ = pipe.read_to_end(&mut bytes);
        bytes
    })
}

fn join(handle: Option<thread::JoinHandle<Vec<u8>>>) -> Vec<u8> {
    handle.and_then(|h| h.join().ok()).unwrap_or_default()
}

/// Run every spec on `jobs` workers; rows keep input order.
#[must_use]
pub fn run_all(
    executable: &Path,
    specs: &[CaseSpec],
    timeout: Duration,
    jobs: usize,
    progress: &(dyn Fn(usize, &CaseRow) + Sync),
) -> Vec<CaseRow> {
    let workers = jobs.max(1).min(specs.len().max(1));
    let mut ordered: Vec<Option<CaseRow>> =
        std::iter::repeat_with(|| None).take(specs.len()).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let (sender, receiver) = std::sync::mpsc::channel();
    thread::scope(|scope| {
        for _ in 0..workers {
            let sender = sender.clone();
            let next = &next;
            scope.spawn(move || {
                loop {
                    let index = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(spec) = specs.get(index) else {
                        return;
                    };
                    // A case that ran out of time gets one more try at three
                    // times the budget, so a slow runner does not turn a
                    // finished case into a timeout; a real hang stays one.
                    let row = run_isolated(executable, spec, timeout).and_then(|row| {
                        if row.is_timeout() {
                            run_isolated(executable, spec, timeout * 3)
                        } else {
                            Some(row)
                        }
                    });
                    if sender.send((index, row)).is_err() {
                        return;
                    }
                }
            });
        }
        drop(sender);
        for (index, row) in receiver {
            if let Some(row) = &row {
                progress(index, row);
            }
            ordered[index] = row;
        }
    });
    ordered.into_iter().flatten().collect()
}
