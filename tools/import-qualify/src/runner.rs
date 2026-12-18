//! Jobs, the bounded worker subprocess per job and the parallel driver.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Mutex;
use std::thread;
use std::time::{Duration, Instant};

use crate::row::{Row, Status, WORKER_STEP};
use crate::{corpus, features};

/// One unit of work: a corpus file or a feature case.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Job {
    /// A STEP file name in the data directory.
    Corpus(String),
    /// A feature-matrix case slug.
    Feature(String),
}

impl Job {
    /// The job's name on the command line: `corpus:<file>` or
    /// `feature:<slug>`.
    #[must_use]
    pub fn name(&self) -> String {
        match self {
            Self::Corpus(file) => format!("corpus:{file}"),
            Self::Feature(slug) => format!("feature:{slug}"),
        }
    }

    /// The job a ledger key belongs to.
    #[must_use]
    pub fn of_key(key: &str) -> Option<Self> {
        let (family, rest) = key.split_once('/')?;
        let (name, _) = rest.split_once('/')?;
        match family {
            "corpus" => Some(Self::Corpus(name.to_owned())),
            "feature" => Some(Self::Feature(name.to_owned())),
            _ => None,
        }
    }

    /// Parse a job name.
    ///
    /// # Errors
    ///
    /// When the name has neither prefix.
    pub fn parse(name: &str) -> Result<Self, String> {
        if let Some(file) = name.strip_prefix("corpus:") {
            Ok(Self::Corpus(file.to_owned()))
        } else if let Some(slug) = name.strip_prefix("feature:") {
            Ok(Self::Feature(slug.to_owned()))
        } else {
            Err(format!(
                "unknown job {name}: expected corpus:<file> or feature:<slug>"
            ))
        }
    }

    /// The key prefix of the job's rows.
    fn prefix(&self) -> String {
        match self {
            Self::Corpus(file) => format!("corpus/{file}"),
            Self::Feature(slug) => format!("feature/{slug}"),
        }
    }

    /// Run the job in this process.
    ///
    /// # Errors
    ///
    /// When a feature slug names no case.
    pub fn run(&self, data: &Path) -> Result<Vec<Row>, String> {
        match self {
            Self::Corpus(file) => Ok(corpus::run_file(&data.join(file))),
            Self::Feature(slug) => {
                let case = features::cases()
                    .into_iter()
                    .find(|c| c.slug == slug)
                    .ok_or_else(|| format!("no feature case {slug}"))?;
                Ok(features::run_case(&case, data))
            }
        }
    }
}

/// Every job: each `*.step` file of `data` in name order, then every case.
///
/// # Errors
///
/// When the data directory cannot be listed.
pub fn all_jobs(data: &Path) -> Result<Vec<Job>, String> {
    let mut files: Vec<String> = std::fs::read_dir(data)
        .map_err(|e| format!("{}: {e}", data.display()))?
        .filter_map(Result::ok)
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .filter(|name| name.to_ascii_lowercase().ends_with(".step"))
        .collect();
    files.sort();
    let mut jobs: Vec<Job> = files.into_iter().map(Job::Corpus).collect();
    jobs.extend(
        features::cases()
            .iter()
            .map(|c| Job::Feature(c.slug.to_owned())),
    );
    Ok(jobs)
}

fn reader<R: Read + Send + 'static>(mut pipe: R) -> thread::JoinHandle<Vec<u8>> {
    thread::spawn(move || {
        let mut bytes = Vec::new();
        let _ = pipe.read_to_end(&mut bytes);
        bytes
    })
}

fn inconclusive(job: &Job, reason: String, started: Instant) -> Vec<Row> {
    vec![
        Row::new(
            format!("{}/{WORKER_STEP}", job.prefix()),
            Status::Inconclusive,
            started.elapsed().as_secs_f64() * 1000.0,
        )
        .reason(Some(reason)),
    ]
}

/// Run one job in a worker subprocess under a wall-clock budget.
///
/// A timeout,
/// a crash or unreadable output is one inconclusive `worker` row; the gate
/// then also reports every baseline key of the job as missing.
#[must_use]
pub fn run_isolated(executable: &Path, data: &Path, job: &Job, timeout: Duration) -> Vec<Row> {
    let started = Instant::now();
    let mut command = Command::new(executable);
    command
        .arg("worker")
        .arg("--job")
        .arg(job.name())
        .arg("--data")
        .arg(data)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = match command.spawn() {
        Ok(child) => child,
        Err(error) => return inconclusive(job, format!("worker_spawn_failed: {error}"), started),
    };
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
            Ok(None) => thread::sleep(Duration::from_millis(10)),
            Err(_) => {
                let _ = child.kill();
                let _ = child.wait();
                break None;
            }
        }
    };
    let stdout = stdout.and_then(|h| h.join().ok()).unwrap_or_default();
    let stderr = stderr.and_then(|h| h.join().ok()).unwrap_or_default();
    let Some(status) = status else {
        return inconclusive(
            job,
            format!("timeout after {} ms", timeout.as_millis()),
            started,
        );
    };
    if !status.success() {
        let tail: String = String::from_utf8_lossy(&stderr)
            .lines()
            .rev()
            .take(3)
            .collect::<Vec<_>>()
            .join(" | ");
        return inconclusive(job, format!("worker_crashed ({status}): {tail}"), started);
    }
    serde_json::from_slice(&stdout).unwrap_or_else(|error| {
        inconclusive(job, format!("unreadable worker output: {error}"), started)
    })
}

/// Run every job on `jobs` threads, each job in its own worker; rows in
/// completion order.
#[must_use]
pub fn run_all(
    executable: &Path,
    data: &Path,
    all: &[Job],
    jobs: usize,
    timeout: Duration,
    progress: &(dyn Fn(&Job, &[Row], Duration) + Sync),
) -> Vec<Row> {
    let queue = Mutex::new(all.iter());
    let rows = Mutex::new(Vec::new());
    thread::scope(|scope| {
        for _ in 0..jobs.max(1) {
            scope.spawn(|| {
                loop {
                    let next = queue.lock().ok().and_then(|mut q| q.next());
                    let Some(job) = next else { break };
                    let started = Instant::now();
                    let out = run_isolated(executable, data, job, timeout);
                    progress(job, &out, started.elapsed());
                    if let Ok(mut rows) = rows.lock() {
                        rows.extend(out);
                    }
                }
            });
        }
    });
    rows.into_inner().unwrap_or_default()
}

/// The data directory argument, or the workspace fixture directory.
#[must_use]
pub fn data_dir(arg: Option<&str>) -> PathBuf {
    arg.map_or_else(features::default_data_dir, PathBuf::from)
}
