//! Command-line entry point for the imported feature editing ledger.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Duration;

use remus_import_qualify::ledger::{Baseline, GateReport, Ledger, gate, markdown};
use remus_import_qualify::row::Row;
use remus_import_qualify::runner::{Job, all_jobs, data_dir, run_all};

const USAGE: &str = "Usage:
  remus-import-qualify run --output DIR [--data DIR] [--only SUBSTRING]
      [--jobs N] [--timeout-ms N] [--baseline FILE]
  remus-import-qualify job --job corpus:<file>|feature:<slug> [--data DIR]
  remus-import-qualify list [--data DIR]
  remus-import-qualify gate --ledger FILE --baseline FILE
  remus-import-qualify baseline --ledger FILE --output FILE

run evaluates every corpus file (each *.step of --data, by default
crates/io/tests/data) and every feature-matrix case in its own worker
subprocess under the time budget (default 600 s), writes ledger.json and
ledger.md to --output, and with --baseline applies the gate: exit 1 on a
missing baseline key, a key that succeeded and no longer does, or a new
wrong or invalid result. job runs one job in-process and prints its rows.
";

type Result<T> = std::result::Result<T, String>;

fn main() -> ExitCode {
    match dispatch() {
        Ok(code) => code,
        Err(error) => {
            let _ = writeln!(std::io::stderr(), "remus-import-qualify: {error}");
            ExitCode::FAILURE
        }
    }
}

struct Args {
    values: BTreeMap<String, String>,
}

impl Args {
    fn parse(raw: &[String]) -> Result<Self> {
        let mut values = BTreeMap::new();
        let mut iter = raw.iter();
        while let Some(flag) = iter.next() {
            let Some(name) = flag.strip_prefix("--") else {
                return Err(format!("unexpected argument {flag}\n\n{USAGE}"));
            };
            let value = iter
                .next()
                .ok_or_else(|| format!("--{name} needs a value"))?;
            if values.insert(name.to_owned(), value.clone()).is_some() {
                return Err(format!("--{name} given twice"));
            }
        }
        Ok(Self { values })
    }

    fn get(&self, name: &str) -> Option<&str> {
        self.values.get(name).map(String::as_str)
    }

    fn require(&self, name: &str) -> Result<&str> {
        self.get(name)
            .ok_or_else(|| format!("--{name} is required\n\n{USAGE}"))
    }

    fn number<T: std::str::FromStr>(&self, name: &str, default: T) -> Result<T> {
        self.get(name).map_or(Ok(default), |value| {
            value
                .parse()
                .map_err(|_| format!("--{name}: not a number: {value}"))
        })
    }
}

fn read_json<T: serde::de::DeserializeOwned>(path: &str) -> Result<T> {
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    serde_json::from_slice(&bytes).map_err(|e| format!("{path}: {e}"))
}

fn write_text(path: &Path, text: &str) -> Result<()> {
    std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
}

fn pretty<T: serde::Serialize>(value: &T) -> Result<String> {
    serde_json::to_string_pretty(value)
        .map(|mut s| {
            s.push('\n');
            s
        })
        .map_err(|e| e.to_string())
}

fn report_gate(report: &GateReport) -> ExitCode {
    let mut err = std::io::stderr();
    for line in &report.improvements {
        let _ = writeln!(err, "improved: {line}");
    }
    for line in &report.failures {
        let _ = writeln!(err, "FAIL {line}");
    }
    if report.passed() {
        let _ = writeln!(
            err,
            "gate: pass ({} improvements)",
            report.improvements.len()
        );
        ExitCode::SUCCESS
    } else {
        let _ = writeln!(err, "gate: FAIL ({} failures)", report.failures.len());
        ExitCode::FAILURE
    }
}

fn dispatch() -> Result<ExitCode> {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    let Some((command, rest)) = raw.split_first() else {
        return Err(USAGE.to_owned());
    };
    let args = Args::parse(rest)?;
    let data = data_dir(args.get("data"));
    match command.as_str() {
        "run" => run(&args, &data),
        "job" | "worker" => {
            let job = Job::parse(args.require("job")?)?;
            let rows = job.run(&data)?;
            let text = if command == "worker" {
                serde_json::to_string(&rows).map_err(|e| e.to_string())?
            } else {
                pretty(&rows)?
            };
            let mut out = std::io::stdout();
            out.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
            Ok(ExitCode::SUCCESS)
        }
        "list" => {
            let mut out = std::io::stdout();
            for job in all_jobs(&data)? {
                writeln!(out, "{}", job.name()).map_err(|e| e.to_string())?;
            }
            Ok(ExitCode::SUCCESS)
        }
        "gate" => {
            let ledger: Ledger = read_json(args.require("ledger")?)?;
            let baseline: Baseline = read_json(args.require("baseline")?)?;
            Ok(report_gate(&gate(&ledger, &baseline)))
        }
        "baseline" => {
            let ledger: Ledger = read_json(args.require("ledger")?)?;
            let path = PathBuf::from(args.require("output")?);
            write_text(&path, &pretty(&Baseline::from_ledger(&ledger))?)?;
            Ok(ExitCode::SUCCESS)
        }
        _ => Err(format!("unknown command {command}\n\n{USAGE}")),
    }
}

fn run(args: &Args, data: &Path) -> Result<ExitCode> {
    let output = PathBuf::from(args.require("output")?);
    std::fs::create_dir_all(&output).map_err(|e| format!("{}: {e}", output.display()))?;
    let jobs: usize = args.number("jobs", 2)?;
    let timeout = Duration::from_millis(args.number("timeout-ms", 600_000)?);
    let mut selected = all_jobs(data)?;
    if let Some(only) = args.get("only") {
        selected.retain(|job| job.name().contains(only));
        if selected.is_empty() {
            return Err(format!("--only {only} selects no job"));
        }
    }
    let executable = std::env::current_exe().map_err(|e| e.to_string())?;
    let progress = |job: &Job, rows: &[Row], took: Duration| {
        let ok = rows.iter().filter(|r| r.status.ok()).count();
        let _ = writeln!(
            std::io::stderr(),
            "{:>8.1}s  {}  {ok}/{} ok",
            took.as_secs_f64(),
            job.name(),
            rows.len()
        );
    };
    let rows = run_all(&executable, data, &selected, jobs, timeout, &progress);
    let ledger = Ledger::new(rows);
    write_text(&output.join("ledger.json"), &pretty(&ledger)?)?;
    let report = match args.get("baseline") {
        Some(path) => {
            let mut baseline: Baseline = read_json(path)?;
            if let Some(only) = args.get("only") {
                baseline
                    .rows
                    .retain(|key, _| Job::of_key(key).is_some_and(|job| job.name().contains(only)));
            }
            Some(gate(&ledger, &baseline))
        }
        None => None,
    };
    write_text(
        &output.join("ledger.md"),
        &markdown(&ledger, report.as_ref()),
    )?;
    Ok(report.as_ref().map_or(ExitCode::SUCCESS, report_gate))
}
