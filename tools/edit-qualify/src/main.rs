//! Command-line entry point for direct-edit qualification.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, Stdio};
use std::time::{Duration, Instant};

use remus_edit_qualify::ledger::{Baseline, Ledger, SeedRange, aggregate, gate, markdown};
use remus_edit_qualify::oracle::{CaseRow, Verdict, evaluate};
use remus_edit_qualify::recipe::{BLOCK_BOSS, FAMILIES, LADDER_LEN, Recipe, generate_in};
use remus_edit_qualify::runner::{CaseSpec, run_all};
use remus_edit_qualify::shrink::{emit, shrink};

const USAGE: &str = "Usage:
  remus-edit-qualify run --seeds A..B --output DIR [--family block-boss|block-boss-step]
      [--cases N]
      [--timeout-ms N] [--jobs N] [--shrink-per-class N] [--shrink-evaluations N]
      [--shrink-budget-s N] [--baseline FILE]
  remus-edit-qualify case ([--family F] --seed S --case I | --recipe FILE)
  remus-edit-qualify recipe [--family F] --seed S --case I
  remus-edit-qualify gate --ledger FILE --baseline FILE
  remus-edit-qualify baseline --ledger FILE --output FILE

run evaluates every (seed, rung) in its own subprocess under the time budget and
writes cases.jsonl, ledger.json and ledger.md, shrinks failing cases into
repros/, and with --baseline applies the gate (exit 1 on wrong > 0 or a gap
class above its baseline). case evaluates one recipe in-process; recipe prints a
generated recipe. block-boss-step draws the block-boss recipes and writes the
finished part to STEP and reads it back before the edit under test.
";

type Result<T> = std::result::Result<T, String>;

fn main() -> ExitCode {
    match dispatch() {
        Ok(code) => code,
        Err(error) => {
            let _ = writeln!(std::io::stderr(), "remus-edit-qualify: {error}");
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

fn dispatch() -> Result<ExitCode> {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    let Some((command, rest)) = raw.split_first() else {
        return Err(USAGE.to_owned());
    };
    let args = Args::parse(rest)?;
    match command.as_str() {
        "run" => run(&args),
        "worker" => {
            remus_edit_qualify::report_phases();
            worker(&args, false)
        }
        "case" => worker(&args, true),
        "emit" => {
            let row: CaseRow = read_json(Path::new(args.require("row")?))?;
            emit(&row, Path::new(args.require("out")?))?;
            Ok(ExitCode::SUCCESS)
        }
        "recipe" => {
            let recipe = generate_in(
                family(&args)?,
                args.number("seed", 0)?,
                args.number("case", 0)?,
            )?;
            print_json(&recipe, true)?;
            Ok(ExitCode::SUCCESS)
        }
        "gate" => {
            let ledger: Ledger = read_json(Path::new(args.require("ledger")?))?;
            let baseline: Baseline = read_json(Path::new(args.require("baseline")?))?;
            Ok(report_gate(&ledger, &baseline))
        }
        "baseline" => {
            let ledger: Ledger = read_json(Path::new(args.require("ledger")?))?;
            write_json(
                Path::new(args.require("output")?),
                &Baseline::from_ledger(&ledger),
            )?;
            Ok(ExitCode::SUCCESS)
        }
        "--help" | "-h" | "help" => {
            let _ = std::io::stdout().write_all(USAGE.as_bytes());
            Ok(ExitCode::SUCCESS)
        }
        other => Err(format!("unknown command {other}\n\n{USAGE}")),
    }
}

fn read_json<T: serde::de::DeserializeOwned>(path: &Path) -> Result<T> {
    let bytes = std::fs::read(path).map_err(|error| format!("{}: {error}", path.display()))?;
    serde_json::from_slice(&bytes).map_err(|error| format!("{}: {error}", path.display()))
}

fn write_json<T: serde::Serialize>(path: &Path, value: &T) -> Result<()> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    std::fs::write(path, bytes).map_err(|error| format!("{}: {error}", path.display()))
}

fn print_json<T: serde::Serialize>(value: &T, pretty: bool) -> Result<()> {
    let text = if pretty {
        serde_json::to_string_pretty(value)
    } else {
        serde_json::to_string(value)
    }
    .map_err(|error| error.to_string())?;
    let mut stdout = std::io::stdout().lock();
    writeln!(stdout, "{text}").map_err(|error| error.to_string())
}

fn worker(args: &Args, pretty: bool) -> Result<ExitCode> {
    let (recipe, seed, case): (Recipe, _, _) = if let Some(path) = args.get("recipe") {
        (read_json(Path::new(path))?, None, None)
    } else {
        let seed = args.number("seed", 0_u64)?;
        let case = args.number("case", 0_usize)?;
        (
            generate_in(family(args)?, seed, case)?,
            Some(seed),
            Some(case),
        )
    };
    let row = evaluate(&recipe, seed, case);
    print_json(&row, pretty)?;
    Ok(ExitCode::SUCCESS)
}

/// The `--family` argument, `block-boss` by default.
fn family(args: &Args) -> Result<&'static str> {
    let name = args.get("family").unwrap_or(BLOCK_BOSS);
    FAMILIES
        .iter()
        .copied()
        .find(|&known| known == name)
        .ok_or_else(|| format!("unknown family {name}"))
}

fn parse_seeds(text: &str) -> Result<SeedRange> {
    let (start, end) = text
        .split_once("..")
        .ok_or_else(|| format!("--seeds wants A..B, got {text}"))?;
    let start = start.parse().map_err(|_| format!("bad seed {start}"))?;
    let end = end.parse().map_err(|_| format!("bad seed {end}"))?;
    if end <= start {
        return Err(format!("empty seed range {text}"));
    }
    Ok(SeedRange { start, end })
}

fn slug(text: &str) -> String {
    let mut out = String::new();
    for ch in text.chars() {
        if ch.is_ascii_alphanumeric() {
            out.push(ch.to_ascii_lowercase());
        } else if !out.ends_with('-') {
            out.push('-');
        }
        if out.len() >= 60 {
            break;
        }
    }
    out.trim_matches('-').to_owned()
}

/// The shrink group of a failing row: its gap class, or `wrong|step|reason`.
fn shrink_group(row: &CaseRow) -> Option<String> {
    if !row.verdict.shrinks() {
        return None;
    }
    row.class()
}

#[allow(clippy::too_many_lines)]
fn run(args: &Args) -> Result<ExitCode> {
    let started = Instant::now();
    let family = family(args)?;
    let seeds = parse_seeds(args.require("seeds")?)?;
    let cases = args.number("cases", LADDER_LEN)?.clamp(1, LADDER_LEN);
    let output = PathBuf::from(args.require("output")?);
    let timeout = Duration::from_millis(args.number("timeout-ms", 60_000)?);
    let jobs = args.number("jobs", 2_usize)?;
    let shrink_per_class = args.number("shrink-per-class", 1_usize)?;
    let shrink_evaluations = args.number("shrink-evaluations", 24_usize)?;
    let shrink_budget = Duration::from_secs(args.number("shrink-budget-s", 600)?);
    std::fs::create_dir_all(&output).map_err(|error| error.to_string())?;
    let executable = std::env::current_exe().map_err(|error| error.to_string())?;

    let specs: Vec<CaseSpec> = (seeds.start..seeds.end)
        .flat_map(|seed| (0..cases).map(move |case| CaseSpec::Generated { family, seed, case }))
        .collect();
    let total = specs.len();
    let progress = |index: usize, row: &CaseRow| {
        let _ = writeln!(
            std::io::stderr(),
            "[{}/{total}] {}/{} {} {} {:.0} ms",
            index + 1,
            row.seed.unwrap_or(0),
            row.case.unwrap_or(0),
            row.edit,
            row.verdict.name(),
            row.total_ms
        );
    };
    let rows = run_all(&executable, &specs, timeout, jobs, &progress);
    let mut jsonl = String::new();
    for row in &rows {
        jsonl.push_str(&serde_json::to_string(row).map_err(|error| error.to_string())?);
        jsonl.push('\n');
    }
    std::fs::write(output.join("cases.jsonl"), jsonl).map_err(|error| error.to_string())?;

    // Shrink the first cases of each failing group, most frequent first.
    let mut groups: BTreeMap<String, Vec<&CaseRow>> = BTreeMap::new();
    for row in &rows {
        if let Some(group) = shrink_group(row) {
            groups.entry(group).or_default().push(row);
        }
    }
    let mut ordered: Vec<(&String, &Vec<&CaseRow>)> = groups.iter().collect();
    ordered.sort_by(|a, b| {
        let wrong = |key: &str| !key.starts_with("wrong|");
        wrong(a.0)
            .cmp(&wrong(b.0))
            .then(b.1.len().cmp(&a.1.len()))
            .then(a.0.cmp(b.0))
    });
    let deadline = Instant::now() + shrink_budget;
    let repros = output.join("repros");
    let scratch = output.join("scratch");
    std::fs::create_dir_all(&scratch).map_err(|error| error.to_string())?;
    let mut shrunk_index = Vec::new();
    for (number, (group, members)) in ordered.iter().enumerate() {
        for row in members.iter().take(shrink_per_class) {
            if Instant::now() >= deadline {
                break;
            }
            let shrunk = shrink(
                &executable,
                &scratch,
                row,
                timeout,
                shrink_evaluations,
                deadline,
            )
            .map_err(|error| error.to_string())?;
            let dir = repros.join(format!("{number:03}-{}", slug(group)));
            let row_path = scratch.join("row.json");
            write_json(&row_path, &shrunk.row)?;
            let status = Command::new(&executable)
                .arg("emit")
                .arg("--row")
                .arg(&row_path)
                .arg("--out")
                .arg(&dir)
                .stdin(Stdio::null())
                .stdout(Stdio::null())
                .status();
            let emitted = status.is_ok_and(|status| status.success());
            let _ = writeln!(
                std::io::stderr(),
                "shrunk {group}: {} features -> {} in {} evaluations{}",
                row.recipe.features.len(),
                shrunk.row.recipe.features.len(),
                shrunk.evaluations,
                if emitted { "" } else { " (bundle failed)" }
            );
            shrunk_index.push(serde_json::json!({
                "group": group,
                "cases": members.len(),
                "original": format!("{}/{}", row.seed.unwrap_or(0), row.case.unwrap_or(0)),
                "evaluations": shrunk.evaluations,
                "bundle": emitted.then(|| dir.strip_prefix(&output).unwrap_or(&dir).display().to_string()),
                "recipe": shrunk.row.recipe,
            }));
        }
    }
    let _ = std::fs::remove_dir_all(&scratch);
    if !shrunk_index.is_empty() {
        std::fs::create_dir_all(&repros).map_err(|error| error.to_string())?;
        write_json(&repros.join("index.json"), &shrunk_index)?;
    }

    let ledger = aggregate(&rows, family, seeds, cases, started.elapsed().as_secs_f64());
    write_json(&output.join("ledger.json"), &ledger)?;
    let mut md = markdown(&ledger);
    let code = if let Some(path) = args.get("baseline") {
        let baseline: Baseline = read_json(Path::new(path))?;
        let report = gate(&ledger, &baseline);
        md.push_str("\n## Gate\n\n");
        if report.failures.is_empty() {
            md.push_str("Passed: no wrong case and no gap class above its baseline.\n");
        } else {
            for failure in &report.failures {
                let _ = writeln!(md, "- FAIL {failure}");
            }
        }
        for improvement in &report.improvements {
            let _ = writeln!(md, "- below baseline (lower it): {improvement}");
        }
        report_gate(&ledger, &baseline)
    } else {
        ExitCode::SUCCESS
    };
    std::fs::write(output.join("ledger.md"), md).map_err(|error| error.to_string())?;
    let wrong = ledger
        .verdicts
        .get(Verdict::Wrong.name())
        .copied()
        .unwrap_or(0);
    let _ = writeln!(
        std::io::stderr(),
        "{} cases in {:.0} s; wrong {wrong}; ledger in {}",
        ledger.cases,
        ledger.wall_seconds,
        output.display()
    );
    Ok(code)
}

fn report_gate(ledger: &Ledger, baseline: &Baseline) -> ExitCode {
    let report = gate(ledger, baseline);
    let mut stderr = std::io::stderr().lock();
    for improvement in &report.improvements {
        let _ = writeln!(stderr, "below baseline (lower it): {improvement}");
    }
    if report.failures.is_empty() {
        let _ = writeln!(stderr, "gate passed");
        ExitCode::SUCCESS
    } else {
        for failure in &report.failures {
            let _ = writeln!(stderr, "gate FAIL: {failure}");
        }
        ExitCode::FAILURE
    }
}
