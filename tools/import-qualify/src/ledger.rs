//! Ledger, Markdown summary, committed baseline and the gate.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::row::{Row, Status, WORKER_STEP};

/// Every row of a run, sorted by key.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Ledger {
    /// The rows.
    pub rows: Vec<Row>,
}

impl Ledger {
    /// A ledger of `rows`, sorted by key.
    #[must_use]
    pub fn new(mut rows: Vec<Row>) -> Self {
        rows.sort_by(|a, b| a.key.cmp(&b.key));
        Self { rows }
    }
}

/// What the gate holds a run to: each key's status in an accepted run.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Baseline {
    /// Status per key.
    pub rows: BTreeMap<String, Status>,
}

impl Baseline {
    /// The baseline a ledger sets.
    #[must_use]
    pub fn from_ledger(ledger: &Ledger) -> Self {
        Self {
            rows: ledger
                .rows
                .iter()
                .map(|row| (row.key.clone(), row.status))
                .collect(),
        }
    }
}

/// What the gate found.
#[derive(Debug, Clone, Default)]
pub struct GateReport {
    /// Failures: each fails the gate.
    pub failures: Vec<String>,
    /// Keys that now succeed where the baseline did not.
    pub improvements: Vec<String>,
}

impl GateReport {
    /// Whether the run passes.
    #[must_use]
    pub fn passed(&self) -> bool {
        self.failures.is_empty()
    }
}

/// Hold `ledger` to `baseline`.
///
/// A run fails when it has no rows,
/// a baseline key is missing, a key that succeeded no longer does (a `pass`
/// that is now only `built` lost its volume check, so it counts), a key is
/// wrong or invalid where the baseline was not (a defect the baseline already
/// holds is tolerated until it is fixed, so the gate can be committed before
/// the fix), or a worker crashed or ran out of time. New keys pass unless
/// they are defects.
#[must_use]
pub fn gate(ledger: &Ledger, baseline: &Baseline) -> GateReport {
    let mut report = GateReport::default();
    if ledger.rows.is_empty() {
        report
            .failures
            .push("empty: the ledger has no rows".to_owned());
    }
    let current: BTreeMap<&str, &Row> = ledger.rows.iter().map(|r| (r.key.as_str(), r)).collect();
    for (key, &was) in &baseline.rows {
        let Some(row) = current.get(key.as_str()) else {
            report
                .failures
                .push(format!("missing: {key} (was {})", was.name()));
            continue;
        };
        let now = row.status;
        if (was.ok() && !now.ok()) || (was == Status::Pass && now != Status::Pass) {
            report.failures.push(format!(
                "regressed: {key}: {} -> {}{}",
                was.name(),
                now.name(),
                row.reason
                    .as_ref()
                    .map_or_else(String::new, |r| format!(" ({r})"))
            ));
        } else if now.defect() && now != was {
            report.failures.push(format!(
                "defect: {key}: {} -> {}{}",
                was.name(),
                now.name(),
                row.reason
                    .as_ref()
                    .or(row.detail.as_ref())
                    .map_or_else(String::new, |r| format!(" ({r})"))
            ));
        } else if !was.ok() && now.ok() {
            report
                .improvements
                .push(format!("{key}: {} -> {}", was.name(), now.name()));
        }
    }
    for row in &ledger.rows {
        if row.step == WORKER_STEP {
            report.failures.push(format!(
                "worker: {} is {}{}",
                row.key,
                row.status.name(),
                row.reason
                    .as_ref()
                    .map_or_else(String::new, |r| format!(" ({r})"))
            ));
        } else if !baseline.rows.contains_key(&row.key) && row.status.defect() {
            report.failures.push(format!(
                "defect: {} is {} (new key)",
                row.key,
                row.status.name()
            ));
        }
    }
    report
}

fn median(values: &mut [f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

/// The corpus file of a key, or `None` for feature-matrix keys.
fn corpus_file(key: &str) -> Option<&str> {
    key.strip_prefix("corpus/")?.split('/').next()
}

/// The Markdown summary.
#[must_use]
pub fn markdown(ledger: &Ledger, gate: Option<&GateReport>) -> String {
    let mut out = String::from("# Imported feature editing ledger\n\n");
    if let Some(report) = gate {
        let _ = writeln!(
            out,
            "Gate: **{}** ({} failures, {} improvements)\n",
            if report.passed() { "pass" } else { "FAIL" },
            report.failures.len(),
            report.improvements.len()
        );
        for failure in &report.failures {
            let _ = writeln!(out, "- {failure}");
        }
        if !report.failures.is_empty() {
            out.push('\n');
        }
    }

    // Steps by status.
    let mut by_step: BTreeMap<(&str, &str), BTreeMap<Status, usize>> = BTreeMap::new();
    for row in &ledger.rows {
        let family = if corpus_file(&row.key).is_some() {
            "corpus"
        } else {
            "feature"
        };
        *by_step
            .entry((family, row.step.as_str()))
            .or_default()
            .entry(row.status)
            .or_default() += 1;
    }
    out.push_str("## Steps\n\n| Family | Step | Pass | Built | Refused | Wrong | Invalid | Inconclusive |\n| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |\n");
    for ((family, step), counts) in &by_step {
        let c = |s: Status| counts.get(&s).copied().unwrap_or(0);
        let _ = writeln!(
            out,
            "| {family} | {step} | {} | {} | {} | {} | {} | {} |",
            c(Status::Pass),
            c(Status::Built),
            c(Status::Refused),
            c(Status::Wrong),
            c(Status::Invalid),
            c(Status::Inconclusive)
        );
    }

    // Corpus per file.
    let mut files: BTreeMap<&str, BTreeMap<&str, (usize, usize)>> = BTreeMap::new();
    for row in &ledger.rows {
        if let Some(file) = corpus_file(&row.key) {
            let entry = files
                .entry(file)
                .or_default()
                .entry(row.step.as_str())
                .or_default();
            entry.1 += 1;
            if row.status.ok() {
                entry.0 += 1;
            }
        }
    }
    out.push_str("\n## Corpus\n\nSucceeded / attempted, per step.\n\n| File | Import | Recognize | Elementary | Remove group | Resize group | Delete feature |\n| --- | --- | --- | --- | --- | --- | --- |\n");
    for (file, steps) in &files {
        let cell = |step: &str| {
            steps
                .get(step)
                .map_or_else(|| "–".to_owned(), |(ok, all)| format!("{ok}/{all}"))
        };
        let _ = writeln!(
            out,
            "| `{file}` | {} | {} | {} | {} | {} | {} |",
            cell("import"),
            cell("recognize"),
            cell("elementary"),
            cell("remove"),
            cell("resize"),
            cell("delete")
        );
    }

    // Feature matrix.
    out.push_str(
        "\n## Feature matrix\n\n| Case | Step | Status | Detail |\n| --- | --- | --- | --- |\n",
    );
    for row in &ledger.rows {
        if let Some(rest) = row.key.strip_prefix("feature/") {
            let (case, step) = rest.split_once('/').unwrap_or((rest, ""));
            let detail = row
                .reason
                .as_ref()
                .or(row.detail.as_ref())
                .map_or("", String::as_str)
                .replace('|', "\\|");
            let _ = writeln!(
                out,
                "| {case} | {step} | {} | {detail} |",
                row.status.name()
            );
        }
    }

    // Refusal classes.
    let mut reasons: BTreeMap<(&str, String), usize> = BTreeMap::new();
    for row in &ledger.rows {
        if row.status == Status::Refused && corpus_file(&row.key).is_some() {
            let reason: String = row
                .reason
                .as_deref()
                .unwrap_or("")
                .chars()
                .take(110)
                .collect();
            *reasons.entry((row.step.as_str(), reason)).or_default() += 1;
        }
    }
    out.push_str("\n## Corpus refusals\n\n| Step | Count | Reason |\n| --- | ---: | --- |\n");
    let mut sorted: Vec<_> = reasons.into_iter().collect();
    sorted.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    for ((step, reason), count) in sorted {
        let _ = writeln!(out, "| {step} | {count} | {} |", reason.replace('|', "\\|"));
    }

    // Latency of edits that built.
    let mut times: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
    for row in &ledger.rows {
        if row.status.ok()
            && matches!(
                row.step.as_str(),
                "remove"
                    | "resize"
                    | "delete"
                    | "edit"
                    | "defeature"
                    | "remove_blends"
                    | "blend_cluster"
            )
        {
            times.entry(row.step.as_str()).or_default().push(row.ms);
        }
    }
    out.push_str("\n## Latency of edits that built (native, ms)\n\n| Step | Count | Median | Max |\n| --- | ---: | ---: | ---: |\n");
    for (step, values) in &mut times {
        let max = values.iter().copied().fold(0.0, f64::max);
        let count = values.len();
        let _ = writeln!(
            out,
            "| {step} | {count} | {:.1} | {max:.1} |",
            median(values)
        );
    }
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;

    fn row(key: &str, status: Status) -> Row {
        Row::new(key.to_owned(), status, 1.0)
    }

    #[test]
    fn gate_holds_successes_and_defects() {
        let base = Ledger::new(vec![
            row("corpus/a.step/import", Status::Built),
            row("corpus/a.step/s0/f1/recognize", Status::Refused),
            row("feature/hole/edit", Status::Pass),
            row("feature/slot/edit", Status::Wrong),
        ]);
        let baseline = Baseline::from_ledger(&base);
        assert!(gate(&base, &baseline).passed());

        // A success turning into a refusal fails; a refusal turning into a
        // success is an improvement.
        let run = Ledger::new(vec![
            row("corpus/a.step/import", Status::Built),
            row("corpus/a.step/s0/f1/recognize", Status::Built),
            row("feature/hole/edit", Status::Refused),
            row("feature/slot/edit", Status::Wrong),
        ]);
        let report = gate(&run, &baseline);
        assert_eq!(report.failures.len(), 1, "{:?}", report.failures);
        assert!(report.failures[0].starts_with("regressed: feature/hole/edit"));
        assert_eq!(report.improvements.len(), 1);

        // A missing key, a new defect and a defect on a new key all fail.
        let run = Ledger::new(vec![
            row("corpus/a.step/import", Status::Built),
            row("corpus/a.step/s0/f1/recognize", Status::Invalid),
            row("feature/hole/edit", Status::Pass),
            row("feature/pad/edit", Status::Wrong),
        ]);
        let report = gate(&run, &baseline);
        assert_eq!(report.failures.len(), 3, "{:?}", report.failures);
    }

    #[test]
    fn gate_fails_a_crashed_worker_on_a_new_job() {
        let baseline = Baseline::from_ledger(&Ledger::new(vec![row(
            "corpus/a.step/import",
            Status::Built,
        )]));
        let run = Ledger::new(vec![
            row("corpus/a.step/import", Status::Built),
            row("corpus/new.step/worker", Status::Inconclusive),
        ]);
        let report = gate(&run, &baseline);
        assert_eq!(report.failures.len(), 1, "{:?}", report.failures);
        assert!(report.failures[0].starts_with("worker: corpus/new.step/worker"));
    }

    #[test]
    fn gate_fails_an_empty_ledger() {
        let empty = Ledger::new(Vec::new());
        let report = gate(&empty, &Baseline::from_ledger(&empty));
        assert!(!report.passed());
        assert!(report.failures[0].starts_with("empty"));
    }

    #[test]
    fn gate_fails_a_pass_that_lost_its_volume_check() {
        let baseline =
            Baseline::from_ledger(&Ledger::new(vec![row("feature/hole/edit", Status::Pass)]));
        for now in [Status::Built, Status::Inconclusive] {
            let run = Ledger::new(vec![row("feature/hole/edit", now)]);
            let report = gate(&run, &baseline);
            assert_eq!(report.failures.len(), 1, "{now:?}: {:?}", report.failures);
            assert!(report.failures[0].starts_with("regressed: feature/hole/edit"));
        }
    }

    #[test]
    fn markdown_lists_every_family() {
        let ledger = Ledger::new(vec![
            row("corpus/a.step/import", Status::Built),
            row("feature/hole/delete/defeature", Status::Pass),
        ]);
        let text = markdown(&ledger, None);
        assert!(text.contains("| `a.step` | 1/1 |"));
        assert!(text.contains("| hole | delete/defeature | pass |"));
    }
}
