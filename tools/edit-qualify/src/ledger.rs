//! The ledger (verdict counts by refusal class, edit timing) and the
//! committed baseline that gates it.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::oracle::{CaseRow, Verdict, normalize_reason};

/// Ledger schema tag.
pub const LEDGER_SCHEMA: &str = "remus-edit-qualify-ledger-v1";
/// Baseline schema tag.
pub const BASELINE_SCHEMA: &str = "remus-edit-qualify-baseline-v1";

/// An inclusive-exclusive seed range `start..end`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeedRange {
    /// First seed.
    pub start: u64,
    /// One past the last seed.
    pub end: u64,
}

/// Edit timing summary over cases whose edit under test ran.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Timing {
    /// Cases timed.
    pub count: usize,
    /// Median kernel time of the edit under test, ms.
    pub median_ms: Option<f64>,
    /// 95th percentile, ms.
    pub p95_ms: Option<f64>,
    /// Slowest, ms.
    pub max_ms: Option<f64>,
}

/// One gap class with an example case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ClassEntry {
    /// `verdict|step_op|kind|code|cause`.
    pub class: String,
    /// Cases in the class.
    pub count: usize,
    /// The first case in the class, `seed/case`.
    pub example: String,
}

/// Aggregate results of one run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Ledger {
    /// [`LEDGER_SCHEMA`].
    pub schema: String,
    /// Part family.
    pub family: String,
    /// Seeds run.
    pub seeds: SeedRange,
    /// Ladder rungs per seed.
    pub cases_per_seed: usize,
    /// Rows aggregated.
    pub cases: usize,
    /// Count per verdict.
    pub verdicts: BTreeMap<String, usize>,
    /// Count per edit kind and verdict.
    pub by_edit: BTreeMap<String, BTreeMap<String, usize>>,
    /// Refusal verdicts (gap, mislabelled limit, limit) by class.
    pub classes: BTreeMap<String, usize>,
    /// Gap and mislabelled-limit classes, most frequent first.
    pub top_gap_classes: Vec<ClassEntry>,
    /// Inconclusive cases by reason.
    pub inconclusive_reasons: BTreeMap<String, usize>,
    /// Skipped cases by reason.
    pub skipped_reasons: BTreeMap<String, usize>,
    /// Every wrong case: `seed/case: reason`.
    pub wrong_cases: Vec<String>,
    /// Passing cases whose face census differs from the twin's.
    pub pass_census_differs: usize,
    /// `(gap + mislabelled_limit) / (pass + gap + mislabelled_limit + limit + wrong)`.
    pub gap_rate: Option<f64>,
    /// Edit-under-test timing.
    pub edit_timing: Timing,
    /// Wall time of the run (cases plus shrinking), seconds.
    pub wall_seconds: f64,
}

fn reason_label(reason: Option<&str>) -> String {
    reason.map_or_else(|| "-".to_owned(), normalize_reason)
}

fn percentile(sorted: &[f64], fraction: f64) -> Option<f64> {
    if sorted.is_empty() {
        return None;
    }
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let index = ((sorted.len() - 1) as f64 * fraction).round() as usize;
    sorted.get(index).copied()
}

fn example(row: &CaseRow) -> String {
    match (row.seed, row.case) {
        (Some(seed), Some(case)) => format!("{seed}/{case}"),
        _ => "recipe".to_owned(),
    }
}

/// Aggregate rows.
#[must_use]
pub fn aggregate(
    rows: &[CaseRow],
    family: &str,
    seeds: SeedRange,
    cases_per_seed: usize,
    wall_seconds: f64,
) -> Ledger {
    let mut verdicts: BTreeMap<String, usize> = Verdict::ALL
        .iter()
        .map(|verdict| (verdict.name().to_owned(), 0))
        .collect();
    let mut by_edit: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    let mut classes: BTreeMap<String, usize> = BTreeMap::new();
    let mut examples: BTreeMap<String, String> = BTreeMap::new();
    let mut inconclusive_reasons = BTreeMap::new();
    let mut skipped_reasons = BTreeMap::new();
    let mut wrong_cases = Vec::new();
    let mut pass_census_differs = 0;
    let mut times = Vec::new();
    for row in rows {
        *verdicts.entry(row.verdict.name().to_owned()).or_insert(0) += 1;
        *by_edit
            .entry(row.edit.clone())
            .or_default()
            .entry(row.verdict.name().to_owned())
            .or_insert(0) += 1;
        if let Some(class) = row.class() {
            *classes.entry(class.clone()).or_insert(0) += 1;
            examples.entry(class).or_insert_with(|| example(row));
        }
        match row.verdict {
            Verdict::Inconclusive => {
                *inconclusive_reasons
                    .entry(reason_label(row.reason.as_deref()))
                    .or_insert(0) += 1;
            }
            Verdict::Skipped => {
                *skipped_reasons
                    .entry(reason_label(row.reason.as_deref()))
                    .or_insert(0) += 1;
            }
            Verdict::Wrong => wrong_cases.push(format!(
                "{}: {}",
                example(row),
                row.reason.as_deref().unwrap_or("-")
            )),
            Verdict::Pass => {
                pass_census_differs += usize::from(row.reason.is_some());
            }
            _ => {}
        }
        if let Some(ms) = row.edit_ms {
            times.push(ms);
        }
    }
    times.sort_by(f64::total_cmp);
    let count = |name: &str| verdicts.get(name).copied().unwrap_or(0);
    let gaps = count("gap") + count("mislabelled_limit");
    let decided = gaps + count("pass") + count("limit") + count("wrong");
    #[allow(clippy::cast_precision_loss)]
    let gap_rate = (decided > 0).then(|| gaps as f64 / decided as f64);
    let mut top_gap_classes: Vec<ClassEntry> = classes
        .iter()
        .filter(|(class, _)| class.starts_with("gap|") || class.starts_with("mislabelled_limit|"))
        .map(|(class, &count)| ClassEntry {
            class: class.clone(),
            count,
            example: examples.get(class).cloned().unwrap_or_default(),
        })
        .collect();
    top_gap_classes.sort_by(|a, b| b.count.cmp(&a.count).then_with(|| a.class.cmp(&b.class)));
    Ledger {
        schema: LEDGER_SCHEMA.to_owned(),
        family: family.to_owned(),
        seeds,
        cases_per_seed,
        cases: rows.len(),
        verdicts,
        by_edit,
        classes,
        top_gap_classes,
        inconclusive_reasons,
        skipped_reasons,
        wrong_cases,
        pass_census_differs,
        gap_rate,
        edit_timing: Timing {
            count: times.len(),
            median_ms: percentile(&times, 0.5),
            p95_ms: percentile(&times, 0.95),
            max_ms: times.last().copied(),
        },
        wall_seconds,
    }
}

fn escape(cell: &str) -> String {
    cell.replace('|', "\\|")
}

/// Render the ledger as Markdown.
#[must_use]
pub fn markdown(ledger: &Ledger) -> String {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "# Direct-edit qualification: {}\n\nSeeds {}..{} × {} rungs = {} cases in {:.0} s.\n",
        ledger.family,
        ledger.seeds.start,
        ledger.seeds.end,
        ledger.cases_per_seed,
        ledger.cases,
        ledger.wall_seconds
    );
    let _ = writeln!(out, "| Verdict | Cases |\n| --- | ---: |");
    for verdict in Verdict::ALL {
        let _ = writeln!(
            out,
            "| `{}` | {} |",
            verdict.name(),
            ledger.verdicts.get(verdict.name()).copied().unwrap_or(0)
        );
    }
    if let Some(rate) = ledger.gap_rate {
        let _ = writeln!(
            out,
            "\nGap rate (gap + mislabelled limit over decided cases): {:.1}%.",
            rate * 100.0
        );
    }
    let timing = &ledger.edit_timing;
    if let (Some(median), Some(p95)) = (timing.median_ms, timing.p95_ms) {
        let _ = writeln!(
            out,
            "Edit under test: median {median:.0} ms, p95 {p95:.0} ms over {} cases.",
            timing.count
        );
    }
    let _ = writeln!(
        out,
        "Passing cases with a differing face census: {}.\n",
        ledger.pass_census_differs
    );
    let _ = writeln!(out, "## By edit\n\n| Edit | Verdicts |\n| --- | --- |");
    for (edit, counts) in &ledger.by_edit {
        let cells: Vec<String> = counts
            .iter()
            .map(|(verdict, count)| format!("{verdict} {count}"))
            .collect();
        let _ = writeln!(out, "| `{edit}` | {} |", cells.join(", "));
    }
    let _ = writeln!(
        out,
        "\n## Gap classes\n\n| Cases | Verdict | Step | Kind | Code | Cause | Example |\n| ---: | --- | --- | --- | --- | --- | --- |"
    );
    for entry in &ledger.top_gap_classes {
        let parts: Vec<&str> = entry.class.splitn(5, '|').collect();
        let cell = |i: usize| escape(parts.get(i).copied().unwrap_or("-"));
        let _ = writeln!(
            out,
            "| {} | `{}` | `{}` | `{}` | `{}` | {} | `{}` |",
            entry.count,
            cell(0),
            cell(1),
            cell(2),
            cell(3),
            cell(4),
            entry.example
        );
    }
    let limits: Vec<_> = ledger
        .classes
        .iter()
        .filter(|(class, _)| class.starts_with("limit|"))
        .collect();
    if !limits.is_empty() {
        let _ = writeln!(out, "\n## Limits\n\n| Cases | Class |\n| ---: | --- |");
        for (class, count) in limits {
            let _ = writeln!(out, "| {count} | `{}` |", escape(class));
        }
    }
    for (title, reasons) in [
        ("Inconclusive", &ledger.inconclusive_reasons),
        ("Skipped", &ledger.skipped_reasons),
    ] {
        if reasons.is_empty() {
            continue;
        }
        let _ = writeln!(out, "\n## {title}\n\n| Cases | Reason |\n| ---: | --- |");
        for (reason, count) in reasons {
            let _ = writeln!(out, "| {count} | {} |", escape(reason));
        }
    }
    if !ledger.wrong_cases.is_empty() {
        let _ = writeln!(out, "\n## Wrong (P0)\n");
        for case in &ledger.wrong_cases {
            let _ = writeln!(out, "- {}", escape(case));
        }
    }
    out
}

/// The committed baseline: the most cases each gap class may have.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Baseline {
    /// [`BASELINE_SCHEMA`].
    pub schema: String,
    /// Part family.
    pub family: String,
    /// The seed range the counts were measured over.
    pub seeds: SeedRange,
    /// Ladder rungs per seed.
    pub cases_per_seed: usize,
    /// Gap and mislabelled-limit classes and their allowed counts.
    pub classes: BTreeMap<String, usize>,
}

impl Baseline {
    /// The baseline a ledger would commit: its gap and mislabelled-limit
    /// classes at their current counts.
    #[must_use]
    pub fn from_ledger(ledger: &Ledger) -> Self {
        Self {
            schema: BASELINE_SCHEMA.to_owned(),
            family: ledger.family.clone(),
            seeds: ledger.seeds,
            cases_per_seed: ledger.cases_per_seed,
            classes: ledger
                .classes
                .iter()
                .filter(|(class, _)| gated(class))
                .map(|(class, &count)| (class.clone(), count))
                .collect(),
        }
    }
}

fn gated(class: &str) -> bool {
    class.starts_with("gap|") || class.starts_with("mislabelled_limit|")
}

/// The gate's findings.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct GateReport {
    /// Reasons the gate fails.
    pub failures: Vec<String>,
    /// Classes now below their baseline (the baseline can be lowered).
    pub improvements: Vec<String>,
}

/// Fail on any wrong case, or any gap class above its baseline count.
#[must_use]
pub fn gate(ledger: &Ledger, baseline: &Baseline) -> GateReport {
    let mut report = GateReport::default();
    if ledger.family != baseline.family
        || ledger.seeds != baseline.seeds
        || ledger.cases_per_seed != baseline.cases_per_seed
    {
        report.failures.push(format!(
            "ledger covers {} seeds {}..{} × {}, baseline covers {} seeds {}..{} × {}",
            ledger.family,
            ledger.seeds.start,
            ledger.seeds.end,
            ledger.cases_per_seed,
            baseline.family,
            baseline.seeds.start,
            baseline.seeds.end,
            baseline.cases_per_seed
        ));
    }
    let wrong = ledger.verdicts.get("wrong").copied().unwrap_or(0);
    if wrong > 0 {
        report.failures.push(format!("{wrong} wrong (P0) case(s)"));
        for case in &ledger.wrong_cases {
            report.failures.push(format!("  wrong {case}"));
        }
    }
    for (class, &count) in ledger.classes.iter().filter(|(class, _)| gated(class)) {
        let allowed = baseline.classes.get(class).copied().unwrap_or(0);
        if count > allowed {
            report
                .failures
                .push(format!("{class}: {count} case(s), baseline {allowed}"));
        }
    }
    for (class, &allowed) in &baseline.classes {
        let count = ledger.classes.get(class).copied().unwrap_or(0);
        if count < allowed {
            report
                .improvements
                .push(format!("{class}: {count} case(s), baseline {allowed}"));
        }
    }
    report
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;

    fn ledger(classes: &[(&str, usize)], wrong: usize) -> Ledger {
        let mut ledger = aggregate(&[], "block-boss", SeedRange { start: 0, end: 4 }, 6, 0.0);
        ledger.classes = classes.iter().map(|(c, n)| ((*c).to_owned(), *n)).collect();
        ledger.verdicts.insert("wrong".into(), wrong);
        ledger
    }

    #[test]
    fn the_gate_holds_gap_classes_to_the_baseline() {
        let base = Baseline::from_ledger(&ledger(
            &[
                ("gap|boss_radius|unproven|x|y", 3),
                ("limit|move_face|limit|a|b", 9),
            ],
            0,
        ));
        assert_eq!(base.classes.len(), 1, "limits are not gated");
        assert!(
            gate(&ledger(&[("gap|boss_radius|unproven|x|y", 3)], 0), &base)
                .failures
                .is_empty()
        );
        let fewer = gate(&ledger(&[("gap|boss_radius|unproven|x|y", 1)], 0), &base);
        assert!(fewer.failures.is_empty());
        assert_eq!(fewer.improvements.len(), 1);
        assert_eq!(
            gate(&ledger(&[("gap|boss_radius|unproven|x|y", 4)], 0), &base)
                .failures
                .len(),
            1
        );
        assert_eq!(
            gate(
                &ledger(&[("mislabelled_limit|move_face|limit|c|d", 1)], 0),
                &base
            )
            .failures
            .len(),
            1,
            "a new class fails"
        );
        assert!(
            !gate(&ledger(&[], 1), &base).failures.is_empty(),
            "wrong fails"
        );
        let mut other = ledger(&[], 0);
        other.seeds.end = 5;
        assert!(
            !gate(&other, &base).failures.is_empty(),
            "seed range must match"
        );
    }

    #[test]
    fn percentiles_pick_ranked_values() {
        let values = [1.0, 2.0, 3.0, 4.0, 100.0];
        assert_eq!(percentile(&values, 0.5), Some(3.0));
        assert_eq!(percentile(&values, 0.95), Some(100.0));
        assert_eq!(percentile(&[], 0.5), None);
    }
}
