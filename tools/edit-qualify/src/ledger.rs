//! The ledger (verdict counts by refusal class, edit timing) and the
//! committed baseline that gates it.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::oracle::{CaseRow, Verdict, normalize_reason};

/// Ledger schema tag.
pub const LEDGER_SCHEMA: &str = "remus-edit-qualify-ledger-v1";
/// Baseline schema tag.
pub const BASELINE_SCHEMA: &str = "remus-edit-qualify-baseline-v3";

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
    /// Every verdict but `pass`, by class (see [`CaseRow::class`]).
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
    /// Counts by supplied rim resolution and final verdict.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rim_resolutions: BTreeMap<String, BTreeMap<String, usize>>,
    /// Cases that ran out of time, even on their retry at three times the
    /// budget.
    pub timeouts: usize,
    /// Cases whose worker crashed, could not start or wrote no valid row.
    pub crashes: usize,
    /// `(gap + mislabelled_limit) / (pass + gap + mislabelled_limit + limit + wrong)`.
    pub gap_rate: Option<f64>,
    /// Edit-under-test timing.
    pub edit_timing: Timing,
    /// Wall time of the run (cases plus shrinking), seconds.
    pub wall_seconds: f64,
    /// The passing cases, as ranges of case indices
    /// `(seed − start) × cases_per_seed + rung` (see [`encode_cases`]).
    pub passing: String,
    /// Passing cases that needed a rim resolution, by resolution code.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rim_resolved_passing: BTreeMap<String, String>,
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
    let mut rim_resolutions: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    let mut timeouts = 0;
    let mut crashes = 0;
    let mut times = Vec::new();
    let mut passing = Vec::new();
    let mut rim_resolved_passing: BTreeMap<String, Vec<u64>> = BTreeMap::new();
    for row in rows {
        if row.verdict == Verdict::Pass
            && let (Some(seed), Some(case)) = (row.seed, row.case)
        {
            let index = case_index(seeds, cases_per_seed, seed, case);
            passing.push(index);
            if let Some(resolution) = &row.rim_resolution {
                rim_resolved_passing
                    .entry(resolution.clone())
                    .or_default()
                    .push(index);
            }
        }
        *verdicts.entry(row.verdict.name().to_owned()).or_insert(0) += 1;
        if let Some(resolution) = &row.rim_resolution {
            *rim_resolutions
                .entry(resolution.clone())
                .or_default()
                .entry(row.verdict.name().to_owned())
                .or_insert(0) += 1;
        }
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
        timeouts += usize::from(row.is_timeout());
        crashes += usize::from(row.is_crash());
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
        rim_resolutions,
        timeouts,
        crashes,
        gap_rate,
        edit_timing: Timing {
            count: times.len(),
            median_ms: percentile(&times, 0.5),
            p95_ms: percentile(&times, 0.95),
            max_ms: times.last().copied(),
        },
        wall_seconds,
        passing: encode_cases(&passing),
        rim_resolved_passing: rim_resolved_passing
            .into_iter()
            .map(|(resolution, indices)| (resolution, encode_cases(&indices)))
            .collect(),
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
        "Passing cases with a differing face census: {}. Timeouts: {}. Crashes: {}.\n",
        ledger.pass_census_differs, ledger.timeouts, ledger.crashes
    );
    if !ledger.rim_resolutions.is_empty() {
        let _ = writeln!(
            out,
            "## Ambiguous rim retries\n\n| Resolution | Verdict | Cases |\n| --- | --- | ---: |"
        );
        for (resolution, counts) in &ledger.rim_resolutions {
            for (verdict, count) in counts {
                let _ = writeln!(out, "| `{resolution}` | `{verdict}` | {count} |");
            }
        }
        out.push('\n');
    }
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

/// The committed baseline: the most cases each non-passing class may have.
///
/// A pass must still pass. A pass that uses a rim resolution must also
/// appear under that resolution in the baseline.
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
    /// Non-passing classes (all verdicts but `pass` and `wrong`) and their
    /// allowed counts.
    pub classes: BTreeMap<String, usize>,
    /// Every case that passes, as index ranges ([`encode_cases`]): each must
    /// still pass. Class counts alone cannot see one case leaving `pass`
    /// while another enters it from the same class.
    pub passing: String,
    /// Allowed passing cases by rim resolution, using [`encode_cases`].
    /// Baselines without this field allow no resolved passes.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rim_resolved_passing: BTreeMap<String, String>,
}

impl Baseline {
    /// The baseline a ledger would commit: its non-passing classes at their
    /// current counts (`wrong` is never allowed).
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
            passing: ledger.passing.clone(),
            rim_resolved_passing: ledger.rim_resolved_passing.clone(),
        }
    }
}

/// The index of a case in a run: `(seed − start) × cases_per_seed + rung`.
#[must_use]
pub fn case_index(seeds: SeedRange, cases_per_seed: usize, seed: u64, case: usize) -> u64 {
    seed.saturating_sub(seeds.start)
        .saturating_mul(cases_per_seed as u64)
        .saturating_add(case as u64)
}

/// Encode case indices as sorted, merged ranges: `0-5,7,9-12`.
#[must_use]
pub fn encode_cases(indices: &[u64]) -> String {
    let mut sorted = indices.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    let mut out = String::new();
    let mut iter = sorted.into_iter().peekable();
    while let Some(start) = iter.next() {
        let mut end = start;
        while iter.peek() == Some(&(end + 1)) {
            end += 1;
            iter.next();
        }
        if !out.is_empty() {
            out.push(',');
        }
        if end == start {
            let _ = write!(out, "{start}");
        } else {
            let _ = write!(out, "{start}-{end}");
        }
    }
    out
}

/// Decode [`encode_cases`] ranges; `None` on malformed text.
#[must_use]
pub fn decode_cases(text: &str) -> Option<Vec<u64>> {
    let mut out = Vec::new();
    for part in text.split(',').filter(|part| !part.is_empty()) {
        let (start, end): (u64, u64) = if let Some((a, b)) = part.split_once('-') {
            (a.parse().ok()?, b.parse().ok()?)
        } else {
            let n: u64 = part.parse().ok()?;
            (n, n)
        };
        if end < start || end - start > 1 << 24 {
            return None;
        }
        out.extend(start..=end);
    }
    Some(out)
}

/// `seed/rung` of a case index.
fn case_label(index: u64, seeds: SeedRange, cases_per_seed: usize) -> String {
    let per = (cases_per_seed as u64).max(1);
    format!("{}/{}", seeds.start + index / per, index % per)
}

fn gated(class: &str) -> bool {
    !class.starts_with("wrong|")
}

/// The gate's findings.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct GateReport {
    /// Reasons the gate fails.
    pub failures: Vec<String>,
    /// Classes now below their baseline (the baseline can be lowered).
    pub improvements: Vec<String>,
}

/// Fail on any wrong case, any crash, a missing row, or any non-passing
/// class (timeouts included) above its baseline count.
///
/// Existing passes must still pass. A passing case may only use a rim
/// resolution recorded for that case in the baseline.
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
    let expected = usize::try_from(ledger.seeds.end.saturating_sub(ledger.seeds.start))
        .unwrap_or(usize::MAX)
        .saturating_mul(ledger.cases_per_seed);
    if ledger.cases != expected {
        report.failures.push(format!(
            "ledger has {} rows, the seed range has {expected} cases",
            ledger.cases
        ));
    }
    if ledger.crashes > 0 {
        report
            .failures
            .push(format!("{} worker crash(es)", ledger.crashes));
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
    // Per case: everything that passed in the baseline must still pass.
    match (
        decode_cases(&baseline.passing),
        decode_cases(&ledger.passing),
    ) {
        (Some(expected), Some(now)) => {
            let now: BTreeSet<u64> = now.into_iter().collect();
            let lost: Vec<u64> = expected
                .iter()
                .copied()
                .filter(|index| !now.contains(index))
                .collect();
            if !lost.is_empty() {
                let shown: Vec<String> = lost
                    .iter()
                    .take(20)
                    .map(|&index| case_label(index, ledger.seeds, ledger.cases_per_seed))
                    .collect();
                report.failures.push(format!(
                    "{} case(s) passed in the baseline and no longer pass: {}{}",
                    lost.len(),
                    shown.join(", "),
                    if lost.len() > shown.len() {
                        ", …"
                    } else {
                        ""
                    }
                ));
            }
            let expected: BTreeSet<u64> = expected.into_iter().collect();
            let gained = now.iter().filter(|index| !expected.contains(index)).count();
            if gained > 0 {
                report.improvements.push(format!(
                    "{gained} case(s) pass that did not in the baseline"
                ));
            }
        }
        _ => report
            .failures
            .push("passing-case ranges in the ledger or baseline are malformed".to_owned()),
    }
    gate_rim_resolved_passes(ledger, baseline, &mut report);
    report
}

fn gate_rim_resolved_passes(ledger: &Ledger, baseline: &Baseline, report: &mut GateReport) {
    let baseline_only = baseline
        .rim_resolved_passing
        .keys()
        .filter(|resolution| !ledger.rim_resolved_passing.contains_key(*resolution));
    for resolution in ledger.rim_resolved_passing.keys().chain(baseline_only) {
        let decode = |ranges: &BTreeMap<String, String>| {
            decode_cases(ranges.get(resolution).map_or("", String::as_str))
                .map(|indices| indices.into_iter().collect::<BTreeSet<_>>())
        };
        let (Some(now), Some(expected)) = (
            decode(&ledger.rim_resolved_passing),
            decode(&baseline.rim_resolved_passing),
        ) else {
            report.failures.push(format!(
                "resolved passing-case ranges for {resolution} in the ledger or baseline are malformed"
            ));
            continue;
        };
        let mut added = now.difference(&expected);
        let shown: Vec<_> = added
            .by_ref()
            .take(20)
            .map(|&index| case_label(index, ledger.seeds, ledger.cases_per_seed))
            .collect();
        if !shown.is_empty() {
            let count = shown.len() + added.count();
            let remaining = if count > shown.len() { ", …" } else { "" };
            report.failures.push(format!(
                "{count} passing case(s) newly require rim resolution {resolution}: {}{remaining}",
                shown.join(", ")
            ));
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;
    use crate::oracle::TwinStatus;
    use crate::recipe::generate;

    fn ledger(classes: &[(&str, usize)], wrong: usize) -> Ledger {
        let mut ledger = aggregate(&[], "block-boss", SeedRange { start: 0, end: 4 }, 6, 0.0);
        ledger.cases = 24;
        ledger.classes = classes.iter().map(|(c, n)| ((*c).to_owned(), *n)).collect();
        ledger.verdicts.insert("wrong".into(), wrong);
        ledger
    }

    fn row(seed: u64, verdict: Verdict, reason: Option<&str>) -> CaseRow {
        let recipe = generate(seed, 0);
        CaseRow {
            family: recipe.family.clone(),
            seed: Some(seed),
            case: Some(0),
            edit: recipe.edit.name().to_owned(),
            verdict,
            reason: reason.map(str::to_owned),
            step: Some(0),
            step_op: Some(recipe.edit.name().to_owned()),
            refusal: None,
            rim_resolution: None,
            twin: TwinStatus::Built,
            twin_reason: None,
            topology_change: None,
            comparison: None,
            edit_ms: Some(1.0),
            prior_edit_ms: 0.0,
            total_ms: 1.0,
            recipe,
        }
    }

    #[test]
    fn the_gate_holds_every_non_passing_class_to_the_baseline() {
        let base = Baseline::from_ledger(&ledger(
            &[
                ("gap|boss_radius|unproven|x|y", 3),
                ("limit|move_face|limit|a|b", 9),
                ("wrong|move_face|differs: volume", 2),
            ],
            2,
        ));
        assert_eq!(base.classes.len(), 2, "wrong is never baselined");
        assert!(
            gate(&ledger(&[("gap|boss_radius|unproven|x|y", 3)], 0), &base)
                .failures
                .is_empty()
        );
        let fewer = gate(&ledger(&[("gap|boss_radius|unproven|x|y", 1)], 0), &base);
        assert!(fewer.failures.is_empty());
        assert_eq!(fewer.improvements.len(), 2);
        assert_eq!(
            gate(&ledger(&[("gap|boss_radius|unproven|x|y", 4)], 0), &base)
                .failures
                .len(),
            1
        );
        assert_eq!(
            gate(&ledger(&[("limit|move_face|limit|a|b", 10)], 0), &base)
                .failures
                .len(),
            1,
            "limits are held too"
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
        let mut short = ledger(&[], 0);
        short.cases = 23;
        assert!(
            !gate(&short, &base).failures.is_empty(),
            "a missing row fails"
        );
    }

    /// Review finding: a regression that hangs (or crashes) on a case that
    /// used to fail must not turn the gate green.
    #[test]
    fn timeouts_and_crashes_cannot_hide_a_failing_case() {
        let seeds = SeedRange { start: 0, end: 3 };
        let before = [
            row(0, Verdict::Pass, None),
            row(1, Verdict::Wrong, Some("differs: surface")),
            row(2, Verdict::Gap, Some("twin_builds")),
        ];
        let failing = aggregate(&before, "block-boss", seeds, 1, 0.0);
        let base = Baseline::from_ledger(&failing);
        assert!(!gate(&failing, &base).failures.is_empty(), "wrong fails");

        let timed_out = [
            row(0, Verdict::Pass, None),
            row(
                1,
                Verdict::Inconclusive,
                Some("timeout: 60000 ms budget, in compare"),
            ),
            row(2, Verdict::Gap, Some("twin_builds")),
        ];
        let ledger = aggregate(&timed_out, "block-boss", seeds, 1, 0.0);
        assert_eq!(ledger.timeouts, 1);
        assert!(
            gate(&ledger, &base)
                .failures
                .iter()
                .any(|failure| failure.contains("timeout")),
            "{:?}",
            gate(&ledger, &base)
        );

        let crashed = [
            row(0, Verdict::Pass, None),
            row(
                1,
                Verdict::Inconclusive,
                Some("worker_crashed: signal 6, in edit side"),
            ),
            row(2, Verdict::Gap, Some("twin_builds")),
        ];
        let ledger = aggregate(&crashed, "block-boss", seeds, 1, 0.0);
        assert_eq!(ledger.crashes, 1);
        let mut lenient = base.clone();
        lenient
            .classes
            .insert("inconclusive|boss_radius|crash".into(), 5);
        lenient
            .classes
            .insert("inconclusive|move_face|crash".into(), 5);
        lenient
            .classes
            .insert("inconclusive|blend_radius|crash".into(), 5);
        assert!(
            !gate(&ledger, &lenient).failures.is_empty(),
            "any crash fails, whatever the baseline"
        );

        let fixed = [
            row(0, Verdict::Pass, None),
            row(1, Verdict::Pass, None),
            row(2, Verdict::Gap, Some("twin_builds")),
        ];
        assert!(
            gate(&aggregate(&fixed, "block-boss", seeds, 1, 0.0), &base)
                .failures
                .is_empty()
        );
    }

    #[test]
    fn case_ranges_round_trip() {
        let indices = [9, 0, 1, 2, 5, 7, 8, 2];
        let text = encode_cases(&indices);
        assert_eq!(text, "0-2,5,7-9");
        assert_eq!(decode_cases(&text).unwrap(), vec![0, 1, 2, 5, 7, 8, 9]);
        assert_eq!(decode_cases(""), Some(Vec::new()));
        assert_eq!(decode_cases("3-1"), None);
        assert_eq!(decode_cases("x"), None);
    }

    /// Review round 2: a case can leave `pass` while another enters `pass`
    /// from the same class, leaving every class count unchanged. The gate
    /// holds each passing case.
    #[test]
    fn a_passing_case_cannot_be_swapped_for_another() {
        let seeds = SeedRange { start: 0, end: 2 };
        let undecided = Some("undecided: surface");
        let boss = |seed, verdict, reason| {
            let mut row = row(seed, verdict, reason);
            row.step_op = Some("boss_radius".to_owned());
            row
        };
        let before = [
            boss(0, Verdict::Pass, None),
            boss(1, Verdict::Inconclusive, undecided),
        ];
        let base = Baseline::from_ledger(&aggregate(&before, "block-boss", seeds, 1, 0.0));
        let swapped = [
            boss(0, Verdict::Inconclusive, undecided),
            boss(1, Verdict::Pass, None),
        ];
        let ledger = aggregate(&swapped, "block-boss", seeds, 1, 0.0);
        assert_eq!(
            ledger.classes,
            aggregate(&before, "block-boss", seeds, 1, 0.0).classes
        );
        let report = gate(&ledger, &base);
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.contains("no longer pass") && f.contains("0/0")),
            "{report:?}"
        );
    }

    #[test]
    fn a_pass_cannot_start_requiring_a_rim_resolution() {
        let seeds = SeedRange { start: 0, end: 2 };
        let mut rows = [row(0, Verdict::Pass, None), row(1, Verdict::Pass, None)];
        rows[1].rim_resolution = Some("chamfer".into());
        let before = aggregate(&rows, "block-boss", seeds, 1, 0.0);
        let baseline = Baseline::from_ledger(&before);
        assert!(gate(&before, &baseline).failures.is_empty());

        // One case stops prompting while another starts. The verdicts and
        // resolution counts stay the same, so the gate must check case IDs.
        rows[0].rim_resolution = rows[1].rim_resolution.take();
        let after = aggregate(&rows, "block-boss", seeds, 1, 0.0);
        assert_eq!(before.passing, after.passing);
        assert_eq!(before.rim_resolutions, after.rim_resolutions);
        let report = gate(&after, &baseline);
        assert_eq!(
            report.failures,
            ["1 passing case(s) newly require rim resolution chamfer: 0/0"]
        );

        rows[0].rim_resolution = None;
        let both_plain = aggregate(&rows, "block-boss", seeds, 1, 0.0);
        assert!(gate(&both_plain, &baseline).failures.is_empty());
        let legacy_baseline = Baseline::from_ledger(&both_plain);
        let json = serde_json::to_value(legacy_baseline).unwrap();
        assert!(json.get("rim_resolved_passing").is_none());
        let legacy_baseline = serde_json::from_value(json).unwrap();
        assert!(!gate(&before, &legacy_baseline).failures.is_empty());
    }

    #[test]
    fn percentiles_pick_ranked_values() {
        let values = [1.0, 2.0, 3.0, 4.0, 100.0];
        assert_eq!(percentile(&values, 0.5), Some(3.0));
        assert_eq!(percentile(&values, 0.95), Some(100.0));
        assert_eq!(percentile(&[], 0.5), None);
    }
}
