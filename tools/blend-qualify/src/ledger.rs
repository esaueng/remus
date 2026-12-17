//! The ledger (verdict counts by class, blend timing) and the committed
//! baseline that gates it.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::oracle::{CaseRow, Verdict};

/// Ledger schema tag.
pub const LEDGER_SCHEMA: &str = "remus-blend-qualify-ledger-v1";
/// Baseline schema tag.
pub const BASELINE_SCHEMA: &str = "remus-blend-qualify-baseline-v1";

/// An inclusive-exclusive seed range `start..end`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeedRange {
    /// First seed.
    pub start: u64,
    /// One past the last seed.
    pub end: u64,
}

/// Blend timing over cases whose blend ran.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Timing {
    /// Cases timed.
    pub count: usize,
    /// Median kernel time of the blend, ms.
    pub median_ms: Option<f64>,
    /// 95th percentile, ms.
    pub p95_ms: Option<f64>,
    /// Slowest, ms.
    pub max_ms: Option<f64>,
}

/// One class with an example case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ClassEntry {
    /// `verdict|family|op|kind|code|cause`.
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
    /// Count per operation and verdict.
    pub by_op: BTreeMap<String, BTreeMap<String, usize>>,
    /// Count per selection (`kind/region`) and verdict.
    pub by_selection: BTreeMap<String, BTreeMap<String, usize>>,
    /// Every verdict but `pass`, by class (see [`CaseRow::class`]).
    pub classes: BTreeMap<String, usize>,
    /// Every class, most frequent first, with an example.
    pub top_classes: Vec<ClassEntry>,
    /// Every wrong case: `seed/case: reason`.
    pub wrong_cases: Vec<String>,
    /// Passing cases checked against a closed-form volume, by form.
    pub closed_form_passes: BTreeMap<String, usize>,
    /// Cases that ran out of time, even on their retry at three times the
    /// budget.
    pub timeouts: usize,
    /// Cases whose worker crashed, could not start or wrote no valid row.
    pub crashes: usize,
    /// `gap / (pass + limit + gap + wrong)`.
    pub gap_rate: Option<f64>,
    /// Blend timing.
    pub blend_timing: Timing,
    /// Wall time of the run, seconds.
    pub wall_seconds: f64,
    /// The passing cases, as ranges of case indices
    /// `(seed − start) × cases_per_seed + rung` (see [`encode_cases`]).
    pub passing: String,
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
    let mut by_op: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    let mut by_selection: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    let mut classes: BTreeMap<String, usize> = BTreeMap::new();
    let mut examples: BTreeMap<String, String> = BTreeMap::new();
    let mut wrong_cases = Vec::new();
    let mut closed_form_passes: BTreeMap<String, usize> = BTreeMap::new();
    let (mut timeouts, mut crashes) = (0, 0);
    let mut times = Vec::new();
    let mut passing = Vec::new();
    for row in rows {
        let verdict = row.verdict.name().to_owned();
        *verdicts.entry(verdict.clone()).or_insert(0) += 1;
        *by_op
            .entry(row.op.clone())
            .or_default()
            .entry(verdict.clone())
            .or_insert(0) += 1;
        *by_selection
            .entry(row.selection.clone())
            .or_default()
            .entry(verdict)
            .or_insert(0) += 1;
        if let Some(class) = row.class() {
            *classes.entry(class.clone()).or_insert(0) += 1;
            examples.entry(class).or_insert_with(|| example(row));
        }
        match row.verdict {
            Verdict::Pass => {
                if let (Some(seed), Some(case)) = (row.seed, row.case) {
                    passing.push(case_index(seeds, cases_per_seed, seed, case));
                }
                if let Some((form, _)) = row.checks.as_ref().and_then(|c| c.closed_form.as_ref()) {
                    *closed_form_passes.entry(form.clone()).or_insert(0) += 1;
                }
            }
            Verdict::Wrong => wrong_cases.push(format!(
                "{}: {} {} {}",
                example(row),
                row.op,
                row.selection,
                row.reason.as_deref().unwrap_or("-")
            )),
            _ => {}
        }
        timeouts += usize::from(row.is_timeout());
        crashes += usize::from(row.is_crash());
        if let Some(ms) = row.blend_ms {
            times.push(ms);
        }
    }
    times.sort_by(f64::total_cmp);
    let count = |name: &str| verdicts.get(name).copied().unwrap_or(0);
    let decided = count("pass") + count("limit") + count("gap") + count("wrong");
    #[allow(clippy::cast_precision_loss)]
    let gap_rate = (decided > 0).then(|| count("gap") as f64 / decided as f64);
    let mut top_classes: Vec<ClassEntry> = classes
        .iter()
        .map(|(class, &count)| ClassEntry {
            class: class.clone(),
            count,
            example: examples.get(class).cloned().unwrap_or_default(),
        })
        .collect();
    top_classes.sort_by(|a, b| b.count.cmp(&a.count).then_with(|| a.class.cmp(&b.class)));
    Ledger {
        schema: LEDGER_SCHEMA.to_owned(),
        family: family.to_owned(),
        seeds,
        cases_per_seed,
        cases: rows.len(),
        verdicts,
        by_op,
        by_selection,
        classes,
        top_classes,
        wrong_cases,
        closed_form_passes,
        timeouts,
        crashes,
        gap_rate,
        blend_timing: Timing {
            count: times.len(),
            median_ms: percentile(&times, 0.5),
            p95_ms: percentile(&times, 0.95),
            max_ms: times.last().copied(),
        },
        wall_seconds,
        passing: encode_cases(&passing),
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
        "# Blend qualification: {}\n\nSeeds {}..{} × {} rungs = {} cases in {:.0} s.\n",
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
            "\nGap rate (gaps over pass, limit, gap and wrong): {:.1}%.",
            rate * 100.0
        );
    }
    let timing = &ledger.blend_timing;
    if let (Some(median), Some(p95)) = (timing.median_ms, timing.p95_ms) {
        let _ = writeln!(
            out,
            "Blend: median {median:.0} ms, p95 {p95:.0} ms over {} cases.",
            timing.count
        );
    }
    let forms: Vec<String> = ledger
        .closed_form_passes
        .iter()
        .map(|(form, count)| format!("{form} {count}"))
        .collect();
    let _ = writeln!(
        out,
        "Passes held to a closed-form volume: {}. Timeouts: {}. Crashes: {}.\n",
        if forms.is_empty() {
            "none".to_owned()
        } else {
            forms.join(", ")
        },
        ledger.timeouts,
        ledger.crashes
    );
    for (title, table) in [
        ("operation", &ledger.by_op),
        ("selection", &ledger.by_selection),
    ] {
        let _ = writeln!(
            out,
            "## By {title}\n\n| {title} | Verdicts |\n| --- | --- |"
        );
        for (key, counts) in table {
            let cells: Vec<String> = counts
                .iter()
                .map(|(verdict, count)| format!("{verdict} {count}"))
                .collect();
            let _ = writeln!(out, "| `{key}` | {} |", cells.join(", "));
        }
        out.push('\n');
    }
    let _ = writeln!(
        out,
        "## Classes\n\n| Cases | Verdict | Op | Kind | Code | Cause | Example |\n| ---: | --- | --- | --- | --- | --- | --- |"
    );
    for entry in &ledger.top_classes {
        let parts: Vec<&str> = entry.class.splitn(6, '|').collect();
        let cell = |i: usize| escape(parts.get(i).copied().unwrap_or("-"));
        let _ = writeln!(
            out,
            "| {} | `{}` | `{}` | `{}` | `{}` | {} | `{}` |",
            entry.count,
            cell(0),
            cell(2),
            cell(3),
            cell(4),
            cell(5),
            entry.example
        );
    }
    if !ledger.wrong_cases.is_empty() {
        let _ = writeln!(out, "\n## Wrong (P0)\n");
        for case in &ledger.wrong_cases {
            let _ = writeln!(out, "- {}", escape(case));
        }
    }
    out
}

/// The committed baseline: the most cases each non-passing class may have,
/// and every case that must keep passing.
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
    /// Non-passing classes (every verdict but `pass` and `wrong`) and their
    /// allowed counts.
    pub classes: BTreeMap<String, usize>,
    /// Every case that passes, as index ranges ([`encode_cases`]).
    pub passing: String,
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
    /// Classes now below their baseline, and new passes (the baseline can be
    /// tightened).
    pub improvements: Vec<String>,
}

/// Fail on any wrong case, any crash, a missing row, a baseline-passing case
/// that no longer passes, or any non-passing class (timeouts included) above
/// its baseline count.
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
    report
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;
    use crate::recipe::{BLOCK_BOSS, generate};

    fn ledger(classes: &[(&str, usize)], wrong: usize, passing: &str) -> Ledger {
        let mut ledger = aggregate(&[], BLOCK_BOSS, SeedRange { start: 0, end: 4 }, 6, 0.0);
        ledger.cases = 24;
        ledger.classes = classes.iter().map(|(c, n)| ((*c).to_owned(), *n)).collect();
        ledger.verdicts.insert("wrong".into(), wrong);
        ledger.passing = passing.to_owned();
        ledger
    }

    #[test]
    fn the_gate_holds_classes_and_passes_to_the_baseline() {
        let gap = "gap|block-boss|fillet|unsupported|x|y";
        let base = Baseline::from_ledger(&ledger(
            &[
                (gap, 3),
                ("wrong|block-boss|fillet|-|-|wrong: volume_sign", 2),
            ],
            2,
            "0-5,9",
        ));
        assert_eq!(base.classes.len(), 1, "wrong is never baselined");
        assert!(
            gate(&ledger(&[(gap, 3)], 0, "0-5,9"), &base)
                .failures
                .is_empty()
        );
        let better = gate(&ledger(&[(gap, 1)], 0, "0-5,9-10"), &base);
        assert!(better.failures.is_empty());
        assert_eq!(better.improvements.len(), 2);
        assert_eq!(
            gate(&ledger(&[(gap, 4)], 0, "0-5,9"), &base).failures.len(),
            1
        );
        let lost = gate(&ledger(&[(gap, 3)], 0, "0-5"), &base);
        assert_eq!(lost.failures.len(), 1, "{lost:?}");
        assert!(lost.failures[0].contains("1/3"), "{lost:?}");
        let wrong = gate(&ledger(&[(gap, 3)], 1, "0-5,9"), &base);
        assert!(!wrong.failures.is_empty());
        let mut missing = ledger(&[(gap, 3)], 0, "0-5,9");
        missing.cases = 23;
        assert_eq!(gate(&missing, &base).failures.len(), 1);
    }

    #[test]
    fn case_ranges_round_trip() {
        let indices = vec![0, 1, 2, 5, 7, 8, 100];
        let text = encode_cases(&indices);
        assert_eq!(text, "0-2,5,7-8,100");
        assert_eq!(decode_cases(&text).unwrap(), indices);
        assert!(decode_cases("3-1").is_none());
    }

    #[test]
    fn rows_aggregate_by_class() {
        let recipe = generate(BLOCK_BOSS, 1, 0).unwrap();
        let mut timeout = CaseRow::new(&recipe, Some(1), Some(0));
        timeout.verdict = Verdict::Inconclusive;
        timeout.reason = Some("timeout: 60000 ms budget, in blend".into());
        let mut pass = CaseRow::new(&recipe, Some(1), Some(1));
        pass.verdict = Verdict::Pass;
        let ledger = aggregate(
            &[timeout, pass],
            BLOCK_BOSS,
            SeedRange { start: 1, end: 2 },
            6,
            0.0,
        );
        assert_eq!(ledger.timeouts, 1);
        assert_eq!(ledger.passing, "1");
        let class = ledger.classes.keys().next().unwrap();
        assert!(class.starts_with("inconclusive|block-boss|"), "{class}");
        assert!(class.ends_with("|-|-|timeout"), "{class}");
    }
}
