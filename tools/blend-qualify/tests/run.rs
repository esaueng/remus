//! A small end-to-end `run`: two seeds of two rungs each through the worker
//! subprocesses, then `baseline` from its ledger and `run --baseline` gating
//! the same range against it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::path::Path;
use std::process::Command;

/// The tool's binary. Under a nextest archive run (CI) the build-time path
/// is gone, and nextest names the extracted one in `NEXTEST_BIN_EXE_*`.
fn binary() -> Command {
    Command::new(
        std::env::var_os("NEXTEST_BIN_EXE_remus_blend_qualify")
            .unwrap_or_else(|| env!("CARGO_BIN_EXE_remus-blend-qualify").into()),
    )
}

fn run(output: &Path, baseline: Option<&Path>) -> std::process::Output {
    let mut command = binary();
    command.args([
        "run",
        "--family",
        "block-boss",
        "--seeds",
        "0..2",
        "--cases",
        "2",
    ]);
    command.args(["--jobs", "2", "--timeout-ms", "120000", "--output"]);
    command.arg(output);
    if let Some(baseline) = baseline {
        command.arg("--baseline").arg(baseline);
    }
    command.output().unwrap()
}

#[test]
fn a_small_run_writes_its_ledger_and_gates_against_its_own_baseline() {
    // CI also builds this file into a `ci_harness_<n>` binary, which can run at
    // the same time as this one.
    let root = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(concat!("blend-qualify-run-", env!("CARGO_CRATE_NAME")));
    let _ = std::fs::remove_dir_all(&root);
    let first = root.join("first");
    let output = run(&first, None);
    assert!(output.status.success(), "{output:?}");

    let cases = std::fs::read_to_string(first.join("cases.jsonl")).unwrap();
    let rows: Vec<serde_json::Value> = cases
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    assert_eq!(rows.len(), 4);
    let mut seen: Vec<(u64, u64)> = rows
        .iter()
        .map(|row| (row["seed"].as_u64().unwrap(), row["case"].as_u64().unwrap()))
        .collect();
    seen.sort_unstable();
    assert_eq!(seen, [(0, 0), (0, 1), (1, 0), (1, 1)]);

    let ledger: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(first.join("ledger.json")).unwrap()).unwrap();
    assert_eq!(ledger["cases"], 4);
    assert_eq!(ledger["family"], "block-boss");
    assert!(
        std::fs::read_to_string(first.join("ledger.md"))
            .unwrap()
            .contains("| Verdict |")
    );

    let baseline = root.join("baseline.json");
    let made = binary()
        .args(["baseline", "--ledger"])
        .arg(first.join("ledger.json"))
        .arg("--output")
        .arg(&baseline)
        .output()
        .unwrap();
    assert!(made.status.success(), "{made:?}");

    let second = root.join("second");
    let gated = run(&second, Some(&baseline));
    assert!(gated.status.success(), "{gated:?}");
    let md = std::fs::read_to_string(second.join("ledger.md")).unwrap();
    assert!(md.contains("## Gate"), "{md}");
    assert!(!md.contains("FAIL"), "{md}");
}
