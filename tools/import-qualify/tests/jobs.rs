//! Jobs run in-process, and the committed baseline against the job list.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;
use std::path::PathBuf;

use remus_import_qualify::features::default_data_dir;
use remus_import_qualify::ledger::Baseline;
use remus_import_qualify::row::Status;
use remus_import_qualify::runner::{Job, all_jobs};

#[test]
fn through_hole_deletes_and_resizes_against_its_twin() {
    let rows = Job::Feature("through-hole".to_owned())
        .run(&default_data_dir())
        .unwrap();
    let status = |key: &str| {
        rows.iter()
            .find(|r| r.key == key)
            .map(|r| r.status)
            .unwrap_or_else(|| panic!("no row {key}: {rows:?}"))
    };
    assert_eq!(status("feature/through-hole/import"), Status::Built);
    assert_eq!(
        status("feature/through-hole/delete/defeature"),
        Status::Pass
    );
    assert_eq!(status("feature/through-hole/edit"), Status::Pass);
}

#[test]
fn a_box_imports_with_nothing_to_edit() {
    let rows = Job::Corpus("reference_box_20x16x12.step".to_owned())
        .run(&default_data_dir())
        .unwrap();
    let keys: Vec<(&str, Status)> = rows.iter().map(|r| (r.key.as_str(), r.status)).collect();
    assert_eq!(
        keys,
        [
            ("corpus/reference_box_20x16x12.step/import", Status::Built),
            (
                "corpus/reference_box_20x16x12.step/s0/validate",
                Status::Built
            ),
        ],
        "{rows:?}"
    );
}

#[test]
fn every_baseline_key_belongs_to_a_job() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("baseline/ledger.json");
    let baseline: Baseline = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    let prefixes: BTreeSet<String> = all_jobs(&default_data_dir())
        .unwrap()
        .iter()
        .map(|job| job.name().replacen(':', "/", 1) + "/")
        .collect();
    for key in baseline.rows.keys() {
        assert!(
            prefixes
                .iter()
                .any(|prefix| key.starts_with(prefix.as_str())),
            "baseline key {key} belongs to no job"
        );
    }
}
