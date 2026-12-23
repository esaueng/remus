//! Repro bundles replay to the qualifier's own outcome through
//! `remus-io`'s `replay_edit` example, whose code is compiled in here
//! unchanged, so the bundle format and the example cannot drift apart.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

#[allow(dead_code, clippy::all, clippy::pedantic, clippy::nursery)]
#[path = "../../../crates/io/examples/replay_edit.rs"]
mod replay_edit;

use std::path::PathBuf;

use remus_edit_qualify::oracle::{CaseRow, Verdict, evaluate, normalize_reason};
use remus_edit_qualify::recipe::generate;
use remus_edit_qualify::shrink::emit;

fn bundle(seed: u64, case: usize) -> (CaseRow, PathBuf) {
    bundle_in(seed, case, "replay")
}

/// Each test writes its own directory: tests in one binary run in parallel,
/// and CI builds this file both on its own and into a `ci_harness_<n>` binary,
/// which can run at the same time.
fn scratch(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("edit-qualify-{}-{name}", env!("CARGO_CRATE_NAME")))
}

fn bundle_in(seed: u64, case: usize, tag: &str) -> (CaseRow, PathBuf) {
    let row = evaluate(&generate(seed, case), Some(seed), Some(case));
    let dir = scratch(&format!("{tag}-{seed}-{case}"));
    let _ = std::fs::remove_dir_all(&dir);
    emit(&row, &dir).unwrap();
    (row, dir)
}

fn replay(dir: &std::path::Path) -> serde_json::Value {
    replay_edit::replay_files(&dir.join("body.arena"), &dir.join("edit.json"))
        .unwrap_or_else(|error| panic!("{}: {error}", dir.display()))
}

fn assert_same_refusal(row: &CaseRow, record: &serde_json::Value) {
    let ours = row.refusal.as_ref().expect("a refused case");
    assert_eq!(record["outcome"], "refused", "{record}");
    let theirs = &record["refusal"];
    assert_eq!(theirs["kind"], ours.kind.as_str(), "{record}");
    assert_eq!(theirs["code"], ours.code.as_str(), "{record}");
    let cause = theirs["reason"].as_str().map(normalize_reason);
    assert_eq!(cause, ours.cause, "{record}");
}

/// Review finding: the moved face of seed 542 case 4 is two coplanar pieces;
/// the qualifier moves both and is refused, so the bundle must move both too
/// (it used to name one face and fail to replay). Seed 42 case 0, the
/// original example, builds since the neighbour-group move (#2144).
#[test]
fn a_split_face_move_replays_to_its_refusal() {
    let (row, dir) = bundle(542, 4);
    assert_eq!(row.verdict, Verdict::Gap, "{row:?}");
    let edit: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.join("edit.json")).unwrap()).unwrap();
    assert_eq!(edit["all"], true, "{edit}");
    assert_same_refusal(&row, &replay(&dir));
}

/// A blend feature with two seam bands of one radius: the bundle names the
/// band the qualifier resized. Seed 258 case 0, the original example,
/// builds since band edits through seam-round caps (#2152), and seed 318
/// case 0, the next, since a boss wall strip between two seam rounds is
/// read as their support (#2261). No other case of seeds 0..1000 refuses
/// on the first of two bands, so this one comes from past them.
#[test]
fn a_two_band_blend_resize_replays_to_its_refusal() {
    let (row, dir) = bundle(1261, 0);
    assert_eq!(row.verdict, Verdict::Gap, "{row:?}");
    let edit: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.join("edit.json")).unwrap()).unwrap();
    assert!(edit.get("near").is_some(), "{edit}");
    assert_same_refusal(&row, &replay(&dir));
}

/// A passing resize replays to the same body.
#[test]
fn a_passing_resize_replays_to_its_volume() {
    let (row, dir) = bundle(1, 2);
    assert_eq!(row.verdict, Verdict::Pass, "{row:?}");
    let record = replay(&dir);
    assert_eq!(record["outcome"], "built", "{record}");
    let ours = row.comparison.as_ref().unwrap().volume_edit.unwrap();
    let theirs = record["volumeAfter"].as_f64().unwrap();
    assert!((ours - theirs).abs() <= 1e-9 * ours, "{ours} vs {theirs}");
}

#[test]
fn a_resolved_rim_move_replays_with_its_resolution() {
    let (row, dir) = bundle(32, 3);
    assert_eq!(row.verdict, Verdict::Pass, "{row:?}");
    assert_eq!(row.rim_resolution.as_deref(), Some("chamfer"));
    let edit: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.join("edit.json")).unwrap()).unwrap();
    assert_eq!(edit["ambiguous_rim"], "chamfer", "{edit}");
    let record = replay(&dir);
    assert_eq!(record["outcome"], "built", "{record}");
    let ours = row.comparison.as_ref().unwrap().volume_edit.unwrap();
    let theirs = record["volumeAfter"].as_f64().unwrap();
    assert!((ours - theirs).abs() <= 1e-9 * ours, "{ours} vs {theirs}");
}

/// Review round 2: the generated test must assert what made the case fail.
/// A wrong body's skeleton checks the surface witnesses (549/4's sliver
/// passed validation and fit the 1e-6 volume allowance), and a refusal's
/// skeleton pins its kind and code.
#[test]
fn skeletons_assert_the_failure() {
    let (mut row, _) = bundle_in(1, 2, "skeleton-source");
    row.verdict = Verdict::Wrong;
    row.reason = Some("differs: surface".to_owned());
    let comparison = row.comparison.as_mut().unwrap();
    comparison.surface_witnesses_twin = vec![[1.5, 2.5, 3.5, 0.0045]];
    comparison.surface_witnesses_edit = vec![[4.5, 5.5, 6.5, 0.002]];
    let dir = scratch("skeleton-wrong");
    let _ = std::fs::remove_dir_all(&dir);
    emit(&row, &dir).unwrap();
    let test = std::fs::read_to_string(dir.join("repro_test.rs")).unwrap();
    assert!(
        test.contains("gap(&topo, edited, [1.5, 2.5, 3.5]"),
        "{test}"
    );
    assert!(test.contains("assert!(d <= "), "{test}");
    assert!(
        test.contains("gap(&topo, edited, [4.5, 5.5, 6.5]"),
        "{test}"
    );
    assert!(test.contains("assert!(d >= 1e-3"), "{test}");

    let (row, dir) = bundle_in(542, 4, "skeleton-refused");
    let test = std::fs::read_to_string(dir.join("repro_test.rs")).unwrap();
    assert!(
        test.contains("fn edit_qualify_block_boss_542_4_still_refuses()"),
        "{test}"
    );
    assert!(
        test.contains("assert_eq!(error.refusal_kind().code(), \"unsupported\""),
        "{test}"
    );
    let cause = row.refusal.as_ref().unwrap().cause.clone().unwrap();
    assert!(
        test.contains(&format!("cause.code() == {cause:?}")),
        "{test}"
    );
}

/// Review round 3: a wrong body whose twin changes topology across the step
/// may be fixed either way, by building the twin or by refusing as a limit
/// (esaueng/remus#2051 refuses 549/4). Its skeleton accepts both; a wrong
/// body whose twin keeps its topology must still build.
#[test]
fn a_wrong_skeleton_accepts_a_limit_only_when_the_topology_changes() {
    let row = evaluate(&generate(549, 4), Some(549), Some(4));
    assert!(
        matches!(row.verdict, Verdict::Wrong | Verdict::Limit),
        "{row:?}"
    );
    assert_eq!(row.topology_change, Some(true), "{row:?}");

    let limit_arm = "Err(error) if error.refusal_kind().code() == \"limit\" => return,";
    let (mut row, _) = bundle_in(1, 2, "skeleton-limit-source");
    row.verdict = Verdict::Wrong;
    row.reason = Some("differs: surface".to_owned());
    for (changed, tag) in [
        (Some(true), "changed"),
        (Some(false), "same"),
        (None, "unknown"),
    ] {
        row.topology_change = changed;
        let dir = scratch(&format!("skeleton-limit-{tag}"));
        let _ = std::fs::remove_dir_all(&dir);
        emit(&row, &dir).unwrap();
        let test = std::fs::read_to_string(dir.join("repro_test.rs")).unwrap();
        assert_eq!(
            test.contains(limit_arm),
            changed == Some(true),
            "{tag}: {test}"
        );
        assert_eq!(
            test.contains(".unwrap_or_else(|error| panic!(\"refused: {error}\"));"),
            changed != Some(true),
            "{tag}: {test}"
        );
        assert!(
            test.contains("validate_solid(&topo, edited)"),
            "{tag}: {test}"
        );
    }
}
