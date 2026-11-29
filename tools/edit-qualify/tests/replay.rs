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
    let row = evaluate(&generate(seed, case), Some(seed), Some(case));
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("edit-qualify-replay-{seed}-{case}"));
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

/// Review finding: the `x_min` face of seed 42 is two coplanar pieces; the
/// qualifier moves both and is refused, so the bundle must move both too
/// (it used to name one face and fail to replay).
#[test]
fn a_split_face_move_replays_to_its_refusal() {
    let (row, dir) = bundle(42, 0);
    assert_eq!(row.verdict, Verdict::Gap, "{row:?}");
    let edit: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.join("edit.json")).unwrap()).unwrap();
    assert_eq!(edit["all"], true, "{edit}");
    assert_same_refusal(&row, &replay(&dir));
}

/// A blend feature with two seam bands of one radius: the bundle names the
/// band the qualifier resized.
#[test]
fn a_two_band_blend_resize_replays_to_its_refusal() {
    let (row, dir) = bundle(258, 0);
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
