#!/usr/bin/env python3
"""Prove the real coverage profile's scheduling and the workflow's partitions.

The coverage profile reserves the pool for its budget-sensitive replays and
starts the tests that run longest under instrumentation first, without
changing the default profile's order. The sharded workflow runs, lists,
records and merges one consistent number of hash partitions.
"""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import tomllib


ROOT = Path(__file__).resolve().parents[1]
SOURCE = r'''
use std::{env, fs, path::PathBuf, thread, time::{Duration, Instant}};
fn state() -> PathBuf { PathBuf::from(env::var_os("SCHEDULING_STATE").unwrap()) }
#[test]
fn REPLAY() {
    let dir = state();
    fs::write(dir.join("started"), b"started").unwrap();
    thread::sleep(Duration::from_millis(300));
    fs::write(dir.join("finished"), b"finished").unwrap();
}
#[test]
fn competing_work() {
    let dir = state();
    let deadline = Instant::now() + Duration::from_secs(5);
    while !dir.join("started").exists() && Instant::now() < deadline {
        thread::sleep(Duration::from_millis(5));
    }
    assert!(dir.join("finished").exists(), "competing test entered the reserved pool");
}
'''


# Nightly run 50073002699 ran out of its 150-minute budget on one of four
# partitions; eight halve the instrumented work each partition carries.
MINIMUM_PARTITIONS = 8
PARTITION_BUDGET_MINUTES = 150
LINE_FLOOR = 60


def main():
    check_partitions((ROOT / ".github/workflows/coverage-sharded.yml").read_text())
    check_coverage_order()
    for replay in ("finding_sphere_minus_box_open_mesh",
                   "finding_trimmed_curved_edge_offsets_refuse_typed"):
        check_reservation(replay)


def check_partitions(workflow):
    """Every partition count in the workflow is the one COVERAGE_PARTITIONS names."""
    declared = re.findall(r"^  COVERAGE_PARTITIONS: (\d+)$", workflow, re.MULTILINE)
    assert len(declared) == 1, "COVERAGE_PARTITIONS must be declared once at workflow level"
    total = int(declared[0])
    assert total >= MINIMUM_PARTITIONS, f"{total} coverage partitions; at least {MINIMUM_PARTITIONS} are needed"
    matrices = re.findall(r"^ +shard: \[([0-9, ]*)\]$", workflow, re.MULTILINE)
    assert len(matrices) == 1, "one shard matrix expected"
    shards = [int(shard) for shard in matrices[0].split(",")]
    assert shards == list(range(1, total + 1)), f"shard matrix {shards} is not 1..{total}"
    partitions = re.findall(r"--partition (\S+)", workflow)
    assert partitions == ['"hash:$SHARD/$COVERAGE_PARTITIONS"'] * 2, \
        f"the run and the listed inventory must use the same hash partition: {partitions}"
    assert not re.search(r"hash:\S*/\d", workflow), "literal partition count in the workflow"
    calls = re.findall(r"scripts/ci_coverage\.py (record|merge)\b([^\n]*)", workflow)
    assert [call for call, _ in calls] == ["record", "merge"], calls
    for call, arguments in calls:
        assert arguments.count("--total") == 1 and '--total "$COVERAGE_PARTITIONS"' in arguments, \
            f"ci_coverage.py {call} must check the workflow's partition count"
    partition_job = workflow.split("\n  partitions:\n", 1)[1].split("\n  report:\n", 1)[0]
    assert f"timeout-minutes: {PARTITION_BUDGET_MINUTES}\n" in partition_job, "partition budget changed"
    assert workflow.count(f"--fail-under-lines {LINE_FLOOR}") == 1, "coverage line floor changed"
    print(f"{total} coverage partitions are run, listed, recorded and merged consistently.")


def coverage_priorities(config):
    """The exact test names the coverage profile starts first, with their priorities."""
    names = {}
    for override in config["profile"]["coverage"].get("overrides", []):
        if "priority" not in override or "threads-required" in override:
            continue
        clauses = [clause.strip() for clause in override["filter"].split("|")]
        for clause in clauses:
            match = re.fullmatch(r"test\(=([A-Za-z_]\w*(?:::[A-Za-z_]\w*)*)\)", clause)
            assert match, f"coverage priority filters name exact tests: {clause}"
            assert match.group(1) not in names, f"{match.group(1)} listed twice"
            names[match.group(1)] = override["priority"]
    return names


def without_coverage_priorities(text):
    stripped, count = re.subn(r"\[\[profile\.coverage\.overrides\]\]\nfilter = '[^'\n]*'\npriority = -?\d+\n",
                              "", text)
    assert count >= 1
    return stripped


# Unit tests have module-qualified names in the nightly nextest inventory.
# Keep the paths observed in run 50073002699 independent of the override
# filters. A bare function name must not pass by creating a top-level test.
MODULE_TESTS = """
mod analytic_intersection { mod bounded_cylinder_tests {
    #[test] fn far_bounded_readings_add_no_reading_off_the_section() {}
    #[test] fn far_readings_in_face_bands_add_no_reading_off_the_section() {}
    #[test] fn transverse_readings_in_face_bands_do_not_depend_on_where_the_origins_lie() {}
}}
mod exact_sweep { mod round_corner_tests {
    #[test] fn a_tilted_profile_keeps_short_runs_between_rounds() {}
}}
mod gear { mod cylinder { mod tests {
    #[test] fn internal_teeth_over_part_of_a_bore_open_only_the_span() {}
    #[test] fn the_glued_ring_is_the_fused_ring() {}
}}}
"""


def check_coverage_order():
    original = (ROOT / ".config/nextest.toml").read_text()
    priorities = coverage_priorities(tomllib.loads(original))
    assert "offset_bore_pole_caps_classify_exactly" in priorities
    defined = set()
    for crate in ("crates", "tools"):
        for path in (ROOT / crate).rglob("*.rs"):
            defined.update(re.findall(r"\bfn ([A-Za-z0-9_]+)\(", path.read_text(errors="replace")))
    missing = sorted(name for name in priorities if name.split("::")[-1] not in defined)
    assert not missing, f"coverage priorities name tests the workspace does not define: {missing}"
    stripped = without_coverage_priorities(original)
    assert coverage_priorities(tomllib.loads(stripped)) == {}
    # A test no override names, sorting first, shows where the unlisted rest starts.
    unlisted = "aaa_unlisted"
    expected = sorted(priorities, key=lambda name: (-priorities[name], name)) + [unlisted]
    with tempfile.TemporaryDirectory(prefix="coverage-order-") as temporary:
        root = Path(temporary)
        (root / "tests").mkdir()
        (root / ".config").mkdir()
        (root / "Cargo.toml").write_text('[package]\nname = "coverage-order-fixture"\nversion = "0.0.0"\nedition = "2021"\n[workspace]\n')
        # The replay reservation names binary op_seq_81, which nextest requires to exist.
        nested = set(re.findall(r"\bfn (\w+)\(", MODULE_TESTS))
        top_level = "".join(f"#[test]\nfn {name}() {{}}\n" for name in expected
                            if "::" not in name and name not in nested)
        (root / "tests/op_seq_81.rs").write_text(MODULE_TESTS + top_level)
        config = root / ".config/nextest.toml"

        def order(profile, text):
            config.write_text(text)
            env = dict(os.environ, CARGO_TARGET_DIR=str(root / "target"), NEXTEST_PROFILE=profile)
            result = subprocess.run(["cargo", "nextest", "run", "--test-threads", "1", "--color", "never",
                                     "--status-level", "pass", "--final-status-level", "none"],
                                    cwd=root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            assert result.returncode == 0, result.stdout
            ran = re.findall(r"^ +PASS \[[^]]*\] +(?:\([^)]*\) +)?\S+ ([\w:]+)$", result.stdout, re.MULTILINE)
            assert sorted(ran) == sorted(expected), result.stdout
            return ran

        assert order("coverage", original) == expected, "coverage profile does not start its longest tests first"
        assert order("default", original) == order("default", stripped), \
            "coverage priorities changed the default profile's order"
        late = order("coverage", stripped)
        assert late.index(unlisted) < max(late.index(name) for name in priorities), \
            "fixture cannot tell whether the coverage priorities take effect"
    print(f"Coverage profile starts its {len(priorities)} longest tests first; the default order is unchanged.")


def check_reservation(replay):
    with tempfile.TemporaryDirectory(prefix="coverage-scheduling-") as temporary:
        root = Path(temporary)
        (root / "tests").mkdir()
        (root / ".config").mkdir()
        (root / "Cargo.toml").write_text('[package]\nname = "coverage-scheduling-fixture"\nversion = "0.0.0"\nedition = "2021"\n[workspace]\n')
        (root / "tests/op_seq_81.rs").write_text(SOURCE.replace("REPLAY", replay))
        config = root / ".config/nextest.toml"
        original = (ROOT / ".config/nextest.toml").read_text()
        config.write_text(original)
        state = root / "state"
        command = ["cargo", "nextest", "run", "--test-threads", "2"]
        env = dict(os.environ, CARGO_TARGET_DIR=str(root / "target"),
                   SCHEDULING_STATE=str(state), NEXTEST_PROFILE="coverage")
        for exclusive in (True, False):
            state.mkdir()
            if not exclusive:
                altered = original.replace('threads-required = "num-test-threads"', '')
                assert altered != original
                config.write_text(altered)
            result = subprocess.run(command, cwd=root, env=env, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if exclusive:
                assert result.returncode == 0, result.stdout
            else:
                assert result.returncode != 0 and "competing test entered the reserved pool" in result.stdout, result.stdout
            shutil.rmtree(state)
        print(f"{replay} scheduling passed; removing the reservation fails the concurrency control.")


if __name__ == "__main__":
    main()
