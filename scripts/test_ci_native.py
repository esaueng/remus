#!/usr/bin/env python3
"""Contracts for the CI Pass gate and the merged native test build."""

import importlib.util
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest import mock

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
CHECKS = (ROOT / ".github/workflows/ci-checks.yml").read_text(encoding="utf-8").replace("\r\n", "\n")


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GATE = load("ci_gate")
NATIVE = load("ci_native")
SECRETS = load("ci_secrets_scan")


def flags(**selected):
    return {name: "true" if selected.get(name) else "false" for name in GATE.FLAGS}


def results(succeeded):
    jobs = set.union(*GATE.GROUPS.values())
    return {job: {"result": "success" if job in succeeded else "skipped"} for job in jobs}


class GateTests(unittest.TestCase):
    ALWAYS = GATE.GROUPS["always"]

    def test_gate_needs_exactly_the_workflow_jobs(self):
        jobs = set(re.findall(r"(?m)^  ([a-z0-9-]+):\n", CHECKS.split("\njobs:\n", 1)[1])) - {"ci-pass"}
        self.assertEqual(jobs, set.union(*GATE.GROUPS.values()))
        needs = re.search(r"(?m)^  ci-pass:\n(?:.*\n)*?    needs: \[(.+)\]$", CHECKS)[1]
        self.assertEqual(set(needs.split(", ")), jobs)
        self.assertRegex(CHECKS, r"(?m)^  ci-pass:\n    name: CI Pass\n    if: always\(\)\n")

    def test_light_selection_passes_with_only_the_light_gates(self):
        GATE.validate(results(self.ALWAYS), flags(), "merge_group")
        GATE.validate(results(self.ALWAYS | {"docs"}), flags(docs=True), "merge_group")

    def test_every_selected_job_must_succeed(self):
        selected = flags(heavy=True, wasm=True, docs=True)
        passing = self.ALWAYS | GATE.GROUPS["heavy"] | GATE.GROUPS["wasm"] | GATE.GROUPS["docs"]
        GATE.validate(results(passing), selected, "push")
        GATE.validate(results(passing | {"wasm-size-gate"}), selected, "pull_request")
        with self.assertRaises(ValueError):  # the size gate is part of a wasm PR
            GATE.validate(results(passing), selected, "pull_request")
        for job in sorted(passing):
            for outcome in ("skipped", "failure", "cancelled"):
                with self.subTest(job=job, outcome=outcome), self.assertRaises(ValueError):
                    broken = results(passing)
                    broken[job] = {"result": outcome}
                    GATE.validate(broken, selected, "push")

    def test_an_unselected_job_may_skip_but_never_fail(self):
        broken = results(self.ALWAYS)
        broken["msrv"] = {"result": "failure"}
        with self.assertRaises(ValueError):
            GATE.validate(broken, flags(), "pull_request")

    def test_no_job_needs_a_write_token_to_report_its_result(self):
        # rustsec/audit-check reports an informational advisory by creating a
        # check run; with this workflow's read-only token that failed the job.
        self.assertNotIn("uses: rustsec/audit-check", CHECKS)
        self.assertEqual(re.findall(r"(?m)^ +([a-z-]+): write$", CHECKS), [])

    def test_advisories_are_checked_by_cargo_deny_alone(self):
        # Cargo Deny reads the RustSec database `cargo audit` read; one job.
        self.assertIn("cargo deny --log-level warn --manifest-path ./Cargo.toml --all-features check\n", CHECKS)
        self.assertNotIn("cargo audit", CHECKS)
        self.assertIn("[advisories]", (ROOT / "deny.toml").read_text(encoding="utf-8"))

    def test_malformed_input_fails_closed(self):
        with self.assertRaises(ValueError):
            GATE.validate(results(self.ALWAYS), flags(), "")
        with self.assertRaises(ValueError):
            GATE.validate(results(self.ALWAYS), {**flags(), "heavy": "yes"}, "push")
        with self.assertRaises(ValueError):
            GATE.validate(results(self.ALWAYS), flags(wasm=True), "push")
        missing = results(self.ALWAYS)
        del missing["clippy"]
        with self.assertRaises(ValueError):
            GATE.validate(missing, flags(), "push")


class NativeBuildTests(unittest.TestCase):
    def package(self, root, files, **target):
        tests = root / "tests"
        tests.mkdir(parents=True)
        targets = []
        for name, source in files.items():
            path = tests / f"{name}.rs"
            path.write_text(source, encoding="utf-8")
            targets.append({"kind": ["test"], "name": name, "src_path": str(path), "test": True, **target})
        return {"manifest_path": str(root / "Cargo.toml"), "targets": targets}

    def test_plain_tests_merge_and_identity_dependent_ones_stay_standalone(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self.package(Path(tmp), {
                "boolean_invariants": "#![allow(dead_code)]\n#[test]\nfn ok() {}\n",
                "prose": "// `crate::util` is only mentioned here\n#[test]\nfn ok() {}\n",
                "cli": 'const BIN: &str = env!("CARGO_BIN_EXE_tool");\n',
                "rooted": "fn helper() {}\n#[test]\nfn ok() { crate::helper() }\n",
                "limit": "#![recursion_limit = \"256\"]\n",
            })
            merged, standalone = NATIVE.split_targets(package)
            self.assertEqual([path.stem for path in merged], ["boolean_invariants", "prose"])
            self.assertEqual(standalone, ["cli", "limit", "rooted"])

    def test_targets_cargo_does_not_discover_from_a_top_level_file_stay_standalone(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            package = self.package(root, {"gated": "#[test]\nfn ok() {}\n"}, **{"required-features": ["x"]})
            nested = root / "tests" / "suite" / "main.rs"
            nested.parent.mkdir()
            nested.write_text("#[test]\nfn ok() {}\n", encoding="utf-8")
            package["targets"].append({"kind": ["test"], "name": "suite", "src_path": str(nested), "test": True})
            package["targets"].append({"kind": ["lib"], "name": "lib", "src_path": str(root / "src/lib.rs")})
            self.assertEqual(NATIVE.split_targets(package), ([], ["gated", "suite"]))

    def test_harnesses_declare_every_merged_file_once(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            big = "#[test]\nfn ok() {}\n" + "// filler\n" * NATIVE.CHUNK_LINES
            package = self.package(root, {"a": big, "b": big, "match": "#[test]\nfn ok() {}\n",
                                          "cli": "fn exe() { std::env::current_exe().unwrap(); }\n"})
            harnesses, standalone = NATIVE.write_harnesses([package])
            self.assertEqual(harnesses, [root / "tests" / f"{NATIVE.HARNESS_PREFIX}{n}.rs" for n in (1, 2, 3)])
            self.assertEqual(standalone, ["cli"])
            written = "".join(path.read_text(encoding="utf-8") for path in harnesses)
            self.assertEqual(sorted(re.findall(r'#\[path = "(\w+)\.rs"\]\nmod (\w+);', written)),
                             [("a", "a"), ("b", "b"), ("match", "t_match")])
            args = NATIVE.build_args(harnesses, standalone)
            self.assertEqual(args[:6], ["--cargo-profile", "ci-test", "--locked", "--workspace", "--lib", "--bins"])
            self.assertEqual(args[6:], ["--test", "ci_harness_1", "--test", "ci_harness_2",
                                        "--test", "ci_harness_3", "--test", "cli"])
            grouped = NATIVE.build_args(harnesses, standalone, ["remus-a", "remus-b"])
            self.assertEqual(grouped[:7], ["--cargo-profile", "ci-test", "--locked",
                                           "-p", "remus-a", "-p", "remus-b"])
            self.assertEqual(grouped[7:], args[4:])

    def test_build_groups_partition_the_workspace(self):
        packages = NATIVE.workspace_packages()
        grouped = [package["name"] for group in NATIVE.GROUPS for package in NATIVE.group_packages(packages, group)]
        self.assertEqual(sorted(grouped), sorted(package["name"] for package in packages))
        self.assertEqual(NATIVE.group_packages(packages, "all"), packages)
        with self.assertRaisesRegex(ValueError, "unknown packages: remus-algo"):
            NATIVE.group_packages([{"name": "remus-math"}], "kernel")
        # The kernel group never compiles remus-operations, so it builds in
        # parallel with it instead of after it.
        kernel = {package["name"] for package in NATIVE.group_packages(packages, "kernel")}
        for package in packages:
            if package["name"] in kernel:
                needs = {dependency["name"] for dependency in package["dependencies"]}
                self.assertEqual(needs & {"remus-operations", "remus-io", "remus", "remus-kernel"}, set(), package["name"])

    def test_a_harness_cargo_does_not_discover_fails_the_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            package = self.package(root, {"a": "#[test]\nfn ok() {}\n"})
            harnesses, _ = NATIVE.write_harnesses([package])
            # `autotests = false`: Cargo still lists only the declared target.
            with self.assertRaisesRegex(ValueError, "ci_harness_1"):
                NATIVE.verify_discovered(harnesses, [package])
            package["targets"].append({"kind": ["test"], "name": "ci_harness_1",
                                       "src_path": str(harnesses[0]), "test": True})
            NATIVE.verify_discovered(harnesses, [package])

    def test_stale_harnesses_are_removed_before_cargo_lists_targets(self):
        with tempfile.TemporaryDirectory() as tmp:
            stale = Path(tmp) / "crates" / "demo" / "tests" / f"{NATIVE.HARNESS_PREFIX}9.rs"
            stale.parent.mkdir(parents=True)
            stale.write_text("stale", encoding="utf-8")
            kept = stale.with_name("real.rs")
            kept.write_text("", encoding="utf-8")
            NATIVE.remove_harnesses(Path(tmp))
            self.assertFalse(stale.exists())
            self.assertTrue(kept.exists())

    def test_generated_harnesses_are_never_committed(self):
        self.assertIn("**/tests/ci_harness_*.rs", (ROOT / ".gitignore").read_text(encoding="utf-8"))

    def test_workflow_builds_every_group_and_runs_every_partition(self):
        groups = re.search(r"group: \[([a-z, ]+)\]", CHECKS)[1].split(", ")
        self.assertEqual(groups, list(NATIVE.GROUPS))
        self.assertIn('ci_native.py archive --group "$GROUP" --archive "$RUNNER_TEMP/native-tests.tar.zst"', CHECKS)
        self.assertEqual(CHECKS.count("ci_native.py archive"), 1)
        partitions = re.findall(r"- \{group: ([a-z]+), shard: ([0-9]+), total: ([0-9]+)\}", CHECKS)
        for group in groups:
            totals = {int(total) for name, _, total in partitions if name == group}
            self.assertEqual(len(totals), 1, group)
            total = totals.pop()
            self.assertEqual(sorted(int(shard) for name, shard, _ in partitions if name == group),
                             list(range(1, total + 1)), group)
        self.assertEqual({name for name, _, _ in partitions}, set(groups))
        self.assertIn('ci_native.py run --archive "$RUNNER_TEMP/native-tests.tar.zst" --shard "$SHARD" --total "$TOTAL"',
                      CHECKS)
        self.assertIn("name: native-tests-${{ matrix.group }}", CHECKS)
        self.assertIn("name: Native tests (${{ matrix.group }} ${{ matrix.shard }}/${{ matrix.total }})", CHECKS)
        self.assertIn("cargo test --workspace --profile ci-test --doc", CHECKS)
        # `cargo test` links examples by default; the merged build does not.
        self.assertIn("cargo build --workspace --examples --locked", CHECKS)
        # The fuzz crate is outside the workspace; the Clippy job compiles it.
        self.assertIn("cargo check --manifest-path fuzz/Cargo.toml --bins", CHECKS)


class NativePartitionTests(unittest.TestCase):
    TESTS = [("remus-operations::ci_harness_3", "slow_file::slowest"),
             ("remus-operations::ci_harness_1", "slow_file::slower"),
             ("remus-operations", "module::tests::medium"),
             ("remus-io::cli", "binary_identity"),
             *(("remus-math", f"tests::quick_{n}") for n in range(40))]
    DURATIONS = {"remus-operations slow_file::slowest": 200.0, "remus-operations slow_file::slower": 150.0,
                 "remus-operations module::tests::medium": 30.0}

    def test_a_harness_test_keeps_its_name_whichever_harness_holds_it(self):
        self.assertEqual(NATIVE.duration_key("remus-operations::ci_harness_3", "file::t"), "remus-operations file::t")
        self.assertEqual(NATIVE.duration_key("remus-operations::ci_harness_9", "file::t"), "remus-operations file::t")
        self.assertEqual(NATIVE.duration_key("remus-operations", "m::t"), "remus-operations m::t")
        self.assertEqual(NATIVE.duration_key("remus-io::cli", "t"), "remus-io::cli t")

    def test_every_test_runs_in_exactly_one_partition(self):
        for total in range(1, 8):
            with self.subTest(total=total):
                shares = NATIVE.plan(self.TESTS, self.DURATIONS, total)
                self.assertEqual(len(shares), total)
                placed = sorted((binary, name) for share in shares for binary, name, _ in share)
                self.assertEqual(placed, sorted(self.TESTS))

    def test_the_plan_is_deterministic_and_separates_the_longest_tests(self):
        shares = NATIVE.plan(self.TESTS, self.DURATIONS, 3)
        self.assertEqual(shares, NATIVE.plan(list(reversed(self.TESTS)), dict(self.DURATIONS), 3))
        heads = [share[0][1] for share in shares]
        self.assertEqual(heads, ["slow_file::slowest", "slow_file::slower", "module::tests::medium"])
        # Every unlisted test counts as DEFAULT_SECONDS and fills the lightest share.
        self.assertEqual(len(shares[2]), 1 + 41)

    def test_filtersets_select_exactly_their_share(self):
        share = [("remus-math", f"tests::quick_{n}", 0.1) for n in range(NATIVE.FILTER_CHUNK + 1)]
        share.append(("remus-io::cli", "binary_identity", 0.1))
        sets = NATIVE.filtersets(share)
        self.assertEqual(len(sets), 3)
        self.assertEqual(sets[0], "binary_id(=remus-io::cli) & (test(=binary_identity))")
        named = [re.findall(r"test\(=([^)]+)\)", filterset) for filterset in sets[1:]]
        self.assertEqual(sorted(name for names in named for name in names), sorted(name for _, name, _ in share[:-1]))
        self.assertTrue(all(len(filterset) < 64 * 1024 for filterset in sets))

    def test_filtersets_stay_under_the_argument_limit_with_long_names(self):
        share = [("remus-math", "m::" + "é" * 650 + str(n), 0.1) for n in range(NATIVE.FILTER_CHUNK)]
        sets = NATIVE.filtersets(share)
        self.assertGreater(len(sets), 1)
        self.assertTrue(all(len(filterset.encode()) <= NATIVE.FILTER_BYTES for filterset in sets))
        named = [name for filterset in sets for name in re.findall(r"test\(=([^)]+)\)", filterset)]
        self.assertEqual(sorted(named), sorted(name for _, name, _ in share))

    def test_groups_get_the_features_the_workspace_build_unifies(self):
        tree = ("remus-math v1.0.0 (/w/crates/math)|default,serde,wasm-fused-arithmetic\n"
                "remus-math feature \"default\"\n"
                "remus-math v1.0.0 (/w/crates/math)|default,serde,wasm-fused-arithmetic (*)\n"
                "serde v1.0.0|derive,std\n"
                "remus-topology v1.0.0 (/w/crates/topology)|\n")
        workspace = NATIVE.parse_member_features(tree, {"remus-math", "remus-topology"})
        self.assertEqual(workspace, {"remus-math": {"default", "serde", "wasm-fused-arithmetic"},
                                     "remus-topology": set()})
        group = {"remus-math": {"default", "serde"}, "remus-topology": set()}
        self.assertEqual(NATIVE.unified_features(workspace, group),
                         ["--features", "remus-math/wasm-fused-arithmetic"])
        self.assertEqual(NATIVE.unified_features(workspace, workspace), [])
        # CI sets CARGO_TERM_COLOR=always, which would wrap ` (*)` in escape codes.
        calls = []
        with mock.patch.object(NATIVE.subprocess, "check_output",
                               side_effect=lambda command, **_: calls.append(command) or tree):
            self.assertEqual(NATIVE.member_features(["remus-math"], {"remus-math"}),
                             {"remus-math": {"default", "serde", "wasm-fused-arithmetic"}})
        self.assertIn(["--color", "never"], [calls[0][i:i + 2] for i in range(len(calls[0]))])
        self.assertEqual(NATIVE.build_args([], [], ["remus-math"], ["--features", "remus-math/x"])[3:7],
                         ["-p", "remus-math", "--features", "remus-math/x"])

    def test_generated_priorities_start_the_longest_tests_first_and_keep_the_repository_config(self):
        share = [("remus-io::cli", "short", 0.5), ("remus-operations::ci_harness_2", "f::long", 90.0),
                 ("remus-operations", "m::tests::mid", 3.0)]
        base = (ROOT / ".config/nextest.toml").read_text(encoding="utf-8")
        config = NATIVE.nextest_config(share, base, junit="junit.xml")
        self.assertTrue(config.startswith("[[profile.default.overrides]]\n"
                                          "filter = 'binary_id(=remus-operations::ci_harness_2) & test(=f::long)'\n"
                                          "priority = 100\n"))
        self.assertIn("filter = 'binary_id(=remus-operations) & test(=m::tests::mid)'\npriority = 99\n", config)
        self.assertNotIn("test(=short)", config)
        self.assertIn(base, config)
        self.assertTrue(config.endswith('[profile.default.junit]\npath = "junit.xml"\n'))
        import tomllib
        parsed = tomllib.loads(config)
        self.assertFalse(parsed["profile"]["default"]["fail-fast"])
        self.assertEqual(parsed["profile"]["default"]["overrides"][0]["priority"], 100)

    def test_durations_come_from_junit_and_drop_quick_tests(self):
        report = """<?xml version="1.0" encoding="UTF-8"?>
<testsuites name="nextest-run">
  <testsuite name="remus-operations::ci_harness_4"><testcase name="f::slow" time="12.34"/>
    <testcase name="f::quick" time="0.2"/></testsuite>
  <testsuite name="remus-io"><testcase name="m::t" time="1.0"/></testsuite>
</testsuites>
"""
        rerun = report.replace('time="12.34"', 'time="20.06"').replace("ci_harness_4", "ci_harness_1")
        with tempfile.TemporaryDirectory() as tmp:
            first, second = Path(tmp) / "a.xml", Path(tmp) / "b.xml"
            first.write_text(report, encoding="utf-8")
            second.write_text(rerun, encoding="utf-8")
            self.assertEqual(NATIVE.record_durations([first, second]),
                             {"remus-io m::t": 1.0, "remus-operations f::slow": 20.1})

    def test_a_partition_fails_unless_it_ran_exactly_its_share(self):
        share = [("remus-io", "m::a", 0.1), ("remus-operations::ci_harness_1", "f::b", 2.0)]
        report = """<testsuites><testsuite name="remus-io"><testcase name="m::a" time="0.1"/></testsuite>
<testsuite name="remus-operations::ci_harness_1"><testcase name="f::b" time="2"/></testsuite></testsuites>"""
        with tempfile.TemporaryDirectory() as tmp:
            junit = Path(tmp) / "junit.xml"
            junit.write_text(report, encoding="utf-8")
            NATIVE.verify_ran(share, junit)
            with self.assertRaisesRegex(ValueError, "not run: .*m::c"):
                NATIVE.verify_ran([*share, ("remus-io", "m::c", 0.1)], junit)
            with self.assertRaisesRegex(ValueError, "unplanned: .*f::b"):
                NATIVE.verify_ran(share[:1], junit)

    def test_the_committed_durations_are_well_formed(self):
        durations = NATIVE.load_durations()
        self.assertGreater(len(durations), 0)
        self.assertTrue(all(seconds >= NATIVE.MIN_RECORDED for seconds in durations.values()))
        self.assertTrue(all(" " in key and HARNESS not in key for key in durations
                            for HARNESS in [NATIVE.HARNESS_PREFIX]))

    def test_partitions_upload_their_timings(self):
        self.assertIn("path: target/nextest/default/junit.xml", CHECKS)
        self.assertIn("path: target/cargo-timings/cargo-timing.html", CHECKS)


class SecretsScanTests(unittest.TestCase):
    BASE = "a" * 40

    def test_the_first_usable_base_bounds_the_scan(self):
        self.assertEqual(SECRETS.log_opts(["", self.BASE, "b" * 40], exists=lambda _: True), f"{self.BASE}..HEAD")

    def test_a_missing_zero_unknown_or_malformed_base_scans_every_ref(self):
        for bases, known in (([], True), (["", ""], True), (["0" * 40], True),
                             ([self.BASE], False), (["main"], True), ([self.BASE + "\n--all"], True)):
            with self.subTest(bases=bases, known=known):
                self.assertEqual(SECRETS.log_opts(bases, exists=lambda _: known), SECRETS.ALL_REFS)

    def test_ci_scans_incoming_commits_and_the_daily_run_scans_history(self):
        self.assertIn("run: python3 scripts/ci_secrets_scan.py", CHECKS)
        daily = (ROOT / ".github/workflows/daily-validation.yml").read_text(encoding="utf-8")
        self.assertIn('gitleaks git --log-opts="--all" --redact .', daily)


if __name__ == "__main__":
    unittest.main()
