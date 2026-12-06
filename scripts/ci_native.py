#!/usr/bin/env python3
"""Build the complete native test suite once and run it in partitions.

Cargo compiles and links every file in a package's `tests/` directory as its
own crate. With several hundred integration tests that link step, not the
tests, dominated CI: about eight of the ten build minutes and a 2.8 GB
archive every partition had to download.

`archive` therefore writes a few generated harness files per package, each
declaring the package's integration tests as modules:

    #[path = "boolean_invariants.rs"]
    mod boolean_invariants;

and builds those instead of the individual targets. The test files are not
moved or edited, local `cargo test --test <name>` is unaffected, and nextest
still runs every test in its own process. Only the test's reported name
changes, from `<binary> <test>` to `ci_harness_<n> <binary>::<test>`.

A test file stays its own binary when it reads its own executable or crate
name (see `STANDALONE`), and so does every target Cargo does not discover
from a top-level `tests/*.rs` file.

The build is CPU-bound on CI's four-core runners, so `archive --group` builds
one of `GROUPS` on its own runner: `remus-operations` alone (its unit tests
and its integration tests are most of the work), the kernel crates below it
(which never compile it), and every other package. The groups partition the
workspace, so the archives together hold the complete suite.

`run` splits the suite by measured time, not by name hash. A few tests take
minutes and the rest milliseconds, so a hash split left one partition three
times longer than another. Every partition lists the archive's tests, deals
them out longest first to the least-loaded partition (durations from
`DURATIONS`, refreshed from CI's JUnit output with `durations`), and runs its
share longest first. Each partition computes the same split from the same
archive and file, so every test runs exactly once; a stale or missing entry
only costs balance. Each partition uploads its JUnit report; to refresh the
file from a CI run:

    gh run download <run-id> -p 'native-junit-*' -D /tmp/junit
    python3 scripts/ci_native.py durations --junit /tmp/junit/*/junit.xml
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ElementTree

ROOT = Path(__file__).resolve().parents[1]
HARNESS_PREFIX = "ci_harness_"
# One rustc invocation per harness: several medium crates use the build
# machine's cores better than one very large crate.
CHUNK_LINES = 30_000
# Source that depends on being the crate root or on the binary's identity.
STANDALONE = re.compile(
    r"CARGO_BIN_EXE|CARGO_CRATE_NAME|module_path!|current_exe|type_name|insta::"
    r"|extern\s+crate|macro_export|#!\[\s*(?:feature|recursion_limit|no_main|type_length_limit)"
    r"|\bcrate::"
)
RUST_KEYWORDS = frozenset(
    "as async await break const continue crate dyn else enum extern false fn for gen if impl in let loop "
    "match mod move mut pub ref return self static struct super trait true try type unsafe use where while".split()
)
PROFILE = ("--cargo-profile", "ci-test", "--locked")
# Measured seconds of the tests that take at least MIN_RECORDED on CI.
DURATIONS = ROOT / ".config" / "ci-test-durations.json"
NEXTEST_CONFIG = ROOT / ".config" / "nextest.toml"
MIN_RECORDED = 1.0
# What an unlisted test is assumed to take: the CI median is a few ms.
DEFAULT_SECONDS = 0.03
# Tests at least this long get a generated priority, longest first.
MIN_PRIORITISED = 2.0
# Linux caps one argument at 128 KiB; keep each filterset well below it.
FILTER_CHUNK = 200
# Linux caps one argument at 128 KiB; stay well under it whatever the names.
FILTER_BYTES = 32 * 1024
# Packages built and archived together on one runner. `rest` is every
# workspace package not named here, so the groups always cover the workspace.
GROUPS = {
    "operations": ("remus-operations",),
    "kernel": ("remus-math", "remus-topology", "remus-geometry", "remus-algo", "remus-blend",
               "remus-heal", "remus-check", "remus-sketch"),
    "rest": None,
}


def run(command: list[str], **kwargs):
    print("+ " + " ".join(command), flush=True)
    return subprocess.run(command, cwd=ROOT, check=True, **kwargs)


def workspace_packages() -> list[dict]:
    raw = subprocess.check_output(
        ["cargo", "metadata", "--no-deps", "--format-version", "1", "--locked"], cwd=ROOT)
    return json.loads(raw)["packages"]


def module_name(stem: str) -> str:
    name = re.sub(r"[^A-Za-z0-9_]", "_", stem)
    if not re.match(r"[A-Za-z_]", name) or name in RUST_KEYWORDS:
        name = "t_" + name
    return name


def without_comments(source: str) -> str:
    """Drop line comments so prose mentioning `crate::` does not pin a file."""
    return "\n".join(line.split("//", 1)[0] for line in source.splitlines())


def split_targets(package: dict) -> tuple[list[Path], list[str]]:
    """Return (files to merge, target names that stay their own binary)."""
    tests_dir = Path(package["manifest_path"]).parent / "tests"
    merged, standalone = [], []
    for target in package["targets"]:
        if "test" not in target["kind"]:
            continue
        path = Path(target["src_path"])
        mergeable = (
            path.parent == tests_dir
            and path.stem == target["name"]
            and target.get("test", True)
            and not target.get("required-features")
            and not STANDALONE.search(without_comments(path.read_text(encoding="utf-8")))
        )
        if mergeable:
            merged.append(path)
        else:
            standalone.append(target["name"])
    return sorted(merged), sorted(standalone)


def chunks(files: list[Path]) -> list[list[Path]]:
    """Greedy split into chunks of about CHUNK_LINES source lines."""
    result, current, lines = [], [], 0
    for path in files:
        size = path.read_text(encoding="utf-8").count("\n")
        if current and lines + size > CHUNK_LINES:
            result.append(current)
            current, lines = [], 0
        current.append(path)
        lines += size
    if current:
        result.append(current)
    return result


def harness_source(files: list[Path]) -> str:
    names = [module_name(path.stem) for path in files]
    if len(set(names)) != len(names):
        raise ValueError("Integration test file names collide as module names")
    body = "".join(f'#[path = "{path.name}"]\nmod {name};\n' for path, name in zip(files, names))
    return "//! Generated by scripts/ci_native.py for CI builds. Never commit this file.\n" + body


def remove_harnesses(root: Path = ROOT) -> None:
    """Delete harnesses from an earlier run before Cargo lists them as targets."""
    for stale in root.glob(f"*/*/tests/{HARNESS_PREFIX}*.rs"):
        stale.unlink()


def write_harnesses(packages: list[dict]) -> tuple[list[Path], list[str]]:
    """Write the harness files; return (harness paths, standalone target names)."""
    harnesses, standalone = [], set()
    for package in packages:
        merged, alone = split_targets(package)
        standalone.update(alone)
        tests_dir = Path(package["manifest_path"]).parent / "tests"
        for index, files in enumerate(chunks(merged), 1):
            path = tests_dir / f"{HARNESS_PREFIX}{index}.rs"
            path.write_text(harness_source(files), encoding="utf-8", newline="\n")
            harnesses.append(path)
    # A generated name must never shadow a real test, and the reverse.
    standalone = {name for name in standalone if not name.startswith(HARNESS_PREFIX)}
    return sorted(harnesses), sorted(standalone)


def verify_discovered(harnesses: list[Path], packages: list[dict]) -> None:
    """Fail unless Cargo lists every written harness as a test target.

    A package with `autotests = false` would not discover its harness, and
    the tests merged into it would silently leave the suite.
    """
    discovered = {Path(target["src_path"]).resolve() for package in packages
                  for target in package["targets"] if "test" in target["kind"]}
    missing = [str(path) for path in harnesses if path.resolve() not in discovered]
    if missing:
        raise ValueError("Cargo does not build these generated harnesses: " + ", ".join(missing))


def group_packages(packages: list[dict], group: str) -> list[dict]:
    """The workspace packages one build group compiles; `all` is the workspace."""
    if group == "all":
        return packages
    names = {package["name"] for package in packages}
    named = {name for members in GROUPS.values() if members for name in members}
    if not named <= names:
        raise ValueError(f"Build groups name unknown packages: {', '.join(sorted(named - names))}")
    members = GROUPS[group]
    return [package for package in packages
            if (package["name"] in members if members else package["name"] not in named)]


def selection_args(packages: list[str] | None) -> list[str]:
    return ["--workspace"] if packages is None else [arg for name in packages for arg in ("-p", name)]


def parse_member_features(tree: str, members: set[str]) -> dict[str, set[str]]:
    """Workspace members' enabled features from `cargo tree -f '{p}|{f}'` lines."""
    features: dict[str, set[str]] = {}
    for line in tree.splitlines():
        package, bar, enabled = line.partition("|")
        name = package.split(" ", 1)[0]
        if bar and name in members:
            # `cargo tree` marks a package it already printed with a trailing ` (*)`.
            enabled = enabled.strip().removesuffix("(*)").strip()
            features.setdefault(name, set()).update(item for item in enabled.split(",") if item)
    return features


def member_features(packages: list[str] | None, members: set[str], extra: list[str] = ()) -> dict[str, set[str]]:
    tree = subprocess.check_output(
        ["cargo", "tree", "--locked", "--color", "never", *selection_args(packages), *extra, "-e", "features,normal,build,dev",
         "--prefix", "none", "-f", "{p}|{f}"], cwd=ROOT, text=True)
    return parse_member_features(tree, members)


def unified_features(workspace: dict[str, set[str]], group: dict[str, set[str]]) -> list[str]:
    """`--features` arguments that give a group's workspace members the
    features the whole-workspace build unifies onto them (such as a feature
    only `remus-wasm` turns on), so a group compiles every test it did."""
    missing = sorted(f"{name}/{feature}" for name, enabled in group.items()
                     for feature in workspace.get(name, set()) - enabled)
    return [arg for item in missing for arg in ("--features", item)]


def group_feature_args(packages: list[str], members: set[str]) -> list[str]:
    workspace = member_features(None, members)
    extra = unified_features(workspace, member_features(packages, members))
    unified = member_features(packages, members, extra)
    differ = sorted(name for name, enabled in unified.items() if enabled != workspace.get(name, set()))
    if differ:
        raise ValueError("Group build features differ from the workspace build for: " + ", ".join(differ))
    return extra


def build_args(harnesses: list[Path], standalone: list[str], packages: list[str] | None = None,
               features: list[str] = ()) -> list[str]:
    # Examples are linked by the Clippy job, off the path the partitions wait on.
    args = [*PROFILE, *selection_args(packages), *features, "--lib", "--bins"]
    for name in [*sorted({path.stem for path in harnesses}), *standalone]:
        args += ["--test", name]
    return args


def duration_key(binary_id: str, name: str) -> str:
    """Name a test the same way whichever generated harness holds it."""
    package, _, binary = binary_id.partition("::")
    if binary.startswith(HARNESS_PREFIX):
        return f"{package} {name}"
    return f"{binary_id} {name}"


def load_durations(path: Path = DURATIONS) -> dict[str, float]:
    if not path.exists():
        return {}
    durations = json.loads(path.read_text(encoding="utf-8"))
    if not all(isinstance(value, (int, float)) and value >= 0 for value in durations.values()):
        raise ValueError(f"{path} must map test names to non-negative seconds")
    return durations


def list_tests(archive: Path) -> list[tuple[str, str]]:
    """Every (binary id, test name) a default run of the archive would run."""
    raw = subprocess.check_output(
        ["cargo", "nextest", "list", "--archive-file", str(archive), "--workspace-remap", str(ROOT),
         "--message-format", "json"], cwd=ROOT)
    tests = []
    for suite in json.loads(raw)["rust-suites"].values():
        for name, case in suite["testcases"].items():
            if case["filter-match"]["status"] == "matches":
                tests.append((suite["binary-id"], name))
    return sorted(tests)


def plan(tests: list[tuple[str, str]], durations: dict[str, float],
         total: int) -> list[list[tuple[str, str, float]]]:
    """Deal tests out longest first to the least-loaded partition.

    Deterministic: the same tests and durations give every partition the same
    plan, and each test lands in exactly one partition.
    """
    weighted = sorted(((durations.get(duration_key(binary, name), DEFAULT_SECONDS), binary, name)
                       for binary, name in tests), key=lambda item: (-item[0], item[1], item[2]))
    loads = [0.0] * total
    shares: list[list[tuple[str, str, float]]] = [[] for _ in range(total)]
    for seconds, binary, name in weighted:
        lightest = loads.index(min(loads))
        loads[lightest] += seconds
        shares[lightest].append((binary, name, seconds))
    return shares


def filtersets(share: list[tuple[str, str, float]]) -> list[str]:
    """Filtersets whose union selects exactly this share's tests."""
    by_binary: dict[str, list[str]] = {}
    for binary, name, _ in share:
        by_binary.setdefault(binary, []).append(name)
    sets = []
    for binary, names in sorted(by_binary.items()):
        names.sort()
        prefix = f"binary_id(={binary}) & ("
        base = len(prefix.encode()) + 1  # the selector and the closing parenthesis
        chunk: list[str] = []
        size = base
        for name in names:
            term = f"test(={name})"
            if chunk and (len(chunk) == FILTER_CHUNK or size + len(term.encode()) > FILTER_BYTES):
                sets.append(prefix + " | ".join(chunk) + ")")
                chunk, size = [], base
            chunk.append(term)
            size += len(term.encode()) + 3
        if chunk:
            sets.append(prefix + " | ".join(chunk) + ")")
    return sets


def nextest_config(share: list[tuple[str, str, float]], base: str, junit: str | None = None) -> str:
    """The repository config, preceded by priorities that start long tests first.

    Overrides apply in file order, so these win over the repository's
    hand-set priorities for the tests they name.
    """
    slow = sorted(((seconds, binary, name) for binary, name, seconds in share if seconds >= MIN_PRIORITISED),
                  key=lambda item: (-item[0], item[1], item[2]))
    blocks = [f"[[profile.default.overrides]]\nfilter = 'binary_id(={binary}) & test(={name})'\n"
              f"priority = {max(1, 100 - rank)}\n\n" for rank, (_, binary, name) in enumerate(slow)]
    config = "".join(blocks) + base
    if junit:
        config += f"\n[profile.default.junit]\npath = {json.dumps(junit)}\n"
    return config


def junit_cases(path: Path) -> list[tuple[str, str, float]]:
    """(binary id, test name, seconds) of every test case in a nextest JUnit report."""
    root = ElementTree.parse(path).getroot()
    return [(suite.get("name", ""), case.get("name", ""), float(case.get("time", "0")))
            for suite in root.iter("testsuite") for case in suite.iter("testcase")]


def record_durations(junit_files: list[Path]) -> dict[str, float]:
    """The longest time each test took in these JUnit reports, if at least MIN_RECORDED."""
    durations: dict[str, float] = {}
    for path in junit_files:
        for binary, name, seconds in junit_cases(path):
            key = duration_key(binary, name)
            durations[key] = max(durations.get(key, 0.0), seconds)
    return {key: round(seconds, 1) for key, seconds in sorted(durations.items()) if seconds >= MIN_RECORDED}


def verify_ran(share: list[tuple[str, str, float]], junit: Path) -> None:
    """Fail unless the run reported exactly the tests this partition was dealt."""
    planned = {(binary, name) for binary, name, _ in share}
    ran = {(binary, name) for binary, name, _ in junit_cases(junit)}
    if planned != ran:
        missing, extra = sorted(planned - ran), sorted(ran - planned)
        raise ValueError(f"Partition ran {len(ran)} tests, planned {len(planned)}; "
                         f"not run: {missing[:5]}, unplanned: {extra[:5]}")


def run_partition(archive: Path, shard: int, total: int) -> None:
    shares = plan(list_tests(archive), load_durations(), total)
    loads = ", ".join(f"{sum(seconds for *_, seconds in share):.0f}s" for share in shares)
    share = shares[shard - 1]
    print(f"Partition {shard}/{total}: {len(share)} tests; estimated serial loads {loads}", flush=True)
    if not share:
        return
    temp = Path(os.environ.get("RUNNER_TEMP", ROOT / "target"))
    temp.mkdir(parents=True, exist_ok=True)
    config = temp / f"nextest-partition-{shard}.toml"
    config.write_text(nextest_config(share, NEXTEST_CONFIG.read_text(encoding="utf-8"), junit="junit.xml"),
                      encoding="utf-8")
    command = ["cargo", "nextest", "run", "--archive-file", str(archive), "--workspace-remap", str(ROOT),
               "--config-file", str(config), "--test-threads", os.environ.get("RUST_TEST_THREADS", "num-cpus")]
    print("+ " + " ".join(command) + f" -E <{len(share)} tests>", flush=True)
    junit = ROOT / "target" / "nextest" / "default" / "junit.xml"
    junit.unlink(missing_ok=True)
    subprocess.run([*command, *(arg for filterset in filtersets(share) for arg in ("-E", filterset))],
                   cwd=ROOT, check=True)
    verify_ran(share, junit)
    print(f"Partition {shard}/{total} ran each of its {len(share)} tests once.", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("command", choices=("archive", "run", "durations"))
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--group", choices=("all", *GROUPS), default="all",
                        help="archive: build only this group's packages")
    parser.add_argument("--shard", type=int, default=1)
    parser.add_argument("--total", type=int, default=1)
    parser.add_argument("--junit", type=Path, nargs="+", default=[],
                        help="durations: CI JUnit reports (every partition of one run)")
    args = parser.parse_args()
    if args.command == "durations":
        if not args.junit:
            raise ValueError("durations needs --junit reports")
        durations = record_durations(args.junit)
        DURATIONS.write_text(json.dumps(durations, indent=0, sort_keys=True) + "\n", encoding="utf-8")
        print(f"Recorded {len(durations)} tests of at least {MIN_RECORDED}s in {DURATIONS.relative_to(ROOT)}")
        return
    if args.archive is None:
        raise ValueError(f"{args.command} needs --archive")
    if args.command == "archive":
        remove_harnesses()
        packages = group_packages(workspace_packages(), args.group)
        harnesses, standalone = write_harnesses(packages)
        verify_discovered(harnesses, group_packages(workspace_packages(), args.group))
        print(f"Group {args.group}: {len(packages)} package(s); merged integration tests into "
              f"{len(harnesses)} harness binaries; {len(standalone)} target name(s) stay standalone: "
              f"{', '.join(standalone)}", flush=True)
        names = None if args.group == "all" else [package["name"] for package in packages]
        features = [] if names is None else group_feature_args(
            names, {package["name"] for package in workspace_packages()})
        if features:
            print("Unified with the workspace build: " + " ".join(features[1::2]), flush=True)
        run(["cargo", "nextest", "archive", *build_args(harnesses, standalone, names, features), "--timings",
             "--archive-file", str(args.archive)])
    else:
        if not 1 <= args.shard <= args.total:
            raise ValueError("Invalid native partition")
        run_partition(args.archive, args.shard, args.total)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
    except ValueError as error:
        sys.exit(str(error))
