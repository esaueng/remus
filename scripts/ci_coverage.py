#!/usr/bin/env python3
"""Bind coverage profiles to their source/archive and require complete partitions."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile


PARTITION_PROFILE = "partition.profdata"


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def identities(inventory):
    return sorted(f"{binary}\0{name}" for binary, suite in inventory["rust-suites"].items()
                  for name, case in suite["testcases"].items()
                  if not case["ignored"] and case["filter-match"]["status"] == "matches")


def merge_profiles(inputs, output):
    # Use the LLVM version that wrote the instrumented counters, as cargo-llvm-cov does.
    libdir = subprocess.check_output(["rustc", "--print", "target-libdir"], text=True).strip()
    llvm_profdata = Path(libdir).parent / "bin" / "llvm-profdata"
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8") as paths:
        paths.writelines(f"{path}\n" for path in inputs)
        paths.flush()
        subprocess.run([llvm_profdata, "merge", "-sparse", "-failure-mode=any",
                        "-f", paths.name, "-o", output], check=True)
    print(f"Merged {len(inputs)} profiles into {output.name} ({output.stat().st_size} bytes)")


def record(directory, profiles, inventory, source, archive, shard, total):
    tests = identities(inventory)
    files = sorted(profiles.glob("*.profraw"))
    if not tests or not files or not 1 <= shard <= total:
        raise ValueError("Coverage partition has no tests/profiles or an invalid index")
    directory.mkdir(parents=True, exist_ok=False)
    profile = directory / PARTITION_PROFILE
    print(f"Partition {shard} raw profiles: {sum(path.stat().st_size for path in files)} bytes")
    merge_profiles(files, profile)
    receipt = {"schema": 2, "source": source, "archive": digest(archive),
               "shard": shard, "total": total, "tests": tests, "profile": digest(profile)}
    (directory / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


def verify(directories, inventory, source, archive, total):
    if len(directories) != total:
        raise ValueError("Missing coverage partition")
    seen_shards, seen_tests = set(), set()
    expected = set(identities(inventory))
    archive_digest = digest(archive)
    verified = []
    for directory in directories:
        receipt = json.loads((directory / "receipt.json").read_text())
        if set(receipt) != {"schema", "source", "archive", "shard", "total", "tests", "profile"}:
            raise ValueError("Malformed coverage receipt")
        shard = receipt["shard"]
        if (type(receipt["schema"]) is not int or receipt["schema"] != 2
                or type(shard) is not int or not 1 <= shard <= total or shard in seen_shards
                or type(receipt["total"]) is not int or receipt["total"] != total
                or receipt["source"] != source or receipt["archive"] != archive_digest):
            raise ValueError("Coverage source, archive or partition does not match")
        tests = receipt["tests"]
        if not isinstance(tests, list) or not tests or len(set(tests)) != len(tests) or seen_tests.intersection(tests):
            raise ValueError("Duplicate or empty coverage test partition")
        seen_tests.update(tests)
        seen_shards.add(shard)
        profile = directory / PARTITION_PROFILE
        if profile.is_symlink() or not profile.is_file() or digest(profile) != receipt["profile"]:
            raise ValueError("Invalid coverage profile content")
        verified.append(profile)
    if seen_tests != expected:
        raise ValueError("Coverage partitions do not equal the complete runnable suite")
    return verified


def merge(directory, artifacts, inventory, source, archive, total, workspace_name):
    output = directory / f"{workspace_name}.profdata"
    if output.exists() or any(directory.glob("*.profraw")):
        raise ValueError("Refusing to merge into stale coverage profiles")
    profiles = verify(sorted(p for p in artifacts.iterdir() if p.is_dir()),
                      inventory, source, archive, total)
    directory.mkdir(parents=True, exist_ok=True)
    merge_profiles(profiles, output)
    print(f"Verified {total} partitions covering {len(identities(inventory))} tests")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("record", "merge"))
    parser.add_argument("--inventory", required=True, type=Path)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--profiles", required=True, type=Path)
    parser.add_argument("--artifacts", required=True, type=Path)
    parser.add_argument("--shard", type=int)
    parser.add_argument("--total", type=int, required=True)
    args = parser.parse_args()
    source = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    inventory = json.loads(args.inventory.read_text())
    if args.command == "record":
        record(args.artifacts, args.profiles, inventory, source, args.archive, args.shard, args.total)
    else:
        # With no raw profiles, cargo-llvm-cov report reads <workspace-directory>.profdata.
        merge(args.profiles, args.artifacts, inventory, source, args.archive, args.total, Path.cwd().name)


if __name__ == "__main__":
    main()
