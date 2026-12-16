#!/usr/bin/env python3
"""Let only the package bot change the committed WASM packages.

Consumers install `crates/wasm/pkg` and `crates/wasm-io/pkg` straight from
`main`, and a source rebuild cannot vouch for a PR that also controls the build
code it runs (SECURITY.md, Supply Chain). So only the package bot's refresh PRs,
which `publish.yml` builds from protected `main`, may change those directories.

This script and `.github/workflows/package-source.yml` always run from the
default branch (`pull_request_target` and `workflow_run`), never from PR or
merge-group code, and treat everything they read as data. The verdict is
published as the `package-source` check run by a GitHub App whose key lives in
an environment that PR and merge-group workflows cannot use, so requiring the
check with that App as its source makes it unforgeable by PR code.

- Merge queue (the boundary): `Package source request` runs on `merge_group`
  without credentials; its completion triggers the trusted run, which reads the
  queue commit's own diff against its single parent. That diff is exactly what
  the queued PR adds to `main` and cannot change after the fact. On refreshes
  the squash message records the publisher's head, which must still match the PR.
- Pull request (early feedback): checks the PR's file list for the event's head
  SHA, and publishes nothing when the PR head moved during the check.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import urllib.error
import urllib.request

PACKAGE_ROOTS = ("crates/wasm/pkg/", "crates/wasm-io/pkg/")
PACKAGE_BOT = "remus-package-bot[bot]"
REFRESH_BRANCH_PREFIX = "codex/wasm-refresh-"
CHECK_NAME = "package-source"
# The pull request files and commit APIs list at most this many files.
MAX_LISTED_FILES = 3000
QUEUE_BRANCH = re.compile(r"^(?:refs/heads/)?gh-readonly-queue/main/pr-([1-9][0-9]*)-[0-9a-f]{40}$")
SHA = re.compile(r"^[0-9a-f]{40}$")
API = "https://api.github.com"


class Stale(Exception):
    """The PR moved while it was being checked; a newer run owns the verdict."""


def changed_paths(files: list[dict]) -> list[str]:
    """Count both sides of renames when deciding whether a refresh is generated only."""
    paths = []
    for entry in files:
        paths.append(entry["filename"])
        if "previous_filename" in entry:
            paths.append(entry["previous_filename"])
    return paths


def is_package_bot_pr(pr: dict, repository: str) -> bool:
    head = pr.get("head") or {}
    ref = head.get("ref") or ""
    return (
        (pr.get("user") or {}).get("login") == PACKAGE_BOT
        and ((head.get("repo") or {}).get("full_name")) == repository
        and ref.startswith(REFRESH_BRANCH_PREFIX)
        and SHA.fullmatch(ref.removeprefix(REFRESH_BRANCH_PREFIX)) is not None
    )


def verdict(pr: dict, files: list[dict], repository: str, expected: int | None) -> tuple[bool, str]:
    """(passes, summary) for one change. `expected` is the file count, if known."""
    if len(files) >= MAX_LISTED_FILES or (expected is not None and (expected > MAX_LISTED_FILES or len(files) != expected)):
        return False, "Could not list every changed file; refusing to vouch for the packages."
    paths = changed_paths(files)
    touched = [path for path in paths if path.startswith(PACKAGE_ROOTS)]
    if (pr.get("user") or {}).get("login") == PACKAGE_BOT:
        if not is_package_bot_pr(pr, repository):
            return False, "The package bot must use this repository's refresh branch with a full source SHA."
        if not touched or len(touched) != len(paths):
            return False, "A package bot refresh must change generated package files only."
        return True, "Package-only refresh from the package bot. Check build integrity separately."
    if not touched:
        return True, "No committed package files change."
    shown = ", ".join(touched[:3]) + (" ..." if len(touched) > 3 else "")
    return False, f"Only the package bot may change committed packages: {shown}"


def package_tree_ids(repository: str, tree: str, token: str) -> dict[str, str] | None:
    """Read both package directory IDs, including unchanged files and modes."""
    if not SHA.fullmatch(tree):
        return None
    data, _ = request("GET", f"{API}/repos/{repository}/git/trees/{tree}?recursive=1", token)
    if data.get("truncated") is not False:
        return None
    roots = {root.rstrip("/") for root in PACKAGE_ROOTS}
    ids = {entry["path"]: entry["sha"] for entry in data["tree"]
           if entry["type"] == "tree" and entry["path"] in roots}
    return ids if ids.keys() == roots and all(SHA.fullmatch(oid) for oid in ids.values()) else None


def check_change(
    pr: dict, files: list[dict], repository: str, token: str, expected: int | None,
    *, refresh_record: str, queue_tree: str | None = None,
) -> tuple[bool, str]:
    """Check the refresh commit itself, never the synthetic merge or queue commit."""
    passed, summary = verdict(pr, files, repository, expected)
    if not passed or not is_package_bot_pr(pr, repository):
        return passed, summary
    head = pr["head"]
    if pr.get("commits") != 1 or not SHA.fullmatch(head["sha"]):
        return False, "Expected one package refresh commit."
    # The queue ref ends in a base SHA. Use the marker copied into the
    # immutable squash message, never the live PR body, for a queue verdict.
    markers = [line for line in refresh_record.splitlines() if line.startswith("WASM-Refresh-Head:")]
    if markers != [f"WASM-Refresh-Head: {head['sha']}"]:
        return False, "Expected exactly one WASM-Refresh-Head matching the refresh commit."
    source = head["ref"].removeprefix(REFRESH_BRANCH_PREFIX)
    commit, _ = request("GET", f"{API}/repos/{repository}/git/commits/{head['sha']}", token)
    if [parent["sha"] for parent in commit["parents"]] != [source]:
        return False, "Refresh parent differs from the source SHA in the branch name."
    if queue_tree is not None:
        # A marker alone is just text. Compare the complete generated output
        # while allowing unrelated changes on main since the source build.
        head_tree = commit["tree"]["sha"]
        if not SHA.fullmatch(head_tree) or not SHA.fullmatch(queue_tree):
            return False, "Missing refresh or queue tree identity."
        if head_tree != queue_tree:
            packages = package_tree_ids(repository, head_tree, token)
            if not packages or packages != package_tree_ids(repository, queue_tree, token):
                return False, "Could not match both queued package trees to the refresh head."
    return True, summary


def queued_pr_number(branch: str) -> int:
    match = QUEUE_BRANCH.match(branch or "")
    if not match:
        raise ValueError(f"unexpected merge queue branch: {branch!r}")
    return int(match.group(1))


def request(method: str, url: str, token: str, body: dict | None = None):
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(url, data=data, method=method)
    req.add_header("Accept", "application/vnd.github+json")
    req.add_header("Authorization", f"Bearer {token}")
    req.add_header("X-GitHub-Api-Version", "2022-11-28")
    with urllib.request.urlopen(req, timeout=30) as response:
        payload = response.read()
        return (json.loads(payload) if payload else None), response.headers.get("Link", "")


def next_link(link_header: str) -> str | None:
    for part in link_header.split(","):
        section = part.split(";")
        if len(section) > 1 and section[1].strip() == 'rel="next"':
            return section[0].strip().strip("<>")
    return None


def paged_files(url: str, token: str, key: str | None = None) -> list[dict]:
    """Every file from a paginated list (`key` selects it from an object page)."""
    files: list[dict] = []
    next_url: str | None = url
    while next_url:
        page, link = request("GET", next_url, token)
        files.extend(page[key] if key else page)
        next_url = next_link(link)
    return files


def check_pull_request(event: dict, repository: str, token: str) -> tuple[str, bool, str]:
    """Verdict for the head SHA named by a pull_request_target event."""
    number = int(event["pull_request"]["number"])
    sha = event["pull_request"]["head"]["sha"]
    if not SHA.match(sha):
        raise ValueError("unexpected head SHA")
    pr_url = f"{API}/repos/{repository}/pulls/{number}"
    before, _ = request("GET", pr_url, token)
    if before["head"]["sha"] != sha:
        raise Stale(sha)
    files = paged_files(f"{pr_url}/files?per_page=100", token)
    after, _ = request("GET", pr_url, token)
    # The file list belongs to this head and base only if neither moved meanwhile.
    if after["head"]["sha"] != sha or after["base"]["sha"] != before["base"]["sha"]:
        raise Stale(sha)
    passed, summary = check_change(
        after, files, repository, token, after.get("changed_files"), refresh_record=after.get("body") or "",
    )
    return sha, passed, summary


def check_merge_group(event: dict, repository: str, token: str) -> tuple[str, bool, str]:
    """Verdict for a queue commit, from its own diff against its single parent."""
    run = event["workflow_run"]
    if run.get("event") != "merge_group" or (run.get("head_repository") or {}).get("full_name") != repository:
        raise ValueError("not a merge group run of this repository")
    sha = run["head_sha"]
    if not SHA.match(sha):
        raise ValueError("unexpected head SHA")
    number = queued_pr_number(run.get("head_branch", ""))
    commit_url = f"{API}/repos/{repository}/commits/{sha}?per_page=100"
    commit, _ = request("GET", commit_url, token)
    if len(commit.get("parents") or []) != 1:
        return sha, False, "Queue commit is not a single squash commit; refusing to vouch for the packages."
    files = paged_files(commit_url, token, key="files")
    pr, _ = request("GET", f"{API}/repos/{repository}/pulls/{number}", token)
    passed, summary = check_change(
        pr, files, repository, token, None, refresh_record=commit.get("commit", {}).get("message", ""),
        queue_tree=commit.get("commit", {}).get("tree", {}).get("sha") or "",
    )
    return sha, passed, summary


def publish(repository: str, sha: str, token: str, passed: bool, summary: str) -> None:
    request(
        "POST",
        f"{API}/repos/{repository}/check-runs",
        token,
        {
            "name": CHECK_NAME,
            "head_sha": sha,
            "status": "completed",
            "conclusion": "success" if passed else "failure",
            "output": {"title": summary[:200], "summary": summary},
        },
    )


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--publish", action="store_true", help="publish the check run (CI only)")
    args = parser.parse_args(argv)

    token = os.environ["GH_TOKEN"]
    repository = os.environ["GITHUB_REPOSITORY"]
    event_name = os.environ["GITHUB_EVENT_NAME"]
    with open(os.environ["GITHUB_EVENT_PATH"], encoding="utf-8") as handle:
        event = json.load(handle)

    check = {"pull_request_target": check_pull_request, "workflow_run": check_merge_group}.get(event_name)
    if check is None:
        print(f"unsupported event: {event_name}", file=sys.stderr)
        return 1
    try:
        sha, passed, summary = check(event, repository, token)
    except Stale:
        print("The PR head or base moved during the check; the newer run publishes the verdict.")
        return 0
    except (OSError, KeyError, ValueError, TypeError, json.JSONDecodeError) as error:
        # Without a trustworthy SHA there is nothing to publish on: a missing
        # required check blocks the merge, which is the fail-closed outcome.
        print(f"Could not verify the package source: {type(error).__name__}: {error}", file=sys.stderr)
        return 1
    print(summary)
    if args.publish:
        publish(repository, sha, os.environ["CHECKS_TOKEN"], passed, summary)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
