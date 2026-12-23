"""Plan a release against the public registries. Only --publish enables writes."""
import argparse
import base64
from graphlib import TopologicalSorter
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time
from urllib.error import HTTPError
from urllib.parse import quote
from urllib.request import Request, urlopen

from registry_release import CRATES, NPM, OUT, require, validate_versions

# https://crates.io/docs/rate-limits — allow for clock skew on a refill.
NEW_CRATE_BURST = 5
REFILL_SECONDS = 610


def crate_order(packages):
    # Cargo strips path-only dev dependencies from the published manifest.
    graph = TopologicalSorter()
    for package in sorted(packages, key=lambda p: p["name"]):
        if package["name"] in CRATES:
            graph.add(package["name"], *sorted(
                d["name"] for d in package["dependencies"] if d["name"] in CRATES
                and not (d["kind"] == "dev" and d["req"] == "*")
            ))
    return list(graph.static_order())


def archive(name, version):
    if name in NPM:
        return OUT / (name[1:].replace("/", "-") + f"-{version}.tgz")
    return OUT / f"{name}-{version}.crate"


def status(name, version):
    """Return new, update or verified. Ambiguous responses and conflicts abort."""
    npm = name in NPM
    url = ("https://registry.npmjs.org/" + quote(name, safe="@") if npm
           else "https://index.crates.io/re/mu/" + name)
    request = Request(url, headers={"User-Agent": "Remus release (github.com/esaueng/remus)",
                                    "Cache-Control": "no-cache"})
    try:
        with urlopen(request, timeout=30) as response:
            require(response.status == 200, f"{name}: incomplete registry response")
            body = response.read()
    except HTTPError as error:
        if error.code == 404:
            return "new"
        raise

    path = archive(name, version)
    if npm:
        package = json.loads(body)
        require(package["name"] == name and isinstance(package["versions"], dict),
                f"{name}: unexpected registry metadata")
        if version not in package["versions"]:
            return "update"
        entry = package["versions"][version]
        require(entry["name"] == name and entry["version"] == version and not entry.get("deprecated"),
                f"{name}: invalid or deprecated npm version")
        digest = base64.b64encode(hashlib.sha512(path.read_bytes()).digest()).decode()
        matches = entry["dist"]["integrity"] == "sha512-" + digest
        attestations = entry["dist"].get("attestations", {})
        require(attestations.get("url") and attestations.get("provenance", {}).get("predicateType")
                == "https://slsa.dev/provenance/v1", f"{name}: missing npm provenance")
    else:
        entries = [json.loads(line) for line in body.splitlines()]
        require(entries and all(row["name"] == name for row in entries),
                f"{name}: unexpected registry metadata")
        found = [row for row in entries if row["vers"] == version]
        if not found:
            return "update"
        require(len(found) == 1 and found[0]["yanked"] is False, f"{name}: duplicate or yanked")
        matches = found[0]["cksum"] == hashlib.sha256(path.read_bytes()).hexdigest()
    require(matches, f"{name} {version}: registry checksum differs from reviewed archive")
    return "verified"


def upload(name, version):
    path = archive(name, version)
    if name in NPM:
        subprocess.run(["npm", "publish", str(path), "--ignore-scripts", "--provenance",
                        "--access", "public"], check=True)
    else:
        command = ["cargo", "publish", "--package", name, "--locked", "--registry", "crates-io"]
        subprocess.run(command + ["--dry-run"], check=True)
        fresh = Path("target/package/tmp-crate") / path.name
        require(fresh.read_bytes() == path.read_bytes(), f"{name}: Cargo archive changed")
        for attempt in range(3):
            result = subprocess.run(command, capture_output=True, text=True)
            if not result.returncode:
                break
            # Avoid forwarding authenticated command output to the public log.
            throttled = re.search(r"\b(?:(?:got|status) 429|429 Too Many Requests)\b", result.stderr, re.I)
            if not throttled or attempt == 2:
                raise RuntimeError(f"{name}: Cargo publish failed, inspect registry before resuming")
            print(f"{name}: crates.io rate limit, waiting for a refill", flush=True)
            time.sleep(REFILL_SECONDS)
            if status(name, version) == "verified":
                return

    # Wait for the public index before starting a dependent package. A slow
    # index is not evidence of a failed upload, so never retry on visibility.
    for attempt in range(13):
        if attempt:
            time.sleep(10)
        if status(name, version) == "verified":
            return
    raise RuntimeError(f"{name}: upload not visible yet, inspect registry before resuming")


def release(crates, version, publish):
    states = {}
    for name in [*crates, *NPM]:
        require(archive(name, version).is_file(), f"{name}: missing release archive")
        states[name] = status(name, version)
        print(f"{name} {version}: {states[name]}", flush=True)
    if publish is None:
        return
    if publish == "npm":
        require(all(states[name] == "verified" for name in crates), "incomplete Rust release")
    # On a partial first release, assume prior uploads consumed burst slots.
    new_count = sum(states[name] == "verified" for name in crates)
    for name in crates if publish == "crates" else NPM:
        if states[name] == "verified":
            continue
        if name in CRATES and states[name] == "new":
            if new_count >= NEW_CRATE_BURST:
                print(f"{name}: waiting for new-crate quota", flush=True)
                time.sleep(REFILL_SECONDS)
            new_count += 1
        # The initial inventory may be hours old by now.
        if status(name, version) != "verified":
            print(f"Publishing {name} {version}", flush=True)
            upload(name, version)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("--publish", choices=("crates", "npm"))
    args = parser.parse_args()
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"]))
    validate_versions(args.tag, metadata["packages"])
    release(crate_order(metadata["packages"]), args.tag[1:], args.publish)


if __name__ == "__main__":
    main()
