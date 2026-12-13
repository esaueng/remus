"""Verify the coordinated Remus registry release without contacting a registry."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile

CRATES = {"remus-" + name for name in (
    "kernel math geometry topology algo blend check heal offset sketch "
    "operations io render wasm wasm-io"
).split()}
NPM = ("@esaueng/remus", "@esaueng/remus-io")
OUT = Path("target/registry")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def validate_versions(tag, packages):
    require(re.fullmatch(r"v20\d\d\.[1-9]\d*\.(0|[1-9]\d*)", tag), "invalid release tag")
    public = {p["name"]: p for p in packages if p["publish"] != []}
    require(public.keys() == CRATES, f"unexpected crate set: {public.keys() ^ CRATES}")
    for name, package in public.items():
        require(package["version"] == tag[1:], f"{name} version differs from {tag}")
        for dep in package["dependencies"]:
            if dep["name"] in CRATES and dep["kind"] != "dev":
                require(dep["req"] == "=" + tag[1:], f"{name}: unpinned {dep['name']}")


def verify_archive(path, prefix, npm_name=None, version=None):
    with tarfile.open(path) as archive:
        for notice in ("NOTICE", "LICENSE-APACHE"):
            require(archive.extractfile(prefix + "/" + notice).read() == Path(notice).read_bytes(),
                    f"{path}: incorrect {notice}")
        if npm_name:
            pkg = json.load(archive.extractfile("package/package.json"))
            require((pkg["name"], pkg["version"]) == (npm_name, version),
                    f"{path}: npm identity mismatch")
        else:
            entries = archive.getnames()
            if prefix.startswith("remus-wasm-") or prefix.startswith("remus-operations-"):
                for entry in entries:
                    if entry.startswith((prefix + "/examples/", prefix + "/benches/",
                                         prefix + "/tests/")) and entry.endswith(".rs"):
                        source = archive.extractfile(entry).read()
                        require(b"../../io/tests/" not in source, f"{entry}: sibling fixture")
                        if prefix.startswith("remus-operations-"):
                            require(b"remus_io::" not in source, f"{entry}: workspace-only dependency")
            require(not any(entry.endswith(".wasm") for entry in entries),
                    f"{path}: unexpected compiled WASM")


def collect(version, target=Path("target")):
    # cargo publish --workspace leaves its verified archives in tmp-crate,
    # distinct from outputs of cargo package or previous single-crate builds.
    artifacts = []
    for name in sorted(CRATES):
        stem = f"{name}-{version}"
        path = target / "package/tmp-crate" / (stem + ".crate")
        verify_archive(path, stem)
        artifacts.append(Path(shutil.copyfile(path, OUT / path.name)))
    for name in NPM:
        path = OUT / (name[1:].replace("/", "-") + f"-{version}.tgz")
        verify_archive(path, "package", name, version)
        artifacts.append(path)
    checksums = "".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n"
                        for p in artifacts)
    (OUT / "SHA256SUMS").write_text(checksums)
    print(checksums, end="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--require-tag", action="store_true")
    args = parser.parse_args()
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"]))
    validate_versions(args.tag, metadata["packages"])
    if args.require_tag:
        def commit(ref):
            return subprocess.check_output(["git", "rev-parse", "--verify", ref + "^{commit}"])
        require(commit("refs/tags/" + args.tag) == commit("HEAD"), "tag must point to HEAD")
    if args.collect:
        collect(args.tag[1:])


if __name__ == "__main__":
    main()
