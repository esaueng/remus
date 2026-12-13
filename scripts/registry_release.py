"""Verify the coordinated Remus registry release without contacting a registry."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

from wasm_notices import notices

CRATES = {"remus-" + name for name in (
    "kernel math geometry topology algo blend check heal offset sketch "
    "operations io render wasm wasm-io"
).split()}
NPM = ("@esaueng/remus", "@esaueng/remus-io")
OUT = Path("target/registry")
RUST_METADATA = {"Cargo.toml", "Cargo.toml.orig", "Cargo.lock", ".cargo_vcs_info.json",
                 "README.md", "LICENSE-APACHE", "NOTICE"}
RUST_EXTRAS = {
    "remus-kernel": {"examples/bracket.rs", "examples/browser_parity.rs"},
    "remus-wasm": {"examples/w9-native.rs"},
    "remus-render": {"shaders/edge.wgsl", "shaders/mesh.wgsl", "shaders/quadric_mesh.wgsl"},
}
HOME_PATH = re.compile(rb"/(?:Users|home)/[^/\s]+/|[A-Za-z]:[\\/]+Users[\\/]+", re.I)
EMAIL = re.compile(rb"[\w.+-]{1,64}@[\w.-]+\.[A-Za-z]{2,}")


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
    crate = prefix.rsplit("-", 1)[0]
    stem = "remus_wasm_io" if npm_name == "@esaueng/remus-io" else "remus_wasm"
    npm_files = {"package.json", "LICENSE-APACHE", "NOTICE", "THIRD-PARTY-NOTICES.txt",
                 stem + ".js", stem + ".d.ts",
                 stem + "_bg.js", stem + "_bg.wasm", stem + "_node.cjs"}
    seen = set()
    with tarfile.open(path) as archive:
        for entry in archive:
            root, _, name = entry.name.partition("/")
            require(entry.isfile() and root == prefix and name not in seen
                    and all(part not in ("", ".", "..") for part in name.split("/")),
                    f"{path}: invalid or duplicate archive entry")
            seen.add(name)
            if npm_name:
                allowed = name in npm_files
            else:
                source = (re.fullmatch(r"src/(?:[\w-]+/)*[\w-]+\.rs", name)
                          and "/tests/" not in name
                          and not name.endswith(("/tests.rs", "_tests.rs", "_fixtures.rs")))
                allowed = name in RUST_METADATA or name in RUST_EXTRAS.get(crate, ()) or source
            require(allowed, f"{path}: unexpected file in release archive")
            payload = archive.extractfile(entry).read()
            require(not HOME_PATH.search(payload), f"{path}: local home path in package")
            require(not EMAIL.search(payload), f"{path}: email address requires review")
            if name.endswith(".wasm"):
                require(payload.startswith(b"\0asm"), f"{path}: invalid WASM")
            else:
                require(b"\0" not in payload, f"{path}: unexpected binary data")
                payload.decode("utf-8")
        require({"NOTICE", "LICENSE-APACHE"} <= seen, f"{path}: missing license or notice")
        for notice in ("NOTICE", "LICENSE-APACHE"):
            require(archive.extractfile(prefix + "/" + notice).read() == Path(notice).read_bytes(),
                    f"{path}: incorrect {notice}")
        if npm_name:
            require(seen == npm_files, f"{path}: incomplete npm archive")
            module = "remus-wasm-io" if npm_name == "@esaueng/remus-io" else "remus-wasm"
            require(archive.extractfile("package/THIRD-PARTY-NOTICES.txt").read() ==
                    notices(module).encode(), f"{path}: dependency notices differ")
            pkg = json.load(archive.extractfile("package/package.json"))
            require((pkg["name"], pkg["version"]) == (npm_name, version),
                    f"{path}: npm identity mismatch")
            require(pkg.get("license") == "Apache-2.0" and not pkg.get("scripts"),
                    f"{path}: unexpected npm license or lifecycle scripts")
        elif version:
            import tomllib
            require({"Cargo.toml", "src/lib.rs", "README.md"} | RUST_EXTRAS.get(crate, set()) <= seen,
                    f"{path}: missing crate inputs")
            pkg = tomllib.load(archive.extractfile(prefix + "/Cargo.toml"))["package"]
            require((pkg["name"], pkg["version"], pkg.get("license")) ==
                    (crate, version, "Apache-2.0"), f"{path}: unexpected crate identity or license")


def scan_contents(artifacts):
    # Only the release runner's temporary directory receives uncompressed bytes.
    # Use generated names and scan printable WASM strings as text as well.
    with tempfile.TemporaryDirectory() as tmp:
        count = 0
        for path in artifacts:
            with tarfile.open(path) as archive:
                for entry in archive:
                    data = archive.extractfile(entry).read()
                    if entry.name.endswith(".wasm"):
                        data = b"\n".join(re.findall(rb"[ -~]{6,}", data))
                    (Path(tmp) / f"{count}.txt").write_bytes(data)
                    count += 1
        subprocess.run(["gitleaks", "dir", "--redact=100", "--no-banner", tmp], check=True)
        print(f"Checked {count} files in {len(artifacts)} archives.")


def collect(version, target=Path("target")):
    # cargo publish --workspace leaves its verified archives in tmp-crate,
    # distinct from outputs of cargo package or previous single-crate builds.
    (OUT / "SHA256SUMS").unlink(missing_ok=True)
    artifacts = []
    for name in sorted(CRATES):
        stem = f"{name}-{version}"
        path = target / "package/tmp-crate" / (stem + ".crate")
        verify_archive(path, stem, version=version)
        artifacts.append(Path(shutil.copyfile(path, OUT / path.name)))
    for name in NPM:
        path = OUT / (name[1:].replace("/", "-") + f"-{version}.tgz")
        verify_archive(path, "package", name, version)
        artifacts.append(path)
    require(set(OUT.iterdir()) <= set(artifacts) | {OUT / "SHA256SUMS"},
            "unexpected files in registry output directory")
    scan_contents(artifacts)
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
