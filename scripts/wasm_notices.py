"""Generate attribution for the locked dependencies of each public WASM bundle."""
import argparse
import json
from collections import defaultdict
from pathlib import Path
import subprocess
import sys

TARGET = "wasm32-unknown-unknown"


def license_files(expression):
    # LICENSE-APACHE is already shipped next to this inventory. Select Apache
    # when offered as a choice. Review new compound expressions explicitly.
    if expression == "(MIT OR Apache-2.0) AND Unicode-3.0":
        return "Apache-2.0 AND Unicode-3.0", ["LICENSE-UNICODE"]
    choices = (expression or "").split(" OR ")
    if "Apache-2.0" in choices and all(c in {"Apache-2.0", "MIT", "MIT-0", "Zlib", "0BSD",
                                            "CC0-1.0"} for c in choices):
        return "Apache-2.0", []
    if expression in ("MIT", "Unlicense OR MIT"):
        return "MIT", ["LICENSE-MIT", "LICENSE-MIT.md", "LICENSE", "LICENSE.md"]
    if expression == "Zlib":
        return "Zlib", ["LICENSE"]
    raise ValueError("Review dependency license before shipping: " + str(expression))


def attribution_text(folder, license_id, candidates):
    # Some crates put their own copyright lines inside the Apache text.
    # Retain the whole selected file, even when there is no separate NOTICE.
    if "Apache-2.0" in license_id:
        apache = next((folder / f for f in ("LICENSE-APACHE", "LICENSE-APACHE.md",
                                            "LICENSE_APACHE", "COPYING") if (folder / f).is_file()), None)
        if apache:
            yield apache.read_text(encoding="utf-8")
    if candidates:
        source = next((folder / f for f in candidates if (folder / f).is_file()), None)
        if not source:
            raise ValueError("Missing attribution for " + folder.name)
        yield source.read_text(encoding="utf-8")
    for notice in sorted(folder.glob("NOTICE*")):
        if notice.is_file():
            yield notice.read_text(encoding="utf-8")


def notices(package, *, kernel_io=False):
    if package not in ("remus-wasm", "remus-wasm-io"):
        raise ValueError("unknown WASM module")
    tree = ["cargo", "tree", "--locked", "--target", TARGET, "-p", package, "--prefix", "none",
            "--edges", "normal,no-proc-macro", "--format", "{p}"]
    if package == "remus-wasm" and not kernel_io:
        tree.append("--no-default-features")
    lines = subprocess.check_output(tree, text=True).splitlines()
    packages = json.loads(subprocess.check_output([
        "cargo", "metadata", "--locked", "--filter-platform", TARGET, "--format-version", "1"
    ]))["packages"]
    by_id = {(p["name"], "v" + p["version"]): p for p in packages}
    parts = ["Rust dependencies of " + package, "Apache-2.0 terms are in LICENSE-APACHE."]
    texts = defaultdict(list)
    for key in sorted({tuple(line.split()[:2]) for line in lines if line.strip()}):
        p = by_id[key]
        if p["source"] is None:
            continue
        folder = Path(p["manifest_path"]).parent
        license_id, candidates = license_files(p["license"])
        label = " ".join(key) + " (" + license_id + ")"
        parts.append(label)
        for text in attribution_text(folder, license_id, candidates):
            texts[text].append(label)
    for text, labels in texts.items():
        parts.extend([", ".join(labels), text])
    # Keep all upstream characters, including trailing spaces.
    result = "\n\n".join(parts)
    return result if result.endswith("\n") else result + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package")
    parser.add_argument("--kernel-io", action="store_true")
    args = parser.parse_args()
    sys.stdout.buffer.write(notices(args.package, kernel_io=args.kernel_io).encode())
