#!/usr/bin/env python3
"""Run the STEP solid check and repair on wasm32, and report what they weigh.

`remus-io` is compiled from Rust for the browser by programs of their own, so
`check_step_solids` and `repair_step_solids` must build for
wasm32-unknown-unknown and answer there as they do natively. This builds small
temporary modules that export one of them each, runs them in Node.js, and
prints the size of each. It fails where an answer differs, and where the
module with the check alone carries the exact integration of volumes, which
only `StepCheckOptions::with_exact_volumes` may bring in. Names of modules as
arguments build those instead; see `MODULES`.

No package of this repository is built or changed. Requires Python 3.11+, the
repository Rust toolchain with wasm32-unknown-unknown, and Node.js.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

# What each module exports. `read` is what a program that shows STEP files has
# anyway, the reader and the triangles, and the two after it tell what the
# check and the repair add to that.
MODULES = {
    "check": ("check",),
    "check+repair": ("check", "repair"),
    "check+exact": ("check", "exact"),
    "read": ("read",),
    "read+check": ("read", "check"),
    "read+check+repair": ("read", "check", "repair"),
}
FEATURES = ("read", "check", "exact", "repair")

# A symbol of the exact integration, which the check alone must not carry.
INTEGRATION = b"integrate_face"

SOURCE = r"""
use std::fmt::Write as _;

#[unsafe(no_mangle)]
pub extern "C" fn reserve(length: usize) -> *mut u8 {
    Box::leak(vec![0u8; length].into_boxed_slice()).as_mut_ptr()
}

fn hand_out(answer: String) -> *const u8 {
    let mut bytes = (answer.len() as u32).to_le_bytes().to_vec();
    bytes.extend(answer.into_bytes());
    Box::leak(bytes.into_boxed_slice()).as_ptr()
}

macro_rules! export {
    ($name:ident, $run:ident) => {
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name(at: *const u8, length: usize) -> *const u8 {
            let mut out = String::new();
            $run(unsafe { std::slice::from_raw_parts(at, length) }, &mut out);
            hand_out(out)
        }
    };
}
#[cfg(feature = "read")]
export!(read, run_read);
#[cfg(feature = "check")]
export!(check, run_check);
#[cfg(feature = "repair")]
export!(repair, run_repair);

#[cfg(feature = "read")]
fn run_read(bytes: &[u8], out: &mut String) {
    use remus_operations::{measure::solid_bounding_box, tessellate};
    let mut topo = remus_topology::Topology::new();
    let text = std::str::from_utf8(bytes).unwrap_or_default();
    let read = remus_io::step::read_step_structure_with_limits(
        text, &mut topo, remus_io::ImportLimits::default(),
    );
    let mut triangles = 0;
    for &solid in read.iter().flat_map(|read| &read.solids) {
        let size = solid_bounding_box(&topo, solid).map_or(1.0, |found| found.max.x());
        triangles += tessellate::tessellate_solid_grouped_with_tolerance(
            &topo, solid, size / 500.0, 0.5,
        )
        .map_or(0, |(mesh, _)| mesh.indices.len() / 3);
    }
    let _ = write!(out, "{triangles}");
}

#[cfg(feature = "check")]
fn run_check(bytes: &[u8], out: &mut String) {
    let options = remus_io::step::StepCheckOptions::default();
    #[cfg(feature = "exact")]
    let options = options.with_exact_volumes();
    let check = remus_io::step::check_step_solids(bytes, &options);
    let _ = write!(
        out,
        "{:?} faces {} loose {} open {} unread {} volume {:.3}",
        check.outcome, check.faces, check.loose_faces, check.open_edges,
        check.unread_faces.len(), check.volume_mm3,
    );
}

#[cfg(feature = "repair")]
fn run_repair(bytes: &[u8], out: &mut String) {
    let options = remus_io::step::StepRepairOptions::default();
    match remus_io::step::repair_step_solids(bytes, &options) {
        Ok(repair) => {
            let report = repair.report;
            let _ = write!(
                out,
                "{:?} new {} faces {} guess {} volume {:.3}",
                report.method, report.new_faces, report.after.faces,
                report.is_guess(), report.after.volume_mm3,
            );
        }
        Err(error) => {
            let _ = write!(out, "{:?}", error.refusal);
        }
    }
}
"""

HOST = r"""
const fs = require('node:fs');
const [modulePath, name, ...files] = process.argv.slice(1);
const compiled = new WebAssembly.Module(fs.readFileSync(modulePath));
// Dependencies declare some of the host's functions. None may be called.
const imports = {};
for (const { module, name } of WebAssembly.Module.imports(compiled)) {
  (imports[module] ??= {})[name] = () => { throw new Error(`${module}.${name} was called`); };
}
const answers = files.map((file) => {
  const { memory, reserve, [name]: answer } = new WebAssembly.Instance(compiled, imports).exports;
  const bytes = fs.readFileSync(file);
  const at = reserve(bytes.length);
  new Uint8Array(memory.buffer).set(bytes, at);
  const result = answer(at, bytes.length);
  const length = new DataView(memory.buffer).getUint32(result, true);
  return new TextDecoder().decode(new Uint8Array(memory.buffer, result + 4, length));
});
console.log(JSON.stringify(answers));
"""


def step_box(missing: set[str] = frozenset(), dangling: str | None = None) -> str:
    """A box of 12 x 10 x 8 with edges of its own on each side.

    Sides in `missing` are not in the file; the plane of `dangling` is not,
    though its face is.
    """
    lines: list[str] = []

    def add(text: str) -> int:
        lines.append(text)
        return len(lines)

    millimetre = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    radian = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
    steradian = add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")
    context = add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)"
        f"GLOBAL_UNIT_ASSIGNED_CONTEXT((#{millimetre},#{radian},#{steradian}))"
        "REPRESENTATION_CONTEXT('',''))"
    )

    def triple(kind: str, values: tuple[float, ...]) -> int:
        return add(f"{kind}('',({','.join(f'{float(v)}' for v in values)}))")

    points: dict[tuple[float, ...], int] = {}
    edges: dict[tuple[tuple[float, ...], tuple[float, ...]], int] = {}

    def vertex(at: tuple[float, ...]) -> int:
        if at not in points:
            points[at] = add(f"VERTEX_POINT('',#{triple('CARTESIAN_POINT', at)})")
        return points[at]

    x, y, z = 12.0, 10.0, 8.0
    sides = {
        "bottom": ((0, 0, -1), [(0, 0, 0), (0, y, 0), (x, y, 0), (x, 0, 0)]),
        "top": ((0, 0, 1), [(0, 0, z), (x, 0, z), (x, y, z), (0, y, z)]),
        "front": ((0, -1, 0), [(0, 0, 0), (x, 0, 0), (x, 0, z), (0, 0, z)]),
        "back": ((0, 1, 0), [(0, y, 0), (0, y, z), (x, y, z), (x, y, 0)]),
        "left": ((-1, 0, 0), [(0, 0, 0), (0, 0, z), (0, y, z), (0, y, 0)]),
        "right": ((1, 0, 0), [(x, 0, 0), (x, y, 0), (x, y, z), (x, 0, z)]),
    }
    faces = []
    for name, (normal, corners) in sides.items():
        if name in missing:
            continue
        uses = []
        for start, end in zip(corners, corners[1:] + corners[:1]):
            low, high = sorted((start, end))
            if (low, high) not in edges:
                way = tuple(b - a for a, b in zip(low, high))
                length = sum(abs(v) for v in way)
                direction = triple("DIRECTION", tuple(v / length for v in way))
                vector = add(f"VECTOR('',#{direction},1.)")
                line = add(f"LINE('',#{triple('CARTESIAN_POINT', low)},#{vector})")
                edges[low, high] = add(
                    f"EDGE_CURVE('',#{vertex(low)},#{vertex(high)},#{line},.T.)"
                )
            sense = ".T." if start == low else ".F."
            uses.append(add(f"ORIENTED_EDGE('',*,*,#{edges[low, high]},{sense})"))
        loop = add(f"EDGE_LOOP('',({','.join(f'#{use}' for use in uses)}))")
        bound = add(f"FACE_OUTER_BOUND('',#{loop},.T.)")
        across = (0, 1, 0) if normal[0] else (1, 0, 0)
        axes = add(
            f"AXIS2_PLACEMENT_3D('',#{triple('CARTESIAN_POINT', corners[0])},"
            f"#{triple('DIRECTION', normal)},#{triple('DIRECTION', across)})"
        )
        plane = 9999 if name == dangling else add(f"PLANE('',#{axes})")
        faces.append(add(f"ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
    listed = ",".join(f"#{face}" for face in faces)
    shell = add(f"CLOSED_SHELL('',({listed}))")
    solid = add(f"MANIFOLD_SOLID_BREP('',#{shell})")
    add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})")
    data = "\n".join(f"#{index}={text};" for index, text in enumerate(lines, 1))
    return (
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n"
        "FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n"
        f"ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    )


OPEN = "loose 5 open 4"
WHOLE = "ClosedSolids faces 6 loose 0 open 0 unread 0 volume 960.000"

# File, answer of the check, answer of the repair.
CASES = {
    "whole": (step_box(), WHOLE, "Healed new 0 faces 6 guess false volume 960.000"),
    "open": (
        step_box({"top"}),
        f"NoSolid faces 5 {OPEN} unread 0 volume 0.000",
        "HealedAndCapped new 1 faces 6 guess false volume 960.000",
    ),
    "two-open": (
        step_box({"top", "bottom"}),
        "NoSolid faces 4 loose 4 open 8 unread 0 volume 0.000",
        "HealedAndCapped new 2 faces 6 guess true volume 960.000",
    ),
    "dangling": (
        step_box(dangling="top"),
        f"NoSolid faces 5 {OPEN} unread 1 volume 0.000",
        "HealedAndCapped new 1 faces 6 guess true volume 960.000",
    ),
    "cut-off": (step_box()[:4000], "Unreadable(Damaged", "Unreadable(Damaged"),
}


def build(name: str, target: Path, work: Path) -> Path:
    package = "step-solids-" + name.replace("+", "-")
    harness = work / package
    (harness / "src").mkdir(parents=True)
    (harness / "src/lib.rs").write_text(SOURCE)
    crates = {
        crate: json.dumps(str(REPO / "crates" / crate))
        for crate in ("io", "operations", "topology")
    }
    features = "".join(f"{feature}=[]\n" for feature in FEATURES)
    (harness / "Cargo.toml").write_text(
        f'[package]\nname="{package}"\nversion="0.0.0"\nedition="2024"\n'
        '[lib]\ncrate-type=["cdylib"]\n'
        f"[features]\n{features}"
        "[dependencies]\n"
        + "".join(f"remus-{crate}={{path={path}}}\n" for crate, path in crates.items())
        # As a program for the browser is built. Names are kept to tell what
        # the module carries, and are left out of the size.
        + '[profile.release]\nopt-level=3\nlto="fat"\ncodegen-units=1\npanic="abort"\n'
    )
    shutil.copyfile(REPO / "Cargo.lock", harness / "Cargo.lock")
    subprocess.run(
        ["cargo", "build", "--release", "--features", ",".join(MODULES[name]),
         "--manifest-path", str(harness / "Cargo.toml"),
         "--target", "wasm32-unknown-unknown"],
        cwd=REPO, check=True, env=dict(os.environ, CARGO_TARGET_DIR=str(target)),
    )
    module = package.replace("-", "_") + ".wasm"
    return target / "wasm32-unknown-unknown/release" / module


def split_names(module: bytes) -> tuple[int, bytes]:
    """The size without custom sections, and the section of names."""
    at, size, names = 8, 8, b""
    while at < len(module):
        start, kind = at, module[at]
        length, shift = 0, 0
        at += 1
        while True:
            byte = module[at]
            at += 1
            length |= (byte & 0x7F) << shift
            shift += 7
            if byte < 0x80:
                break
        body = module[at:at + length]
        at += length
        if kind != 0:
            size += at - start
        elif body[1:1 + body[0]] == b"name":
            names = body
    return size, names


def main() -> int:
    names = sys.argv[1:] or ["check", "check+repair"]
    if unknown := [name for name in names if name not in MODULES]:
        print(f"no module {unknown[0]}: one of {', '.join(MODULES)}", file=sys.stderr)
        return 2
    failures = []
    # A build directory of its own under the repository's, so a second run is
    # quick and nothing is left elsewhere.
    target = REPO / "target" / "step-solids-wasm"
    with tempfile.TemporaryDirectory(prefix="remus-step-solids-wasm-") as temporary:
        work = Path(temporary)
        files = []
        for case, (text, _, _) in CASES.items():
            path = work / f"{case}.step"
            path.write_text(text)
            files.append(str(path))
        for name in names:
            module = build(name, target, work)
            size, symbols = split_names(module.read_bytes())
            print(f"{name}: {size} bytes")
            if not symbols:
                failures.append(f"{name}: the module names no functions")
            if name == "check" and INTEGRATION in symbols:
                failures.append("check: the module carries the exact integration of volumes")
            for at, export in enumerate(("check", "repair")):
                if export not in MODULES[name]:
                    continue
                answers = json.loads(subprocess.run(
                    ["node", "-e", HOST, str(module), export, *files],
                    check=True, capture_output=True, text=True,
                ).stdout)
                for (case, (_, *expected)), answer in zip(CASES.items(), answers, strict=True):
                    if not answer.startswith(expected[at]):
                        failures.append(f"{name}, {case}: {answer!r}, not {expected[at]!r}")
    for failure in failures:
        print(f"error: {failure}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
