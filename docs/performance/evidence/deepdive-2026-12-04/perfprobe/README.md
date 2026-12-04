# perfprobe: in-process sampling harness

The harness behind the sampled profiles in the
[deepdive kickoff](../../../deepdive-2026-12-04.md). `perf` and ptrace attach
are blocked on the host it ran on, so it samples itself with `pprof`
(`SIGPROF`, 997 Hz).

It is kept outside the Cargo workspace on purpose. `pprof` never enters the
kernel's dependency graph, and the workspace lints and checks do not apply
to it. [`main.rs`](main.rs) is the exact source used, with only the fixture
path made relative.

## Setup

Copy it under the checkout's `target/` (ignored by git, so build output stays
inside the worktree):

```bash
mkdir -p target/perfprobe/src
cp docs/performance/evidence/deepdive-2026-12-04/perfprobe/main.rs target/perfprobe/src/
cp rust-toolchain.toml target/perfprobe/
```

Then write `target/perfprobe/Cargo.toml`:

```toml
[package]
name = "perfprobe"
version = "0.0.0"
edition = "2024"
publish = false

[workspace]

[dependencies]
remus-math = { path = "../../crates/math" }
remus-topology = { path = "../../crates/topology" }
remus-check = { path = "../../crates/check", features = ["perf-counters"] }
remus-operations = { path = "../../crates/operations" }
remus-io = { path = "../../crates/io" }
remus-wasm = { path = "../../crates/wasm", default-features = false }
remus-algo = { path = "../../crates/algo" }
pprof = { version = "0.14", features = ["flamegraph"] }

# Mirrors the workspace profiles.
[profile.release]
codegen-units = 1
opt-level = 3
overflow-checks = true

[profile.profiling]
debug = true
inherits = "release"
lto = false
```

The overflow-check comparison (finding 7) added
`[profile.profiling.package.remus-math] overflow-checks = false` and built
into a separate target directory.

## Use

```bash
cd target/perfprobe
cargo build --profile profiling
./target/profiling/perfprobe holder_validate 10 out    # profile for 10 s
NOPROF=1 ./target/profiling/perfprobe holder_validate 10 out   # timing only
./target/profiling/perfprobe lines      # Gauss-line counters (perf-counters)
./target/profiling/perfprobe census     # NURBS face census of the holder
```

A profiled run writes `out/<workload>.svg` (a flame graph) and
`out/<workload>.txt` (self and inclusive tables). It prints first-run, min,
median and max wall times for the loop. Workloads: `holder_import`,
`holder_validate`, `holder_mass`, `holder_volume` (`solid_volume` at 0.01),
`holder_tess`, `holder_tess_fine`, `holder_move`, `holder_relations`,
`holder_recognize`, `holder_display_mesh`, `fuse_box_box`, `cut_box_cyl`,
`intersect_box_sphere`, `mesh_sphere_fine`, `multi_boolean`.

The edit workloads (`holder_move`, `holder_relations`, `holder_recognize`,
`holder_display_mesh`) call `fresh_caches()` before every iteration. It turns
the kernel's thread caches on as the WASM constructor does, then clears them.
The other workloads run with the native defaults, where the opt-in caches
are off. Every workload therefore measures cold-cache cost. That is not the
warm-session cost the maintained baseline's `*_warm` phases report.

Sampled leaf frames inside large inlined functions can be misattributed (see
finding 6). Confirm a hotspot with a counter or by perturbing it before you
act on it.
