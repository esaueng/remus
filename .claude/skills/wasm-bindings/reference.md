# wasm-bindings reference

Deep detail backing SKILL.md. Everything here is verified against the repo; re-verify with the given rg patterns if a symbol has moved.

## 1. cargo xtask wasm-build (the release-grade package)

`xtask` is aliased in `.cargo/config.toml` (`xtask = "run --manifest-path xtask/Cargo.toml --"`) and is intentionally not a workspace member. Source: `xtask/src/main.rs`, `xtask/src/wasm.rs`.

`cargo xtask wasm-build [--no-simd] [--kernel-io]` builds two packages, described by the `PackageSpec` constants `KERNEL` and `TRANSLATORS` in `xtask/src/wasm.rs`:

1. `check_tools`: requires `wasm-pack`. If a local `wasm-bindgen-cli` is installed it must equal the `WASM_BINDGEN_VERSION` constant, which must match the workspace `Cargo.toml` pin. `check_versions_match` then refuses to build if `crates/wasm` and `crates/wasm-io` declare different versions: the two packages ship in lockstep. `test_size_policy` runs the boundary tests of the size policy and the per-PR size gate (`node --test scripts/test-wasm-size-policy.mjs scripts/test-wasm-size-gate.mjs`) before any module is measured.
2. Per package, `build_both_targets`: two wasm-pack builds with `RUSTFLAGS="-Dwarnings"` (plus `-C target-feature=+simd128` unless `--no-simd`): `--target bundler --out-dir pkg` (wasm-opt with the flags from the crate's `Cargo.toml`, `-Oz --enable-simd`) and `--target nodejs --out-dir pkg-node --no-opt`. The kernel build passes `--no-default-features` so the format translators stay out of it; `--kernel-io` drops that and produces the pre-split single module.
3. Per package, `merge_packages`: copies `pkg-node/<stem>.js` into `pkg/` as `<stem>_node.cjs` (renamed to `.cjs` because the bundler package.json has `"type": "module"`), patches `pkg/package.json` (`name`, `main`, `module`, an `exports` map with node/import/default conditions, `files`), then deletes `pkg-node/`.
4. Per package, `validate_output`: required files exist, `.wasm` size inside the package's `SizeBudget` (kernel: at least 500 KB, then the shared `scripts/wasm-size-policy.mjs` raw/gzip/Brotli policy; translators: 500 KB to 10 MiB raw, no review band), the `.d.ts` exports the package's class (`RemusKernel` / `RemusIo`) with at least `min_methods` methods, and package.json fields.
5. Once both exist: `node scripts/test-wasm-smoke.mjs` and `node scripts/test-wasm-tarball-consumer.mjs`, which load the pair together.

Output lands in `crates/wasm/pkg/` and `crates/wasm-io/pkg/`, each git-ignored by wasm-pack's own generated `.gitignore` (the refresh workflow force-adds them).

`cargo xtask wasm-publish [--dry-run]` runs the same pipeline, then `npm publish --provenance --access public` for the kernel package only. It requires a `TAG_NAME` env var matching the `package.json` version.

### Which build for which purpose

| Purpose | Build | Entry file |
|---|---|---|
| Node / vitest, quick iteration | `wasm-pack build crates/wasm --target nodejs --release` (add `-- --no-default-features` to match the shipped kernel; `wasm-pack build crates/wasm-io --target nodejs --release` for the translators) | `crates/wasm/pkg/remus_wasm.js` (CJS despite the name) |
| Published packages, smoke test, overlay into a real app | `cargo xtask wasm-build` | `crates/wasm/pkg/remus_wasm_node.cjs` + `crates/wasm-io/pkg/remus_wasm_io_node.cjs` (node), `remus_wasm.js` / `remus_wasm_io.js` (bundler ESM) |
| Browsers via a bundler | the same xtask package; the bundler resolves the `import` condition | `remus_wasm.js` |

Never `--target web` for node: its init path uses `fetch()`. The bundler ESM entry also fails under vitest because Vite resolves the `import` exports condition to an entry that uses the unsupported WASM ESM integration proposal (see the comment in `$BREPJS/vitest.config.ts`). Node and vitest must get the CJS entry.

## 2. Running a local kernel build inside a JS consumer

### Cheap path: vitest resolve.alias (preferred, no npm install)

brepjs maps `'remus-wasm'` to `resolve(__dirname, 'node_modules/remus-wasm/remus_wasm_node.cjs')` in `vitest.config.ts`, `vitest.bench.config.ts`, and `vitest.stress.config.ts`. To test a local kernel:

```bash
wasm-pack build crates/wasm --target nodejs --release
```

Then temporarily change the alias target to `$REMUS/crates/wasm/pkg/remus_wasm.js` (plain nodejs build; only the xtask merge renames the entry to `.cjs`). Run the tests or bench, then revert the alias. This sidesteps npm install and the lockfile and lint-config churn that comes with it.

### Full overlay: pnpm + Vite consumers (e.g. gridfinity-layout-tool)

pnpm resolves through its `.pnpm` store, so `node_modules/remus-wasm/` is a link-like copy of `node_modules/.pnpm/remus-wasm@<ver>/node_modules/remus-wasm/`. Overlaying only one location silently loads the old build; Vite's dep-optimizer cache adds a second layer of staleness. The full recipe (copy into BOTH node_modules locations, `rm -rf node_modules/.vite*`, md5-verify all copies, restore with `pnpm install --force`) is owned by the parity-benchmarking skill, Procedure 2. Get the package contents from `crates/wasm/pkg/` after `cargo xtask wasm-build`, or unpack `npm pack remus-wasm@<ver>`. Alternative overlay check: probe for a binding key that only exists in the new build (`typeof kernel.myNewMethod === 'function'`).

## 3. dispatch_op anatomy

`executeBatch` (`pub fn execute_batch(&mut self, json: &str) -> String`, rg: `js_name = "executeBatch"` in `crates/wasm/src/bindings/batch.rs`) takes a JSON array of `{"op": "...", "args": {...}}` and returns a JSON array of `{"ok": <value>}` / `{"error": "<msg>"}`. One boundary crossing for N ops. An error entry does not stop later ops; invalid input JSON returns `[{"error": "invalid JSON: ..."}]`.

Adding an op is a match arm in `fn dispatch_op(&mut self, op: &str, args: &serde_json::Value) -> Result<serde_json::Value, String>`:

```rust
"makeBox" => {
    let w = get_f64(args, "width")?;
    let h = get_f64(args, "height")?;
    let d = get_f64(args, "depth")?;
    let solid = remus_operations::primitives::make_box(self.topo_mut(), w, h, d)
        .map_err(|e| e.to_string())?;
    Ok(serde_json::json!(solid_id_to_u32(solid)))
}
```

Arg helpers `get_f64` / `get_u32` live in `crates/wasm/src/helpers.rs` and return `Result<_, String>` so `?` composes directly. Optional args: `get_u32(args, "segments").unwrap_or(16)`.

Handles in batch args are arena indices returned by earlier calls (batched or not), NOT positions in the batch result array. The header of `bindings/gridfinity_tests.rs` states this and its tests show the pattern.

`tessellateSolid` is not in the dispatcher (stated in the `bindings/gridfinity_tests.rs` header); call it as a direct method. Its tessellation reproducer tests therefore live in `crates/operations/src/tessellate/` instead of the wasm contract tests.

## 4. Panic safety, verbatim pattern

Two live variants, both hand-rolled with `panic_message` from `crates/wasm/src/helpers.rs`:

- Non-poisoning (fillet): `bindings/operations.rs`, rg: `catch_unwind` in that file. Wraps the body, converts a panic payload into a `JsError` via `panic_message(&panic_info, "Fillet")`, kernel stays usable.
- Poisoning (`compoundCut`): `bindings/booleans.rs`, in its own impl block. Checks `self.poisoned` first and refuses with "Kernel poisoned after panic. Create a new RemusKernel instance."; on a caught panic sets `self.poisoned = true` because the topology may be half-mutated.

Choose poisoning when the op mutates `self.topo` before the panic-prone phase; choose non-poisoning when the mutation is atomic-ish or recoverable. Either way the point is the same: an uncaught panic across the FFI boundary aborts the whole wasm instance, taking every handle with it.

## 5. scripts/test-wasm-smoke.mjs

Loads `crates/wasm/pkg/remus_wasm_node.cjs` via `createRequire` (CJS from ESM), then asserts in order:

1. `new RemusKernel()` constructs.
2. `makeBox(10, 20, 30)` returns a number handle.
3. `volume(box, 0.1)` is within 1e-6 of 6000.
4. `tessellateSolid` returns non-empty positions and indices, both multiples of 3.
5. `exportStl` if present; feature-detected, skipped when the `io` cargo feature is off (`io` is a default feature per `crates/wasm/Cargo.toml`).

Output shape: `ok - ...` per check, final line `All smoke tests passed`. Run it after every `cargo xtask wasm-build` (the build prints a reminder); `cargo xtask wasm-publish` runs it automatically. It will not work after a plain wasm-pack build because that names the entry `remus_wasm.js`, not `remus_wasm_node.cjs`.

## 6. Binary size: budget and diagnosis

Small wasm size is a headline competitive property of this kernel. The shipped `.wasm` is several times smaller than the reference kernel's. The only enforcement is the coarse `validate_output` gate in `xtask/src/wasm.rs` (below); inside that window erosion is silent unless someone reads the size comment.

### What CI measures

On a PR, the `wasm` job runs `cargo xtask wasm-build` on the PR head and uploads both built modules. Two jobs then run `scripts/wasm-size-gate.mjs` from the BASE commit (trusted code; the PR's modules and description are data) against the packages committed on the base: `WASM Size Gate` in `.github/workflows/ci-checks.yml`, part of `CI Pass`, and `WASM Size Report` (`wasm-size-report.yml`, called from `ci.yml`), which posts or updates one PR comment titled "WASM Binary Size" with base/PR/delta for kernel raw, gzip and Brotli q11 plus the translator's raw size. Both fail when the PR kernel exceeds a hard limit of `scripts/wasm-size-policy.mjs`, or when the kernel grows by more than 64 KiB raw and the PR description has no line starting with `WASM-Size:` that names the capability and a tier (`Tier: core`, `Tier: lazy:<module>` or `Tier: native`); lines inside HTML comments do not count. When the kernel build fails a hard limit, the `wasm` job still uploads the module it built, so the comment reports the failure. The gate reads the current description from the API, so after adding the line, re-run the failed jobs. Treat the comment as a review item on every PR that touches `crates/wasm` or anything in its dependency tree.

The hard gate is `validate_output` in `xtask/src/wasm.rs`, which runs inside `cargo xtask wasm-build` and therefore in every CI and publish build. Every module must be at least `MIN_WASM_SIZE` (500 KB). The kernel's limits live only in `scripts/wasm-size-policy.mjs`, which measures raw bytes, Node `zlib.gzipSync()` defaults and Brotli q11 exactly like the consumer's `KERNEL_WASM_POLICY` in esaueng/openzcad `scripts/bundle-size-policy.mjs` (rationale in its `docs/kernel-wasm-size-policy.md`): raw 23 MiB review (inclusive) and 24 MiB hard, gzip 10 MiB hard, Brotli review two thirds of that (6,990,506 B) (ceiling step 3, raised 2026-12 from 15/16/6/4 MiB; step 2 raised 2026-11 from 11/12/4.5/3 MiB; step 1 raised 2026-10 from 9/10/3.5/2.5 MiB; the consumer's policy records the evidence for each). Hard limits fail the build, review limits print a WARN. Change them only together with that policy, and only in the script; its boundary tests (`scripts/test-wasm-size-policy.mjs`) run at the start of every `wasm-build`. Check a module by hand with `node scripts/wasm-size-policy.mjs crates/wasm/pkg/remus_wasm_bg.wasm`. The lazily loaded translator module keeps a raw 10 MiB hard limit (`MAX_LAZY_WASM_SIZE`) in xtask.

Both CI numbers are the shipped artifact: `cargo xtask wasm-build` runs `wasm-opt` with the flags from `crates/wasm/Cargo.toml` (`-Oz --enable-simd`) on `pkg/remus_wasm_bg.wasm` and prints before and after KB. A plain `cargo build --release` for wasm32 is larger and only useful for attribution with twiggy.

### Budget rule

- A kernel growth above 64 KiB raw needs a `WASM-Size:` line in the PR description naming the capability and its module tier (`core`, `lazy:<module>` or `native`; see CLAUDE.md "WASM module tiers").
- Adding any new dependency to the wasm dependency tree always needs a justification sentence in the PR body, even if the measured delta is small.

### Diagnosis recipe

1. Reproduce the CI measurement: `cargo xtask wasm-build` on the branch, then compare `stat -c %s crates/wasm/pkg/remus_wasm_bg.wasm` against the committed package on main (`git cat-file -s main:crates/wasm/pkg/remus_wasm_bg.wasm`). The wasm-opt before/after line shows how much of the growth survives optimization.

2. For attribution, build the un-optimized artifact, which keeps symbol names twiggy can use:

```bash
cargo build -p remus-wasm --target wasm32-unknown-unknown --release
stat -c %s target/wasm32-unknown-unknown/release/remus_wasm.wasm
```
3. Attribute the growth with twiggy. Check availability first (`command -v twiggy`; `cargo install twiggy` if missing):

```bash
twiggy top -n 30 target/wasm32-unknown-unknown/release/remus_wasm.wasm
twiggy diff base.wasm pr.wasm
twiggy monos target/wasm32-unknown-unknown/release/remus_wasm.wasm
```

Without twiggy, optimize both files with `wasm-opt -O3` and compare the optimized sizes. Growth that survives `-O3` is real code or data, not padding.
4. Check the dependency graph for a new crate and diff against main:

```bash
cargo tree -p remus-wasm --target wasm32-unknown-unknown -e normal
```

### Usual suspects

- A new crate pulled into the wasm graph, often transitively. The `cargo tree` diff finds it.
- Format and panic string bloat: `format!` in error paths, derived `Debug` on large types, long message literals. Shows up in twiggy as `core::fmt` frames and data-segment growth.
- Code that should be feature-gated or live in a lazy module (CLAUDE.md "WASM module tiers"). `crates/wasm/Cargo.toml` defines `default = ["io"]` and `io = ["dep:remus-io"]`; a heavy optional capability should follow that pattern instead of landing unconditionally.
- Monomorphization bloat from a generic instantiated with many types. `twiggy monos` lists it.

The release profile is already size-conscious (`codegen-units = 1`, `lto = true` in the root `Cargo.toml` `[profile.release]`). Attribute the growth before reaching for profile tweaks.

## 7. Glossary

- **RemusKernel**: the single WASM-exported modeling context; owns all topology; JS holds only opaque `u32` handles.
- **Handle**: a `u32` arena index into the kernel's `Topology`, resolved via `resolve_*` in `crates/wasm/src/handles.rs`. Not a batch result index.
- **executeBatch / dispatch_op**: the one-boundary-crossing JSON batch API and its string-keyed dispatcher in `bindings/batch.rs`.
- **Contract test**: a native `cargo test` exercising bindings via `execute_batch` JSON or `_impl` fns, because `JsError`/`JsValue` panic when constructed off-wasm.
- **Poisoned kernel**: `poisoned: bool` set after a caught panic in a non-recoverable op; guarded calls then refuse.
- **bundler vs nodejs target**: wasm-pack output flavors. ESM for bundlers (uses the WASM ESM integration proposal, unsupported in node) vs CJS for node. The published package merges both.
- **Dual-target merge**: the xtask step producing `remus_wasm_node.cjs` and the patched `exports` map.
- **Overlay**: hand-copying a local build over an installed `remus-wasm` in a consumer's node_modules (both direct and `.pnpm` copies) plus clearing the `.vite` cache.
- **tsify**: derive crate generating TypeScript types for the typed result structs in `crates/wasm/src/types.rs`.
- **io feature**: default cargo feature gating `bindings/io.rs` (STEP, STL, and the other formats).
