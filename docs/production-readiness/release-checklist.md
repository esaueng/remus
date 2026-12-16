# Release checklist

This checklist is a release gate, not authorization to publish. The production
fork must not publish until the ownership requirements in
`fork-maintenance.md` are satisfied and every P0/P1 audit row is closed.

## Source and version

- [ ] Record the exact commit, upstream base, fork-only diff, and clean status.
- [ ] Confirm the tag, `crates/wasm/Cargo.toml`, generated `package.json`,
  changelog, and release notes use the same version.
- [ ] Check the proposed version against `docs/VERSIONING.md`, including the
  year/release/patch decision and migration notes for public contract changes.
- [ ] Confirm all publishable Rust crate manifests and exact sibling pins use
  the release version, and both WASM npm packages were built from the same
  source commit.
- [ ] Confirm root and xtask lockfiles are committed and unchanged by builds.
- [ ] Review all changes since the previous tag; identify public behavior or
  format changes and supply migration notes where required.

## Required local validation

Run with the versions pinned by `rust-toolchain.toml` unless a row explicitly
selects the MSRV:

```text
npm ci
cargo fmt --all -- --check
cargo check --workspace --all-targets --all-features
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo test --workspace --all-features
cargo test -p remus-operations --features perf-counters scaling_ -- --nocapture
cargo test --release -p remus-operations --test perf_64cut_determinism -- --nocapture
cargo +1.88.0 check --locked --workspace --exclude remus-gauntlet --all-features
cargo +1.93.0 check --locked -p remus-gauntlet --all-features
cargo check -p remus-wasm --target wasm32-unknown-unknown
cargo check -p remus-wasm --target wasm32-unknown-unknown --no-default-features
cargo test --manifest-path xtask/Cargo.toml
RUSTDOCFLAGS=-Dwarnings cargo doc --workspace --no-deps --all-features
./scripts/check-boundaries.sh
cargo xtask wasm-build
(cd crates/wasm/pkg && npm pack --dry-run)
(cd crates/wasm-io/pkg && npm pack --dry-run)
```

- [ ] Every command exits zero and its duration/result is attached to the
  release record.
- [ ] The generated tarball contains browser JS, Node CJS, TypeScript types,
  WASM, `LICENSE-APACHE`, and no temporary inputs.
- [ ] The Node smoke test constructs a kernel, creates and measures a box,
  tessellates it, and exports STL.
- [ ] Representative size and deterministic complexity results are compared
  with the prior release; unexplained regressions block release.
- [ ] Oversized model imports and WASM batches fail with explicit limit errors;
  stale post-checkpoint handles remain invalid after new allocation.
- [ ] Boolean fallback and modifier failures return typed errors rather than
  open, non-manifold, partial, or cavity-dropping success values.

## CI and artifact gate

- [ ] All required fork CI jobs pass on the release commit, including coverage,
  MSRV, WASM/no-I/O, deny, RustSec, docs, boundaries, machete, and Taplo.
- [ ] The coverage job remains at or above its configured 60% line threshold.
- [ ] The CI and publish workflows produce the same package through
  `cargo xtask wasm-build`.
- [ ] Run `cargo xtask wasm-publish --dry-run` with `TAG_NAME` set to the exact
  candidate tag. Never remove `--dry-run` during validation.
- [ ] Record the tarball hash, unpacked file list, WASM size, provenance plan,
  and rollback/yank owner.

## Approval and recovery

- [ ] No P0/P1 audit row affects the declared release scope.
- [ ] Named maintainers approve package identity, vulnerability intake,
  signing/provenance, rollback, and yanking authority.
- [ ] A rollback candidate and previous known-good artifact are available.
- [ ] Publishing credentials and remote settings are changed only by an
  authorized maintainer outside this review workflow.
- [ ] After a future authorized publish, install into disposable browser and
  Node consumers, repeat the smoke flow, and retain the results with the tag.

## Committed WASM package refresh

The staging refresh builds from the exact triggering commit and opens a ready
PR containing only generated package files. It never pushes to protected `main`
or merges automatically. Package-only merges do not trigger another refresh.
The existing bot app needs repository contents and pull-request write permission;
the workflow does not grant those permissions or bypass protection. Check the
recorded source SHA before merging a refresh PR. If package-producing source
has changed, rebuild from that source instead of transplanting older output.

## Coordinated registry release

Run development tests and performance probes from the full checkout.
In particular, both `cargo test --lib` and plain `cargo bench` compile the
`remus-operations` library test harness, which uses sibling STEP fixtures
and a path-only dependency on `remus-io`. Those inputs are available only
in the workspace. Use a separate consumer to verify the packaged library.

### Package privacy review

The Rust manifests include library source, required renderer shaders, a
small set of standalone examples, notices and documentation. Cargo adds
package metadata. Keep geometry files, binary captures, replay data, test
trees, profiling examples and benchmark targets in the checkout. Review any
change to the file lists against source provenance and redistribution rights.
Review inline source examples and third-party notices as well.
The WASM build generates `THIRD-PARTY-NOTICES.txt` for each module from
its locked dependency tree using Python 3 and Cargo. Git packages, validation
tarballs and scoped registry releases must all carry the same notice bytes
for a given build. Verify that the selected licenses and any
upstream notices match those dependencies. A new license expression may
require review in `scripts/wasm_notices.py`.

Run the collector with Python 3.11 or newer and Gitleaks 8.30.1 on PATH.
It checks each archive member, including the two generated WASM modules,
for unexpected files, local home paths and email addresses. Gitleaks sees
the text files and printable WASM strings. Findings stop artifact upload.
Keep diagnostic values out of public logs. Inspect the full file inventories
and metadata privately before approval. Automated checks cannot establish
ownership or permission to redistribute a model.

### Release procedure

The sole maintainer runs **Release Remus packages** on protected `main`.
Merging code and refreshing Git packages never publish to either registry.
The workflow defaults to validation. A candidate tag such as `v2026.3.1`
can be supplied for rehearsal before the tag exists.

1. Run the checks above. Confirm the main push CI run succeeded for the
   proposed SHA. Check all publishable manifests, dependencies and release
   notes against that version. Complete the Git package refresh first when
   one is pending. Run the following on a clean checkout before local WASM
   builds modify the Git packages.

   ```sh
   export TAG_NAME=v2026.3.1
   python3 scripts/registry_release.py "$TAG_NAME"
   cargo publish --workspace --locked --registry crates-io --dry-run
   cargo xtask wasm-publish --dry-run
   python3 scripts/registry_release.py "$TAG_NAME" --collect
   python3 scripts/publish_registry.py "$TAG_NAME"
   ```

2. Dispatch from protected `main` with publication disabled. Leave
   `rehearsal_sha` empty to validate the dispatch commit. If main advanced
   after the package refresh, enter the full SHA of the reviewed refresh
   commit. It must be on main's first-parent history and use the same
   archive and registry verification scripts. Record the source SHA from
   the job summary alongside the dispatch SHA. A historical rehearsal
   cannot publish and does not qualify a newer commit for release.
   Inspect `registry-packages`, its
   SHA256SUMS, the 15 crate archives and two scoped tarballs. The workspace
   tools are private. Rust archives must include LICENSE-APACHE and NOTICE
   and exclude the generated WASM. Check the installed tarballs in a fresh
   browser bundler and Node project. Retain the release record separately
   before the workflow artifact expires.
3. The maintainer configures the `remus-release` environment for protected
   main only, with the sole maintainer as required reviewer, self-approval
   permitted, administrator bypass disabled and the two registry bindings
   `CARGO_REGISTRY_TOKEN` and `NPM_TOKEN`. Confirm first-publication rights,
   package ownership, npm account two-factor authentication and recovery
   arrangements. Check any prior release and record the recovery decision.
   No placeholder uploads.
4. Only after release authorization, tag that exact commit and dispatch
   from the same main SHA with publication enabled and `rehearsal_sha`
   empty. Confirm the rebuilt
   checksums in the new run before approving the environment. The workflow
   verifies the tag, checks the main CI result, compares a fresh Cargo dry run
   byte for byte against the reviewed crates and attests the archive checksums.
   The workflow inventories both registries before writing. It publishes
   crates in dependency order and verifies each public checksum before
   continuing. Allow about 102 minutes of pacing for 15 new names under
   [crates.io rate limits](https://crates.io/docs/rate-limits), plus build
   and indexing time. The publish job has four hours. npm publishes the
   tested tarballs with provenance once all Rust versions match.
5. Check each registry version and checksum against the release record.
   Verify attestations and npm provenance. Install both npm packages and
   the Rust facade from the registries, run the smoke flow, and record the
   results before announcing the release.

### Interrupted publication

Keep consumers on the last verified build (the last verified Git commit for
the first release). Inspect both registries and the original SHA256SUMS.
For a transient failure, rerun only the failed publish job on the original
tagged commit while its approved artifact is retained. Review the environment
approval again. Never move the tag. The job skips exact checksum matches
and uploads only missing versions. Conflicting, yanked or deprecated versions
and missing npm provenance metadata stop the run. Verify the attestations
separately before announcing the release. Cargo retries explicit rate limits
at most twice after a refill and a fresh registry check. If an upload is
slow to appear, wait for the registry to settle before resuming.

If the original artifacts cannot be verified or the contents must change,
prepare a new coordinated version with updated exact pins and fresh checks.
The maintainer decides whether to yank affected crates or deprecate npm
versions and records the reason.
