# Contributing to Remus

Thanks for your interest in contributing. Remus is a solid modeling kernel,
so the bar is correctness first: a change that makes a failing case pass by
weakening a test, widening a tolerance, or introducing a mesh fallback will
not be accepted. Everything else in this document exists to make meeting that
bar straightforward.

## License and sign-off

All contributions are inbound under the [Apache License, Version 2.0](./LICENSE-APACHE),
the same license the project ships under. Sign off each contribution commit with
`git commit -s`. This records your [Developer Certificate of Origin](https://developercertificate.org/)
certification that you have the right to submit the work under those terms.
Use your approved public Git identity and GitHub noreply address.

This includes agent-assisted work. Review the actual diff before certifying
it. An agent may add your sign-off only on your explicit instruction for
that change. Ask for fresh certification if the contribution changes.

Before enqueueing, verify the sign-offs on the PR commits and record the
reviewed head SHA in the PR. Disable pending auto-merge before verification.
Use an enqueue-only request bound to that SHA. If the head changes, repeat
verification before submitting a new request. The squash merge links back
to the PR, which retains the original commit evidence.
A review approval or a green check alone cannot certify a contribution.

### Owner's standing certification

The repository owner gives a standing certification for agent-assisted work
done at the owner's request. An agent session the owner runs signs off its
own contribution commits with the owner's approved public identity and
GitHub noreply address, without asking for each change. This also covers
re-made or merge commits on that session's pull requests. The owner accepts
that independent review and the merge gate above stand in for reading each
diff before certification. Sign-off verification before enqueueing still
applies.

The standing certification does not cover:

- commits by anyone else, or by an agent the owner did not start;
- code taken from outside this repository, such as vendored files, pasted
  snippets or ports of another project. Before committing it, the agent
  names its source and license in the pull request and asks the owner for
  an explicit certification of that change.

The owner can withdraw the standing certification by removing this section.
Commits made after that need an explicit instruction again.

### Generated WASM refreshes

The sole exception covers the bot's generated output. For a refresh
without a contributor sign-off, verify all of the following.

- `remus-package-bot[bot]` opened the PR from this repository's
  `codex/wasm-refresh-<full source SHA>` branch. Its single refresh commit
  has that protected `main` source commit as its parent. Preserve the
  publisher's `WASM-Refresh-Head` line in the PR and squash message. It
  must name the current refresh commit.
- Every change, including both sides of a rename, stays under
  `crates/wasm/pkg/` or `crates/wasm-io/pkg/`. Check `package-source` on
  the current head and again when the queue candidate runs.
- Both package trees match the tested output of that protected build.
  Record the PR head, source SHA and build run link in the review. Verify
  the exact artifact match in the WASM version guard or compare both trees
  with that run's artifact if the guard fell back to a rebuild.

If evidence is missing or the head changes, hold the refresh until verified.
Submit changes to source or build tooling separately with sign-off.
All review, CI and queue requirements still apply.

**Rollout.** An open refresh created before the bot added the head marker
cannot pass the new check. Dequeue it if necessary. Run the package refresh
on protected `main` after this change lands. If a new PR opens, verify the
replacement before enqueueing it and close the old PR if still open. If
the workflow reports that the committed packages already match, close the
old PR without waiting for a replacement. Rerunning the old build reuses
its existing PR and cannot add the missing marker.

### Upstream contributions

One hard rule, because this project is the permanent Apache-2.0 continuation
of an upstream that relicensed to AGPL at v3: **do not port, paste, or adapt
code from upstream v3 or later.** Behavior from those releases enters only
under an explicit Apache-2.0 grant from its copyright holder, or as an
independent implementation with a regression test proving the contract.
`scripts/check-apache-lineage.sh` enforces this in CI. See
[fork maintenance and release policy](docs/production-readiness/fork-maintenance.md).

## Setup

1. Fork and clone the repository.
2. Install Rust via [rustup](https://rustup.rs/) — `rust-toolchain.toml` pins
   the toolchain and the `wasm32-unknown-unknown` target automatically.
3. Install Node.js 20+ and run `npm install` to set up the Husky hooks
   (commitlint plus the pre-commit checks).
4. Optional but recommended: `cargo install taplo-cli cargo-machete` — the
   pre-commit hook uses both when present.
5. Verify with `cargo build --workspace && cargo test --workspace`.

## Development workflow

1. Branch from `main`.
2. Make your changes. [`AGENTS.md`](./AGENTS.md) has the module map, the
   layer rules, and the ripple-effect checklists — read the relevant section
   before touching shared enums like `EdgeCurve` or `FaceSurface`.
3. Run the checks CI will run:

   ```bash
   cargo fmt --all
   cargo clippy --all-targets -- -D warnings
   cargo test --workspace
   ./scripts/check-boundaries.sh    # if you touched crate dependencies
   ./scripts/check-doc-paths.sh     # if you moved or renamed a source file
   python3 scripts/ci_preflight.py  # the whole Repository Policy job
   ```

4. Commit with a signed-off conventional commit message.
5. Open a pull request describing what changed and how it was verified.

The hooks split the work: pre-commit runs the fast checks (fmt, clippy,
taplo, machete in parallel), commit-msg runs commitlint, and the full test
matrix — nextest, doc tests, boundaries, lineage, and cargo-deny and audit
when dependency or toolchain files change — is gated by CI on pull requests
and pushes to `main`. See [`docs/ci-cadence.md`](docs/ci-cadence.md).

## Commit messages

[Conventional commits](https://www.conventionalcommits.org/), enforced by
commitlint:

```
feat(sketch): add tangent-line-circle constraint
fix(algo): classify full-period quadrics analytically in ray-cast
docs: correct offset limitations in README
test(io): add STEP round-trip golden for cone seam
refactor(topology): simplify arena slot lookup
```

Scope with the crate name (minus the `remus-` prefix) when the change is
crate-local.

## Code style

- `rustfmt` defaults; CI checks formatting.
- No `unsafe`, no `unwrap()`, no `expect()`, no `panic!()` in library code —
  all denied by workspace lints. Return `Result` with the crate's typed error.
- Public items need doc comments (`missing_docs` warns).
- Tests may use `unwrap`/`expect` behind
  `#![allow(clippy::unwrap_used, clippy::expect_used)]` in the test module.

## Architecture

The workspace is a strictly layered DAG — each crate depends only on lower
layers, and `scripts/check-boundaries.sh` fails the build on a violation.
The layer table and per-crate allowed `use` paths are in
[`AGENTS.md`](./AGENTS.md). The one rule that is never bent: **no dependency
from a lower layer to a higher one.**

## Testing

- Unit tests live alongside the code; `proptest` for property-based coverage
  where the input space warrants it.
- Golden files (`tests/golden/`) for STEP/3MF round-trips.
- Integration tests in `tests/integration/`.
- **Bug fixes need a regression.** Where the failure is expressible through
  the batch API, land it as a [reproduction bundle](crates/wasm/src/repro.rs) —
  versioned JSON that replays the failing operation sequence identically on
  native and WASM. Every discovered defect is meant to become a permanent,
  replayable regression.
- Geometry claims need ground truth: verify volumes, watertightness, and
  manifoldness, not just "it didn't error".

## Website and demo

The [Remus website and demo](https://remuskernel.com/#demo) are maintained
separately from the kernel. For display or interaction problems, [open an
issue here](https://github.com/esaueng/remus/issues/new) with your browser,
the steps to reproduce the problem and any demo dimensions you changed.

## Security

Report vulnerabilities privately — see [SECURITY.md](./SECURITY.md). Please
don't open public issues for security-sensitive bugs.
