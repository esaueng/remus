# Fork maintenance and release policy

## Upstream relationship

- Historical upstream: `https://github.com/andymai/remus`.
- Production fork remote: `https://github.com/esaueng/remus`
  (renamed from `esaueng/remus`; GitHub redirects the old path).
- Permanent Apache branch: `main` (the former `apache-main`, since deleted;
  workflows and the consumer pin follow `main`).
- Final permissive upstream release: `v2.129.15` (`a878e2b9`).
- Last fork commit before the AGPL upstream merge: `1886e873`.
- Fork-only changes must be conventional commits with an audit or issue
  reference. Do not rewrite upstream history or remove attribution.

## Upstream intake policy

Do not merge upstream v3 or later into `main`. Code from those releases
can enter this project only when its copyright holder provides an explicit
Apache-2.0 grant. Otherwise specify and implement the behavior independently,
with a regression that proves the fork contract. Run
`scripts/check-apache-lineage.sh` before every push and release.

Security fixes are prioritized over feature work. If a vulnerability is
discovered in fork-only code, create a private maintainer record first; do not
promise an upstream disclosure SLA that this fork has not formally adopted.

## Release ownership

Remus uses the [calendar versioning policy](../VERSIONING.md) beginning at
`2026.1.0`. Historical `2.130.x` references remain as provenance, not the
version sequence for new packages.

This fork must not publish Rust crates or npm packages or create GitHub releases
until named maintainers, package identity, vulnerability intake,
signing/provenance, rollback, and yanking authority are established. The
project and its first-party packages are Apache-2.0-only; contributions use the
same inbound license.

### Package names

Remus uses these names for the coordinated registry release.

| Registry | Names | Note |
|----------|-------|------|
| crates.io | `remus-kernel` (the `crates/remus` facade, imported as `remus`) | `remus` belongs to an unrelated crate, so the facade's package is renamed and its library keeps the name `remus` |
| crates.io | `remus-math`, `remus-geometry`, `remus-topology`, `remus-algo`, `remus-blend`, `remus-check`, `remus-heal`, `remus-offset`, `remus-sketch`, `remus-operations`, `remus-io`, `remus-render`, `remus-wasm`, `remus-wasm-io` | the workspace crates under their own names |
| npm | `@esaueng/remus`, `@esaueng/remus-io` | the kernel and translator packages built from `crates/wasm/pkg` and `crates/wasm-io/pkg`, under the project's npm organization `esaueng` (created 2026-12-12); Git builds retain the unscoped names for compatibility |

On 2026-12-12 crates.io returned 404 for every crate name above, and npm for
both scoped names. Only members of the `esaueng` organization can publish under
its scope; the unscoped `remus` on npm is an unrelated package. A name is held
only once this project publishes a working package under it, and nothing is
published only to hold a name: npm's dispute policy treats packages and
organizations with no genuine function as squatting, and crates.io's usage
policy does the same for crates. The project has one named maintainer, who
owns the `esaueng` npm organization; publishing requires that account's
two-factor authentication, and its recovery codes are kept somewhere other than
the account itself.

The sole maintainer owns both registry releases, reviews private reports
through the repository’s security reporting channel, approves release
provenance, and decides when to roll back, deprecate or yank a version.
The Git snapshot refresh has no registry publishing role. The manual
[registry release workflow](../../.github/workflows/registry-release.yml)
builds scoped copies, exercises both installed tarballs and verifies the
Rust crates from the same source. Follow the [release checklist](release-checklist.md)
before authorizing any upload.

The manual `Build OpenZCAD WASM Candidate` workflow is validation-only: it
builds and uploads a short-lived workflow artifact, but cannot push commits or
create releases. The checked-in `crates/wasm/pkg` directory remains a frozen
compatibility snapshot while OpenZCAD consumes
`github:esaueng/remus#main&path:/crates/wasm/pkg`. Remove that snapshot only
after the consumer has migrated to an independently versioned artifact.

Before any independent release:

1. Confirm the branch contains a recorded upstream base and fork-only diff.
2. Pass the full native, MSRV, WASM, package smoke, npm dry-run, and dependency
   scanning matrix with checked-in lockfiles.
3. Review the production-readiness audit for unresolved P0/P1 findings.
4. Verify artifact contents, checksums, provenance/attestation, and release
   notes against the tag.
5. Document rollback and package-yank decisions with the release record.
