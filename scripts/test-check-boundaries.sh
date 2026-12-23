#!/usr/bin/env bash
# Regression tests for scripts/check-boundaries.sh: a forbidden dependency is
# caught whether it is written `name = {...}` or `name.workspace = true`, and
# the facade is caught under both its dependency key `remus` and its package
# name `remus-kernel`.
set -euo pipefail

script="$(cd "$(dirname "$0")" && pwd)/check-boundaries.sh"
fixture=$(mktemp -d)
trap 'rm -rf "$fixture"' EXIT

mkdir -p "$fixture/scripts"
cp "$script" "$fixture/scripts/"
# The module-graph checks are tested on their own; stub them here.
printf 'import sys\nsys.exit(0)\n' > "$fixture/scripts/test-ops-module-graph.py"
printf 'import sys\nsys.exit(0)\n' > "$fixture/scripts/check-ops-module-graph.py"

write_algo() {
  mkdir -p "$fixture/crates/algo"
  {
    printf '[package]\nname = "remus-algo"\n\n[dependencies]\n'
    printf 'remus-math.workspace = true\nremus-topology = {workspace = true}\n'
    printf '%s\n' "$@"
    printf '\n[dev-dependencies]\nremus-operations.workspace = true\n'
  } > "$fixture/crates/algo/Cargo.toml"
}

run() {
  (cd "$fixture" && bash scripts/check-boundaries.sh 2>&1)
}

expect_pass() {
  write_algo "$@"
  if ! out=$(run); then
    printf 'expected pass with %s\n%s\n' "$*" "$out" >&2
    exit 1
  fi
}

expect_violation() {
  local dep="$1"
  shift
  write_algo "$@"
  if out=$(run); then
    printf 'expected a violation for %s\n%s\n' "$*" "$out" >&2
    exit 1
  fi
  if ! grep -Fqx "VIOLATION: crates/algo depends on ${dep} (not allowed)" <<<"$out"; then
    printf 'expected the violation to name %s\n%s\n' "$dep" "$out" >&2
    exit 1
  fi
}

# Allowed dependencies in both spellings, and a forbidden one only under
# [dev-dependencies], pass.
expect_pass 'remus-geometry.workspace = true'

expect_violation remus-operations 'remus-operations.workspace = true'
expect_violation remus-operations 'remus-operations = {path = "../operations"}'
expect_violation remus 'remus.workspace = true'
expect_violation remus 'remus = {path = "../remus", package = "remus-kernel"}'
expect_violation remus-kernel 'remus-kernel = {path = "../remus"}'
expect_violation remus-kernel 'remus-kernel.workspace = true'

echo "check-boundaries tests passed"
