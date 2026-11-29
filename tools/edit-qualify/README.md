# Direct-edit qualification

Phase 1 of the [direct-edit capability program](../../docs/roadmap/edit-capability-program.md).
The tool generates parts from seeded recipes, applies a direct edit over a
ladder of values, rebuilds the expected part from scratch at the edited
parameters (the *twin*), compares the two, and keeps a ledger by refusal
class that the nightly workflow gates against a committed baseline.

Tier: native. It links the kernel crates directly and ships nothing to the
browser.

```bash
cargo build -p remus-edit-qualify --profile ci-test
B=target/ci-test/remus-edit-qualify

$B run --seeds 0..1000 --output /tmp/eq --jobs 8 \
  --baseline tools/edit-qualify/baseline/block-boss.json
$B recipe --seed 40 --case 0 > recipe.json   # one generated recipe
$B case --recipe recipe.json                 # evaluate it in-process
$B baseline --ledger /tmp/eq/ledger.json --output tools/edit-qualify/baseline/block-boss.json
```

`run` writes `cases.jsonl` (one row per case, recipe included),
`ledger.json`, `ledger.md` and `repros/`. Each case runs in its own worker
subprocess under `--timeout-ms` (default 60 s); a timed-out or crashed case
is `inconclusive` with the phase it stopped in.

## Recipes

A recipe is JSON: a block standing on `z = 0`, a vertical boss whose axis
sits at or near one block corner (on a side plane, overhanging, inset, or
flush with a side so its wall is tangent to it), a boss top below, level
with or above the block top, zero to three prior features, and one edit:

| Prior feature | What |
| --- | --- |
| `offset` | Move a block face along its outward normal, often one of the two faces beside the boss so the boss wall's sides lie on planes off its axis |
| `fillet` | Round `boss_seams`, `boss_top_rim`, `boss_foot_ring`, one block top edge or all four |
| `chamfer` | Equal-setback chamfer on the same targets |

| Edit | Kernel call | Twin |
| --- | --- | --- |
| `boss_radius` | `push_pull::resize_cylindrical_face` on the boss wall | the recipe at the new radius |
| `move_face` | `push_pull::move_faces` on the block face's planar faces | the block face offset |
| `blend_radius` | `resize_blend::resize_blend`, once per band of the feature | the fillet at the new radius |

Blend targets the kernel's blend engine refuses on the fresh part most of the
time are not drawn (rim and seam blends on a boss lower than the block, a rim
blend on a boss level with it, all four top edges once the boss reaches the
top); the rest of those refusals show up as `skipped` reasons.

With `history: false`, prior offsets are folded into the block's
construction. With `history: true` they are replayed as `move_faces` calls in
feature order, so a refusal of an earlier edit is a finding too (its step is
recorded). The seed fixes the part, its features and the edit kind; the case
index (0–5) picks the rung of that edit's ladder (radius ×0.6…×1.5, move
±2…30 % of the block side, blend radius ×0.5…×2). Every case reproduces from
`(family, seed, case index)`.

The edited side and the twin share only the construction code (box,
cylinder, fuse, unify) and the blend routes (filletable-edge filter and
`fillet_cascade`; planar bevel then `chamfer_v2`). The twin never calls a
direct-edit operation and lives on its own arena.

## Verdicts

| Verdict | Meaning |
| --- | --- |
| `pass` | The edit builds and matches the twin |
| `gap` | The twin builds and the edit refuses |
| `mislabelled_limit` | The edit refuses typed `limit`, the twin builds and its topology census does not change across the step |
| `limit` | The edit refuses and the twin proves the result impossible (collapsed block, detached or touching boss, a blend's typed limit), or the refusal is typed `limit` and the twin's topology does change |
| `wrong` | The edit builds a body that fails validation, or differs from a verified twin. P0 |
| `inconclusive` | The twin failed or did not verify, the case timed out, a comparison was undecided, or an allowance applied |
| `skipped` | The construction before the first direct edit failed (a blend the kernel cannot build), or a selector found nothing. Not counted |

A ledger class is `verdict|step|kind|code|cause`, where `kind` is the
refusal's `RefusalKind`, `code` follows `replay_edit`, and `cause` is the
named `UnsupportedMoveCause` or the reason text with numbers replaced by `#`.

## Comparison

Both bodies are validated (`validate_solid`), meshed at 1e-4 of the part
diagonal and checked closed and manifold. The twin must pass both or the case
is `inconclusive`. An edited body with validation errors is `wrong`; one with
an open mesh is `inconclusive` (the tessellator, not the edit, may be at
fault).

| Check | Agrees | Differs (decisive) | Otherwise |
| --- | --- | --- | --- |
| Volume (`solid_volume`) | ≤ 1e-7 relative | > 1e-5 relative + 10 × drift | undecided |
| Bounding box (mesh) | ≤ one deflection | > 3 deflections + 1e-7 diagonal | undecided |
| Material probes | no mismatch | any mismatch | — |
| Face census by surface type | reported | never decisive | — |

*Volume.* Most of these bodies have an exact `solid_volume` path. When the
first readings disagree by more than 1e-7, both are re-measured at a quarter
of the deflection; the drift between the two readings bounds the measuring
error, and a difference counts only above 1e-5 of the volume plus ten times
that drift. A missing R1 round on one edge of a 40 mm block is about 1e-4.

*Box.* Mesh vertices lie on the surface, so each mesh box lies inside the
exact box and at most one deflection short of it.

*Probes.* Surface points sampled from both meshes (half by area, half by
triangle, which favours finely meshed blends) are offset ten deflections to
either side, plus 32 uniform points in the union box. A probe counts only
when it is more than 2.5 deflections from both meshes and, on each body, the
generalized winding number of the mesh and the ray caster
(`remus_check::classify`, prepared) agree.

*Census.* A direct edit may keep splits or seams that a fresh construction
merges, or carry a sampled blend where the construction builds a torus, so
the census is reported (`pass` rows with `census_differs`) and never decides.

### Allowances

Each turns a difference into `inconclusive`, never into `pass`:

- **Blend semantics.** With prior blends, a direct edit may re-solve a blend
  (as the twin does) or carry its faces as surfaces and re-limit them; a
  boss resize keeps a seam chamfer's plane as a side plane, so the chamfer's
  setbacks change. Both are correct. A difference is not decisive when every
  mismatched probe lies within two blend sizes of a blend face, the volume
  difference is within a two-blend-size slab over the blend faces' area, and
  the box difference within two blend sizes.
- **Tangent face moves.** Moving a block face the boss wall is tangent to
  either trims the boss with the plane (the B-rep face move) or leaves the
  boss whole (the twin's reading of the recipe). Both are defensible, so no
  difference is decisive.
- **Topology-changing limits.** A refusal typed `limit` is a correct limit
  when the twin's face/edge/vertex counts change across the step: these edits
  preserve topology by contract.

## Shrinking and repros

For the first case of each `gap`, `mislabelled_limit` and `wrong` class (most
frequent first, `wrong` before all), the runner tries simpler recipes in
isolated workers: drop a prior feature, fold history, move the block to the
origin, round parameters, halve the edit's change. A candidate is kept when
its verdict and class are unchanged. The bundle in
`repros/NNN-<class>/` holds `recipe.json`, `row.json`, the body the decisive
step acted on (`body.arena`), `edit.json` for

```bash
cargo run --profile ci-test -p remus-io --example replay_edit -- body.arena edit.json
```

and `repro_test.rs`, an ignored test skeleton with the twin's volume as its
acceptance target.

## The gate

`.github/workflows/edit-qualify.yml` runs seeds `0..1000` nightly and on
dispatch, uploads the ledger, rows and repros, and fails when any case is
`wrong` or any `gap`/`mislabelled_limit` class has more cases than
`baseline/block-boss.json` allows (a new class counts as above a baseline of
zero). `limit`, `inconclusive` and `skipped` are reported but not gated.
Timeouts only produce `inconclusive`, so a slower runner cannot raise a gap
count. Raising the baseline is a reviewed change to that file; lower it when
the run reports classes below baseline.
