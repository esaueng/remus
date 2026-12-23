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
| `move_face` | `push_pull::move_faces` on the block face's planar faces, with one rim-resolution retry where the recipe implies it | the block face offset |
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

**`block-boss-step`** draws the same recipes as `block-boss` for a seed.
After the prior features, and before the edit under test, it writes the part
to STEP and reads it back into a fresh arena. The edit then meets an imported
body with no construction history, no journal and new handles, as a part
from another CAD system would arrive (the first phase of
[imported feature editing](../../docs/roadmap/imported-feature-editing.md)).
The twin is still built natively. A part that does not come back from STEP is
a `gap` at the pseudo-step `step-round-trip`, with refusal kind `import`; its
repro's `body.arena` is the part handed to the writer. Run it with
`--family block-boss-step` and gate it against
`baseline/block-boss-step.json`.

Its first run over seeds 0..1000 (6000 cases) found no wrong case and no
part that failed to come back from STEP. Only 35 cases read differently from
`block-boss`, and none of them lost a pass. Two boss-wall resizes (547/3, 547/4)
pass on the imported body where the native one refuses, three gaps became
`inconclusive`, and the rest kept their verdict with another refusal cause on
the imported wall (`wall_boundary_curve` read as `partial_wall_side_tangency`
or `wall_support_surface`).

The edited side and the twin share only the construction code (box,
cylinder, fuse, unify) and the blend routes (filletable-edge filter and
`fillet_cascade`; planar bevel then `chamfer_v2`). The twin never calls a
direct-edit operation and lives on its own arena.

### Ambiguous rim bands

Both chamfer routes build the band without a journal entry. The recipe's
`history` flag controls replay of earlier offsets, which also use native
calls without journaling. When the face move under test returns the typed
`AmbiguousRimChamfer` refusal, the runner compares full arena snapshots to
verify byte-for-byte rollback. It then retries once with `chamfer` if the
recipe applied a chamfer. The block, cylinder, rounds and axis-aligned
offsets in this family have no draft or taper feature. Cases without an
implied resolution keep the refusal.

The retry uses the standard twin comparison and its measurement bands.
A decisive geometric difference is `wrong` even in a region that an
ordinary case's blend or tangent-move allowance would cover. Case rows record
`rim_resolution` whenever a retry is made, and the ledger counts the
resulting verdicts by resolution.

## Verdicts

| Verdict | Meaning |
| --- | --- |
| `pass` | The edit builds and matches the twin |
| `gap` | The twin builds and the edit refuses |
| `mislabelled_limit` | The edit refuses typed `limit`, the twin builds and its topology does not change across the step (same face, edge and vertex counts and the same face adjacency graph) |
| `limit` | The edit refuses and the twin proves the result impossible (a block or boss with no extent, a boss detached from or touching the block, each within 1e-9; a blend's typed limit), or the refusal is typed `limit` and the twin's topology does change. A thin but positive block is not impossible: the twin builds it, or the case is `inconclusive` |
| `wrong` | The edit builds a body that fails validation, differs from a verified twin, or exists where the parameters provably admit no single solid. P0 |
| `inconclusive` | The twin failed or did not verify, the case timed out, a comparison was undecided, or an allowance applied |
| `skipped` | The construction before the first direct edit failed (a blend the kernel cannot build), or a selector found nothing. Not counted |

Every verdict but `pass` has a ledger class. A refusal's class is
`verdict|step|kind|code|cause`, where `kind` is the refusal's `RefusalKind`,
`code` follows `replay_edit`, and `cause` is the named `UnsupportedMoveCause`
or the reason text with numbers replaced by `#`. Every other class is
`verdict|step|reason`; all timeouts share the reason `timeout` and all
worker failures `crash`.

## Comparison

Both bodies are validated (`validate_solid`), meshed at 1e-4 of the part
diagonal and checked closed and manifold. The twin must pass both or the case
is `inconclusive`. An edited body with validation errors is `wrong`; one with
an open mesh is `inconclusive` (the tessellator, not the edit, may be at
fault).

| Check | Agrees | Differs (decisive) | Otherwise |
| --- | --- | --- | --- |
| Surface distance (exact, both ways) | ≤ 1e-7 diagonal + 2e-7 | > 1e-6 diagonal + 4 × the loosest entity tolerance (at least 1e-7) | undecided |
| Volume (`solid_volume`) | ≤ 1e-12 relative, or ≤ 1e-10 relative + drift | > 1e-5 relative + 10 × drift | undecided |
| Bounding box (mesh) | ≤ one deflection | > 3 deflections + 1e-7 diagonal | undecided |
| Material probes | no mismatch | any mismatch | — |
| Face census by surface type | reported | never decisive | — |

*Surface distance.* Every B-rep vertex of each body, and its mesh vertices
at a fixed stride (up to 4,000 points), is measured by exact point-to-solid
distance (`remus_check::distance`, prepared) against the other body's
boundary. Mesh vertices lie on the exact surface, so equal bodies read zero
up to their tolerances whatever their face splits or meshes; a missing or
extra piece of material leaves a vertex of one body off the other. The
bands use the kernel's linear tolerance (1e-7), never an entity's: a loose
vertex or edge tolerance only widens the *decided* band, so a gap it could
explain is undecided rather than agreeing (a test pins one vertex at 0.01
beside the 1.1e-3 notch). A
point on an edge of the other body can make a trim test undecidable; it is
re-read from points nudged by a tenth of the agreement band and the nudge is
added back, so a reading stays an upper bound. A point that cannot be read
even nudged leaves the comparison undecided. The narrowest sliver the
generator can open, a block corner just outside a boss circle on the 1/4
grid, is about 1/(8r) ≥ 1.1e-3 thick, several times the decided band on
these parts (diagonals up to about 200). A test pins a 1.1e-3 corner notch,
which changes the volume by only 1e-9.

*Volume.* Most of these bodies have an exact `solid_volume` path. When the
first readings differ by more than 1e-12 of the volume, both are re-measured
at a quarter of the deflection. The drift between the two readings bounds
the measuring error: the volumes agree within 1e-10 of the volume plus that
drift, and differ above 1e-5 of the volume plus ten times it. A missing R1
round on one edge of a 40 mm block is about 1e-4.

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
  the box difference within two blend sizes. Surface points off the other
  body count as mismatched probes here.
- **Tangent face moves.** Moving a block face the boss wall is tangent to
  either trims the boss with the plane (the B-rep face move) or leaves the
  boss whole (the twin's reading of the recipe). Both are defensible, so no
  difference is decisive.
- **Topology-changing limits.** A refusal typed `limit` is a correct limit
  when the twin's topology changes across the step: these edits preserve
  topology by contract. The twin's topology changes when its face, edge or
  vertex counts change, or its face adjacency graph does (compared by an
  isomorphism-invariant Weisfeiler–Lehman signature over surface types,
  loop sizes and edge curve types). Counts alone miss a block corner coming
  out of the boss wall: the wall trades a seam on one block side for a
  second seam on the other, and the block gains one corner edge for the one
  it hid, with the same counts.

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

and `repro_test.rs`, a test skeleton (run `cargo fmt` after pasting). Its
ignored acceptance test asserts what made the case fail: the twin's volume,
the surface witnesses (the twin's points the edited body missed must lie on
it, the edited body's points off the twin must move away), or for geometry
no single solid has, a refusal typed `limit`. A refused case also gets a
live `_still_refuses` test pinning the refusal's kind and code, which fails
once the edit builds and goes with the ignore. Selections are made on the body as it loads from
`body.arena`: a block face the boss split into coplanar pieces is moved
whole (`"all": true`), and one band of a multi-band blend is named by a
vertex of it alone (`"near"`). `tests/replay.rs` replays emitted bundles
through `replay_edit`'s own code and requires the qualifier's outcome. A
blend radius change is one `resize_blend` call per band; a bundle replays the
first. A rim retry's bundle replays the resolution recorded in the row.

## The gate

`.github/workflows/edit-qualify.yml` runs seeds `0..1000` nightly and on
dispatch, uploads the ledger, rows and repros, and fails when:

- any case is `wrong`, or any worker crashed;
- the ledger is missing rows for the seed range;
- any case that passes in `baseline/block-boss.json` no longer passes
  (the baseline lists passing cases as index ranges of
  `(seed − start) × 6 + rung`, a few kilobytes);
- a passing case uses a rim resolution that the baseline did not record
  for that case. Baselines without `rim_resolved_passing` allow no passes
  that need a resolution;
- any non-passing class (`gap`, `mislabelled_limit`, `limit`,
  `inconclusive`, `skipped`, timeouts included) has more cases than the
  baseline allows; a new class counts against zero.

The per-case check is what holds `pass`: class counts alone cannot see one
case leaving `pass` while another enters it from the same class. The class
counts hold the rest, so a regression that refuses, hangs or crashes shows
up either way. A case that runs out of time gets one retry at three times the
budget before it counts as a timeout, so a slower runner does not turn a
finished case into one. Raising the baseline is a reviewed change to that
file; lower it when the run reports classes below baseline.
