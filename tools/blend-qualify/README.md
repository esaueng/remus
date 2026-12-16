# Blend qualification

Phase 1 of the [blend capability program](../../docs/roadmap/blend-capability-program.md).
The tool generates parts from seeded recipes, selects edges on them, applies
a fillet or an equal-setback chamfer over a ladder of sizes through the same
route the wasm bindings use, and judges the result against its own input:
no rebuilt twin, only checks that hold for every correct blend. It keeps a
ledger by refusal class that the nightly workflow gates against a committed
baseline.

Tier: native. It links the kernel crates directly and ships nothing to the
browser.

```bash
cargo build -p remus-blend-qualify --profile ci-test
B=target/ci-test/remus-blend-qualify

$B run --family block-boss --seeds 0..1000 --output /tmp/bq --jobs 8 \
  --baseline tools/blend-qualify/baseline/block-boss.json
$B recipe --family pipe-tee --seed 16 --case 0 > recipe.json  # one recipe
$B case --recipe recipe.json                                  # evaluate it in-process
$B case --family pipe-tee --seed 16 --case 0                  # the same, generated
$B baseline --ledger /tmp/bq/ledger.json --output tools/blend-qualify/baseline/block-boss.json
$B gate --ledger /tmp/bq/ledger.json --baseline tools/blend-qualify/baseline/block-boss.json
```

`run` writes `cases.jsonl` (one row per case, recipe included),
`ledger.json`, `ledger.md` and `repros/`. Each case runs in its own worker
subprocess under `--timeout-ms` (default 60 s); a timed-out or crashed case
is `inconclusive` with the phase it stopped in. A case that runs out of time
gets one retry at three times the budget first, so a slower runner does not
turn a finished case into a timeout.

## Recipes

A recipe is JSON and is reproducible from `(family, seed, case)`: the part,
the operation, the selection and the size. The six cases of a seed share
everything but the size, which climbs a ladder of `0.04, 0.08, 0.15, 0.3,
0.5, 0.8` times the part's scale, quantized to 1/32.

**`block-boss`** draws the part exactly as `tools/edit-qualify` does: a block
standing on `z = 0` and a vertical boss whose axis lies near a block corner,
inside or outside the footprint, with a top above or below the block's. The
scale is the smallest of the boss radius, the block's smaller side and the
boss height.

**`pipe-tee`** is the fitting `crates/io/tests/fillet_pipe_tee_runout.rs`
covers (#2429): a run cylinder along x and a branch cylinder up z from the
run's axis, fused, with equal outer diameters 45 % of the time and the branch
0.35–0.85 of the run otherwise. Sixty percent carry through bores at a wall
of 0.12–0.35 branch radii (at least 0.5): the run bore cut through, then the
branch bore cut from the run's axis up. A part away from the origin is
translated after it is built. The scale is the branch radius on the outer
seam; on the bore seam it is the smaller of 2.5 walls and the branch bore's
radius. The tee is not face-unified after its booleans, as in the regression
tests (see *Findings* below).

Operations: `fillet` (65 % of tees, 60 % of block-boss parts) and `chamfer`
with equal setbacks.

| Selection | Block-boss | Pipe tee |
| --- | --- | --- |
| `one_edge` | one sharp edge anywhere, picked by the recipe's `pick` among the sorted candidates | one edge of the outer or bore seam |
| `tangent_chain` | a run of edges joined G1 (within 1e-3 rad), grown from a picked seed | the same, on one seam |
| `all_seams` | every edge where the boss wall meets the block (sides, and the top when the boss stands taller) | every edge of the outer seam, or of the bore seam |
| `feature` | every edge of the boss wall, or of the block top | every edge of the branch's outer wall, or of its bore |

## Routes

The blend runs exactly as the wasm bindings run it:

- **Fillet** (`fillet_solid`): `filter_filletable_edges` (an empty result is
  an `invalid_input` refusal), then `blend_ops::fillet_cascade`. A result with
  any failed edge is a partial blend.
- **Chamfer** (`chamfer_solid`): `planar_chamfer_with_origins` on a snapshot,
  kept only if its shell is closed; otherwise the arena is restored and
  `chamfer_v2` runs with equal distances, also kept only if closed.

The walking fillet rounds whole G1 ridgelines, not just the named edges
(`crates/blend/src/fillet_builder.rs` expands each seed through
`g1_chain::g1_chains`). The oracle applies the same expansion and judges the
fillet over the ridgeline, recording the edge count as `zone_edges`. The
chamfer route chamfers exactly the selection.

## Verdicts

| Verdict | Meaning |
| --- | --- |
| `pass` | The blend built and every check agrees. |
| `limit` | The route refused with a refusal typed `limit` (`refusal_kind().code()`). |
| `gap` | The route refused with any other kind: `unproven`, `unsupported`, `invalid_input`. |
| `wrong` | The route returned a body a check decisively rejects, returned a partial blend, or refused after changing its input. P0. |
| `inconclusive` | A check was undecided, the result mesh is open, or the worker timed out or crashed. |
| `skipped` | The part could not be built or did not verify (validation errors or an open input mesh), or the selection found nothing. Not a blend verdict. |

A refused case is also checked for damage to its input: the same entity
counts, no validation errors, and a volume within 1e-5 relative. A refusal
that leaves its input changed is `wrong` (`refusal_changed_input`).

## Oracle

Every comparison is three-way, as in `tools/edit-qualify`: a quantity
*agrees* when it is within what the measurement resolves, *differs* when it
exceeds a provable bound on measurement error, and is undecided in between.
Only a decided difference (or an invalid result) is `wrong`; an undecided
one is `inconclusive`, never `pass`.

**Measurement.** Both bodies are meshed at a deflection of 1e-4 of the part
diagonal. A result must pass `validate_solid` (`result_invalid`) and mesh
closed and manifold (an open mesh is `inconclusive`, `result_mesh_open`).
Volumes come from `solid_volume` at that deflection.

**Analysis of the selection**, before the blend:

- *Convexity.* At three points of each edge the oracle steps ±1e-3 diagonals
  along `n₁ − n₂` (the faces' outward normals). Air on both sides is convex,
  material on both sides concave; anything else, or edges that disagree, is
  mixed.
- *Reach.* At seven points of each edge, the wedge angle θ between the faces
  gives the setback (`r·cot(θ/2)` for a fillet, the chamfer distance
  otherwise) and the depth the blend cuts into the corner
  (`r(1/sin(θ/2) − 1)` for a fillet, `d·cos(θ/2)` for a chamfer).
- *Zone.* The zone is every point within `ρ = 2 × max(size, largest
  setback) + 4 deflections` of the edges, measured to 256-segment polylines
  of each edge plus a bound on their chord sag.

**Checks on a built result:**

1. *No selected edge is left sharp.* Corner points whose blend depth is
   decisively measurable (over ten times the decided band plus mesh slack,
   and over 5 % of the size) must leave the result's surface. An edge whose
   every such point still lies on the result is `edge_left_sharp`.
2. *Volume sign.* A convex selection must lose material and a concave one
   gain it (`volume_sign`). Mixed selections have no sign check.
3. *Closed form,* where it is exact (`volume_closed_form`):
   - `line_between_planes`: one straight convex edge between two planes,
     each end on a third plane square to the edge, the faces clear of other
     edges for 1.05 setbacks along them and 1.5 across the end caps. The
     change is the wedge's cross-section times the length:
     `r²(cot(θ/2) − (π − θ)/2)` for a fillet, `½d² sin θ` for a chamfer.
   - `circular_rim`: a full circle where a plane square to a coaxial
     cylinder caps it (θ = 90°), both faces clear for 1.5 setbacks. By
     Pappus, `(1 − π/4)r²` swept at a centroid `r(10 − 3π)/(12 − 3π)` in
     from the corner for a fillet, `d²/2` at `d/3` in for a chamfer, around
     the axis at `R ∓ x̄` (outer wall or bore).

   Elsewhere the volume is held only by its sign and the zone envelope.
4. *Zone envelope.* `|ΔV|` must not exceed the zone's volume, `πρ²` times
   the polyline length plus a ball of radius ρ at each open end
   (`volume_outside_zone`).
5. *Material outside the zone.* Probes are taken from three sources:
   - 48 surface samples per body, at ±10 deflections along the normal;
   - 32 uniform probes in the union's box (padded 5 %);
   - up to 240 probes at ±½ and ±1 reach about each edge along both normals,
     their bisector and `n₁ − n₂`.

   A probe is classified only when it is more than 2.5 deflections from both
   meshes and three-ray mesh parity agrees with the exact B-rep classifier.
   Outside the zone the two bodies must agree (`material_outside_zone`).
   Inside it, a convex selection may only remove material and a concave one
   only add it (`material_added_at_convex`, `material_removed_at_concave`).
   No classified probe outside the zone leaves locality undecided.
6. *Surface outside the zone.* Every B-rep vertex, three points of every
   edge, and the mesh vertices strided to 4,000 points in all, taken from
   each body beyond the zone (plus a band), must lie on the other body's
   boundary (`surface_outside_zone`). A zone wider than half the diagonal
   leaves this and check 5 undecided (`zone_too_wide`).

**Bands**, from `tools/edit-qualify`, D the part diagonal:

| Quantity | Agrees | Differs |
| --- | --- | --- |
| Surface distance | `≤ 1e-7·D + 2e-7` | `> 1e-6·D + 4 × the loosest vertex or edge tolerance of either body` |
| Volume, exact readings | `≤ 1e-12` relative | — |
| Volume after refinement at deflection/4 | `≤ 1e-10·V + drift` | `> 1e-5·V + 10 × drift` |

`drift` is how far each volume moved between the two deflections. Surface
distances come from `remus_check::distance`'s exact query, re-read from
three nudged points (the nudge added back) when a trim test is undecidable.
That query certifies edge minima only on line and circle carriers, so on a
body with an ellipse or a walked edge it fails. There the distance is read
from the body's mesh, with a slack of two deflections per mesh reading added
to both bands. The judged quantity is the excess, a point's distance to the
other body minus its distance to its own body. A boolean seam edge whose
curve strays from its faces by more than its tolerance then does not read as
a difference; the row counts such points as `surface_self_off`.

## Classes and the ledger

A class is `verdict|family|op|kind|code|cause`, where `cause` is the refusal
message with every number replaced by `#`. Non-refusals use `-|-` and their
reason. Timeouts and crashes collapse to one class each. `ledger.md`
tabulates:

- the verdicts by operation and by selection;
- the classes, each with an example seed and rung;
- every `wrong` case;
- the gap rate (gaps over pass, limit, gap and wrong);
- blend timing, and the passes held to a closed form.

`repros/` holds `recipe.json` and `row.json` for the first case of each
`wrong` and `gap` class (wrong first, at most `--repros`), with an
`index.json`. `case --recipe repros/<dir>/recipe.json` replays one.

## The gate

`.github/workflows/blend-qualify.yml` runs each family nightly and on
dispatch, one job per family, uploads the ledger, rows and repros, and fails
when:

- any case is `wrong`, or any worker crashed;
- the ledger is missing rows for the seed range;
- any case that passes in `baseline/<family>.json` no longer passes (the
  baseline lists passing cases as index ranges of `(seed − start) × 6 +
  rung`);
- any non-passing class (`gap`, `limit`, `inconclusive`, `skipped`,
  timeouts included) has more cases than the baseline allows; a new class
  counts against zero.

A family whose baseline holds `wrong` cases cannot gate green until they are
fixed. The gate is meant to report them nightly, not to hide them. Raising a
baseline is a reviewed change to its file; lower it when the run reports
classes below baseline.

## Findings

The phase 1 baseline's findings are in the
[program's phase 1 results](../../docs/roadmap/blend-capability-program.md#phase-1-results).
In short, 48 block-boss cases are `wrong`, in four groups:

- invalid bodies from boss-foot seam chamfers and fillets (Euler
  characteristic off by one);
- chamfers that spread silently along a G1 run of the selected edge;
- a chamfer that bevels a boss rim tangent to its edge's line;
- a chamfer that changes the boss wall outside its zone.

Equal-diameter tees mesh open once face-unified, and so do most of their
fillets. That is why tees are not unified here, and why 116 tee fillets are
`inconclusive`.

## Later phases

Out of scope for phase 1:

- shrinking failing cases, and repro bundles beyond `recipe.json` +
  `row.json`;
- `resize_blend` sweeps over an existing blend;
- variable-radius blends;
- vertex blends beyond those the selections produce on their own;
- independent twins (rebuilding the expected blended part).
