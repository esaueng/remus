# Blend capability program

Every fillet and chamfer with a valid result should build within a growing
set of part families. Refusals should converge on proven geometric limits.
CI measures and protects that progress.

Tier: core for the blend routes the bindings expose. Tier: native for the
qualification tool.

## Independent oracle

A blend's expected result can be judged without rebuilding it. A correct
blend:

- is a valid closed solid;
- rounds or bevels every selected edge;
- removes material at a convex edge and adds it at a concave one, by the
  exact closed form where one exists;
- changes nothing farther from the selected edges than a stated multiple of
  the blend's reach.

A result that breaks one of these decisively is a P0 correctness failure. A
refusal typed `limit` is a limit, and any other refusal is a capability gap.
A check the measurement cannot decide is inconclusive. Rebuilt twins (the
expected blended part built another way) are a later phase.

Start with seeded native generators:

- the block-and-corner-boss family of the [direct-edit program](edit-capability-program.md);
- the pipe tee of #2429, with equal and unequal diameters and optional bores.

Blend one edge, a tangent chain, every seam or every edge of a feature over a
ladder of sizes, through the routes the wasm bindings use, and publish a
nightly CI ledger by refusal code.

## Phases and measures

| Phase | Work |
| --- | --- |
| 1 | Add the twin-free oracle, the block-boss and pipe-tee generators, and the nightly gate. |
| 2 | Shrink failing cases and emit replayable bundles; sweep `resize_blend` over existing blends. |
| 3 | Add variable-radius blends, vertex blends beyond those the selections produce, and independently rebuilt twins. |
| 4 | Close gap classes once the generator finds zero gaps in each across a recorded seed count; add part families. |

Track zero wrong results, zero untyped refusals, a gap rate that cannot rise
in CI, and blend latency.

## Phase 1 results

The generator and oracle live in `tools/blend-qualify` ([README](../../tools/blend-qualify/README.md)).
`.github/workflows/blend-qualify.yml` runs one job per family nightly:

- seeds `0..1000` of block-boss (6,000 cases);
- seeds `0..300` of pipe-tee (1,800 cases).

Each job fails on any `wrong` case or crash, on a lost baseline pass, or on
any non-passing class (timeouts included) above
`tools/blend-qualify/baseline/<family>.json`.

Baseline, 2026-12-16, `ci-test` profile, kernel main at `0cf328e4`.

| Verdict | Block-boss | Pipe tee |
| --- | ---: | ---: |
| `pass` | 2,537 | 759 |
| `limit` | 113 | 125 |
| `gap` | 3,279 | 737 |
| `wrong` | 48 | 0 |
| `inconclusive` | 23 | 119 |
| `skipped` | 0 | 60 |

The gap rate is 54.9 % on block-boss and 45.5 % on the tee (gaps over pass,
limit, gap and wrong). 735 block-boss passes are held to the box-edge closed
form and 117 tee passes to the circular-rim form. The blend takes 106 ms at
the median and 1.4 s at p95 on block-boss, and 678 ms and 2.8 s on the tee.

Timing, measured on one machine at `--jobs 4`:

- block-boss: 1.7 s a seed;
- pipe tee: 5.8 s a seed;
- edit-qualify for comparison: 3.3 s a seed.

Edit-qualify's 1,000 seeds take 22–28 minutes on CI's 4-core runner. So each
blend job should take about half that, an estimate not yet measured on CI,
and the two jobs together use about the runner time of edit-qualify.

Top gap classes:

| Cases | Family | Op | Kind | Code / cause |
| ---: | --- | --- | --- | --- |
| 907 | block-boss | `fillet` | `unsupported` | `unsupported-vertex-blend`: # stripes meet |
| 846 | block-boss | `chamfer` | `unproven` | `trimming-failure` |
| 791 | block-boss | `fillet` | `unproven` | `trimming-failure` |
| 451 | pipe-tee | `chamfer` | `unproven` | `partial-result` |
| 268 | block-boss | `fillet` | `unproven` | `postcondition-failed`: free boundary edges |
| 148 | pipe-tee | `fillet` | `unproven` | `trimming-failure` |

**P0: 48 `wrong` cases on block-boss, none on the tee.** They were not
fixed in phase 1.

- **An invalid body returned (21 cases).** The result fails
  `validate_solid` with an Euler characteristic off by one:
  - chamfers of the boss-foot seams: seeds 35, 153, 259, 364 and 686, in 13 cases;
  - fillets of the boss-foot seams: seeds 468, 658, 689, 713 and 844, in 8 cases.

  The smallest is seed 35, rung 3: a 78.5 × 77 × 24.5 block at (33, −6)
  with an r17.5 boss of height 48.5 at (30.25, −9), its foot seams chamfered
  at d = 5.25. The result has V − E + F = 3 where 2 + L = 4.
- **A chamfer that spreads along a tangent run (20 cases).** Seeds 89, 232,
  534 and 882 chamfer one block edge, and the result also chamfers the
  edges that continue it tangentially: a collinear segment, or a boss rim it
  is tangent to. The result is exactly the chamfer of the G1 chain, which
  passes when judged over the chain. The planar and analytic chamfer routes
  do this silently. `chamfer_v2` instead refuses
  (`chamfer-tangent-chain-required`, "chamfer the chain"), and the wasm
  route tries the planar engine first.
- **A chamfer that cuts past its edge (6 cases).** On seed 376 a straight
  block-top edge's line is tangent to the flush boss's top rim 7.75 beyond
  the edge's end. The chamfer also bevels that rim, removing 4.0 mm³ more
  than the box-edge closed form at rung 1.
- **A chamfer that changes the boss wall (1 case).** On seed 432, rung 5,
  chamfering the block top's edges at d = 5 changes the boss wall 13 above
  the block top, outside the 10-wide zone.

The 48 cases are in the committed baseline's ledger, but the gate does not
allow any `wrong`. The block-boss job fails nightly until they are fixed,
and the tee job gates normally.

**Measurement findings.**

- *Unified equal tees mesh open.* `unify_faces_checked` on an equal-diameter
  tee, bored or not, leaves a body that validates but tessellates with
  hundreds of boundary edges. The generator leaves tees un-unified, as the
  #2429 regression tests do.
- *Filleted tees mesh open.* 116 tee fillets validate but mesh open and stay
  `inconclusive`. All but one are on equal tees, on the outer or the bore seam.
- *Exact distance limit.* The exact point-to-solid distance certifies edge
  minima only on line and circle carriers, so the tee's ellipse and walked
  edges are measured from the mesh with a stated slack.
- *Tee construction refusals.* 60 tee cases are skipped because the exact
  boolean pipeline refuses to build the part.
