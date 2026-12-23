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

Baseline, `ci-test` profile on Linux (the nightly runner's platform):
block-boss regenerated 2026-12-17 at kernel main `62028648`; pipe tee
generated at `0cf328e4` and reproduced case for case at `62028648`.

| Verdict | Block-boss | Pipe tee |
| --- | ---: | ---: |
| `pass` | 1,765 | 356 |
| `limit` | 113 | 125 |
| `gap` | 3,287 | 737 |
| `wrong` | 12 | 0 |
| `inconclusive` | 823 | 522 |
| `skipped` | 0 | 60 |

The gap rate is 63.5 % on block-boss and 60.5 % on the tee (gaps over pass,
limit, gap and wrong). 616 block-boss passes are held to the box-edge closed
form and 75 tee passes to the circular-rim form. The blend takes 117 ms at
the median and 1.5 s at p95 on block-boss, and 708 ms and 3.0 s on the tee.
A second run of each family, gated against its baseline, reproduced it
case for case.

The oracle abstains wherever it cannot certify a reading, so `inconclusive`
is large:

- 430 block-boss and 28 tee cases have an edge whose exact cross-section no
  station could probe: every station lies within 1.5 setbacks of another
  edge (short boss-foot arcs where the boss straddles a block side, large
  rungs on short edges). Their volume alone cannot tell a chamfer from a
  fillet (`profile_unsampled`).
- 100 tee and 42 block-boss cases have surface or profile points no
  certified reading can place (see *Exact distance limit* below).
- 116 tee and 23 block-boss fillets mesh open or non-manifold.
- 328 block-boss and 278 tee cases have a selected edge whose blending
  no deep sample proves (`edge_sharpness`). An edge counts as blended only
  when every sample deep enough to judge is proven off the result. Most
  are first rungs, whose blends cut shallower than the sampling floor
  (ten times the decided band plus two deflections, and 5 % of the size),
  so the edge has no sample at all. A sample off the result counts only on the side a correct
  blend leaves it, and the result's edges along a selected edge are
  checked between the samples too; no baseline case has a sample on the
  wrong side or a sharp span left between samples.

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
| 855 | block-boss | `chamfer` | `unproven` | `trimming-failure` |
| 794 | block-boss | `fillet` | `unproven` | `trimming-failure` |
| 451 | pipe-tee | `chamfer` | `unproven` | `partial-result` |
| 268 | block-boss | `fillet` | `unproven` | `postcondition-failed`: free boundary edges |
| 148 | pipe-tee | `fillet` | `unproven` | `trimming-failure` |

**P0: 12 `wrong` cases on block-boss, none on the tee.** They were not
fixed in phase 1. Every one is proven: by validation, by the material
probes, by a closed form, or by exact surface readings.

- **An invalid body returned (21 cases at `0cf328e4`, #2442; none at
  `62028648`).** The result failed `validate_solid` with an Euler
  characteristic off by one:
  - chamfers of the boss-foot seams: seeds 35, 153, 259, 364 and 686, in 13 cases;
  - fillets of the boss-foot seams: seeds 468, 658, 689, 713 and 844, in 8 cases.

  The smallest is seed 35, rung 3: a 78.5 × 77 × 24.5 block at (33, −6)
  with an r17.5 boss of height 48.5 at (30.25, −9), its foot seams chamfered
  at d = 5.25. The result had V − E + F = 3 where 2 + L = 4.

  Main's kernel changes up to `62028648` no longer return these bodies:
  12 of the 21 are now `inconclusive` (`profile_unsampled`), 7 refuse
  (`trimming-failure`) and 2 pass (364/2, 689/3).
- **A chamfer that spreads along a tangent run (9 cases, #2443).** Seeds
  89, 232, 534 and 882 chamfer one block edge, and the result also chamfers
  the edges that continue it tangentially: a collinear segment, or a boss
  rim it is tangent to. The result is exactly the chamfer of the G1 chain.
  The planar and analytic chamfer routes do this silently. `chamfer_v2`
  instead refuses (`chamfer-tangent-chain-required`, "chamfer the chain"),
  and the wasm route tries the planar engine first. The oracle now holds a
  chamfer to its unselected G1 continuations. Proven wrong: 89/0–2, 89/4–5,
  882/0–1, 882/3 and 882/5. The other 15 rungs of these seeds (89/3,
  232/0–5, 534/0–5, 882/2, 882/4) show the same defect but stay
  `inconclusive`: each result has an ellipse edge where the bevel meets the
  boss, the exact distance query refuses a body with one, and a mesh
  reading decides nothing.
- **A chamfer that cuts past its edge (3 cases, #2444).** On seed 376 a
  straight block-top edge's line is tangent to the flush boss's top rim
  7.75 beyond the edge's end. The chamfer also bevels that rim, removing
  4.0 mm³ more than the box-edge closed form at rung 1. Proven wrong:
  376/1, 376/3–4; 376/0, 376/2 and 376/5 are `inconclusive` for the same
  reason.

#2445 (a chamfer changing the boss wall 13 above the block top, seed 432,
rung 5) was an oracle false positive: the result's mesh strayed 3.4
deflections from a boss wall the exact query and the boundary test put the
points on. Mesh readings no longer decide a difference. 432/5 is now
`inconclusive` (`profile_unsampled`).

The 12 cases are in the committed baseline's ledger, but the gate does not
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
  minima only on line and circle carriers. On a body with ellipse or walked
  edges (the tee, or a chamfered boss rim) a point the other witnesses
  cannot place stays undecided: the mesh bounds it only from above. On a
  NURBS trim the query's boundary minimum is a local estimate, so it bounds
  from below only on bodies with line and circle edges. The body's own
  boundary test is not used: it decides trim membership against a 32-gon
  inscribed in each curved trim. Most tee fillets that passed through that
  test are now `inconclusive`. A certified distance to ellipse and walked
  carriers would decide them.
- *Platform-dependent results.* A walked tee fillet's surfaces differ
  slightly between Windows and Linux builds (the #2429 runout tee's volume
  reads 31265.816101 and 31265.816050 at every deflection, with identical
  vertices). The tessellator emits non-manifold edges on that result at some
  deflections on both platforms (two at the oracle's deflection on Linux,
  one at 0.005 on Windows), so whether it can be judged depends on the
  platform. Seven block-boss chamfers refuse on one platform and build on
  the other. Baselines are generated on Linux.
- *Tessellation straying past its deflection.* The 432/5 result's mesh lies
  0.038 (3.4 deflections) from its boss wall.
- *A shallow tee cut that changes nothing.* A boolean cut of a box 0.012
  deep into a pipe tee's cap returns the tee unchanged (13 faces, the same
  volume) without an error. Seen while writing an oracle test; not yet
  reduced.
- *Tee construction refusals.* 60 tee cases are skipped because the exact
  boolean pipeline refuses to build the part.
