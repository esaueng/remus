# Direct-edit capability program

Every edit with a valid result should build within a growing set of part
families. Refusals should converge on proven geometric limits. CI measures and
protects that progress.

Tier: core for direct-edit diagnostics because these operations edit live
handles and journal history. Tier: native for replay and qualification tools.

## Independent oracle

Rebuild the expected part from scratch at the edited parameters. When both
builds agree, the case passes. When the twin builds but the edit refuses, the
case is a capability gap. When the twin proves the requested result impossible
and the edit refuses, the case is a limit. A built result that differs from the
twin is a P0 correctness failure. An inconclusive twin needs investigation.

Start with seeded native block-and-corner-boss generators. Randomize the layout,
including off-axis faces, rounds, chamfers, and sequences of earlier edits.
Try a ladder of edit distances, shrink failing cases, and publish a nightly CI
ledger by refusal code.

## Kernel and field replay

Use certificates as fast paths. After an unproven or unsupported refusal, try
one shared fallback ladder per edit: local rebuild, blend-group removal and
rebuild, then a boolean route. Accept only after exact verification checks
strict validity, absence of new self-contact, the expected topology census,
independent volume, and a watertight mesh. If the routes fail, suggest editing
the source dimension. The editor can collect anonymized gap reproducers with
opt-in consent for nightly replay against kernel main.

## Phases and measures

| Phase | Work |
| --- | --- |
| 0 | Classify refusals, build native replay, and establish the refusal-site baseline in the [inventory](../kernel-maturity/edit-refusal-inventory.md). |
| 1 | Add the independent oracle and nightly block-and-boss generator. |
| 2 | Close gap classes once the generator finds zero gaps in each across a recorded seed count. Begin verification after move and replace operations. |
| 3 | Add part families, operations, longer edit sequences, and the field replay loop. |

Track zero wrong results, zero untyped refusals, a gap rate that cannot rise in
CI, and preview and commit latency.

## Phase 1 results

The generator and oracle live in `tools/edit-qualify` ([README](../../tools/edit-qualify/README.md)).
`.github/workflows/edit-qualify.yml` runs seeds `0..1000` of the
block-and-corner-boss family nightly (six ladder rungs each, 6,000 cases) and
fails on any `wrong` case or on a gap class above
`tools/edit-qualify/baseline/block-boss.json`.

First baseline, 2026-11-29, kernel `949c8a86`, `ci-test` profile: 248 s wall
on 16 local workers (2,371 CPU-seconds; about 15 minutes on a 4-core
runner).

| Verdict | Cases |
| --- | ---: |
| `pass` | 1,561 |
| `gap` | 1,853 |
| `mislabelled_limit` | 39 |
| `limit` | 304 |
| `wrong` | 25 |
| `inconclusive` | 802 |
| `skipped` | 1,416 |

The gap rate is 50.0 %: 1,892 gaps and mislabelled limits out of 3,782
decided cases. The edit under test takes 12 ms at the median and 129 ms at
p95. The top gap classes:

| Cases | Edit | Kind | Code / cause |
| ---: | --- | --- | --- |
| 741 | `boss_radius` | `unproven` | `topology_change`: partial-wall vertex does not slide along an outward edge that clears the sweep |
| 160 | `move_face` | `unproven` | `topology_change`: support-surface intersection produced # records and # replacement edges |
| 145 | `boss_radius` | `unproven` | `unsupported_move_face`: `partial_wall_side_tangency` |
| 121 | `boss_radius` | `unproven` | `topology_change`: partial-wall sweep may contact a source edge |
| 103 | `move_face` | `unproven` | `topology_change`: rebuilt analytic edge lost its source trim branch |

Mislabelled limits: 22 `move inverts source edge` and 16 `resized partial
wall no longer cuts its side plane` refusals, plus 1 `wall_meets_face`
diameter refusal, are typed `limit` where the twin builds with unchanged
topology.

**P0.** All 25 `wrong` cases fall into two defects.

- **A dropped block corner.** Shrinking the boss, or moving a block face, so
  that a block corner the boss used to cover now lies outside the boss disc
  returns the old topology with that corner's material missing. The minimal
  case is a 64 × 36 × 21 block at the origin with an r8.5 boss of height 34
  at (59.75, 3.25), shrunk to r5. The result is 45 mm³ short of the closed
  form.
- **A detached boss built.** A block face moved far enough to detach the
  boss, or to leave it only touching, still builds. With a seam chamfer, the
  chamfer plane is stretched into a bridge to the boss.

Of the inconclusive cases, 592 are twins whose display mesh is open. A boss
taller than the block, with its axis outside the footprint, tessellates its
wall to zero triangles without an error. Of the 1,416 skipped cases, 1,242
are construction blends the blend engine refuses on the fresh part (on both
sides), 84 are prior offsets that detach the boss and 90 are top-edge
selections an offset left empty. All are reported in the ledger and none is a
direct-edit verdict.
