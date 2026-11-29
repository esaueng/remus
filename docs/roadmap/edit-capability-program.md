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
block-and-corner-boss family nightly (six ladder rungs each, 6,000 cases). It
fails on any `wrong` case or crash, or on any non-passing class (timeouts
included) above `tools/edit-qualify/baseline/block-boss.json`, so a case can
leave `pass` only through a reviewed baseline change.

Baseline, 2026-11-29, `ci-test` profile, after two rounds of independent
review tightened the oracle (an exact bidirectional surface-distance check
over every vertex, three points on every edge and the mesh; bands from the
kernel's tolerance, not an entity's). The committed baseline is measured on
kernel main plus the corner fix (esaueng/remus#2051), which the nightly
workflow lands with or after. A run takes about 270 s wall on 16 local
workers (about 2,600 CPU-seconds; an estimated 15–20 minutes on a 4-core
runner).

| Verdict | Kernel main (`94f70fff`) | Main + #2051 (committed baseline) |
| --- | ---: | ---: |
| `pass` | 1,497 | 1,495 |
| `gap` | 1,853 | 1,848 |
| `mislabelled_limit` | 39 | 39 |
| `limit` | 304 | 345 |
| `wrong` | 32 | 0 |
| `inconclusive` | 859 | 857 |
| `skipped` | 1,416 | 1,416 |

The gap rate is 50.8 % on main and 50.6 % with #2051 (gaps and mislabelled
limits over decided cases). The edit under test takes 14 ms at the median
and about 160 ms at p95. #2051 turns all 32 `wrong` cases into limits typed
from the twin's topology change, 6 gaps into limits, and two passes into
limits: seed 768, rungs 4 and 5, whose history-mode face moves passed through
a dropped corner that the later boss growth covered again. Seed 233, rung 4
moves from `inconclusive` to a new gap class (a block corner that would cross
a cylinder wall it stands outside). The top gap classes:

| Cases (main + #2051) | Edit | Kind | Code / cause |
| ---: | --- | --- | --- |
| 741 | `boss_radius` | `unproven` | `topology_change`: partial-wall vertex does not slide along an outward edge that clears the sweep |
| 160 | `move_face` | `unproven` | `topology_change`: support-surface intersection produced # records and # replacement edges |
| 140 | `boss_radius` | `unproven` | `unsupported_move_face`: `partial_wall_side_tangency` |
| 121 | `boss_radius` | `unproven` | `topology_change`: partial-wall sweep may contact a source edge |
| 103 | `move_face` | `unproven` | `topology_change`: rebuilt analytic edge lost its source trim branch |

Mislabelled limits: 22 `move inverts source edge` and 16 `resized partial
wall no longer cuts its side plane` refusals, plus 1 `wall_meets_face`
diameter refusal, are typed `limit` where the twin builds with unchanged
topology.

**P0 on kernel main, fixed by #2051.** The 32 `wrong` cases fall into two defects (22 and 10 cases).

- **A dropped block corner.** Shrinking the boss, or moving a block face, so
  that a block corner the boss used to cover now lies outside the boss disc
  returns the old topology with that corner's material missing. The minimal
  case is a 64 × 36 × 21 block at the origin with an r8.5 boss of height 34
  at (59.75, 3.25), shrunk to r5. The result is 45 mm³ short of the closed
  form. The narrowest cases found (seed 549, rungs 1 and 4) leave a corner
  sliver 0.004 thick that changes the volume by only 1e-8; in rung 1 every
  corner of the twin's sliver face lies on the edited body.
- **A detached boss built.** A block face moved far enough to detach the
  boss, or to leave it only touching, still builds. With a seam chamfer, the
  chamfer plane is stretched into a bridge to the boss.

Of the inconclusive cases, 592 are twins whose display mesh is open, and 72
have surface points that neither the exact distance query nor the
classifier's boundary test can read. A boss
taller than the block, with its axis outside the footprint, tessellates its
wall to zero triangles without an error. Of the 1,416 skipped cases, 1,242
are construction blends the blend engine refuses on the fresh part (on both
sides), 84 are prior offsets that detach the boss and 90 are top-edge
selections an offset left empty. All are reported in the ledger and none is a
direct-edit verdict.

## Phase 2: verify-after fallback

Tier: core. The accepted result edits live handles and journal history
through the edit that runs the fallback.

A certificate stays the fast path. When it refuses `unproven` (it could not
prove the edit clear, which does not prove the edit invalid), the edit may
climb one shared ladder of rungs. Each rung builds the result another way
and is accepted only when an independent construction rebuilds the same
body. The shared pieces live in `crates/operations/src/verify_after.rs`:

- `Ladder`: started only after an `unproven` refusal. A `limit`, an
  `unsupported` or an `invalid_input` refusal is returned as is. Each rung
  runs in its own transaction. When no rung is accepted, the certificate's
  refusal is returned unchanged, so a case the fallback cannot verify keeps
  its kind, code and reason on the wire.
- `bodies_agree`: the acceptance check. A rung is accepted only when the
  candidate and the witness are both strictly valid and both mesh closed and
  manifold. Their face census by surface type, face, edge and vertex counts
  (with an edge chain split at a vertex between the same two faces counted as
  one edge) and shell sizes must match. Their volumes must agree within
  `1e-12` relative, or within `1e-10` plus the drift of a reading refined
  four times, and that drift must stay below `1e-9`, so only an exact reading
  can accept. Every B-rep vertex, three points on every edge and up to 4,000
  mesh vertices from a seeded start on each body must lie within `1e-7` of
  the part diagonal plus `2e-7` of the other body's boundary, by exact
  point-to-solid distance.

### First slice: partial boss-wall resizes

`push_pull::resize_cylindrical_face` on a partial wall
(`resize_partial_cylindrical_face`, the plain path) and
`resize_cylindrical_face_with_entity_evolution` (the journaled path, also
the sharp edit inside blend-group edits and prepared group commits) both go
through `replace_partial_wall`. Its one rung does this:

1. `remus_offset::replace_surface_deferring_clearance` runs the
   topology-preserving rebuild without the refusing
   `partial_cylinder::validate_clearance` check. Only that certificate's
   `unproven` refusals are deferred. Every other check and postcondition
   still runs: the hidden-corner and detachment limits in `wall_corners.rs`,
   the rebuilt edge and wire censuses, strict validation, the divergence
   volume and the resized-wall checks. A rebuild any of them refuses returns
   the certificate's refusal unchanged.
2. `push_pull/wall_witness.rs` builds the witness on a private arena from
   the untouched source with the boolean engine, the way a fresh part is
   built. It cuts the old boss away (the cylinder just outside the old
   radius over the wall's span, less the prism behind the wall's side
   planes), then fuses the cylinder at the new radius over the wall's exact
   span, and unifies.
3. `bodies_agree` compares the rebuild with the witness.

Every check that can decline runs on private arenas: the trial rebuild on a
copy of the source, the witness, and the caller's postconditions (the
divergence volume, closed shell and resized-wall checks) on the trial. A
declined rung therefore leaves the live arena exactly as the certificate's
refusal left it, handle slots included: a rollback restores live entities
but keeps allocation high-water marks, so declining after a live write would
shift every later handle. Once the trial is accepted, it is copied into the
live arena exactly, with its face, edge and vertex maps carried through the
copies to the source's indices, so history is the rebuild's own. Nothing on
that path declines; an error there is an internal error. The witness is
discarded. Test-only hooks force a decline at the rung's last decline point
on the plain, journaled and blend-group routes
(`push_pull/verify_after_tests.rs`).

**Why acceptance is sound.** The two constructions share only the edit's
reading, and nothing either one computes. The rebuild assumes that the
moving wall meets nothing but its own neighbours, which is the claim the
certificate could not prove, and it re-intersects only those neighbours.
The boolean assumes nothing about contacts and computes every intersection
of the new cylinder with the whole body. When the sweep reaches a face or
edge the rebuild did not re-intersect, the two differ in census, volume or
surface, and the edit keeps its refusal. The shared reading is that material
behind the wall's side planes (the block it stands against) stays and
everything else within the wall is the boss. Where that reading fails, a
hidden block corner crosses the wall, which `wall_corners` proves and
refuses as a `limit` before any comparison. Any other material the witness's
cut removes and does not put back makes the two disagree. The independence
of the comparison is what #2051 lacked: the rebuild's own divergence volume
reads the same topology-preserving model, so it agrees with a wrong body by
construction. Seed 470, rung 5 is the case in point. Without its
certificate the rebuild builds a body 1e-3 off the fresh part, and the
witness refuses it.

**Drag path.** Preview frames (display-only blends) skip the ladder and
keep the certificate's refusal. A rung costs a rebuild and a copy, three booleans, a
unify, two meshes and up to about 10,000 exact distance queries. On the
generator's parts that is 163 ms at the median and 564 ms at p95, too slow
for a frame. The commit runs the ladder, so a frame can refuse a value its
commit builds.

**What the engine limits.** The witness avoids two boolean-engine failures
it hit. First, a tool whose cap plane meets the old partial wall along its
rim keeps the section circle whole across the wall's angular gap, and shell
assembly then refuses an endless cylinder face. That is why the witness cuts
the boss away before it fuses. Second, a cylinder whose seam the hidden
prism cuts away comes out non-manifold, so the witness turns its cylinders'
seam to the direction clearest of the prism. The remaining witness failures
are mostly cuts whose faces lie on the block's side planes, many of them on
a boss tangent to a block face. They are boolean-engine follow-ups, not
fallback work.

### First-slice results

Measured with the generator (`tools/edit-qualify`), seeds `0..1000`, 6,000
cases, `ci-test` profile, 20 local workers. The main column is the committed
baseline before this change. The committed baseline
(`tools/edit-qualify/baseline/block-boss.json`) now records the 430 new
passes and the lowered class.

| Verdict | Main | With the fallback |
| --- | ---: | ---: |
| `pass` | 1,495 | 1,925 |
| `gap` | 1,848 | 1,418 |
| `mislabelled_limit` | 39 | 39 |
| `limit` | 345 | 345 |
| `wrong` | 0 | 0 |
| `inconclusive` | 857 | 857 |
| `skipped` | 1,416 | 1,416 |

The only verdicts that change are 430 `boss_radius` cases, from `gap` to
`pass`. The gap rate falls from 50.6 % to 39.1 %. No case that passes on main
changes.

| Target class (`boss_radius`, `unproven`) | Main | With the fallback |
| --- | ---: | ---: |
| partial-wall vertex does not slide along an outward edge that clears the sweep | 741 | 311 |
| partial-wall sweep may contact a source edge | 121 | 121 |
| `partial_wall_side_tangency` | 140 | 140 |

Why the 572 target cases that still refuse do (read from a traced run):

- In 274, the rebuild itself fails without the certificate. These are
  topology changes the rebuild cannot express. In 94 of them a block corner
  would cross the wall, and `wall_corners` refuses it: in 88 an exposed corner
  the growing wall reaches (`unproven`), and in 6 an absorbed corner the
  shrinking wall uncovers.
- In 278, a witness boolean fails, mostly with cutter faces on the block's
  side planes, and often on a boss tangent to a block face.
- In 10, the witness disagrees with the rebuild.
- In 10, the rebuild's own divergence-volume postcondition declines.

Closing the other two classes needs a second rung, a construction other
than the topology-preserving rebuild, with its own independent check. It
does not need a looser check.

| `boss_radius` edit time | Main median / p95 | With the fallback |
| --- | ---: | ---: |
| All 2,454 decided or inconclusive cases | 17.6 / 145 ms | 56.7 / 257 ms |
| Cases passing on main (path unchanged) | 58.5 / 158 ms | 60.1 / 160 ms |
| Newly built cases | 0.5 / 35 ms (refused) | 163 / 564 ms |
| Target cases still refused | 0.5 / 47 ms | 17.4 / 90 ms |
