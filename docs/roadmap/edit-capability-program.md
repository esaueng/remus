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

### Qualifying moves over ambiguous rim bands

The block-and-boss generator builds its chamfers without journal entries.
The kernel asks for a chamfer-or-draft decision when the band supports
both readings. The qualification runner checks the default typed refusal
and byte-identical arena state, then supplies the recipe's `chamfer`
reading for the move under test. This family has no draft or taper
feature. A retry still has to pass the independent twin comparison, with
any decisive difference counted as `wrong` (P0). The ledger reports the
retried cases by resolution and verdict.

In the paired 6,000-case run against main at `8d9ff1ae`, 75 moves used
`chamfer`. Of those, 22 passed, 45 exposed downstream refusals with a
verified twin, six stayed limits, and two stayed inconclusive. The 24
ambiguous-rim gaps still in the ledger came from earlier replayed offsets.
Across the full run, every main pass still passed and there were zero
wrong results.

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
wall to zero triangles without an error (fixed; see
[Inconclusive twins: unified boss walls](#inconclusive-twins-unified-boss-walls)). Of the 1,416 skipped cases, 1,242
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
does not need a looser check. The third slice below adds it.

| `boss_radius` edit time | Main median / p95 | With the fallback |
| --- | ---: | ---: |
| All 2,454 decided or inconclusive cases | 17.6 / 145 ms | 56.7 / 257 ms |
| Cases passing on main (path unchanged) | 58.5 / 158 ms | 60.1 / 160 ms |
| Newly built cases | 0.5 / 35 ms (refused) | 163 / 564 ms |
| Target cases still refused | 0.5 / 47 ms | 17.4 / 90 ms |

### Second slice: the witness booleans

Of the 572 target cases the first slice left refused, 278 were declined
because a witness boolean failed: 270 in the cut that strips the boss, 6 in
the fuse at the new radius and 2 in the cut that builds the cutter. Traced
on minimal reproducers built from primitives through the public boolean
API, the strip failures came from two engine defects. Neither is
specific to the witness, and both are fixed in the engine. The witness
construction is unchanged (its declines now name the boolean that failed),
so the first slice's independence argument stands as written: the witness
shares only the edit's reading (axis, radius, span, side planes) with the
rebuild.

- **A chord left as a slit (planar face splitter).** The cutter's flat
  face on the block's side plane meets the block's bottom along the chord
  where that plane crosses the boss foot. The chord joins the two corners
  where the bottom's straight edges meet the foot's arc and continues those
  edges straight on at both ends. The wire walker ranks a straight
  continuation last, so it ran round the arc and left the chord out and
  back as a two-edge loop of its own. The bottom stayed whole and the cut
  came out open. The existing DCEL repair for a spur (#1246) did not count a
  two-edge slit as one, read its loops through pcurves that fold on reversed
  boundary arcs, and ran for one section only. It now counts slits,
  samples loops through the plane frame and counts only loops that enclose
  area as regions. When the established partition of a planar face fails
  its checks, `split_face_2d` retries once with the repair admitted for any
  number of sections (a boss over a block corner leaves two chords meeting
  inside its foot). The retry starts from the split registry as it stood
  before the first attempt, and its result is kept only when it passes the
  same partition checks. Otherwise the registry and the result are the
  first attempt's, as before.
- **A non-convex body read as convex (analytic classifier).**
  `try_build_convex_analytic` accepted a body as the intersection of its
  faces' half-planes and the boss cylinder when the vertex centroid lay
  inside them. A block with a boss standing on its face passes that test,
  and the block face's half-plane then voted the boss's interior Outside,
  so the cutter's face inside the boss was dropped. The builder now
  proves the solid inside every constraint before it answers: each
  constraint's excess is a convex function, every admitted face is ruled,
  so its largest value over the solid lies on an edge, and each edge is
  read point by point in the constraint's own coordinates (relative to its
  origin, as the classifier reads it). A segment is exact at its ends, and
  a positive-weight NURBS is bounded by its control polygon. A circle or
  ellipse arc passes in closed form when it lies on its own constraint;
  otherwise it is sampled from the point itself, and bounded between
  samples by the second derivative of a degree-two trigonometric
  polynomial, bisected near a touch. Every computed excess carries an
  explicit rounding allowance, and a bound that cannot clear the slack
  declines the model rather than accepting it. Review of #2055 found three
  faults in earlier versions of this proof:
  - It read a round constraint as the edge's largest radius less its
    least allowed one, which declined every seamed cone and every oblique
    rim.
  - It sampled an expanded polynomial that cancellation could make
    certify a huge arc leaving its cylinder.
  - It formed world-level sums that inflated a far cone's radius.

Regression tests for the classifier cover cones between oblique planes,
built from exact topology since the engine cannot yet cut a cone along an
ellipse (`oblique_cone_tests` in `crates/algo/src/classifier/analytic.rs`,
with the edge bounds in `round_bound_tests`), and a cylinder under an
oblique cap through the public split
(`crates/operations/tests/regress_convex_analytic_classifier.rs`).
Regression tests through the public boolean API
(`crates/operations/tests/regress_boss_witness_booleans.rs`) check closed-form
volumes, strict validation, watertight meshes and ray-cast probes at scales
0.01, 1 and 100. They cover a boss centred on a block face (strip and
regrow), the generator's seed 161 (a boss over a block corner, where it
stands: from the origin the same cut built before), and the sliver a cutter
0.1 off the face leaves. Each fails on main.

| Verdict | First slice (committed baseline) | With the engine fixes |
| --- | ---: | ---: |
| `pass` | 1,925 | 2,156 |
| `gap` | 1,418 | 1,214 |
| `mislabelled_limit` | 39 | 39 |
| `limit` | 345 | 345 |
| `wrong` | 0 | 0 |
| `inconclusive` | 857 | 854 |
| `skipped` | 1,416 | 1,392 |

The gap rate falls from 39.1 % to 33.4 %. No case that passes on main
changes, and no new class appears. The 231 new passes are all `boss_radius`
cases whose witness strip failed. The engine fixes also let construction
chamfers and twins build that failed before: 24 skipped cases and 3
inconclusive ones are now decided, all as gaps in existing typed classes,
and 6 skipped cases move from a chamfer skip to the blend-cliff skip. That
raises six classes: `quarter_wall_rim_shape`, `wall_boundary_curve`, the
swept-face move gap and the blend-cliff skip by 6 each, and
`unsupported_neighbor` and `ambiguous_rim_chamfer` by one each. Every case
behind a rise was undecided before, and the committed baseline records the
new counts.

| Target class (`boss_radius`, `unproven`) | First slice | With the engine fixes |
| --- | ---: | ---: |
| partial-wall vertex does not slide along an outward edge that clears the sweep | 311 | 93 |
| partial-wall sweep may contact a source edge | 121 | 115 |
| `partial_wall_side_tangency` | 140 | 140 |

The vertex class gives 219 cases to `pass` and takes one newly decided case;
the sweep-contact class gives 12 and takes 6. Why the 278 now go (from traced runs):

| Root cause | Cases |
| --- | ---: |
| Pass: the splitter fix alone | 212 |
| Pass: the classifier fix alone (6) or both fixes together (13) | 19 |
| Now refused by a correct comparison: the rebuild differs from the twin (−1e-4 to −4e-2 of the volume, witness equal to it to 1e-15): volume (14) or census (6) | 20 |
| Still a witness boolean failure: a boss taller than its block on a side plane, whose wall face the strip leaves unsplit; and a fuse onto a filleted or chamfered top (seeds 537, 665) | 14 |
| The comparison cannot measure a surface point (seeds 162 and 347, with blends; the rebuild matches the twin to 1e-13) | 7 |
| The witness volume reads 1e-8 off a rebuild equal to the twin (seed 50, filleted top) | 3 |
| The divergence-volume postcondition declines a rebuild equal to the twin | 3 |

**The first slice's other declines.** Of the 10 cases where the witness
disagreed, 470-5 is the correct refusal the first slice describes. The
other 9 (seeds 543 and 655, filleted tops) have a rebuild equal to the twin
exactly while the witness's volume reads 2e-9 to 1.5e-8 off, so the
witness is at fault, not the rebuild. Of the 10 divergence-volume
declines, 8 (seeds 232, 470 rungs 3–4, 478) have a rebuild equal to the
twin: `partial_wall_volume_change` refuses a side plane that does not cut
the wall at both radii, though the rebuild is right. In the other two
(seed 852, a seam chamfer) the witness agrees with the rebuild. The twin
re-solves the chamfer at the new radius while both keep its plane as a side
(the qualifier's blend-semantics allowance), so this is not a wrong result.

| `boss_radius` edit time | First slice median / p95 | With the engine fixes |
| --- | ---: | ---: |
| All 2,310 decided or inconclusive cases | 60.2 / 262 ms | 90.5 / 298 ms |
| Cases passing on main (path unchanged) | 119.7 / 265 ms | 121.4 / 264 ms |
| Newly built cases | 22.5 / 45 ms (refused) | 108 / 232 ms |
| Target cases still refused | 1.0 / 109 ms | 1.0 / 293 ms |

Both columns were measured on one machine with 24 workers, so they differ
from the first slice's table. Refused target cases cost more at p95 because
more of them now run the whole witness and decline at the comparison.

**Found, not fixed.** `try_build_cylinder_classifier` is used for a solid
with cone faces too. On a cylinder chamfered by a coaxial cone at its top,
its pipe model ignores the cone and votes points between the chamfer and
the cylinder's radius Inside (`(4.9, 0, 11.5)` on an r5 cylinder of height
10 with a cone to r3 at height 12), on main as well. Every GFA sub-face that
classifier decides on such a body is at risk. The fix is to send solids
with cone faces past it, measured on its own.

## Mislabelled limits

A `limit` tells the user the edit is impossible, so it must be a proof.
The Phase 1 ledger had 39 `mislabelled_limit` cases: edits refused typed
`limit` whose twin builds with the face/edge/vertex counts of the part
before the step. They fell into three refusals:

| Cases | Edit | Refusal | Site |
| ---: | --- | --- | --- |
| 22 | `move_face` | `topology_change`: move inverts source edge # | `validate_edge_directions` (`crates/offset/src/move_faces/multi.rs`) |
| 16 | `boss_radius` | `topology_change`: resized partial wall no longer cuts its side plane | `partial_cylinder::validate_clearance` |
| 1 | `boss_radius` | `cylinder-diameter-unbuildable` (`wall_meets_face`), wrapping the side-plane refusal | the blend-group resize's sharp step (`blend_cluster/edit.rs`) |

Both kernel refusals are proofs only while every face the edit does not
select keeps its carrier. Read with traced repros, the cases split two ways.

**The oracle was wrong in 11 cases.** Counts miss a rearrangement. A block
corner hidden in the boss wall that comes out of it, when the block face is
moved past it (seed 797, rung 1) or the boss shrinks off a block side it
crossed (seed 793, rung 0), trades the wall's seam on one side for a second
seam on the other, and the block gains one corner edge for the one it hid:
the twin's topology changes and the counts do not. The oracle now also
compares the twin's face adjacency graph (`adjacency_signature` in
`tools/edit-qualify/src/oracle.rs`: a Weisfeiler–Lehman signature over
surface types, loop sizes and edge curve types, which is
isomorphism-invariant, so a different signature proves a different
topology). These 11 are correct limits.

**The kernel was wrong in the other 28** (13 moves, 14 side-plane resizes
and the diameter refusal; the oracle fix took 9 moves and 2 resizes). In
each the face that fails is a chamfer that the twin re-solves at the edited
parameters with its topology kept:

- a seam chamfer between a block side and the boss wall, whose bottom edge
  a block-face move turns around, or whose plane, one of the partial wall's
  side planes, a shrinking wall leaves (the diameter refusal copies its
  kind from that refusal on the sharp step);
- the small planar cap a top-edge chamfer is closed with against the boss
  wall, which is also one of the wall's side planes.

Neither proves that no result exists, so both refusals are now typed
`unproven` when the failing face is a blend, with code and reason
unchanged. `OffsetError::limit_assumes_fixed_supports` names the two
refusals. The operations layer
(`crates/operations/src/push_pull/blend_support.rs`, called where the
planar move and `replace_partial_wall` return them) retypes one when its
named face, or a face of its named edge, is a recognized band or chamfer
stripe, a stripe's end cap (a boundary face of the stripe's cluster lying
within two blend sizes of one of its sharp vertices), or a seam chamfer.
Blend recognition does not read plane-to-cylinder seam chamfers, so these
are recognized geometrically: a plane strip parallel to the wall's axis
and oblique to a second plane, with one axial line edge on the wall and one
on that plane along the same stretch of the axis, set back from where the
plane meets the wall by one distance `d`, along the plane and as an arc of
length `d` round the wall (chord `2 r sin(d / 2r)`), as the chamfer engine
cuts it. Review of #2069 found that a looser first version, which asked only
that both edges lie within half the radius of that line, also read a sharp
block side as a chamfer where a boss over the block's corner leaves it as a
narrow strip between the corner and the seam (a 40 × 30 × 12 block, an r4.9
boss at (4, 3) shrunk to r3.75); the strip meets its neighbour square and
its setbacks differ, so it is a limit again. Sharp variants pin it: the
review case, its mirror, another offset and radius, and an oblique sharp
fill with unequal setbacks. The setbacks are compared relative to the
part's scale (the larger of the radius and the axis's distance from the
origin), so a part reads the same at any size.

Geometry alone cannot tell a seam chamfer from a side sketched in its exact
shape (the re-check of #2069: a block whose outline runs 0.5 short of the
seam and out to a point 0.5 of arc round the wall). So the journal decides
first, as it does for rim chamfers (#1957): a face a `fillet`, `chamfer` or
`resize_blend` entry made is a blend; a face an `extrude`, `revolve`,
boolean or `split` entry made, with no blend entry anywhere in its lineage
since, is not, and its lost side plane stays a `limit`. The shape decides
only when the record does not: on an imported or unjournaled body, or when
a blend touched the face's lineage without making it (the chamfer engine
records a seam chamfer's plane as modified from the block side it
replaces). The qualifier builds without the journal, and its repro arenas
carry none, so every case in the ledger and every repro-body test takes the
shape path; the sketched-side test and the operations unit tests take the
history path. A partial-wall refusal retyped `unproven` may now reach the
verify-after ladder. No case in the run builds through it.

On sharp bodies both refusals stay `limit`, and the hidden-corner and
detachment limits in `wall_corners.rs` are unchanged.
`crates/io/tests/edit_blend_support_refusals.rs` pins one case from each
group on the qualifier's shrunk repro bodies (the four `unproven` tests fail
on main), and two sharp limits (seeds 797 and 793) through the public move
and resize. `tools/edit-qualify/tests/oracle.rs` pins the oracle's reading
of seed 797, rung 1, and a pair the first signature confused (review of
#2069): plates extruded with a triangular and a pentagonal hole and with two
square holes, alike in counts and in which faces meet which, whose caps
differ only in their loops. The signature now starts each face from its
loop sizes.

| Verdict | Before (main) | After |
| --- | ---: | ---: |
| `pass` | 2,156 | 2,156 |
| `gap` | 1,214 | 1,255 |
| `mislabelled_limit` | 39 | 0 |
| `limit` | 345 | 343 |
| `wrong` | 0 | 0 |
| `inconclusive` | 854 | 854 |
| `skipped` | 1,392 | 1,392 |

Moves: 28 `mislabelled_limit` → `gap`, 11 `mislabelled_limit` → `limit`, and
13 `limit` → `gap`. The 13 (seeds 12, 13, 99, 225, 288, 511, 721 and 857,
the later rungs) involve the same chamfers, and their twins do change
topology, so they are limits. But the kernel's only evidence was the
chamfer's own fold, which the 28 show is no proof, so they are now
`unproven`. For six of them `wall_corners` would refuse with a `limit` of
its own (a hidden block corner crossing the wall, or a face that no longer
cuts the wall its hidden part lies in) if the fold check did not stop the
move first. Reporting that limit instead was tried and dropped: the same
certificate fires on chamfered bodies where the twin keeps its topology
(seed 511, rung 4, and 14 `boss_radius` cases), so on a chamfered body it
is no proof either. Making `wall_corners` read seam chamfers as blends
would restore those limits honestly; that is a follow-up
(esaueng/remus#2068).

No case that passes changes and no case is `wrong`. The committed baseline
records the new counts: two new gap classes (24 fold refusals, 15 side-plane
refusals) and two more `wall_meets_face` gaps, the 39 mislabelled limits
gone, and the limit classes moved as above.

## Third slice: resizes that change topology

Tier: core, as for the first slice: the accepted result replaces the live
body through the plain resize that runs the rung.

The first slice found 274 target cases whose rebuild fails without its
certificate. Traced again on the committed baseline (`boss_radius` gaps,
seeds `0..1000`, each case rerun with the rebuild's own error and the
rung's decline logged), 311 boss-resize gaps stop in the rebuild. The
qualifier's twin changes topology in 278 of them, so a rebuild that keeps
every face, edge and vertex cannot build any of those, whatever its checks:

| Rebuild failure (all `boss_radius` gaps) | Cases | Twin topology changes |
| --- | ---: | ---: |
| moved source vertex does not lie on every rebuilt incident edge | 110 | 103 |
| a block corner would cross a cylinder wall it stands outside | 89 | 83 |
| support-surface intersection produced # records and # replacement edges | 70 | 70 |
| face would cut into a cylinder wall it did not cut | 20 | 11 |
| rebuilt analytic edge lost its source trim branch | 13 | 2 |
| a block corner hidden in a cylinder wall would cross it | 6 | 6 |
| move collapsed a non-degenerate source edge | 3 | 3 |
| Total | 311 | 278 |

Read from the generator's parts, three layouts make up most of it: a boss
wall tangent to a block side, which pinches the block's top (and, for a
boss lower than the block, its bottom) into two faces that meet at the
tangent point, so any resize merges or splits them; a growing wall that
swallows a block corner it stood just outside; and a boss centred on one
block side and tangent to another, growing past it. The rest of the 677
boss-resize gaps are 278 refusals typed `unsupported` or reached by
another route (no rung runs after them) and 88 cases whose first rung
declined (the witness failed or disagreed).

### The boolean rung

The plain partial-wall resize (`resize_cylindrical_face`, partial path)
now climbs a second rung after the first declines
(`crates/operations/src/push_pull/wall_boolean.rs`). Its candidate is the
witness's own boolean construction: strip the old boss outside the prism
behind its side planes, fuse the cylinder at the new radius over the wall's
levels, unify. The first slice's argument for the witness's reading
stands: material behind the side planes stays, everything else within the
old wall is the boss. Before building, the rung declines a wall whose
neighbours are not all sharp planes along the axis (sides) or across it
(caps): a seam chamfer, a chamfer's end cap or a blend run into the wall
would be re-solved by a fresh part, and the boolean would keep it.

**What the construction understands.** Before the candidate is compared,
every source face that meets a region the construction strips or fuses must
be one it understands, decided from conservative face boxes and exact
topology rather than surface samples (review of #2076, below):

- caps across the axis at the wall's end levels may have inner loops only
  around the wall;
- a wall with side planes bounds a prism with them;
- every other face lies clear of the strip's region: its box misses the
  strip's levels or reach, or lies wholly behind the side planes;
- every face that is not a wall neighbour and whose box meets the new
  cylinder's region is a plane along or across the axis with no inner loop,
  no concave edge, and only convex or tangent edges near the new wall;
- the old boss is a full cylinder of material over the wall's levels (round
  2 of the review, below).

A pocket, a pad or any other feature on or near the old or new boss
declines there.

The candidate is accepted only when it matches the reading's set,
`E = (S \ X) ∪ N` (`S` the source, `X` the old boss less the prism, `N`
the new cylinder), point by point. Nothing in the check runs the boolean
engine. Membership in `S` comes from the source's exact classifier and
point-to-solid distance; `X` and `N` are closed forms whose signed
distances never exceed the true distance; a point within 16 bands of a
boundary decides nothing. The band is the first slice's (`1e-7` of the part
diagonal plus `2e-7`). The candidate must:

- be strictly valid, mesh closed and manifold, and have as many shells as
  the source, each connected. A shrink that leaves the boss clear of its
  block has two lumps; the unchecked construction built two such cases
  (seeds 202 and 299, rung 0), which the qualifier read as `wrong`.
- have every surface point (B-rep vertices, three points per edge,
  strided mesh vertices) within the band of the boundary of `S`, `X` or
  `N`, and decidedly neither inside nor outside `E`;
- have on its boundary every source surface point decidedly clear of `X`
  and `N`, and every sample of `N`'s wall and caps, and of the prism's
  planes and caps inside the old wall, that bounds `E` there;
- agree with `E` on material at probes ten mesh deflections to either side
  of both bodies' meshes and of `N`'s wall, wherever both are decided.

A unit test feeds the check the construction at a radius 0.05 off, the
unchanged source and the construction less a 1 mm block corner, and each
is declined by the check that should decline it.

The journaled resize, and the sharp step inside blend-group edits, keep
only the first rung: they report a one-to-one face map, which a topology
change does not have (esaueng/remus#2073). The rung reads the source and
builds on private arenas; an accepted body is copied into the live arena,
so a declined rung leaves its handle slots where the refusal left them.
The late-decline hook now forces both rungs on the plain route.

### Third-slice results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, 20 local workers. The main column is the committed baseline before
this change, which a run of main reproduced exactly.

| Verdict | Main | With the boolean rung |
| --- | ---: | ---: |
| `pass` | 2,156 | 2,375 |
| `gap` | 1,255 | 1,036 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 343 | 343 |
| `wrong` | 0 | 0 |
| `inconclusive` | 854 | 854 |
| `skipped` | 1,392 | 1,392 |

The gap rate falls from 33.4 % to 27.6 %. The only verdicts that change
are 219 `boss_radius` cases, from `gap` to `pass`; no case that passes on
main changes. The committed baseline records the 219 passes and the
lowered classes.

| Target class (`boss_radius`, `unproven`) | Main | With the boolean rung |
| --- | ---: | ---: |
| partial-wall vertex does not slide along an outward edge that clears the sweep | 93 | 25 |
| partial-wall sweep may contact a source edge | 115 | 78 |
| `partial_wall_side_tangency` | 140 | 26 |

Of the 311 rebuild failures, 177 pass. The 42 other new passes are cases
whose first rung declined, among them seed 470, rung 5, whose uncertified
rebuild is 1e-3 off the part while the boolean construction is right. Why
the remaining 134 rebuild failures still refuse:

| Rung 2 outcome | Cases |
| --- | ---: |
| The witness strip fails (mostly a boss tangent to a block side and taller than the block, seed 31) | 61 |
| A wall neighbour is a blend | 25 |
| The journaled or blend-group route, which has no boolean rung | 23 |
| The witness cutter fails | 13 |
| A surface point cannot be measured | 8 |
| The candidate does not mesh closed and manifold | 4 |

| `boss_radius` edit time | Main median / p95 | With the boolean rung |
| --- | ---: | ---: |
| All 2,328 decided or inconclusive cases | 80.6 / 256 ms | 99.1 / 286 ms |
| Cases passing on main (path unchanged) | 100.3 / 248 ms | 103.7 / 235 ms |
| Newly built cases | 0.6 / 329 ms (refused) | 154 / 748 ms |
| Target cases still refused | 29.9 / 160 ms | 31.4 / 368 ms |
| Other edits | 10.4 / 155 ms | 11.2 / 159 ms |

Edits that passed before take their old path at their old cost. Refused
cases cost more at p95 because the rung now runs its witness, which in
most of them fails inside the boolean engine. A newly built case costs
about 35 ms of booleans and 150 ms of checks at the median; preview
frames skip the ladder, as before.

Regression tests: `crates/operations/tests/regress_boss_resize_topology_change.rs`
(seeds 232, 77, 246 and 470 at the generator's placements against
closed-form volumes, census, validation, watertight meshes and ray-cast
probes, each failing on main; the detaching shrink of seed 299, and a
pocket and a pad on seed 246's boss cap, still refuse with the source
unchanged, while the same pocket and pad on the block top clear of the
boss build), the gate's and the check's unit tests in
`wall_boolean.rs`, and `regress_boss_resize_verify_after.rs`, whose seed 470
and 11 refusals now hold on the journaled route while the plain route
builds the fresh part.

**Review (Sol 6.2, high).** The first version gated only the wall's
neighbours and trusted the sampled check for everything else. Two
reproducers through `resize_cylindrical_face` on seed 246 (r4.25 to r5)
built wrong bodies:

- a 1 × 1 × 0.5 pocket in the boss cap came back filled, 0.5 above the
  fresh part with the pocket;
- a 1 × 1 × 1e-4 pad there was stripped. Its points lay within the
  check's 16-band margin and between its probes, so nothing read it.

Neither feature shares an edge with the wall. The allow-list gate above
stops both by itself (unit-tested on the gate alone), with the same pocket
and pad clear of the boss as building controls. It costs one pass against
the first version (seed 449, rung 5: a filleted-top block whose blend face
the new wall reaches). The suggestion to reuse the first rung's witness in
the second was declined: the first rung builds it only when the rebuild
succeeds, which is the minority of second-rung cases, and sharing it would
thread state through the journaled path's shared function.

**Review round 2 (Sol 6.2, high; cut off by a content filter before it
finished).** It reported a wrong result on the gated version: a
half-cylinder boss whose milled flat runs its full height, grown, came back
as a full cylinder, filling the flat that the topology-preserving rebuild
keeps. Its exact geometry was not captured. The hole is a flat that is the
wall's only side plane: the flat then bounds the side planes' prism itself,
so it passed as a block side, and the fuse put a full turn back where the
part has none. Reproduced as a half-cylinder boss standing in the block's
footprint and taller than it. On the gated version the witness boolean
happened to come out in two shells there, so the rung declined by chance,
not by the gate.

The rung now also proves the old boss is a full cylinder of material over
the wall's levels (`old_boss_is_solid`), from exact topology:
- no source edge but the wall's enters the open cylinder slab: lines in
  closed form, circles across the axis over their whole circle, tilted
  circle arcs by their exact box over their own angles, any other curve by
  its faces' boxes;
- no face covers a point of it: each plane cuts the slab in a convex section
  that no edge reaches, so one exact boundary test there decides it, and
  any other face whose box meets the slab declines;
- one point of the slab classifies inside.

A flat, a flat on part of the height, two flats, a keyway or a flat in a
block side all leave boundary inside the old cylinder, and the check alone
declines each (unit test on the check alone; the generator's plain parts,
seed 31's tangent pinch among them, pass it). It costs no pass in the run.

**Review round 3 (Opus 5.5, medium)** found no hole in the check and
raised three items, all taken. A rung-level test now pins the check: the
half-cylinder boss is refused by it at three radii, and with the call
removed the test fails (the shrink to r5 is refused later, by the
point-by-point comparison). A plane not along the axis that misses the axis
between the levels, however near horizontal, and a circle not across the
axis to rounding now go through their boxes, so a cap tilted by a hair
cannot slip a sliver past the check. The check's documentation now says its
face boxes are conservative bounds, not exact geometry. The run is
unchanged.

Follow-ups: the witness strip and cutter failures, mostly a boss tangent to
a block side and taller than the block (esaueng/remus#2072); history for a
topology-changing result, so the journaled and blend-group routes can take
the rung (esaueng/remus#2073); blends run into the wall (esaueng/remus#2074);
unmeasurable surface points and open meshes (esaueng/remus#2075).

## Inconclusive twins: unified boss walls

On the third-slice baseline, 854 of the 6,000 cases are `inconclusive`. In
every one of them the edit side was read; the twin or the comparison was
not. By side and stage:

| Stage | Side | Cases |
| --- | --- | ---: |
| Display mesh open (0 validation errors) | final twin: `boss_radius` 342, `move_face` 220, `blend_radius` 30 | 592 |
| Display mesh open | twin of a prior `move_face` step | 60 |
| Construction (blend engine: trimming failure 46, partial fillet or chamfer 27, convex-added refusal 14, exact-only 6, other 3) | twin | 96 |
| Surface points neither the distance query nor the boundary test can read | comparison | 72 |
| Differences inside the blend or tangent-move allowance | comparison | 34 |

So the 592 figure is right, and with the step twins the open meshes are 652.
Of those, 540 (498 final, 42 step) have the boss wall meshed to zero
triangles. The other 112 are boss-seam fillets (95) and boss foot-ring
blends (17).

### Root cause

Unifying a fuse of a block and a boss that stands partly outside it and
rises above its top merges the wall's pieces into one cylinder face with
three closed wires meeting at the seam vertices:

- the lower part outside the block (outer wire);
- the seam slit below the block top (one edge both ways);
- the full ring above it.

Each wire is valid topology, but the two inner wires are not chart holes:
each touches the outer wire, and the ring winds the period. Three readers
took them as holes:

- the tessellator's CDT refused the holed periodic face and returned no
  triangles without an error, so the mesh was open;
- the classifier's trim polygons (`FaceTrimData`) put the ring and the slit
  inside the outer polygon as holes, so the distance query and trim
  membership answered wrongly on the wall;
- `face_aabb` boxed only the outer wire, so the ray BVH pruned the ring and
  points beside it were misclassified.

The third bug decided the blend engine's sign rule too. It read the concave
boss seams as convex and refused fillets on them ("fillet on convex edges
added material"), so 186 skipped cases now construct.

### Fix

The splice that #1641 added for torus faces moved to
`remus_topology::touching_cycles::chart_walks`. Every inner cycle that
shares a vertex with the outer walk is inserted into it at that vertex. Two
closed walks through one vertex join into one closed walk over the same
oriented edges, so the material on their left is unchanged. The merged
face's walk is then the cut-open chart polygon the pieces had before they
were merged. The tessellator splices cylinder faces as well as tori; it
still refuses a walk whose lift does not close. The classifier's trim
polygons (`face_trim_polygons`) splice cylinder faces. `face_aabb` folds in
every inner wire, which leaves the box unchanged when the holes lie inside
the outer loop. `stepped_rim_interior_points` reads the spliced walk:
reading only the stored outer wire, it saw two of the wall's three levels
and fanned chord triangles across the band, leaving the mesh 162 mm³ short
on seed 3. The oracle is unchanged.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, 20 local workers. The main column reproduces the committed
baseline exactly.

| Verdict | Main | With the splice |
| --- | ---: | ---: |
| `pass` | 2,375 | 2,833 |
| `gap` | 1,036 | 1,287 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 343 | 358 |
| `wrong` | 0 | 0 |
| `inconclusive` | 854 | 316 |
| `skipped` | 1,392 | 1,206 |

Transitions: 401 inconclusive → pass, 165 inconclusive → gap, 3
inconclusive → limit, 52 skipped → pass, 91 skipped → gap, 12 skipped →
limit, 31 skipped → inconclusive, 5 gap → pass. No passing case changes and
no case is `wrong`.

The ledger's gap rate rises from 27.6 % to 28.7 %, but only through cases
decided for the first time. Over the 3,754 cases decided on main it falls
from 27.60 % to 27.46 % (1,036 gaps to 1,031). The 724 newly decided cases
decide at 35.4 % gaps, mostly `topology_change` refusals (138) and
unsupported moves (80) in existing typed classes. The committed baseline
records the new passes and the class counts.

| Edit time, median / p95 | Main | With the splice |
| --- | ---: | ---: |
| All cases | 44.9 / 261 ms | 41.1 / 232 ms |
| Decided on both, `move_face` | 9.0 / 108 ms | 8.6 / 101 ms |
| Decided on both, `boss_radius` | 105.1 / 348 ms | 98.3 / 303 ms |
| Decided on both, `blend_radius` | 18.9 / 309 ms | 20.6 / 225 ms |

The edit path does not change; these differences are run-to-run noise. The
generator's wall time is 273 s against 276 s.

Rebased on main after #2121 (review round 5), the committed baselines read:

| Verdict | Main | With the splice |
| --- | ---: | ---: |
| `pass` | 2,375 | 2,833 |
| `gap` | 1,048 | 1,323 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 341 | 356 |
| `wrong` | 0 | 0 |
| `inconclusive` | 844 | 282 |
| `skipped` | 1,392 | 1,206 |

No case that passes on main's baseline stops passing, and there are no
timeouts or crashes. Round 5 makes the splice stricter. It admits only the
exact boss-wall layout: at most one slit and one ring among the cycles
connected to the outer wire, and every one of them must join. A failed
attempt restores the shared pool exactly. Where the splice adds no mesh,
the output is main's, with no new refusal. Trying the stored wires first
was measured and rejected. The stored wires mesh some real boss walls to a
nonempty but open mesh (seed 76's twin: 84 boundary edges), so
stored-first lost 46 baseline passes. The splice therefore runs first and
stands only when it meshes the wall.

The 316 still inconclusive:

| Stage | Cases |
| --- | ---: |
| Display mesh open, every case with a boss-seam fillet or chamfer (96 final, 22 step) | 118 |
| Surface points that cannot be measured | 92 |
| Twin construction: trimming failure 52, partial fillet or chamfer 12, exact-only 6, other 3 | 73 |
| Differences inside the blend (28) or tangent-move (5) allowance | 33 |

Regression tests: `crates/operations/tests/regress_boss_wall_touching_cycles.rs`
covers seeds 3 and 102 at the generator's placements, with closed manifold
meshes at two deflections, mesh volume within the chord slab of
`solid_volume`, `solid_volume` against the exact disc–rectangle closed form,
normals against `effective_face_normal`, grid classification through both
classifiers, and wall trim membership and distance. It also checks that seed
21's concave boss seams read concave and fillet. The splice's unit tests are
in `touching_cycles.rs`.

Follow-ups: open meshes from boss-seam blends (esaueng/remus#2115);
surface points that cannot be measured (esaueng/remus#2075); blend-engine
trimming failures on the twin (esaueng/remus#2116); and splicing touching
cycles in face unification itself, so that readers this change does not
touch (the GFA classifier's polygons, healing) see one walk
(esaueng/remus#2117).

## Blend construction: split boss rims (#2116)

On main after #2114, 1,488 of the 6,000 cases are `skipped` or
`inconclusive`. The largest share of them is blend construction failing
with a trimming failure, on the part or its twin. By refusing stage, and
by whether the recipe rounds or bevels the boss's top rim:

| Refusing stage | Recipe blends the boss top rim | Cases | Built now |
| --- | --- | ---: | ---: |
| trimming failure | no | 414 | 0 |
| trimming failure | yes | 281 | 142 |
| walker cliff (radius too large) | no / yes | 114 / 16 | 0 |
| partial fillet or chamfer | no / yes | 38 / 49 | 0 |
| corner solver | no / yes | 55 / 6 | 0 |
| chamfer boundary rebuild | no | 24 | 0 |
| other blend refusals | no / yes | 108 / 11 | 0 |
| not a blend (comparison, edit twin) | no / yes | 339 / 33 | 0 |

The 414 trims without a rim blend spread over the block's four top edges
(130 cases with top-edge fillets alone), the boss seams and the foot ring,
and do not share a cause. The rim trims have one. The fuse that builds the
part splits the boss's top circle into arcs at the points where the
block's seam lines reach it, and unify leaves them so (in an inner wire of
the boss wall, behind a slit, when the boss stands over a block corner).
The closed-rim rebuild, which makes the exact torus or cone band of a full
rim, took only one closed circle edge, so a split rim fell to the per-face
trimmer, which cannot cut that wall. (A rim in the wall's outer wire, the
boss on a block face, was already blended: by the trimmer, one band per
arc, or by the rolling-ball fallback, one torus bounded by two rings of
arcs.)

A rim is now a `RimRun` (`crates/blend/src/builder_utils.rs`): one closed
circle, or arcs on one circle closing into one cycle over the full turn,
contiguous in their wall wire and meeting the rest of it at one anchor.
Every check runs before anything is allocated. The rebuild takes a run of
arcs only from an inner wire of the wall (`RimRun::rebuilds_on`), where
the trimmer fails, and gives it one closed contact circle each side at the
anchor's angle and a band with an exact seam (a minor circle, a cone
ruling). A rim in the wall's outer wire keeps the paths that blend it on
main: taking it here changed the faces later blends of the same part see
(the rolling-ball fallback merges the fuse's split planar faces as it
rebuilds), and with them the face counts of the shoulder edits
(`regress_move_face_shoulder_clearance.rs`, the packaged face-move
fixture). The chamfer builder, which makes one stripe per arc, groups the
stripes of such a rim on one cone first, and only stripes asked for the
same setbacks, bit for bit, whose cones share their apex within the fixed
linear tolerance (a tolerance growing with the distance from the origin
grouped a rim asked for 1.50 and 1.55 a million units out onto one cone).

A full-turn setback removes the whole band of wall between the rim and the
contact circle, so the wall must have material there all the way round. The
wall's overall axial extent cannot tell: a boss standing 1 above a block
corner is exposed to its foot on three quarters of the turn and only to the
block top on the last. Every setback check (the fillet's and chamfer's, at
detection and again before the rebuild) now also refuses when a boundary of
the wall other than the rim and its doubly used seams reaches into that band
(`wall_band_obstruction`; lines, circles and ellipses read exactly, NURBS by
their control hull, anything else as reaching the rim). Without it, a 1.5
round or chamfer of that boss's rim came back complete and valid with an
open mesh.

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, 16 local workers, main (`6d3f09b3`, with #2114 and #2121) and this
change run back to back. The main column reproduces the committed
baseline exactly.

| Verdict | Main | Split rims |
| --- | ---: | ---: |
| `pass` | 2,833 | 2,903 |
| `gap` | 1,323 | 1,374 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 356 | 370 |
| `wrong` | 0 | 0 |
| `inconclusive` | 282 | 267 |
| `skipped` | 1,206 | 1,086 |

Transitions: 63 skipped → pass, 38 skipped → gap, 12 skipped → limit, 7
skipped → inconclusive, 7 inconclusive → pass, 13 inconclusive → gap, 2
inconclusive → limit. No case decided on main changes its verdict, and no
case is `wrong`. The ledger's gap rate moves from 29.3 % to 29.6 % only
through the 135 cases decided for the first time (70 pass, 51 gap, 14
limit; the gaps in existing typed classes, mostly unsupported moves and
`topology_change` refusals); over the 4,512 cases decided on main it stays
at 29.32 %. Two refusal classes are new, both typed and both on parts that
failed at the rim before and now fail at a later blend: 6 skipped cases
whose second chamfer refuses ("non-manifold topology: cannot reverse
wire"; seed 596's rim chamfer alone builds and its edit passes) and 5
inconclusive cases whose twin's later fillet is partial.

| Edit time on cases timed in both, median / p95 | Main | Split rims |
| --- | ---: | ---: |
| `move_face` (1,764) | 9.8 / 133 ms | 9.5 / 122 ms |
| `boss_radius` (2,388) | 106.5 / 356 ms | 103.5 / 306 ms |
| `blend_radius` (324) | 50.6 / 265 ms | 46.5 / 257 ms |

The edits these cases run take the same path; the differences are
run-to-run noise. The generator's wall time is 346 s against 358 s.

Regression tests: `crates/operations/tests/regress_split_rim_blend.rs`
(a fillet and a chamfer of the split rim on the back-face and corner
layouts, against closed-form volumes, strict validation, closed manifold
meshes at two deflections, the band's carrier and contact wires, and
material probes across the split points; each fails on main with a
trimming failure on the corner layout; the back-face layout is the control
on main's paths; and the review's two reproducers, each failing on the
first revision of this change: a 1.5 round and chamfer of a boss 1 above the
block corner refused while 0.5 builds against its closed form, and mixed
setbacks on a split rim 1e6 from the origin refused while equal ones build
one cone).

Review (Sol 6.2, high) found both of those; they changed no generator
verdict: the 0..1000 run after the fixes matches the one before them case
for case, and the baseline is unchanged.

Follow-ups: the trimming failures of top-edge, boss-seam and foot-ring
fillets, the walker's cliffs, and partial chamfers of boss seams.

## Witness strips at a tangent side

The third slice's boolean rung builds its witness as three exact booleans:
the source less a cutter (the strip), and the strip fused with the new wall.
On main, 85 of the 458 `boss_radius` gaps were these booleans failing inside
the GFA, mostly a boss tangent to a block side (esaueng/remus#2072). By the
boolean and the stage that broke it (main at `59431dbf`, before #2114, whose
changes do not reach the boolean path):

| Boolean | Stage | Cases |
| --- | --- | ---: |
| strip | same-domain grouping dropped a face (shell assembly free edges 27, exact-result gate 6, open growth shell 6) | 39 |
| strip | a cylinder face's boundary loop winding round its axis | 17 |
| strip | exact-result gate (seed 638) | 6 |
| strip | open growth shell | 2 |
| cutter | a cylinder face's boundary loop winding round its axis | 15 |
| fuse | shell assembly free edges | 6 |

### Root causes

The block top of a boss tangent to a block side is pinched into two faces
that meet at the tangent point, and the cutter's cap, a little wider than
the boss, lies on both. Four things went wrong on that plane. Two are
fixed in `crates/algo`:

- **Outer-wire orientation** (`builder/fill_images_faces.rs`). The winding
  of a planar wire was read from chord samples of its arcs. The crescent
  between the boss rim (four edges) and the cutter rim (one edge) is
  narrower than the cutter arc's chord sagitta, so the chord polygon wound
  it backwards and the face came out reversed. When every curved edge of
  the wire is a circle or ellipse arc, their exact segment areas are now
  added to the chord polygon's; a wire with any other curve keeps the chord
  winding.
- **Classification sample** (`builder/mod.rs`). A planar face's interior
  sample was tested against its vertex polygon, which for that crescent
  crosses the face, so the sample landed in the boss disc and the fuse
  dropped the crescent. Curved edges now add points along their arcs to the
  test polygon.

Two are not fixed. **Coplanar sections**
(`pave_filler/phase_ff_coplanar.rs`): the coplanar phase sections a circle
edge of one face across the other by its chord, clipped to the face's chord
polygon, even where the regular FF phase has already sectioned the exact
arc over part of the edge (split at the face's boundary, so the pieces
never match the edge end to end). That leaves the splitter a lens of a
chord and an arc that it cannot partition. Skipping the chord needs a proof
that the sections cover the arc's whole stretch inside the target face;
four review rounds found a hole in each proof offered (below), so the
phase is main's. **Same-domain grouping** is transitive, so the one cutter
cap coincident with both pinched faces puts them in one group, and the
second is dropped as a within-rank copy of the first, leaving its region of
the result open. Keeping it needs a proof that the two faces do not
overlap, and they touch at the pinch: a proof by a positive gap between
their outlines (the only one that held up under review) never applies
there, so the grouping is main's too. The generator's edits on seeds 31,
441 and 514 still refuse on these two (seed 514's strip alone builds at
scales 1 and 100, below).

Separately, the face splitter's chart rescue no longer reads sections that
lie along the face's own boundary edges: they coincide with an edge over
its whole length, so the certificate bisected them until it ran out of
spans (seed 638 spent about 740 ms there). This is not only a latency
change: where the certificate ran out of spans the rescue failed, and with
those sections left out it now partitions the face. Seed 638's strip
needs it, and two resizes that used to refuse now build through the plain
resize's boolean rung: the half-turn boss grown to r22 past the block ends,
and a boss grown over a block corner between its two bumps. Each matches
the closed-form volume of the block fused with the new boss, and their
tests now assert that instead of the refusal. The Gentle-Gecko boss grown
to r18, r20 and r40 past the block's faces built only with the coverage
skip, and refuses as on main.

### Review

Four rounds of review (Sol 6.2, high) found shortcuts taken without
proof, and each round dropped what it could not make exact.

- Round 1: holed copies both kept, a mixed circle and spline wire
  reversed, a descending arc matched to a disjoint section, and a major arc
  taken as clear of a corner its traversed stretch crosses.
- Round 2: clearance read on the target's chord polygon, a section anywhere
  on the edge skipping the whole edge, overlap read on inscribed outlines,
  and copies kept when neither is the rank's representative.
- Round 3: overlapping discs proven apart by a perimeter-scaled area
  allowance, a missing grouping record read as evidence for dropping a
  member, and a near-tangent crossing missed because the perpendicular's
  foot fell off the segment.
- Re-check of round 3: crossings within a millionth of a radian of each
  other merged so an exit crossing was lost, and the circle–circle crossing
  cancelling at radius 1e12. A refused cut could also leave a source the
  test's check would not tell from the part.
- Round 4: on two circles of radius 9.9e6 centred 10 apart, the centres
  were projected into the phase's frame (on a face's first vertex, 9.9e6
  out) before being subtracted, which moved the exit crossing 1.73e-4
  along the arc, so a section ending 1e-4 short of it counted as covering.
  And the refusal check still passed a block whose `x_min` side had moved
  half a unit in.

After round 3 each shortcut was disabled in turn over seeds `0..1000` to
see which of the 68 cases then gained needed it:

| Shortcut disabled | Of the 68 still passing | Main's passes lost |
| --- | ---: | --- |
| Same-domain "proven apart" keep | 26 | none |
| Coplanar chord skip by section coverage | 48 | none |
| Coplanar arc corner clearance | 68 | none |
| Chart rescue without boundary sections | 45 | none |
| Exact arc orientation | 52 | 4 (seeds 68 and 510) |
| Dense planar classification samples | 49 | 4 (seeds 68 and 510) |

The arc corner clearance was needed by no case and went. The same-domain
keep lost every case it carried once made exact, so it went too. The
section-coverage skip was patched with abstentions after the re-check of
round 3 and removed after round 4: of the 26 cases it was measured on, the
12 that pass without it (seed 638 in full, cases 0 to 2 of seeds 105 and
585) are what this change keeps. A planar sample can still fall outside a
very thin crescent (`builder/mod.rs`); main does the same, and it is
recorded on esaueng/remus#2072.

Every review repro of the coverage skip stays as a unit test in
`phase_ff_coplanar.rs`, now asserting main's chord: the round-4 repro in a
frame on either face's first vertex (it fails on the skip), and a sweep
over radii `1e-3` to `1e12` and centres up to `1e6` from the origin in
which same-circle sections over an independent dense sampler's inside
stretches change no chord unless they share the arc's ends (main's
matching-arc rule).

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, 20 local workers, on main at `dc4c386f` (after #2126 and the
package refresh #2130). The main column is the committed baseline before
this change.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 2,903 | 2,915 |
| `gap` | 1,374 | 1,362 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 370 | 370 |
| `wrong` | 0 | 0 |
| `inconclusive` | 267 | 267 |
| `skipped` | 1,086 | 1,086 |

The only change is 12 `boss_radius` cases moving from `gap` to `pass`:
seed 638 (all six cases) and cases 0 to 2 of seeds 105 and 585. No case
that passes on main regresses.

| Class (`boss_radius`, `unproven`) | Main | With the fix |
| --- | ---: | ---: |
| partial-wall sweep may contact a source edge | 96 | 90 |
| `partial_wall_side_tangency` | 32 | 26 |

Seed 638 at scale 100 still refuses its strip: the tangent pinch is a typed
refusal there, never a wrong solid.

Regression tests: `crates/operations/tests/regress_boss_tangent_witness_booleans.rs`
pins every outcome. Seed 638's strip builds at scales 0.01 and 1 and
refuses at 100; seed 514's builds at 1 and 100 (the chart rescue
partitions the block top; main refuses at every scale) and refuses at
0.01; seeds 31 and 441 refuse at every scale. A strip or fuse that builds
is checked against its closed-form volume, validation, watertight meshes at
two deflections, ray-cast probes and its closed-form material a step either
side of every face. Seed 638's resizes through `resize_cylindrical_face`
(shrunk off its tangent side and grown past it) build and are checked the
same way against the block-and-disc volume; they fail on main. The resizes
of seeds 31, 441 and 514 refuse with their typed errors (the partial-wall
sweep and the side tangency). A refusal must leave the source byte for
byte as its arena serialization was just before the call and as a fresh
build serializes, and also match the fresh build's counts, bounding box,
vertices, edges (curve type and 17 points each), face carriers (a 5 × 5
grid over the range their boundary covers), validation report and
material, all to 1e-12 of the part's size. Tests show the check tells a
translated part, a half-radius boss, a block with its `x_min` side moved
half a unit in (seeds 31 and 441) and seed 514 with a top edge bowed
`0.001` into the block apart from the part. The orientation fix has a unit
test in `fill_images_faces.rs`.

Follow-ups: a proof that same-circle sections cover a boundary arc's
stretch inside the target that survives far frames and large radii
(computed in a frame on the circles, with exact or certified crossings),
which seeds 105, 435, 514, 585 and 734 need; a same-domain proof for faces
that touch only at a vertex (the sectors the two faces occupy at the shared
vertex, separated by an angle, and a positive gap away from it), which the
42 pinched cases need; the remaining strip failures (seeds 57, 125, 170,
383, 385, 526, 869 and 909, among them seed 170's chamfered strips); and the
cutter failures (seeds 78, 254, 830 and 903, among others).

## Fourth slice: face moves past a boss wall

Tier: core: the accepted result replaces the live body through the plain
move that runs the rung (`push_pull::move_faces`).

The largest gap class on main (`dc4c386f`, after #2128) was
`gap|move_face|unproven|topology_change|support-surface intersection
produced # records and # replacement edges`: 192 cases. Every one is
`1 records and 0 replacement edges` from `remus_offset`'s topology-preserving
planar move, and in every one the twin changes topology: a block side moved
outward past a boss wall it used to cut, so the plane no longer meets the
cylinder and the edge between them has no replacement. By the step that
refused:

| Step that refused | Cases |
| --- | ---: |
| the `move_face` edit itself | 156 |
| a history offset under a `move_face` edit | 18 |
| a history offset under a `boss_radius` edit | 18 |
| Total | 192 |

By side moved: `y_max` 67, `x_min` 50, `x_max` 46, `y_min` 29; 145 of the
192 have no earlier blend. The same message is also 181 `limit` cases. Each
is an inward move that detaches the boss (twin impossible,
`boss_detached`), so none of them is mislabelled.

### The move boolean rung

The plain move now climbs a verify-after rung after the rebuild refuses
`unproven` (`crates/operations/src/push_pull/move_boolean.rs`). The journaled
move and the multi-face moves keep only the rebuild, since they report a
one-to-one face map. The reading: let the selected faces `F` lie on the plane
`n·x = h₀` and move by `d > 0`. Every face across an edge of `F` must be one
of three kinds:

- a side: a plane along `n` whose inner half-space holds `F`;
- a boss wall: an outward cylinder across `n`, not a blend;
- another plane along `n` (a boss cap).

The sides bound a prism `Q` along `n`, square to the plane. On the plane,
`Q`'s section is `F` and a part `L` that `F` leaves out (the boss's chord, a
cap's segment). `L` must be proven material of the source on the plane. The
section and `F`'s edges cut the plane into trapezoids, each wholly in `F` or
in `L`. Over each trapezoid of `L`, no source face may meet the plane:

- a plane's trace on the plane must miss the trapezoid;
- so must a cross-axis cylinder's rulings;
- any other face must lie on the plane's outer side.

So each trapezoid is wholly inside or wholly outside the source, and its
midpoint, classified exactly, must be inside. The move then fills the slab
`P = Q ∩ {h₀ ≤ n·x ≤ h₀ + d}`, so the result is `E = S ∪ P`. The rung
declines when any of these holds:

- the move is inward;
- `F` has an inner loop or a curved edge;
- a neighbour is anything else (draft, chamfer, bore, round, or a side
  whose half-space cuts `F`);
- a side leans off square to the move by more than a tenth of the linear
  tolerance over the slab's depth and the selection's extent;
- the section is open;
- the part `L` of the section outside `F` is not proven material (a notch,
  a gap between two bosses);
- a face the move extends (the selection, a side or a boss wall) meets a
  blend. A fresh part re-solves a round or chamfer over the longer edge;
  the union would leave a sharp corner (seed 221);
- a face the slab reaches is not a plane along `n`, a cylinder across it,
  or has an inner loop or a concave edge.

The candidate is the source fused with the prism over `P`, unified. A boss
wall the fuse splits along two rulings merges back with one ruling kept as
its seam. Without the seam, unify leaves a full-turn band the tessellator
meshes open. A merge never joins faces that come from two source faces.
Each fused face is traced to the one source face that a point well inside
it lies on, or to none (a face of the slab). A group holding two source
faces, or a face that cannot be traced, stays unmerged. Both rules go
through one scoped entry point (`unify_faces_checked_scoped`); every public
unify entry point is unchanged. If the unified candidate is declined, the
rung tries the candidate with only its planar faces unified, then the plain
fused body.

A candidate is accepted only when it matches `E` point by point, with the
partial-wall boolean rung's checks:

- soundness;
- its surface on `∂S ∪ ∂P` and not decided in or out of `E`, read at every
  vertex, edge point and sampled mesh vertex, and at points inside every face;
- `E`'s boundary on its surface;
- material probes either side of both meshes and of `P`'s faces.

None of these runs the boolean engine: `S` is read with its exact classifier
and distance, `P` in closed form. It must also agree with a witness built
from the source another way, finished the same way, under
`verify_after::bodies_agree` (census, volume, two-way exact distances). The
witnesses are tried in order, each built only if needed:

1. the prism started behind the plane, inside the source, so the operands
   overlap where the candidate's touch;
2. the slab fused in two layers, split at half its depth or off centre,
   with the first layer unified before the second;
3. the slab fused with the operands swapped.

Unit tests confirm that a slab 0.05 too deep or too shallow is declined, and
so is a candidate with a 0.2 corner cut.

### Fourth-slice results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, 24 local workers. The main column is the committed baseline before
this change, which a run of main reproduced exactly.

| Verdict | Main | With the move rung |
| --- | ---: | ---: |
| `pass` | 2,915 | 3,043 |
| `gap` | 1,362 | 1,225 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 370 | 373 |
| `wrong` | 0 | 0 |
| `inconclusive` | 267 | 273 |
| `skipped` | 1,086 | 1,086 |

No case that passes on main changes. The gap rate falls from 22.7 % to
20.4 %. The review fixes below leave these counts unchanged. Seven new passes
keep more faces than their twins: coplanar pieces the boss split in the
source stay distinct (see below).

| Change | Cases |
| --- | ---: |
| support-surface gap → `pass` (`move_face` 78, `boss_radius` 12) | 90 |
| rebuilt analytic edge lost its source trim branch → `pass` | 33 |
| moved source vertex not on every rebuilt edge → `pass` | 5 |
| history step now builds; the boss resize is `inconclusive` (seed 625, volumes agree to 2e-12, no witness, 2 surface points unmeasured) | 6 |
| history step now builds; the foot-ring fillet fails its postcondition (seed 938) | 6 |
| history step now builds; the edit is a real `limit` (seeds 79, 133, 238) | 3 |
| history step now builds; the edit refuses with the support-surface gap (was: lost trim branch) | 2 |

The rung runs after any `unproven` refusal of the plain move, so it also
builds 38 outward moves the rebuild refused for other reasons. The classes in the
last four rows grew because the steps before them now build, so the
regenerated baseline raises them: `inconclusive|boss_radius|undecided:
surface` from 40 to 46, `gap|fillet|unproven|postcondition-failed|-` from 0
to 6, the support-surface `limit` from 181 to 183 and the inverted-edge
`limit` from 35 to 36.

Seed 938's history move gives the twin's 9 faces, but its boss's foot ring
keeps a vertex where the old `x_min` face met it. The walking fillet then
fails its postcondition ("wire self-intersection"), where the twin's ring,
split elsewhere, fillets.

The 97 support-surface gaps left, by the rung's decline:

| Decline | Cases |
| --- | ---: |
| a face the move extends meets a blend | 32 |
| the fuse fails under the exact-only policy (a corner boss over two sides with a coplanar slab side) | 23 |
| a face the slab reaches has a concave edge | 18 |
| a selected face has a curved edge | 14 |
| no candidate meshes closed | 6 |
| no candidate validates | 1 |
| a boss wall edge off its rulings and rims | 1 |
| reached through a history step that now builds | 2 |

Latency: edits that pass on main never reach the rung. The new passes take
591 ms median (1.87 s at p90), mostly the fuses, the witness and the
acceptance meshes. Before the review fixes it was 414 ms (947 ms). In the
same run, the median over every edit is 61 ms (88 ms on main).

Regression tests: `crates/operations/tests/regress_move_face_past_boss.rs`.
Seeds 89 (a box results, closed-form volume), 148 (the seam merge) and 938's
history move are checked against twins built fresh:

- faces equal, and edges equal up to split rim arcs;
- volume to 1e-9;
- strict validation;
- watertight meshes;
- ray-cast probes in the slab and past it.

Seed 221's move beside a chamfer refuses with the rebuild's own message and
leaves the source's counts, faces and volume unchanged.

### Review fixes

An independent review of the first version found four blocking defects,
and its re-check a fifth, each with a reproducer. Each is now a regression
test that fails on the version it was found on:

| Defect | Fix | Test |
| --- | --- | --- |
| A notch between two coaxial bosses was filled: the left-out part was checked against the bosses' combined levels (+78.75 mm³) | `L` proven material on the plane, trapezoid by trapezoid | `move_over_a_notch_between_two_bosses_is_declined` |
| A candidate with a 0.2 corner cut was accepted: its edges lie on `∂E` and the slab's grid missed the cut face | points inside every face read; a witness must agree under `bodies_agree` | `a_candidate_with_a_corner_cut_is_declined` (unit) |
| Unify merged an imprint on the opposite wall into the wall | merges limited to faces from one source face | `move_keeps_an_imprint_on_the_opposite_wall` |
| A side leaning 9e-13 was extruded square over a 300 000 move (+1.05 mm³) | the lean times the slab's depth and extent must stay within a tenth of the tolerance | `move_beside_a_side_leaning_off_square_is_declined`, `a_side_leaning_off_square_is_declined` (unit) |
| Re-check: a partition of the selection (seed 89 split at `y = 20`, the halves fused) lost its edge: the slab's prism has one cap | an edge between two selected faces declines; selected faces that share no edge leave none to keep | `move_keeps_a_partition_of_the_selected_faces` |

With the fixes (and again after the re-check's), the generator's verdicts
are unchanged: 3,043 passes, wrong 0, the same classes and counts. The baseline regenerated from the
fresh run is identical to the one committed with the first version. Seven
passing cases keep more faces than their twins (25 against 18): block-side
pieces the boss split in the source, now joined across the slab. They were
distinct faces in the source, so they stay distinct. Their geometry still
matches the twin. The 97 support-surface declines keep their causes.

The per-face mesher (`tessellate::tessellate`) meshes the complement of a
cylinder wall that ends on its carrier's parametric seam: seed 693's wall
spans 97° to 360°, and its own mesh covers 5° to 96°. The solid mesh is
right, so the rung reads face samples from the solid's grouped mesh.

Follow-ups:

- **Foot-ring fillets.** A pass that collapses degree-2 vertices between
  arcs of one circle (the arc analogue of `collapse_collinear_vertices`),
  or a fillet that handles them.
- **Corner bosses.** The exact-only fuse of a corner boss with a coplanar
  slab side.
- **Unify seams.** Keeping the seam in every unify call: today only this
  rung asks for it.
- **Blended parts.** A reading for moves past a blend, which has to
  re-solve the blend.
- **Seam-ended walls.** The per-face mesher's lift for a cylinder face that
  ends on its parametric seam.
- **Source-split faces.** A reading of which source faces a fresh part would
  have as one (pieces of one block side split only by the boss), so the
  rung could merge them.

## Boss resizes through seam rounds that end in planar caps

On main, 97 `boss_radius` gaps refused as `wall_boundary_curve` and 66 as
`unsupported_neighbor`. Both refusals come from the partial boss-wall
certificate (`move_faces/partial_cylinder.rs`), which reads only line and
circle boundaries against planar neighbours. A refusal there goes on to the
blend-group route (`blend_cluster::resize_cylinder_through_group`). For
these cases that route returned `None`, so the certificate's refusal is
what the caller saw.

### Buckets

The cases were bucketed by the curves bounding the boss wall and the face
across each one. The table covers every case of the two classes on main,
gaps and others:

| Class | Wall boundary (curve on neighbour) | Cases | Body | With the fix |
| --- | --- | ---: | --- | --- |
| `wall_boundary_curve` | degree-1 NURBS line on a cylinder | 96 | a round on a boss seam (its walked contact) | 47 pass, 6 refuse as `wall_meets_face`, 43 unchanged |
| `wall_boundary_curve` | ellipse on a plane | 18 | a chamfer on a block top edge the boss crosses | unchanged |
| `wall_boundary_curve` | ellipse on a plane and NURBS on a cylinder | 6 | both of the above | unchanged |
| `unsupported_neighbor` | circle on a cone | 60 | a chamfer on the boss's foot ring (a concave, filling bevel) | unchanged |
| `unsupported_neighbor` | circle on a torus and NURBS on a cylinder | 6 | a round on the foot ring, seams rounded | unchanged |
| `unsupported_neighbor` | circle on a cone and NURBS on a cylinder | 6 | a chamfered foot ring, seams rounded | 6 pass |

The first bucket is the largest. The group route recognized its seam
rounds but could not remove them to sharp.

### Root causes

- **End caps.** Where a boss seam round runs into the block top or bottom,
  the fillet engine leaves the band's end as a small face of its own,
  coplanar with the face the band continues. Removal reads that cap as a
  retained face that the band's sharp vertex does not lie on, so the group
  has no sharp parent. The cylinder group route now tries again once on a
  copy where those caps, and only those, are merged into the faces they
  continue (`heal::unify_faces_with_history_where`). The retry runs only
  when the plain copy recognizes the group but cannot remove it for its
  caps, and a group found only on the merged copy answers only when it
  builds: otherwise the route declines and the caller keeps the refusal it
  had on main. A body the plain copy answers is answered as before.
  - Only a merge group made of the removal's caps and exactly one other
    face is merged. That face must be a plane, and each cap must lie on it:
    the same plane and orientation, and every vertex, circle centre and
    NURBS control point of its wires on the plane, to within 16 ulps of the
    coordinates' magnitude. The bound covers rounding, since the fillet engine
    writes a cap's carrier up to rounding of the face's (a normal component
    of 3.7e-16, a signed zero), and nothing else. No other face of the body
    is merged: the general merge's tolerance would fold faces a few
    micrometres off a plane into it (the review of #2132 flattened a 5e-5
    pyramid that way).
  - Caps are the faces the bands left, read from what the fillet engine
    builds (`rounds_own_cap`): a planar face bounded only by a band's end
    section and by traces of the band's own supports on its plane (a line
    or a half-turn arc on a support plane or cylinder), whose other
    vertices are the group's predicted sharp vertices. When any face
    bounding the group is not one, no cap is named and the route keeps
    main's refusal; a coplanar partition the caller made beside a round is
    never merged. Every distance in that reading is held to the model's
    linear tolerance plus 16 ulps of the coordinates it was computed from,
    an absolute bound, so a body decides the same wherever it stands (a
    tilted circle counts as the distance its tilt moves its rim).
  - The merged face keeps the continued face's own plane, whatever the
    shell order: the merge takes its carrier from the face the caps
    continue, so a cap's rounding error never becomes the support plane.
  - Face history keeps one source per face: the face a cap continues is
    the image of that face alone, and the caps are recorded deleted, so
    edges between unchanged faces keep their persistent references.
  - Reuse of the source's recognized cluster (`source_cluster`) is off for
    merged copies, whose faces are not images of the caller's.
  - The face-move and prepared routes keep the plain copy.
- **Reversed contacts.** Removal oriented a sharp edge rebuilt from a walked
  contact by the contact curve's parameter direction alone. A contact whose
  trim descends (the walker's contacts on one side of a band) gave a sharp
  edge that ran backwards. The tangent now follows the edge from its start
  to its end.

The ellipse buckets need the partial-wall certificate to read an oblique
planar neighbour. The witness rung cannot check those cases, because its
boolean witness keeps the block corner unbevelled where the rebuild and the
twin both bevel it. The foot-ring chamfer is a concave (filling) chamfer,
which blend recognition does not read as a group. Both buckets are
unchanged.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, 16 local workers, on main at `32d42950`. Both columns are fresh
runs; the baseline is regenerated from the second.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 2,915 | 2,968 |
| `gap` | 1,362 | 1,309 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 370 | 370 |
| `wrong` | 0 | 0 |
| `inconclusive` | 267 | 267 |
| `skipped` | 1,086 | 1,086 |

53 `boss_radius` cases move from `gap` to `pass`: every case of seeds 183,
191, 205, 568, 584, 598, 741, 926 and 980 but one. No case that passes on
main regresses.

Rebased onto main at `0b607588` (after #2133), a fresh run on the rebased
head passes 3,096 cases against main's 3,043, with `wrong` 0. The passing
set is main's plus the same 53 cases, and none is lost. The class changes
are the four in the table below. The committed baseline is regenerated from
that run.

| Class (`boss_radius`, `gap`) | Main | With the fix |
| --- | ---: | ---: |
| `unsupported` `wall_boundary_curve` | 97 | 44 |
| `unsupported` `unsupported_neighbor` | 66 | 60 |
| `unproven` `wall_meets_face` | 33 | 36 |
| `unsupported` `wall_meets_face` | 11 | 14 |

The two `wall_meets_face` rises are the six cases of seed 757. Its seam
rounds now remove to sharp on the plain copy (their contacts descend), and
the sharp resize's own partial-wall certificate refuses there (a
nonplanar nonadjacent face, a sweep that may contact a source edge). That is the group route's existing typed refusal in place of the
certificate's. No other class changes.

Latency (edit under test). The machine was shared, so the two binaries
ran at the same time, 8 workers each, and saw the same load. Their verdicts
match the 16-worker runs case for case.

| Cases | Main median | With the fix median |
| --- | ---: | ---: |
| passing in both (2,915) | 84.8 ms | 84.4 ms |
| `boss_radius` refused in both (490) | 32.8 ms | 35.3 ms |
| newly passing (53) | refused | 149 ms (max 468 ms) |
| every decided case (4,596) | 38.2 ms | 43.5 ms |

The refusals pay for the merged retry where a group is recognized but does
not remove (2.5 ms at the median). The median over every decided case
moves mostly because the 53 cases that now build are no longer quick
refusals. `move_face` and `blend_radius`, which this change does not touch,
are within noise (8.6 and 41.6 ms against 7.9 and 41.8 ms).

### Tests

`crates/operations/tests/regress_boss_seam_round_caps.rs` covers three
generator bodies with rounded boss seams: seed 568, whose boss sits level
with the block top; seed 205, whose boss is tall; and seed 741, whose boss
stands on a block corner. Each is shrunk and grown through
`resize_cylindrical_face`, and each result is checked against the part
built fresh at the new radius:

- validation, a closed manifold mesh, and the face census by surface type;
- volume to 1e-9;
- every vertex of each body on a face of the other.

The other cases in the file:

- **Refusal.** A resize whose rounds do not build on the merged copy
  (seed 205 grown to r6.75) is declined by the route, so the resize keeps
  main's `wall_boundary_curve` refusal, with the source's arena
  serialization unchanged byte for byte.
- **History.** The merged route reports the history of every source face.
  The boss and every cluster face are each modified into exactly one face,
  the caps are deleted, no result face has two sources, and every
  horizontal planar face stays at its level.
- **A shallow pyramid on another face** (review of #2132). A 22 × 10
  pyramid whose apex stands 5e-5 off the far side keeps its apex: the
  resize matches the part built fresh with it, or refuses with the source
  unchanged.
- **A persistent reference to an untouched edge** (review of #2132). An
  edge of the block bottom and its far side, recorded by a journaled face
  move, still resolves to the same edge after a journaled resize through
  the merged route. On the first version of this change it was unresolved,
  because the bottom was the image of two faces.
- **A coplanar partition beside a round** (re-check of #2132). The bottom
  cap's straight edge rerouted through a vertex at `(38, 40, 0)`: the
  journaled resize keeps both faces of the partition and references to
  them resolve, or it refuses with the source unchanged (it refuses, with
  main's `wall_boundary_curve`). On the second version of this change the
  partition was merged away and a reference to it was left dangling.
- **A partition a hair off its support, far from the origin** (second
  re-check of #2132). The same straight edge rerouted through
  `(33.037128874149275, 35.003, 0)`, 0.003 off the block side, and the
  cap's boss-foot arc replaced by the arc through the same ends whose
  centre is 0.0007 off the boss axis along the chord's bisector (trimmed
  like the original), each at the origin and moved 1e4 and 1e5 along z.
  Every variant refuses with the source unchanged, or keeps both faces with
  their references resolving. On the third version of this change the cap
  test's tolerance was the linear tolerance times the largest coordinate,
  so the arc read as a cap 1e4 out and the detour 1e5 out, and the resize
  deleted the partition and left its reference dangling.

Unit tests in `blend_cluster/edit/cap_merge_tests.rs` run the merge filter
on two fused boxes, whose top is several coplanar faces, with a pyramid
5e-5 high over one side. The general merge flattens the pyramid. The
filtered merge joins the top and leaves the pyramid. Pyramid faces named
as caps of another are never merged, and a group with no cap stays as it
stands. Caps whose carriers are a few roundings off the face they continue,
and that come first in shell order, merge into a face on that face's plane
bit for bit.

The four resize tests fail on main. A unit test in
`blend_cluster/remove/tests.rs` runs `sharp_forward` with an ascending and
a descending contact; the descending one fails on main.

### Follow-ups

- **Ellipse buckets (24 cases, seeds 281, 283, 472 and 752 among them).**
  The partial-wall certificate needs to read an oblique planar neighbour.
  The moved ellipse's axial range must be covered at both radii, and its
  end vertices slide along the lines where the chamfer plane meets the side
  and top planes.
- **Concave foot-ring chamfers (66 cases).** Recognize filling chamfers as
  a removable group. Done: see
  [Edits beside a chamfered boss foot](#edits-beside-a-chamfered-boss-foot).
- **Seam rounds still refused (49 cases, seeds 123, 326, 361, 469, 485,
  748, 757, 834, and seed 205's r6.75 rung).** Removal fails on seeds 123
  (a boss tangent to a block side) and 361. On seed 834 the merged copy
  removes, but the sharp body fails validation with a self-intersecting
  wire. The sharp resize's own certificate refuses on seeds 748 and 757.
  Seed 469 is a side tangency. The rounds do not rebuild on seeds 326 and
  485, or on seed 205 grown to r6.75.

## Boss resizes past curved faces and along slide lines

On main, the partial boss-wall certificate (`move_faces/partial_cylinder.rs`)
refused four `boss_radius` gap classes before it read any geometry, or
because it read only one kind of edge:

| Class (`boss_radius`, `gap`) | Main |
| --- | ---: |
| `unproven` partial-wall sweep may contact a source edge | 90 |
| `unsupported` partial-wall clearance currently requires planar nonadjacent faces | 67 |
| `unproven` partial-wall vertex does not slide along an outward edge that clears the sweep | 30 |
| `unsupported` partial-wall clearance requires line and circle edges | 9 |

### Buckets

Each case was replayed with a traced certificate that printed the face or
edge it stopped at, and shrunk with `case`:

- **Curved faces (67).** A round or chamfer on a block top edge, often on
  the far side of the block, makes a cylinder, cone or torus face that the
  certificate does not adjoin the wall. It refused every non-planar face
  outright, wherever it stood.
- **Rational and elliptic edges (9; seeds 424 and 565).** A chamfer run into
  a round meets it along a fitted NURBS curve, and a chamfer cut by the boss
  along an ellipse. The certificate bounded only lines and circles.
- **Edges along a slide line (30, and 4 limits).** A wall vertex slides
  radially, or along its side plane when that plane is off the axis. The
  certificate accepted an edge leaving the vertex along that line only
  when it ran outward and ended past the swept slab. Three shapes fall
  outside that:
  - the chord of a boss cap lower than its block, between two wall vertices
    on one side plane (seed 162);
  - a cap edge from a wall vertex to a block corner standing on the cap
    (seed 537);
  - an edge whose far end lies inside the slab and is reached by the
    sliding vertex, which is real contact (seeds 170, 347, 435, 526, 766
    and 830).
- **Sweep contact (90).** On every case of the class, a source edge really
  meets the swept slab. Most are a block's bottom or top edge that a
  growing boss covers, or a blend's rail it reaches. The boolean rung
  (`push_pull/wall_boolean.rs`) declines these, because its witness strip
  is tangent to a block side or its cutter crosses a blend. This class is
  out of reach of a clearance proof.

### Changes

- **Curved faces are bounded by their carriers.** A face that is not a
  plane is enclosed in a conservative box in the wall's frame:
  - a cylinder by its axis segment over the axial range of its boundary,
    widened by its radius;
  - a cone by the segment from its apex over that range, widened to include
    the apex and by its largest radius on the range;
  - a sphere or torus by the whole carrier (its centre widened by its
    radius; its centre circle widened by its minor radius);
  - a rational patch by its control hull.

  The axial extremes of a cylinder or cone face lie on its boundary (a
  cone's apex aside, which the widened range covers), so the range is read
  from the boundary edges' boxes. Every bound is widened by the face's edge
  and vertex tolerances and by rounding of its coordinates. A face whose
  boundary has an edge with no bound still refuses as before.
- **Ellipses and rational edges are bounded.** An ellipse is bounded by the
  whole ellipse in closed form. A NURBS edge with only positive, finite
  weights is bounded by its control hull: the hull's box, its farthest
  control point from the axis, and as its nearest distance the distance
  from the axis to the hull's centroid less the hull's spread. Any other
  weight, a hyperbola or a parabola still refuses as unsupported.
- **Edges along a slide line keep their run.** A straight edge from a wall
  vertex, perpendicular to the axis and along the line that vertex slides
  on, is also accepted when its far end stays put or slides along the same
  line, and the slid ends keep their order along it with more than four
  times the linear tolerance between them. A line that only shortens or
  lengthens along its own line meets nothing the slab does not already
  cover. The old outward rule is unchanged.
- **A hidden corner on a blend plane is unproven.** Clearing the round on
  seed 766 let the rebuild reach its hidden-corner check, which found the
  crossing of a block side with a seam chamfer's plane coming out of the
  wall. That `limit` holds only while the chamfer keeps its plane. The
  resize route now retypes it `unproven` when the corner's plane, or a
  wall neighbour meeting it, is a blend
  (`blend_support::unproven_when_corner_blend`), as it already did for a
  side plane that is a blend. This only ever weakens a limit, and the
  verify-after ladder then runs and declines.

Each bound over-approximates, so the certificate can still refuse a valid
edit, but it never accepts a contact. The verify-after tests'
fixture shows one remaining over-approximation: an R10 round's arc edges,
bounded by their whole circles, reach a sweep its band does not.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, 12 local workers, on main at `a0640f4c`. Both columns are fresh
runs; the baseline is regenerated from the second.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 3,096 | 3,182 |
| `gap` | 1,172 | 1,073 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 373 | 372 |
| `wrong` | 0 | 0 |
| `inconclusive` | 273 | 287 |
| `skipped` | 1,086 | 1,086 |

The gap rate falls from 0.2525 to 0.2319. 86 `boss_radius` cases move to
`pass`, and no case that passes on main stops passing. `move_face` and
`blend_radius` are unchanged case for case.

| Class (`boss_radius`) | Main | With the fix | Where the cases went |
| --- | ---: | ---: | --- |
| gap `unsupported` requires planar nonadjacent faces | 67 | 0 | 62 pass (seeds 75, 116, 383, 404, 435, 801, 810, 878, 918, 963, 965); seed 766 rungs 1–2 to the hidden-corner gap, rungs 3–4 inconclusive `allowance_blend`; seed 435 rung 0 to the lost-trim-branch gap |
| gap `unsupported` requires line and circle edges | 9 | 0 | seed 424's six rungs inconclusive `undecided: surface`; seed 565 rungs 2–3 inconclusive `allowance_blend`, rung 1 to the lost-trim-branch gap |
| gap `unproven` vertex does not slide along an outward edge | 30 | 13 | 5 pass (seeds 537 and 665); seed 162 rungs 0–2 inconclusive `undecided: surface`; seed 347 rungs 0–2 and seed 449 rung 5 to sweep contact; seed 202 rungs 1–5 to "face would cut into a cylinder wall it did not cut" |
| limit `unproven` vertex does not slide along an outward edge | 4 | 2 | seed 162 rung 3 inconclusive `twin_limit_but_edit_built`; seed 449 rung 4 a limit by sweep contact |
| gap `unproven` sweep may contact a source edge | 90 | 94 | +4 from the slide-line class, real contacts |
| gap `unsupported` `wall_meets_face` | 14 | 0 | 13 pass (seeds 413, 757 and 981), whose group route's sharp resize met a curved face; seed 413 rung 5 to `group_reblend_failed` |
| gap `unsupported` `wall_boundary_curve` | 44 | 38 | 6 pass (seed 748), the same route |

Each class that rose is explained below.

- **Sweep contact (+4) and its limit (+1).** These five cases met the
  slide-line rule first on main, and the sweep really meets an edge
  there. With the new rule they get past it, and the next check finds the
  contact.
- **"Face would cut into a cylinder wall it did not cut" (+5, seed 202).**
  The certificate now passes, and the rebuild's own trim check refuses with
  its existing typed reason: a re-trimmed face would cut a cylinder face
  (the boss wall or the R1.5 round on the block's `x_min` top edge) that it
  did not cut.
- **Hidden corner (+2, seed 766 rungs 1–2).** The retyped refusal described
  above. The twin re-solves the seam chamfer at the new radius, so it has
  no such corner.
- **Lost source trim branch (+2, seed 435 rung 0 and seed 565 rung 1).** The certificate
  passes, and the rebuild's existing guard refuses where a rebuilt circle
  would lose its trim branch.
- **`group_reblend_failed` (+1, seed 413 rung 5).** The group route's sharp
  resize now builds, and re-filleting it fails with the route's typed
  refusal.
- **Inconclusive (+14).** Each of these cases builds:
  - On seeds 162 and 424, volume is within 3e-13 of the twin and the
    surface gap equals the twin's own: the gap sits on the oracle's lower
    band, so it calls the surface undecided.
  - On seeds 565 and 766 (`allowance_blend`), the edit keeps the blends'
    surfaces where the twin re-solves them at the new radius. The
    differences, at most 6.7e-4 in volume, are within the blend band.
  - On seed 162 rung 3, the twin cannot be built (a blend cliff).
- **Passes with a differing census (25 to 32).** Seven of the new passes
  (seeds 413 and 757, through the group route) have four planar faces more
  than the twin, coplanar pieces the twin unifies. The oracle accepts them
  on surface, volume and material, as it did the 25 on main.

Latency (edit under test). The machine was shared, so the two binaries
ran at the same time, 6 workers each, on seeds `0..200`:

Their verdicts match the 12-worker runs case for case.

| Cases | Main median | With the fix median |
| --- | ---: | ---: |
| `boss_radius` passing in both (438) | 98.7 ms | 38.6 ms |
| of which more than 2x faster (152) | 117.2 ms | 12.9 ms |
| the other `boss_radius` passes (286) | 87.9 ms | 90.2 ms |
| `move_face` passing in both (175) | 18.5 ms | 18.5 ms |
| `blend_radius` passing in both (23) | 3.0 ms | 2.9 ms |
| `boss_radius` refused in both (76) | 47.4 ms | 51.8 ms |
| newly passing (12 here; 86 in the full run) | refused | 19.2 ms (full run: 32.1 ms, p90 302 ms) |
| every decided case (924) | 54.0 ms | 18.8 ms |

No case passing in both is more than 1.5 times slower (the median ratio is
0.97). The 152 faster cases (seeds 2, 8, 11, 22, 27 and others) passed on
main through the verify-after fallback, whose boolean witness dominates
their time. The certificate now proves them, as it does seeds 2, 8 and 27
by the slide-line rule, so they take the fast path. The refusals pay for the curved-face and rational-edge
bounds that now run before a later check refuses (4.4 ms at the median).

### Tests

`crates/operations/tests/regress_boss_resize_curved_clearance.rs` covers the
following generator bodies at their placements:

- seeds 116 and 75 (a round on a block top edge);
- seed 424 (a chamfer run into a round, along a NURBS edge);
- seed 537 (a cap edge lengthening toward a block corner);
- seed 162 (a cap chord shortening).

Each is resized through `resize_cylindrical_face` and compared with the
part built fresh at the new radius: validation, a closed manifold mesh,
the census, volume to 1e-9, and every vertex of each body on a face of the
other. Seeds 57 and 45 (real sweep contact) and seed 766 (the hidden corner
on a seam chamfer's plane, `unproven`) refuse, and leave the source's arena
serialization unchanged byte for byte. Each resize that builds refuses on
main, and seed 766 refuses there as `unsupported` (a nonplanar face).

Unit tests in `move_faces/partial_cylinder.rs` cover the near-contact
bounds:

- a torus band clears the sweep at a 1e-3 gap and meets it at 5e-8 and
  at -1e-3, over twelve turns of the frame;
- a pointed cone face is bounded down to its apex;
- a rational edge whose control polygon dips 0 or 5e-8 into the slab
  meets it, and one 1e-3 clear does not;
- an edge keeps its run only while its ends keep their order;
- a wall vertex slides along its one side plane.

The certificate now proves fixtures that two older test files relied on it
to refuse. Their tests are kept and strengthened:

- `regress_boss_resize_topology_change.rs`: a half-cylinder boss's flat
  through its axis, and a keyway, refused on main. They now build the part
  milled at the new radius (closed-form volumes, probes). A flat short of
  the axis still refuses as unsupported.
- `regress_boss_resize_verify_after.rs`: seeds 2, 8 and 27 are now proven
  by the certificate. Their twin comparisons stay, and the fallback is
  exercised by a block with an R10 round beside the boss, for both the
  plain and the journaled resize, a preview frame and the deferred entry
  point.
- The unit tests in `push_pull/verify_after_tests.rs` read seed 2's
  certificate as refusing through their existing hook.

### Follow-ups

- **Sweep contact (94 cases, 28 seeds).** These need the boolean rung's
  witness to build when its strip is tangent to a block side (#2072) and
  when its cutter crosses a blend (#2074), or a typed limit where the twin
  confirms one.
- **Slide-line contact (13 cases; seeds 170, 347, 435, 526, 766 and
  830).** A far end inside the slab is real contact: the edge must be
  split, or the vertex merged with it.
- **Seed 202 (5 cases).** Find which cylinder face the rebuild's trim
  check sees cut, and whether the twin cuts it too.
- **Tighter arc bounds.** Bound a circular arc by its own sweep rather than
  its whole circle. The R10 fixture shows a case where the whole circle is
  too loose.

## Face moves past split rim arcs and beside rounded boss feet

The two largest `move_face` gap classes on main at `a0640f4c` were:

- `unproven` `topology_change` "rebuilt analytic edge lost its source trim
  branch" (131 cases, and 9 more with `boss_radius` as the failing step);
- `unsupported` `unsupported_move_face` `unsupported_neighbor` (143 cases).

### Buckets

The lost-trim refusals were bucketed by the failing arc's fixed end, and
the `unsupported_neighbor` refusals by the face they name (counted by the
step that refused, as the ledger does):

| Class | Bucket | Main | With the fix |
| --- | --- | ---: | --- |
| lost trim branch (`move_face` step) | the fixed end is the vertex splitting the boss's foot or top rim into two arcs, sometimes also the wall's seam foot (129); another vertex (2) | 131 | 78 pass, 14 `limit`, 1 inconclusive, 2 refuse at the next obstacle, 36 unchanged |
| lost trim branch (`boss_radius` step) | the same, on a shrinking wall | 9 | 6 pass, 1 inconclusive, 2 unchanged |
| `unsupported_neighbor` (`move_face` step) | a torus: a round on the boss's foot ring, ending on the moved side | 97 | 32 pass, 30 `undecided: surface`, 12 twin failures, 23 unchanged |
| `unsupported_neighbor` (`move_face` step) | a cone: a chamfer on the foot ring (a concave, filling bevel) | 35 | unchanged |
| `unsupported_neighbor` (`move_face` step) | a freeform band: a walked boss seam round the moved side supports | 11 | 6 refuse at the next step, 5 unchanged |

One more case (seed 477) was filed on main under the blend-group route's
`wall_meets_face`, whose message ends in the lost-trim refusal; it passes
through the arc join as well.

### Root causes and fixes

- **Split rim arcs.** Fusing a block with a boss that stands over a block
  side splits the boss's rim circle where the side meets it: one circle, two
  arcs, a vertex that carries nothing else. A move or a wall resize that
  slides the side past that vertex leaves the arc between the moving
  corner and the vertex with no length, so the topology-preserving rebuild
  refuses. On that refusal, `push_pull/arc_merge.rs` joins the refused arc
  with the one beyond its fixed end on a copy in a private arena and runs
  the same rebuild again there (at most 16 joins), for the planar move
  (`offset_faces_checked`, after the seam relocation) and the partial
  boss-wall resize (`replace_partial_wall`). Only an accepted build is
  copied into the caller's arena; a declined join leaves it exactly as the
  plain refusal does, its handle slots included.
  - Two arcs are joined only when they follow each other along one circle
    (contiguous parameters up to whole turns and 16 roundings of the
    parameters), span less than a turn together, meet both far vertices
    within the edge's tolerance, and appear one after the other, the same
    way, in the wires of exactly two faces. The joined edge is the first
    arc's circle over the union of the trims, so the second arc's points
    move onto that circle. They move by at most `|Δc| + √(|P|² + |Q|²)`
    (`P`, `Q` the differences of the radius-scaled in-plane axes), read
    from the two circles' own centres, radii and frames and never their
    distance from the origin; that bound must lie within both edges'
    tolerances.
  - When the fixed end is the foot of the boss wall's seam (a vertex with
    the seam on it), the seam is re-cut at a clear ruling first
    (`seam_relocation::relocate_seam_at`, the existing relocation) and the
    arcs either side are then joined.
  - Joined and split source edges are reported with their result edges, as
    the seam relocation already reports split arcs, and recorded in the
    edit's history: a persistent reference to either joined arc resolves to
    the joined edge, after a move and after a journaled resize. Anything else, or a
    rebuild that refuses with another reason, restores the arena and keeps
    the original refusal.
- **Blend neighbours.** The planar move reads planes, cylinders and axial
  cones beside the moved face; a foot round is a torus. The blend-aware move
  (`move_planar_faces_with_blends`) did not reach these cases: the moved
  side seeds no blend (the round's supports are the block top and the boss
  wall; the side is a boundary face). On an `unsupported_neighbor` refusal
  that names a torus, cone or freeform face,
  `blend_cluster::move_faces_through_neighbor_group` recognizes the
  neighbour's group from that blend face, requires every selected face to
  be planar and outside the group with one a support or boundary face,
  removes the group to sharp, moves the selected faces exactly on the sharp
  body and re-fillets at the recorded radii. This is the existing group
  move (`build_move`, now `build_move_with` for several faces) with another
  seed. The result must pass the move's strict validation; otherwise, and
  whenever the route declines or refuses, the planar refusal stands. The
  prepared move (`PreparedFaceMove`) takes the same fallback, so prepared
  and unprepared moves build the same bodies.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile. Main and this branch ran at the same time, 6 workers each. A
second main run with 12 workers matched the first case for case.

After rebasing onto the partial-wall clearance change (#2145, `20b7ce5`),
a fresh run against its baseline gave 3,300 pass (main 3,182), 896 gap
(main 1,073), 387 limit, 331 inconclusive and 0 wrong. No case that passes
on main stops passing, and every class moves by the same amount as in the
tables below, except the `boss_radius` lost-trim gap (11 → 3, since #2145
first lets more resizes reach the rebuild) and the `boss_radius` blend
allowance (11 → 12). The baseline is regenerated from that run.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 3,096 | 3,213 |
| `gap` | 1,172 | 996 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 373 | 388 |
| `wrong` | 0 | 0 |
| `inconclusive` | 273 | 317 |
| `skipped` | 1,086 | 1,086 |

The gap rate falls from 25.3% to 21.7%. No case that passes on main stops
passing. 117 cases move to `pass`: 85 through the arc join and 32 through
the neighbour group.

Of the refusals made at the same step in both runs, 1,478 are byte
identical. The other four (seeds 79 and 133) differ only in entity ids: an
earlier move in their history, which main built with the boolean rung
after the lost-trim refusal, is now built by the arc join.

Class changes (the committed baseline is regenerated from this run):

| Class | Main | With the fix |
| --- | ---: | ---: |
| `gap` `move_face` lost trim branch | 131 | 36 |
| `gap` `boss_radius` lost trim branch | 9 | 2 |
| `gap` `move_face` `unsupported_neighbor` | 143 | 63 |
| `gap` `boss_radius` `wall_meets_face` (`unproven`) | 36 | 35 |
| `gap` `move_face` `resize-blend-failed` | 67 | 72 |
| `gap` `move_face` support-surface intersection | 97 | 99 |
| `limit` `move_face` support-surface intersection | 183 | 187 |
| `limit` `move_face` `resize-blend-failed` | 21 | 22 |
| `limit` `move_face` hidden block corner would cross the wall | 14 | 20 |
| `limit` `boss_radius` wall no longer cuts its side plane | 22 | 24 |
| `limit` `boss_radius` sides off the axis would cross | 3 | 5 |
| `inconclusive` `move_face` `undecided: surface` | 17 | 46 |
| `inconclusive` `move_face` `undecided: surface,volume` | 0 | 1 |
| `inconclusive` `fillet` twin trimming failure | 12 | 18 |
| `inconclusive` `chamfer` twin partial result | 0 | 6 |
| `inconclusive` `move_face` tangent-move allowance | 5 | 6 |
| `inconclusive` `boss_radius` blend allowance | 10 | 11 |

Every rise is a case that now gets past the refusal it had on main:

- **`resize-blend-failed` (+5 gap, +1 limit).** Seed 243: its history move
  beside a seam round now builds through the neighbour group, and the
  edit after it refuses in the blend-aware move (a seam round reaching the
  boss wall).
- **Support-surface intersection (+2 gap, +4 limit).** Seeds 557, 558 and
  897: after the arc join the rebuild reaches the next obstacle, a moved
  plane that no longer meets the boss wall.
- **The three `limit` certificates (+6, +2, +2).** Seeds 307, 311, 343 and
  418: past the arc join, the existing certificates now prove the
  topology change (a hidden block corner crossing the wall, a partial wall
  leaving its side plane, sides off the axis crossing).
- **`undecided: surface` (+29, +1).** Seeds 98, 214, 542 and others: the
  edit builds through the neighbour group and the oracle cannot measure a
  handful of surface points (6 of 7,200 on seed 98), the same oracle limit
  as the 17 main cases. Volume agrees with the twin to 1e-11 or better, and
  the census and every probe match.
- **Twin failures (+6, +6).** Seeds 42 and 198: the edit, or a history
  step before it, now builds, and the twin's own fillet or chamfer fails.
- **Allowances (+1, +1).** Seeds 83 and 67 build and fall inside the
  tangent-move and blend allowances.

After the review of #2144 (the arc join moved to a private arena, its
circle test bounded by the edges' tolerances, the joined arcs' history kept
by the journaled resize, and the prepared move given the neighbour-group
fallback), main and the branch ran again at the same time, 6 workers each.
Main matched its first run case for case. The branch matched its first run
in every verdict, class and refusal; 28 refusals carry lower entity ids,
because a declined join no longer allocates in the caller's arena. The
committed baseline regenerates byte for byte.

Latency (edit under test, from that concurrent rerun):

| Cases | Main median | With the fix median |
| --- | ---: | ---: |
| passing in both (3,096) | 81.9 ms | 80.8 ms |
| of which `move_face` (1,067) | 21.3 ms | 20.7 ms |
| of which `boss_radius` (1,850) | 94.6 ms | 93.7 ms |
| `move_face` refused at the edit in both (342) | 0.52 ms | 1.11 ms |
| newly passing `move_face` (90) | refused | 28.3 ms (max 1.4 s) |
| newly passing `boss_radius` (27) | refused | 87.3 ms (max 211 ms) |
| every case decided in both (4,357) | 49.9 ms | 49.6 ms |

A refusal now costs about 0.6 ms more at the median: the arc join and the
neighbour-group recognition run before the refusal stands (0.13 to 0.33 ms
on `unsupported_neighbor`, 1.06 to 1.74 ms on the lost trim branch).

### Tests

- `crates/operations/tests/regress_move_face_split_rim_arcs.rs`: seeds 25
  (a side sliding past the split foot vertex and the seam foot) and 719
  (a side moved in and out through a boss centred on it), and the boss
  resizes of seeds 139 and 738, each against the part built fresh at the
  edited extents (face count, volume to 1e-9, strict validation, watertight
  meshes, ray-cast probes). A side brought tangent to the boss (seed 206)
  still refuses with the lost-trim message and leaves the source unchanged.
- `crates/operations/tests/regress_move_face_beside_boss_round.rs`: seeds
  137 (in, and out past the boss axis) and 866 (through a boss centred on
  the side), each against the part built fresh and rounded the same way
  (face census by surface type, volume to 1e-9, strict validation,
  watertight meshes, ray-cast probes). A chamfered foot ring keeps its
  `unsupported_neighbor` refusal with the source unchanged. Prepared moves
  of seed 137, plain and journaled, build what the unprepared move builds
  (census, entity counts and volume bit for bit).
- `regress_move_face_split_rim_arcs.rs` also resizes seed 139's boss
  through the journal: persistent references to both joined rim arcs
  resolve to the joined edge.
- Unit tests in `push_pull/arc_merge.rs` check the wire rewrite (forward,
  reversed and wrapped pairs are replaced in place; pairs out of order,
  apart or mixed in orientation are left alone) and the circle test: arcs
  of circles 1e12 out whose centres and radii differ by 1e-3 are not
  joined, nor arcs 1e-7 apart in radius or with opposite normals, while
  arcs of one circle up to rounding are. Seed 206's declined join leaves
  the arena's whole image identical to the refusal without the join.

Main refuses every recipe these tests build (the generator run above).

### Follow-ups

- **Concave foot-ring chamfers (35 `move_face` cases, seeds 112, 129, 304,
  569, 620, 660, 690; and 60 `boss_radius` cases).** Recognize a filling
  bevel as a removable group, then this route takes them as it takes the
  rounds. Done: see
  [Edits beside a chamfered boss foot](#edits-beside-a-chamfered-boss-foot).
- **Walked seam rounds (5 cases, seed 200).** The route recognizes the
  round's group, but removing it to sharp fails: "the sharp parent is
  ambiguous: retained arc would reverse or wrap". (Seed 243's history move
  beside a seam round builds through the route.)
- **Foot rounds whose sharp move refuses (about 20 cases, seeds 131, 137
  rung 5, 414, 464, 516, 538, 624, 634, 679, 858, 971).** The sharp move
  past the boss is a topology change ("support-surface intersection
  produced 1 records and 0 replacement edges", or a collapsed edge). The
  plain move answers it with the boolean rung, which reports no edge
  history, so the re-fillet cannot find the restored sharp edges. A
  boolean rung that reports its sharp-edge images would let the group
  route use it.
- **Lost trim branch, still refused (36 `move_face`, 2 `boss_radius`).**
  Genuine topology changes (a face vanishes, or a block corner crosses the
  wall: seeds 206, 209, 309, 334, 346, 411, 462, 479, 496, 520, 668, 717,
  725, 879) are candidates for a typed limit with a proof. A seam split
  into two stacked rulings (seeds 364, 476, 885, 897) is not a seam the
  relocation reads. Seeds 45 and 734 (`boss_radius`) are not yet
  investigated.
- **`undecided: surface` (46 cases).** The oracle's distance query cannot
  read a few points on these bodies; the boundary fallback does not
  confirm them either.

## Blend radius edits and face moves through seam-round caps

On main, 93 `blend_radius` gaps and 67 `move_face` gaps refused as
`unproven` `resize-blend-failed`. A band-radius edit first tries the
per-band reconstruction (`resize_blend`) and then the blend-group route
(`blend_cluster::resize_band_through_group`). A planar face move through
rounds tries the per-band remove/rebuild, then the rigid translation, and
then the group route (`blend_cluster::move_faces_through_group`). For these
cases every route declined, and the caller saw the per-band refusal.

### Buckets

The cases were bucketed by the refusal's message, then by what the group
route did on the private copy (on main at `8e68ca19`, before #2144; the
results below are on the later main):

| Edit | Per-band refusal | Cases | Body | With the fix |
| --- | --- | ---: | --- | --- |
| `blend_radius` | region boundaries are not full closed loops | 71 | rounds on a boss seam that end in caps on the block top or bottom | 54 pass, 17 unchanged |
| `blend_radius` | planar support heal failed | 18 | seam rounds beside a chamfer whose end cap faces the round's sharp edge (seeds 74, 519, 724) | unchanged |
| `blend_radius` | unsupported torus supports | 4 | a corner where three rounds meet (seed 217) | unchanged |
| `move_face` | prismatic sharp support neighbourhood | 36 | a block side under top-edge rounds beside a boss | 10 pass, 2 inconclusive, 24 unchanged |
| `move_face` | region boundaries are not full closed loops | 25 | a block side carrying a boss whose seams are rounded | 11 pass, 2 limit, 12 unchanged |
| `move_face` | planar support heal failed | 6 | seed 319 | unchanged |

### Root causes

- **End caps on the band route.** #2132 found that a seam round running
  into the block top or bottom leaves its end as a small face coplanar with
  the face it continues, and that removal then finds no sharp parent. It
  added a retry with those caps merged, but only on the cylinder resize
  route. The band-radius and face-move routes now take the same retry: a
  plain copy first, then, when the group is recognized but does not remove
  for its caps, a copy with the edited group's caps merged into the faces
  they continue. A group answered only on the merged copy answers only when
  it builds; otherwise the route declines and the caller keeps main's
  refusal byte for byte. The rules for naming and merging caps are #2132's
  (`rounds_own_cap`, `cap_on_plane` within 16 ulps, one continued plane per
  merge group), shared through one `merged_copy`.
- **Other rounds' caps.** When two seam rounds end on the same block face,
  the merge group of the edited round's cap also holds the other round's
  cap. Merging it too would leave the other band without its cap, so it
  would no longer recognize for a later edit. The merge now takes a
  selected subset of a planned group
  (`heal::unify_faces_with_history_selecting`): the continued face and the
  edited group's caps. Caps of every other recognized group are left as
  they stand.
- **History.** Absorbed caps are recorded deleted. The face each cap
  continues keeps one source, so the other round and its caps are carried
  one to one.
- **The move route's gate.** The move route ran only when the translation
  refused on a blend face reaching a non-invariant support face. The
  translation also refuses with "boundary edge N reaches non-invariant
  unmoved face M" for the same neighbourhood (a top-edge round beside a
  boss). That message now opens the route too.
- **Refusal detail.** When the group route is tried and fails, on the
  plain or the merged copy, its error is appended to the composed move
  refusal (`; blend group route failed (...)`). The kind and code are
  unchanged.
- **Edge and vertex history of a group move (review).** The move route
  claimed no edge or vertex correspondence, as on main, so a journaled
  move through a group severed references to edges and vertices it left
  as they were. Each result edge and vertex is now matched to the source
  entity with the same face incidence through the group's face history
  (`boundary_evolution::induce_boundary_evolution`), as the journaled
  cylinder resize through a group records it. Plain, journaled and
  prepared moves share that route. Several source entities can share one
  incidence: the four arcs of a boss's bottom rim all lie between the
  boss wall and the block bottom, and their ends meet the same faces. A
  result entity with such an incidence binds to the one candidate it is
  bit for bit (a vertex at the same position; an edge with the same
  stored carrier, end positions and trim, as stored or, when both
  trims are explicit, exactly reversed, since an untrimmed arc read the
  other way round is its complement; no tolerance, since an entity the
  route leaves untouched comes back from the private copy with the same
  bits; a non-finite value never matches, not even its own bits), only
  when exactly one candidate matches and no other result entity binds
  it; only a source so bound, proven to survive whole, is struck from
  the candidates of the claims left unresolved (re-checks 2 to 4 of the
  review: sampled and tolerance-based matches both admitted different
  edges, and bit equality admitted NaN geometry and reversed untrimmed
  circles). Every other
  result entity is recorded as generated or unresolved with its
  candidates, so each result edge and vertex is an output of the move
  (re-check of the review). The move through a neighbour's group (#2144),
  which recorded no edge or vertex claim either, takes the same claims.
- **Prepared edits (review).** `PreparedGroupEdit::prepare_band` and
  `prepare_cylinder` read the group through the same cap-merge retry, so
  a prepared drag of a seam round or of the boss under it prepares where
  the unprepared edit builds. Merged caps are recorded deleted on every
  copy-out, and a merged group that does not build gives the unprepared
  call's refusal, from a commit and a journaled commit alike. A preview
  frame at such a value may still show a body: frames skip the measuring
  guards, as for every prepared group.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, on main at `42a6d75d` (with #2144, #2149 and #2151). The machine
was shared, so main and the branch ran at the same time, 6 workers each,
and saw the same load. The baseline is regenerated from the branch run,
and the gate passes against it.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 3,287 | 3,366 |
| `gap` | 904 | 816 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 386 | 388 |
| `wrong` | 0 | 0 |
| `inconclusive` | 331 | 338 |
| `skipped` | 1,092 | 1,092 |

The gap rate falls from 0.198 to 0.179. No case that passes on main stops
passing, and no run timed out or crashed. The class changes are the only
differences between the two runs:

| Class | Main | With the fix |
| --- | ---: | ---: |
| `gap` `blend_radius` `unproven` `resize-blend-failed` | 93 | 39 |
| `gap` `move_face` `unproven` `resize-blend-failed` | 72 | 38 |
| `limit` `move_face` `unproven` `resize-blend-failed` | 22 | 24 |
| `inconclusive` `move_face` `undecided: surface` | 46 | 48 |
| `inconclusive` `move_face` `undecided: surface,volume` | 1 | 2 |
| `inconclusive` `move_face` `allowance_blend: differs surface within the blend band` | 0 | 2 |
| `inconclusive` `move_face` `allowance_blend: differs surface,volume within the blend band` | 0 | 2 |

54 `blend_radius` cases and 25 `move_face` cases move from `gap` to `pass`.
Nine `move_face` gaps now build or reach a limit without passing:

- **`limit` (+2, seed 272 rungs 0 and 1).** The case runs a history-mode
  offset before the edit. On main that offset refused, so the case was a
  gap. The offset now builds through the group route. The final move then
  refuses where the twin shows the boss detached, so the generator scores
  it as a limit. The refusal's kind and code are main's.
- **`undecided` (+3, seed 193 rungs 2 to 4).** The move now builds. On
  rungs 2 and 3 volume and census match the twin exactly, and the surface
  gap the oracle measures equals the twin's own gap at the band edge, but
  454 points are left unmeasured; rung 4 is the same move further, within
  1e-4 of the twin's volume. The oracle does not decide.
- **`allowance_blend` (+4, seed 243 rungs 1 to 4, new with #2144's sharp
  moves).** The move of `x_min` into a boss with R3 seam rounds now builds.
  Its seam round is an exact R3 cylinder with circular rim edges. The twin
  rounds the same seam with a walked NURBS band on that same cylinder (every
  sampled point at distance 3 from its axis), but bounds the block top and
  bottom with straight chords between the band's contacts instead of its
  arcs. Every surface point the oracle finds 1.39 away from the edited
  body lies on those chords, so the difference is the twin's. The oracle
  scores the differences inside the blend band as inconclusive.

Main's committed baseline does not match main: 13 baseline-passing cases
(seeds 238, 280, 745 and 773) refuse on main and on the branch alike
(`support-surface intersection produced 1 records and 0 replacement
edges`), and some classes away from this work drifted. The regenerated
baseline takes main's behaviour for them; none of them changes here.

Latency (edit under test, from the same pair of runs):

| Cases | Main | With the fix |
| --- | ---: | ---: |
| passing in both (3,287), median | 28.1 ms | 28.0 ms |
| `move_face` passing in both (1,150), median | 23.6 ms | 23.7 ms |
| `boss_radius` passing in both (1,958), median | 65.1 ms | 60.7 ms |
| `blend_radius` passing in both (179), mean | 79.3 ms | 84.5 ms |
| newly passing `blend_radius` (54), median | refused | 398 ms (max 553 ms) |
| newly passing `move_face` (25), median | refused | 143 ms (max 233 ms) |

Per case, the median ratio of branch to main time for edits that pass in
both is 0.999 for `blend_radius`, 0.998 for `move_face` and 0.996 for
`boss_radius`. The `blend_radius` times are bimodal, with the median between
the modes (the 45th and 55th percentiles are equal on both binaries), so
the table gives the mean. Its rise comes from seeds 904 and 732, which ran
about 1.5 times slower on the branch in the parallel runs. Run alone, three
times each, they take the same time on both binaries (seed 904 rung 5: 218
to 222 ms on each), so the spread is load. A band resize through the group
route removes the group, rounds it again and checks the result, so it costs
about half a second.

Earlier pairs on `20b7ce54` and `8e68ca19` (before #2144) gave the same
verdict on both binaries for every case and the same picture: 54
`blend_radius` and 21 `move_face` gaps closed, no pass lost.

### Tests

`crates/operations/tests/regress_blend_group_seam_caps.rs` builds five
generator bodies and one control:

- seed 21 (a tall boss on a block corner) and seed 115 (narrow seam rounds):
  every band resized smaller and larger through `resize_blend`, and the
  journaled resize;
- seed 353 (a boss level with the block top), seed 187 (top-edge rounds
  beside a boss) and seed 998 (a rounded side carrying a lower boss): block
  sides moved both ways through `push_pull::move_faces`, and the
  journaled and prepared moves.

Each result is checked against the part built fresh at the new radius or
side:

- strict validation and a closed manifold mesh;
- the face census by surface type;
- volume to 1e-9;
- every vertex of each body on a face of the other.

The band-resize history test checks that the edited round's own caps are
deleted, that every result face has one source, and that the other round
keeps its two caps. The refusal tests check that a radius the merged copy
cannot round (40 on seed 21), a move the sharp body cannot make (seed 998
by +0.75, which inverts an edge), a move past the boss (seed 114) and a
move the merged copy cannot make (seed 353 by +14) keep their refusal and
leave the source solid byte for byte unchanged (its serialized document:
the per-band attempt main makes before the group route still allocates
arena slots on the R40 refusal). The seed 998 and seed 353
refusals name the group route's failure.

The review added:

- prepared band edits of seed 21 to R1 and R3, and a prepared boss resize
  to r10: the preview frame, the commit and the journaled commit match the
  unprepared edit (F/E/V, census, volume to 1e-9, the journaled face
  history);
- the prepared band commit at R40 refusing as the unprepared and the
  journaled edits do, with and without a preview first;
- persistent references to seed 353's untouched bottom `x_min` edge, to
  the quarter of its boss's bottom rim on the far side of the move, and
  to their ends, still bound after a journaled group move of the `x_max`
  side, plain and prepared, with every result edge and vertex recorded as
  an output of the move.

Fourteen of the sixteen tests fail on main; the two that pass there are
refusal tests.

The re-check also added a test to `regress_move_face_beside_boss_round.rs`:
a journaled move through a neighbour's group (seed 137), plain and
prepared, keeps references to an untouched block edge and its vertex and
records every result edge and vertex. It fails without the fix. The replay
test's two-band resize moves from seed 258 case 0, which now builds, to
seed 318 case 0, which still refuses.

### Follow-ups

- **Seam rounds still refused (17 `blend_radius` cases, seeds 318, 432 and
  949).** On seeds 318 and 949 recognition stops: no band ends at the
  corner. On seed 432 the second band's cap sits under a chamfer at
  `z = 23`, and is coplanar with no face.
- **Chamfer end caps (18 cases, seeds 74, 519 and 724).** A chamfer's own
  end cap faces the round's sharp edge, and recognition reads it as a
  support the sharp edge misses.
- **Torus corners (4 cases, seed 217).** Removal of the third band fails
  where three rounds meet.
- **Sharp moves that change topology (about 20 `move_face` cases).** The
  group route reaches the sharp move, and the move refuses because the
  side crosses the boss (`support-surface intersection produced …`,
  `lost its source trim branch`, `moved source vertex …`). These are the
  `move_face` topology-change classes.
- **Gated moves (seeds 114, 201, 319, 353, 366, 667, 692, 820, 950,
  997).** The translation refuses before the group route is tried: a line
  edge that would reverse, a swept face reaching a nonadjacent face, or a
  blend face reaching a cylinder support.
- **The twin's chord rim (seed 243).** A fresh R3 fillet of the boss seam
  after the block side moves into the boss bounds the block top and bottom
  with straight chords between the band's contacts. The face it rounds is
  on the right cylinder; the rims are not on it.
- **Main's baseline.** 13 baseline-passing cases refuse on main at
  `42a6d75d`; this baseline records them as main does.

## Face moves into the body past a boss

Tier: core: the accepted result replaces the live body through the plain
move that runs the rung (`push_pull::move_faces`).

Three `move_face` topology-change gap classes on main (at `76ed21d`, with
#2144) come from
the topology-preserving planar move (by the move that refused, the edit or
a history offset before it):

| Class | Main | Moves into the body | Moves out | Refused at a history step |
| --- | ---: | ---: | ---: | ---: |
| support-surface intersection produced # records and # replacement edges | 113 | 0 | 113 | 24 |
| moved source vertex # does not lie on every rebuilt incident edge | 47 | 35 | 12 | 6 |
| swept face reaches nonadjacent face # before completing the move | 44 | 43 | 1 | 24 |

### Buckets

- **A face moved into the body past a boss it uncovers (most of the
  second and third classes).** A block side or top moved inward past a
  boss that stood in the block: below the old face the boss was buried,
  and the moved face now meets its wall or cap. A fresh part keeps the
  whole boss poking out of the moved face. The rebuild keeps every face,
  so it refuses with "swept face reaches nonadjacent face" or, when the
  boss wall was tangent to the old face, "moved source vertex does not lie
  on every rebuilt incident edge". The move boolean rung (#2133) read only
  outward moves.
- **A boss wall tangent to the moved face, moved outward (part of the
  first and second classes).** The outward rung declined these: the wall's
  box reaches the slab, so it was read as a face entering it.
- **The rest of the first class:** outward moves the outward rung already
  declines for other reasons (a blend beside a face the move extends, an
  exact-only fuse failure, a selected face with a curved edge; see the
  follow-ups).

### Changes

- **The inward reading** (`push_pull/move_boolean/inward.rs`). The rung now
  reads a move by `−d`: `E = S ∖ (P ∖ C)`, where `P` is the slab the
  selection's sides bound between the old and the new plane, and `C` is
  the union of the *bosses* that reach it. A boss is read from a run of
  outward cylinder faces on one carrier whose levels along the axis overlap
  or meet: the solid cylinder between the lowest and highest levels of the
  run's edges. Coaxial walls apart along the axis are separate bosses, and
  the material between them is the block's. A boss is read only when those edges are rulings or
  circles about the axis and every face across them is a plane along or
  square to the axis, none of them a blend. `E ⊂ S` whatever `C` is, so the
  move never adds material. The rung declines unless:
  - no face but the selection and the sides enters the open slab (face
    boxes; a kept boss's walls and the caps inside its end disc may);
  - the part of the section the selection leaves out lies in one boss's
    section, trapezoid by trapezoid;
  - every plane notching the selection is a boss's end cap, and every
    cylinder across the selection belongs to a kept boss;
  - every boss reaching the slab is whole: at both end levels every plane
    across its rim faces away from it. A boss whose rim meets a plane
    facing back along it (a boss rising out of the block's top) runs on
    hidden inside the source past that rim; the source does not say how
    far, so the rung declines instead of guessing (seeds 3 and 211).
- **The candidate.** The source cut by the slab's prism less every boss,
  on a private arena, finished as the outward rung finishes (unified,
  planes unified, as cut). A boss wall tangent to a side or to the old
  plane meets the tool along a line, which the exact boolean pipeline does
  not resolve; when the plain prism fails, the prism is tried again with
  each such plane carried outward by half its clearance to the source's
  other faces (`Reach`). Past those planes the source holds nothing but the
  bosses, so the cut removes the same set.
- **Acceptance.** As for the outward rung: strict validation, closed
  manifold meshes, connectivity like the source, the candidate's surface
  on `E`'s boundary and `E`'s boundary on the candidate (the moved floor
  outside the bosses, the bosses' surfaces inside the slab), material
  probes on both sides of both meshes, all read with the source's exact
  classifier and distance and with `P` and `C` in closed form; and
  `bodies_agree` with a witness built another way (the prism raised past
  the old plane, the slab removed whole and each boss's part fused back,
  or the slab cut in two layers).
- **Both readings.**
  - A boss wall tangent to the moved plane touches the slab and never
    enters it (`touches_only`), so the outward rung reads it too.
  - The section's corners are the sides' exact line intersections, not the
    clip's interpolation. A corner a rounding off the source's planes made
    the engine replace a foot arc with a chord.
  - Every edge must lie on the planar and cylindrical faces it bounds
    (`edges_on_faces`), by a closed-form bound over its whole curve rounded
    outward: lines by their ends (and, on a cylinder, their closest
    approach to the axis), circles and ellipses from their centre and
    axes, rational curves on a plane by their control points. An edge the
    source carries unchanged is its own; a new edge with no such bound
    declines. The strict validator reads vertices only; an early candidate
    for seed 335 passed it with a chord edge off its cylinder.
  - Straight edges the fuse or cut split at a vertex that nothing else
    fixes are joined (`arc_merge::merge_lines_at`), as a fresh part has
    them, but never at a source vertex the move leaves in place. The bound
    on the shared vertex's distance from the chord adds the cross product's
    cancellation relative to its operands and is rounded outward. The arc
    join from #2144 is unchanged.
  - `bodies_agree` (shared with every verify-after rung) agrees within a
    band tied to the bodies' recorded tolerances (twice the larger of the
    kernel's linear tolerance and the largest vertex or edge tolerance,
    plus 1024 roundings of the largest coordinate), no longer a fraction of
    the part's size, and requires the same vertex and edge layout.

The rung still runs only on the plain move, as the outward rung does: the
journaled and multi-face moves report a one-to-one face map, which a
topology change does not have.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile. Main (`76ed21d`, with #2144) and this branch ran at the same time,
6 workers each. The same pair one commit earlier (`8e68ca1`, before #2151
and #2149) gave the same changes case for case; there main reproduced its
committed baseline case for case.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 3,287 | 3,349 |
| `gap` | 904 | 829 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 386 | 393 |
| `wrong` | 0 | 0 |
| `inconclusive` | 331 | 337 |
| `skipped` | 1,092 | 1,092 |

The gap rate falls from 19.8% to 18.1%. No case that passes on main stops
passing, and every refusal made at the same step in both runs is byte
identical (1,351 of 1,351). 62 cases move to `pass`:

- 28 `move_face` edits into the body (seeds 0, 4, 59, 85, 121, 335, 416,
  462, 533, 673, 683, 744, 795, 812, 873, 994);
- 24 `move_face` edits outward past a boss tangent to the moved side
  (seeds 3, 19, 211, 263, 335, 416, 744, 795);
- 4 `move_face` edits whose outward history offset past a tangent boss
  (seed 979) now builds;
- 6 `blend_radius` edits whose history offset into the body (seed 231)
  now builds.

The three target classes:

| Class | Main | With the fix |
| --- | ---: | ---: |
| `gap` `move_face` support-surface intersection | 113 | 95 |
| `gap` `move_face` moved source vertex off a rebuilt incident edge | 47 | 13 |
| `gap` `move_face` swept face reaches a nonadjacent face | 44 | 28 |

Other class changes (the committed baseline is regenerated from this run):

| Class | Main | With the fix |
| --- | ---: | ---: |
| `gap` `move_face` lost trim branch | 36 | 29 |
| `limit` `move_face` move collapsed a non-degenerate source edge | 5 | 11 |
| `limit` `move_face` swept face reaches a nonadjacent face | 6 | 7 |
| `inconclusive` `fillet` twin trimming failure | 18 | 24 |
| `inconclusive` `move_face` moved source vertex (twin fillet partial) | 5 | 2 |
| `inconclusive` `move_face` twin fillet partial, no refusal | 0 | 3 |

Every rise is a case that now gets past the refusal it had on main:

- **Move collapsed a non-degenerate source edge (+6 `limit`).** Seed 496:
  its first history move (`y_min` out by 5.5), refused on main with the
  lost trim branch, now builds; the next history move back in refuses with
  a typed limit, which the oracle confirms (`twin_topology_changes`).
- **Swept face reaches a nonadjacent face (+1 `limit`).** Seed 979 case 0:
  its history move outward past a tangent boss now builds, and the edit
  (`x_max` in by 19.75) refuses with a typed limit, which the oracle
  confirms (`boss_detached`). Case 1 moves from the support-surface gap to
  this gap class, refused at the edit after a round.
- **Twin trimming failure (+6 `inconclusive`).** Seed 405: the edit (a
  side moved in past a boss tangent to the next side) now builds, and the
  twin's own fillet fails.
- **Twin fillet partial (+3, −3).** Seed 649: a history move that refused
  on main now builds; the twin's fillet fails either way, so only the
  recorded refusal changes.

Latency (edit under test, from the concurrent runs):

| Cases | Main median | With the fix median |
| --- | ---: | ---: |
| passing in both (3,287) | 36.5 ms | 36.8 ms |
| of which `move_face` (1,150) | 28.9 ms | 28.6 ms |
| of which `boss_radius` (1,958) | 81.7 ms | 82.0 ms |
| newly passing `move_face` edits moving in (28) | refused | 566 ms (max 2.1 s) |
| newly passing `move_face` edits moving out (28) | refused | 321 ms (max 3.2 s) |
| newly passing `blend_radius` (6) | refused | 4.4 ms |
| `move_face` refused at the edit in both (595) | 0.54 ms | 2.42 ms |

These are from the rerun after the review fixes (both builds at the same
time, 6 workers each); the run before them gave the same verdicts case for
case. Edits that passed already are no slower. A refusal costs more where
the rung now builds a candidate before it declines: support-surface
refusals at the edit (233, mostly typed limits where the inward move
detaches the boss) go from 0.45 to 9.7 ms at the median, because the cut
runs before the result is found to be in pieces. The other refusal classes
cost up to 6 ms more (the lost trim branch, where the arc join now reaches
the rung).

Rebased onto main at `83f47a4` (with #2152) and run again after the
second re-check's fix, against main's committed baseline:

| Verdict | Main's baseline | With the fix |
| --- | ---: | ---: |
| `pass` | 3,366 | 3,428 |
| `gap` | 816 | 741 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 388 | 395 |
| `wrong` | 0 | 0 |
| `inconclusive` | 338 | 344 |
| `skipped` | 1,092 | 1,092 |

The gap rate falls from 13.6% to 12.4%. No case main's baseline passes
stops passing, the three target classes and every class rise are those
above, case for case, and no case that passed before the fix stops
passing. The baseline is regenerated from this run.

### Review

An independent review (gpt-6.2-sol, high) of the first version found four
blocking defects, each fixed with a regression test that fails on that
version:

- **Coaxial bosses with a gap between them were read as one boss**, so an
  inward move kept the block material between them (344 too much volume
  on the reviewer's case). Walls on one carrier are now split into runs
  whose levels meet, each its own boss.
- **The line join erased a split the caller placed on an untouched
  edge.** Joins now happen only at the boolean's own vertices; a source
  vertex the move leaves in place stays.
- **The edge-on-face check was sampled** (a spike between samples passed).
  It is now a closed-form bound over the whole curve, rounded outward, and
  declines a new edge it cannot bound.
- **`bodies_agree` accepted different bodies:** two 100 000-unit cubes
  0.0078 apart (inside a band of a tenth of a millionth of the part), and
  boxes with an imprint in different places. Its band is now tied to the
  bodies' recorded tolerances, and it requires the same vertex and edge
  layout.

The generator rerun after the fixes matched the run before them case for
case (verdicts, classes and refusals), and main reproduced its own run;
the regenerated baseline is unchanged.

A scoped re-check of those fixes found five more blocking defects, each
fixed with a regression test that fails on the version it was found on:

- **The carried-edge key left out the trim.** A result that kept a source
  curve but used another part of it (a 0.001 rise outside the source's
  trim) passed as the source's own edge. The key now holds the trim.
- **Different edge layouts agreed.** An imprint side bent 0.5 between the
  three points read per edge agreed with the straight side. Edges are now
  compared as pieces under certified rules (segments by convexity, arcs by
  their carriers and angular ranges, a ball around a midpoint, any other
  curve only by itself over a covered range), never by samples.
- **One loose vertex loosened the whole comparison.** A vertex at
  tolerance 0.01 let two 100-unit cubes 0.0078 apart agree. Each point is
  now compared within the tolerances of the entities around it.
- **The edge bounds grew with the part's distance from the origin.** Seed
  89 placed 5e8 out declined, since the bound's padding read the
  coordinates' size. The plane offset is now carried error-free
  (two-product and two-sum), and the cylinder's is read from its own
  origin.
- **A reparameterized edge disagreed with itself.** The edge index's
  boxes came from 64 samples, which missed a bend between them. Boxes are
  now certified (end points, centre and radius, control hulls).

The generator rerun after these fixes matched the run before them case for
case (verdicts, classes, refusals at the same step), lost no pass main has,
and the regenerated baseline is unchanged.

A second scoped re-check (gpt-6.2-sol was stopped by its cybersecurity
filter; the re-check ran again on gpt-daybreak-blue-latest, high) found
the other four fixes sound and one more blocking defect, fixed with a
regression test that fails on the version it was found on:

- **A loose edge loosened its whole box.** A circular top rim at tolerance
  0.01 let every point inside its 40 × 40 box take an allowance of 0.02,
  so two R20 cylinders with a pocket 0.0078 apart in the
  middle of their tops agreed. An entity now lends its tolerance only to
  points it can touch: those whose distance to its pieces, read as an
  upper bound (in closed form for segments and arcs), is within twice the
  tolerance and the base allowance. Boxes only rule entities out.

CI then showed a defect the rung had from its first version: a move that
lands the selected face exactly on a face across the slab, facing back at
it, was built by the union (`move_faces_planar`'s
`move_refuses_contact_with_nonadjacent_geometry`: two boxes 10 apart in
one shell, the lower top moved up 10 became one box). The rung read the
face it lands on as only touching the slab. Closing that gap joins two
pieces of material across a face-to-face contact, which the plain move
types as a topology change; the rung now declines it, so the typed
refusal stands.

### Tests

- `crates/operations/tests/regress_move_face_into_body_past_boss.rs`:
  - moves into the body: seeds 0 (the top lowered below a corner boss),
    744 (a side past a boss tangent to it), 335 (a side past a tangent
    boss below a lowered top), 231 (a side short of a boss tangent to its
    old plane) and 405 (a side past a boss tangent to the next side);
  - outward moves past a tangent boss: seeds 744 and 3 (seed 3's boss
    touches two sides and pinches the source's top into two faces, which
    the moved top keeps as coplanar pieces);
  - each against a twin built fresh: face count, Euler-matched edge and
    vertex counts, volume to 1e-9, strict validation, watertight meshes
    and ray-cast probes; seeds 0, 744 and 335 also against closed-form
    volumes;
  - a refusal that stands: seed 3's move uncovering a boss that rises out of
    the block. It keeps the rebuild's refusal and leaves the arena exactly as
    the rebuild's own refusal leaves it. Seed 58's move past a tangent boss
    whose caps lie on the block's top and bottom was refused too until the
    boolean's check for lost material asked the result as well (#3016); it
    builds now, against its twin and a closed-form volume;
  - from the review: two coaxial bosses with a gap between their levels
    (built as the fresh part, closed-form volume), and a split on an
    untouched edge that survives the move.
- `crates/operations/tests/regress_move_face_past_boss.rs`: seed 89 placed
  5e8 along x, its side moved out by 5.25, builds the same body as at the
  origin (from the re-check).
- Unit tests:
  - `move_boolean::inward`: the reading's three-valued set algebra against
    brute force;
  - `move_boolean`: exact section corners; edge-on-face bounds at or above
    the dense-sampled distance for lines, circles and ellipses on planes
    and cylinders 0, 1e6 and 1e9 from the origin, a spike between samples
    caught by the control hull, and unbounded curves declined;
  - `verify_after`: translated 100 000-unit cubes, a moved imprint, a
    bent imprint side and 100-unit cubes 0.0078 apart with one loose
    vertex disagree, as do R20 cylinders with a pocket 0.0078 apart under
    a loose rim (by `bodies_agree` and by the layouts alone); a degree-1
    side parameterized two ways agrees; each body agrees with itself
    rebuilt;
  - `move_boolean` (re-check): a carried curve used over another trim is
    read again; edges on their carriers 5e8 and 1e9 out bound within 1e-11;
  - `arc_merge`: line joins along the chord only (tolerance, fold-back and
    closed pieces), and the bound kept outward 1e9 from the origin.

### Follow-ups

Of the 122 cases left in the three target classes at `8e68ca1`, by the
reason the rung declines (each is the rebuild's refusal, unchanged; #2151
adds 14 support-surface gaps on main, below):

- **A blend beside a face the move extends (53: 36 support-surface,
  17 swept face; seeds 24, 28, 38, 83, 117, 133, 151, 221, 250, 349, 448,
  501, 735, 760 and others).** A fresh part re-solves the round or chamfer
  along the moved edge; the union keeps it as it was. These need a
  blend-aware rung: remove the group to sharp, move by the rung,
  re-fillet, which needs the rung to report edge history (as the #2144
  follow-up on foot rounds also does).
- **Exact-only fuse failures on outward moves (23; seeds 138, 150, 184,
  185, 233, 242, 291, 306, 345, 420, 479, 592 and others).** The exact
  boolean pipeline cannot fuse the slab.
- **A selected face with a curved edge (18; seeds 101, 310, 329, 331, 408,
  412, 459, 504, 544, 756, 818, 861, 932, 944, 979).** The section is read
  only for straight edges; a selection a boss rim bounds has another
  reading.
- **A tangent boss whose caps lie on the block's faces (7; seeds 58, 59).**
  The exact cut fails with the prism and with the prism grown; the
  tangency remains where the boss's caps lie on the block's top and
  bottom.
- **A cylinder reaching the slab that is not a kept boss (6; seeds 19,
  263)** and **boss walls with edges off their rulings and rims (3; seeds
  581, 883).**
- **A boss that runs on hidden past a rim (5; seeds 3, 211).** Declined
  by design: the source does not say how far the hidden part reaches.
- **Results that do not mesh closed (6, seed 956) or fail validation (1,
  seed 271).**

Also:

- **Main lost 13 passes between `8e68ca1` and `76ed21d`** (#2151 changed
  the boolean; #2149 touched only threads; tracked as #2158). Seeds 238, 280, 745 and 773
  now end in the support-surface gap where they passed before, one
  support-surface `limit` became that gap, and 12 recipes are now skipped
  as `construction_failed: chamfer` (6 of them were `boss_radius` gaps).
  Main's own run fails the committed baseline's gate on these cases. This
  branch changes none of them; the baseline regenerated here records them
  as main has them.
- **Journaled, prepared and multi-face moves** still do not take the
  rung, which reports no face or edge history. History for the boolean
  rungs (outward and inward) would let them take it.
- **Faces from two source faces stay apart.** On seed 3 moved out, the
  source's top is two faces (the boss pinches off a corner), and the
  moved top keeps four coplanar pieces where a fresh part has one. The
  rung never joins faces from two source faces (#2133).
- **Refusal cost.** The cut that ends in a detached boss could be ruled
  out before the boolean runs, from the bosses' connection to the material
  outside the slab.

## Edits beside a chamfered boss foot

After #2144, the two largest `unsupported_neighbor` gap classes were:

- `boss_radius` `unsupported` `unsupported_move_face` `unsupported_neighbor`
  (60 cases), refused by the partial boss-wall certificate;
- `move_face` `unsupported` `unsupported_move_face` `unsupported_neighbor`
  (63 cases), refused by the planar move.

### Buckets

Bucketed by the surface of the face each refusal names and by the recipe's
blend features:

| Class | Bucket | Cases | With the fix |
| --- | --- | ---: | --- |
| `boss_radius` `unsupported_neighbor` | a cone: a chamfer on the boss's foot ring (seeds 203, 275, 276, 297, 613, 633, 727, 935, 954, 976) | 60 | 24 pass, 35 `undecided: surface`, 1 typed `limit` |
| `move_face` `unsupported_neighbor` | a cone: a chamfer on the foot ring (seeds 112, 129, 304, 569, 620, 660, 690) | 35 | 5 pass, 19 `undecided: surface`, 1 `limit`, 10 unchanged |
| `move_face` `unsupported_neighbor` | a torus: a foot round whose sharp move refuses | 23 | unchanged |
| `move_face` `unsupported_neighbor` | a walked seam round (seed 200) | 5 | unchanged |

Every case of the first class, and 35 of the second, is a chamfered foot
ring.

### Root cause and fix

The generator chamfers the foot ring, the concave circle where the boss
meets the block top, with an equal-distance bevel: a cone that fills the
corner. Blend recognition (`blend_cluster.rs`) read a plane or cone as a
chamfer stripe only when its sharp edge lay outside the material, a bevel
that cut material away. The filling cone was therefore an ordinary face, no
group contained it, and the existing group routes
(`resize_cylinder_through_group` for the boss resize,
`move_faces_through_neighbor_group` for the side move) declined.

A cone stripe whose sharp circle lies inside the material is now a concave
chamfer band (`BlendMemberKind::ChamferBand`, `Convexity::Concave`). It
passes every check a convex stripe does: exactly one pair of non-tangent
neighbours with elementary carriers explains it, every sample of its
contacts with them and every vertex lies at one setback from their exact
section, and the cone is coaxial with that circle. Its depth below the
section must exceed the setback tolerance, so a cone that touches its
circle is not read either way, and the supports must meet there in a
concave corner: every contact on each support lies outside the other
support's material, decided in closed form on its exact carrier. Filling
planes are still not read: a step's bevel stays an ordinary face. Tests pin
both.

Nothing else in the pipeline is new. Removal deletes the cone and restores
the circle exactly from the block top and the boss wall, as it does for a
convex stripe (convexity plays no part there). The re-chamfer stage takes
the member's convexity, so a concave stripe is never merged into a convex
stage of the same distance, and `chamfer_v2` rebuilds it at the recorded
distance. Each route still runs on a private copy under the strict
postconditions, so a refusal leaves the caller's arena as main leaves it.
Prepared group edits already decline groups with chamfer members (no
adoption), and the journaled resize and the prepared move take the same
route as the plain edits.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, on main at `42a6d75d` (#2144 merged). The base and the branch ran
at the same time, 6 workers each. Earlier runs on #2144's heads `a687b27c`
and `b5e6a9e2` moved the same cases the same way.

| Verdict | Base | With the fix |
| --- | ---: | ---: |
| `pass` | 3,287 | 3,316 |
| `gap` | 904 | 819 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 386 | 388 |
| `wrong` | 0 | 0 |
| `inconclusive` | 331 | 385 |
| `skipped` | 1,092 | 1,092 |

The gap rate (gaps over pass, gap and limit) falls from 19.8% to 18.1%.
No case that passes on the base stops passing. 85 gaps leave the two
classes. Every other row is unchanged except one refusal (seed 620 rung 5)
that now comes one step later, after its history move builds.

| Class | Base | With the fix |
| --- | ---: | ---: |
| `gap` `boss_radius` `unsupported_neighbor` | 60 | 0 |
| `gap` `move_face` `unsupported_neighbor` | 63 | 38 |
| `inconclusive` `boss_radius` `undecided: surface` | 55 | 90 |
| `inconclusive` `move_face` `undecided: surface` | 46 | 65 |
| `limit` `boss_radius` `cylinder-diameter-unbuildable` `wall_meets_face` | 3 | 4 |
| `limit` `move_face` `unsupported_neighbor` | 22 | 23 |

The rises:

- **`undecided: surface` (+35, +19).** The edit builds and agrees with its
  twin wherever the oracle can read it: volume to 1e-15 relative, the same
  census, every probe matching. Two or so surface points per case, block
  corners beside the bevel, are unmeasured. The bevel meets each block side
  in a hyperbola that `chamfer_v2` stores as a cubic NURBS, and
  `remus_check`'s certified planar trim (`distance/plane_trim.rs`) reads only
  line and circle boundaries, so it cannot place a point on that side. The
  twin has the same edge, and the regression tests below check these bodies
  against their twins directly.
- **`limit` `wall_meets_face` (+1).** Seed 976 rung 0: the boss shrinks
  past a block corner and the twin's topology changes. The group route's
  typed limit, the sharp resize's proof that the wall meets another face,
  replaces the certificate's refusal; any other refusal of a group read
  through a concave chamfer leaves the certificate's refusal as it was
  (see [Review fixes](#review-fixes)).
- **`limit` `unsupported_neighbor` (+1).** Seed 620 rung 0: its history
  move now builds through the group. The edit that follows detaches the
  boss, which the twin proves impossible.

Latency (edit under test, from the concurrent runs):

| Cases | Base median | With the fix median |
| --- | ---: | ---: |
| passing in both (3,287) | 38.6 ms | 38.0 ms |
| of which `move_face` (1,150) | 30.2 ms | 30.1 ms |
| of which `boss_radius` (1,958) | 79.7 ms | 79.9 ms |
| of which `blend_radius` (179) | 61.8 ms | 62.5 ms |
| `move_face` refused at the edit in both (593) | 0.63 ms | 0.71 ms |
| `boss_radius` refused at the edit in both (319) | 56.4 ms | 54.3 ms |
| newly passing `boss_radius` (24) | refused | 236 ms (max 384 ms) |
| newly passing `move_face` (5) | refused | 319 ms (max 332 ms) |
| newly built, `undecided: surface` (54) | refused | 304 ms |

On the edits that pass in both runs, the per-case median of the time ratio
is 0.996 (p10 0.77, p90 1.27) and the total time is 0.2% higher, within
noise. The refusals that got slower are the 14 chamfered foot rings whose
sharp move still refuses: the route now removes the bevel and tries the
sharp move first, which takes about 37 ms (median) where main refused in
0.4 ms. The other 45 `unsupported_neighbor` move refusals are unchanged
(29.9 against 27.0 ms).
Recognition itself takes 0.4 ms. A new pass spends its
time in the existing guards: volume measurements of bodies with the bevel's
spline traces (about 20 ms each), the sharp edit and the re-chamfer.

The committed baseline is regenerated from the branch run. It also takes
up what main's own run shows against the baseline #2144 committed: 13
passes lost to a `move_face` `support-surface intersection` refusal of the
outward-move boolean rung (seeds 238, 280, 745 and 773), 6 fewer
`wall_boundary_curve` gaps, and 12 more recipes skipped for a chamfer
corner. None of these moves between main and the branch; the lost passes
are tracked as esaueng/remus#2158.

### Tests

- `crates/operations/tests/regress_chamfered_foot_ring.rs` covers both
  buckets. Each test fails before this change, except the refusal test,
  which pins the refusal.
  - Boss resizes of seeds 275, 935 and 203 (the last one of the
    `undecided` seeds) over their generator ladders.
  - Side moves of seeds 112 and 129, in and out.
  - Each result is checked against the part built fresh at the edited
    parameters: the face census, volume to 1e-9, strict validation,
    watertight meshes at two deflections, and material probes on a
    lattice about the foot (at least 300 decided on both bodies).
  - The journaled resize and the prepared moves (plain and journaled) build
    the same body as the plain edit.
  - Seed 112's side moved out past the boss still refuses as
    `unsupported_neighbor`, and the source arena's image is unchanged.
- `tests/blend_cluster.rs`:
  - Seed 112's chamfered corner boss reads as one concave cone band at
    setback 1.5, from the bevel or either support. It rolls on the block
    top and the boss wall and ends on the two block sides (boundary faces).
    Its sharp edge is the foot circle, with ends at the closed-form
    crossings of the two sides.
  - A planar filling bevel along a step's concave edge is not a member.
- `tests/blend_cluster_remove.rs`: a full-ring chamfered foot on a block (d
  0.5, 1.5 and 3) is checked at each stage:
  - before removal, against the Pappus volume of the bevel,
    `π (r + d/3) d²`;
  - removed to the fused sharp body (closed-form volume, one closed sharp
    circle at the boss radius, construction history, material probes);
  - re-chamfered by the recorded plan back to the chamfered volume and
    recognized again.
- `regress_move_face_beside_boss_round.rs` drops its "chamfered foot ring
  still refuses" case, which now builds; the refusal test above takes its
  place.

### Review fixes

The review of #2159 (gpt-6.2-sol, high) reported four blocking findings:

- **A drafted flange read as a filling chamfer.** A column rising from a
  flange whose underside runs out past it and tapers back has both taper
  rims at one setback from the circle the underside and column meet in,
  and that circle lies in the material; but the two meet there in a convex
  corner, and a re-chamfer would cut a different profile. Fixed: every
  contact on each support must lie outside the other support's material
  (`fills_concave_corner`). `tests/blend_cluster.rs` pins the flange.
- **Unequal setbacks read as one far from the origin.** The setback
  tolerance scaled with the stripe's coordinates, so 2e7 up the axis a
  bevel of setbacks 10 and 11 passed as one. Fixed: the tolerance is the
  linear tolerance or 1e-7 of the setback, plus a rounding bound at the
  point's coordinates, rounded outward (`setback_tolerance`), for convex
  stripes too. `tests/blend_cluster.rs` checks equal and unequal foot
  bevels at the origin and 2e7 up.
- **No edge or vertex history from journaled moves through the
  neighbour's group.** The route records face history only. #2152 adds
  edge and vertex lineage for this route (face incidence through the
  group's face history, ties told apart on exact geometry); this PR adds
  the test that references to the moved side's bottom edge and its
  vertices resolve after a journaled move, plain and prepared, and depends
  on #2152 for it.
- **A failed group resize replaced main's refusal.** Fixed: a group read
  through a concave chamfer band declines unless its refusal is a typed
  limit, so the partial-wall certificate's refusal stands byte for byte.
  Unit tests in `blend_cluster/edit/concave_chamfer_refusal_tests.rs`
  compare it with the same resize through a route that declines (main's
  path), plain and journaled, and keep the proven wall limit.

Its scoped re-check reported three more, each now a test that fails on the
version it was found on:

- **A cone between two branches of its supports' section read as a
  chamfer.** A sphere and a coaxial cylinder meet in two circles. A cone
  from an R25 sphere cap at `(r, z) = (7, 24)` to an R24 bore wall at
  `(24, 7 − 17√2)` lies `17√2` from both contacts' circle `z = +7`, which
  recognition measured from the sphere contact; assembly, reading the
  branch nearest the wall contact, restored `z = −7`, from which the
  setbacks are 35.36 and 10.04. Fixed: every point of every edge the
  stripe shares with its supports must name the same branch, the one the
  setbacks are measured from, or the stripe is not read (`one_branch`).
  `tests/blend_cluster.rs` builds the part with the sphere read first.
- **Prepared commits replaced main's refusal.** The prepared cylinder edit
  served its group route without the decline above, so on the r6 edge boss
  with a 3 bevel grown to r18.25 its commits returned the group's
  `GroupReblendFailed`. Fixed: the cylinder route's decline rule
  (`declines_after`) is shared by the unprepared route and the prepared
  commits, plain and journaled, and frames; a learned frame that declines
  runs the partial-wall attempt for its refusal. The unit tests now cover
  the prepared commits and frames.
- **The rounding allowance missed the carrier's origin.** On an R20
  cylinder whose carrier origin lies `2³³` along its axis `(0.6, 0.8, 0)`
  from the part, the section's centre cancels the far origin against the
  axial travel, with rounding near `ε · 2³³`, and an exact 1 mm rim
  chamfer was no longer read. Fixed: the allowance scales with the larger
  of the point's coordinates and the supports' stored numbers
  (`Carrier::magnitude`: a plane's offset, an origin or centre, a radius).
  `tests/blend_cluster.rs` reads that chamfer.

The generator gives the same verdicts as before these fixes, case for
case.

A second scoped re-check found that allowance too loose, and branch
identity still a distance compared within a tolerance that grows with
placement. Both are now tests that fail on the version they were found
on:

- **An unequal bevel read through a far carrier origin.** With the boss
  wall's carrier origin stored `2⁴⁰` up its axis, the allowance grew to
  0.0156, a foot bevel of setbacks 3 and 3.0078125 was read as one
  setback, and the group resize rebuilt it with two setbacks of 3.
- **Two section branches compared equal far from the origin.** Carried
  `2e8` along `x`, the two-branch cone's circles `z = ±7` (14 apart) were
  one section to `Section::same`, which allowed `1e-7` of the coordinates
  (20 mm), so the stripe was read from `z = +7` and assembled from
  `z = −7`.

Fixed by reading a chamfer stripe in a local frame at one of its contacts
and certifying, never estimating:

- `Carrier::local` expresses each support relative to that contact without
  cancellation: a cylinder's origin slid along its own axis to the
  contact's foot in double-double arithmetic (two-product and two-sum), a
  plane's offset reduced the same way, a sphere's centre subtracted. Every
  distance then rounds at the stripe's scale, wherever the carriers are
  stored.
- `setback_tolerance` is the linear tolerance or 1e-7 of the setback,
  plus the rounding bound in that frame, and certifies nothing (the stripe
  is not read) unless the rounding is at most half the feature tolerance.
- Branches are told apart by their index in the section's construction,
  which depends only on the carriers' axes and normals. Every contact
  point must name the reference's branch, with the next branch farther by
  more than twice the rounding. Assembly restores a chamfer's sharp edge
  in the same local frame. `Section::same` allows `1e-7` of the section's
  size plus 64 roundings of its position, no longer `1e-7` of its
  coordinates.

The exact 1 mm rim chamfer on the cylinder whose origin lies `2³³` along
its axis is still read when the moved origin is exactly on the axis. When
it is rounded off the axis by more than the linear tolerance (the earlier
fixture, `1.9e-7`), the stored carrier is not the wall the chamfer meets
and the stripe is not read: an abstention, not a recovery.

With these fixes the generator gives the same verdict as before, case for
case. Rebased onto main with #2152 (`83f47a40`), the branch passes 3,395
cases against the 3,366 of main's baseline, with wrong 0 and no
baseline-passing case lost. Its class deltas are the ones above:
`unsupported_neighbor` gaps 60 → 0 (`boss_radius`) and 63 → 38
(`move_face`). The baseline is regenerated from that run. The journaled
move test that needed #2152's lineage now passes.

A third scoped re-check found three more ways a bound could certify what
was not exact. Each is now a test that fails on the version it was found
on:

- **Skew cylinders read as parallel.** Two R20 walls whose axes are
  `9e-10` from parallel passed the `1e-9` parallel test. The walls meet in
  no line, so points that named one branch in the stripe's frame could name
  the other in a frame centred elsewhere. Assembly recomputed the section
  at a different point and could restore a line 38 mm off.
- **A plane's normalisation hid an unequal bevel.** With the block top at
  `z = −2⁴⁰` stored as `(0, 0, 1.9)·p = −1.9·2⁴⁰`, normalising rounded the
  offset by `2⁻¹³`. That is exactly the difference between setbacks 3 and
  `3 − 2⁻¹³`, and the bevel was read as one setback. Stored unit, the same
  plane was refused.
- **A near-tangent section outran its bound.** A sphere of radius
  100000.1 and a coaxial cylinder of radius 100000.0999999 meet at
  `z = ±√(R² − r²) ≈ 0.1414`. The difference of squares rounds like
  `ε·R²/z`, so the circle was computed 2.4e-6 off against a bound of
  1.4e-9.

The fixes abstain wherever the bound is not cheap and obviously sound,
and assembly reuses what recognition certified:

- `sharp::conditioning` states how much a section's construction amplifies
  the rounding of its carriers' stored numbers: `R/√(R² − r²)` for a square
  root of a difference of squares, `1/sin²θ` for two planes. The rounding
  bound is scaled by that factor, so near tangency `setback_tolerance`
  abstains. It returns `None` unless the pair has a line or circle section
  to rounding: a plane square to or along a cylinder's axis, parallel
  cylinders and a sphere on a cylinder's axis, each within 16 units of
  `f64::EPSILON`. Then the stripe is not read.
- A plane whose stored normal is not unit records its offset's size, and
  each local frame adds its anchor's. `Carrier::magnitude` carries that
  rounding, so no setback is certified against such a plane far from the
  origin. A unit plane is still read exactly.
- `Form::Chamfer` keeps the support pair, the frame anchor and the branch
  index recognition certified. Assembly uses the recorded section as is.
  It recomputes the branch once in the recorded frame and refuses on any
  disagreement: another support pair, another branch, or a margin within
  twice the rounding.
- Cone and torus supports stay excluded: their sections have no line or
  circle form in general.

Assembly also refuses a prediction in which two distinct sharp vertices
lie within four weld radii of each other. The weld still grows with
placement (below), but it can no longer merge two vertices into one.

With these fixes the generator gives the same verdict, reason and
refusal for each of the 6,000 cases as before them: wrong 0, no
baseline-passing case lost, and a baseline regenerated from the run is
byte-identical to the committed one.

A fourth scoped re-check found two more. Each is now a test that fails
on the version it was found on:

- **A normalised plane through the origin lost its rounding.** The
  recorded size of a non-unit plane's rounding was its offset `|d|`, and
  `d = 0` records none. The plane `(1, 3, 0)·p = 0` holds the anchor
  `(3·2⁴⁰, −2⁴⁰, 0)` exactly, but normalising moves the local point by
  `2⁻¹⁴`, while the bound stayed at 64 roundings of a unit. Setbacks 3
  and `3 − 2⁻¹⁴` would read as one. Each local frame of a non-unit plane
  now adds its anchor's coordinates to the recorded size, so the bound
  scales with the anchor whatever the offset.
- **The weld merged vertices before the guard saw them.** Assembly joined
  predicted sharp vertices within the weld radius as it added them, and
  the guard compared only the survivors. A 1 × 10 × 200 box with R0.1
  rounds on the two long edges bounding its 1-wide face, carried to
  `x = 2e7`, has a weld radius near 20. The ends 1 apart merged, the
  survivors were 200 apart, and the cluster came back with 2 sharp
  vertices instead of 4. This also happens on main (`83f47a4`), where no
  guard exists. Assembly now joins two predictions only within the linear
  tolerance plus 64 roundings of their coordinates. Nearer than the weld
  but farther apart than that, it refuses as unproven. The weld only
  chooses which predictions to compare. The refusals that remain far from
  the origin are #2164.

With these fixes the generator again gives the same verdict, reason and
refusal for each of the 6,000 cases: wrong 0, no baseline-passing case
lost, and a regenerated baseline byte-identical to the committed one.

A fifth scoped re-check found four more leaks, each at an extreme
placement or encoding:

- a third face's plane met through its rounded world-frame carrier;
- a join allowance past 2 at `2⁴⁷`;
- a subnormal plane normal;
- a unit plane at `2¹²⁰` whose offset residual was lost in the local
  frame.

Five rounds had each found a new leak in the certified arithmetic far
from the origin, so the approach changed: a **placement envelope** now
stands in front of all of it.

- **The bound.** Every rounding bound here is `64·ε` of the largest number
  a distance cancels. Requiring that to be at most a sixteenth of the
  linear tolerance gives `M = tol / (16 · 64 · ε)`, about 4.4e5 for
  `tol = 1e-7` (`sharp::envelope`).
- **What is refused.** Recognition refuses the whole solid, typed
  (`NoSharpForm`, unsupported) and before reading anything, when any
  vertex, edge-curve centre, radius or control point, or face-carrier
  origin, offset or radius lies past `M`. It also refuses a plane normal
  or an axis whose length is not in `[0.5, 2]`, or that has a subnormal
  component.
- **No path skips it.** `Carrier::of` applies the same test, so every
  path that reads a carrier does too, third faces included. Assembly
  refuses any point it reads or predicts past `M`, such as a section
  meeting a third face far away.
- **Inside the envelope**, the existing local-frame arithmetic stays. It
  keeps the bounds at a stripe's own scale near the origin and is covered
  by every earlier test. The reviewer fixtures that lie past the envelope
  are now refused, and each has a twin inside it that is read correctly.

The first finding reproduces on main (`a69a37a`): with the block `2³⁰`
down, removal validates with its corners `2.4e-7` off the bottom plane
(#2165).

The generator works near the origin. With the envelope it gives the
same verdict, reason and refusal for all 6,000 cases. Rebased onto main
with #2157 (`818e4774`), the branch passes 3,457 cases against the 3,428
of main's baseline, with wrong 0 and no baseline-passing case lost. The
class deltas are the ones above, and the baseline is regenerated from
that run.

A sixth scoped re-check found three leaks inside the envelope. Each came
from a construction's conditioning or from a field that was never read:

- **A shallow third-face meet.** A sharp line meeting a plane at
  `n·d = 2e-12` divides the line's rounding by that number. The vertex
  landed units from its exact place, yet still sat on all three planes
  to about `1e-11`.
- **Fillet sections with no conditioning.** Assembly built a fillet's
  sharp edge without the chamfer path's conditioning factor. A plane cut
  an R100000.1 cylinder `1e-7` inside tangency, and its lines landed
  `2.4e-6` off.
- **Unscreened curve frames.** A circle stored with a `u` axis `1e12`
  long kept its ends inside the envelope while its samples reached
  `1e12`.

The fix is one gate, `sharp::condition`, for every section, meet and
projection that recognition, assembly or removal computes:

- **The factor.** Each construction states the factor by which it
  amplifies the rounding of what it reads. That is `R / √(R² − r²)` for
  a square root of a difference of squares, `1 / sin²θ` for two planes,
  `1 / |n·d|` for a line meeting a plane, and the product for chained
  constructions.
- **The refusal.** The construction is refused when that factor times its
  rounding, plus any error it carries in, passes a sixteenth of the
  tolerance.
- **No other route.** Sections are computed only through
  `sharp::placed`, sharp vertices only through `sharp::meet_placed`, and
  feet on a sharp circle only through `Section::projected`.
- **Root choice.** A third face meeting a sharp edge at two points that
  the bound cannot order is refused.
- **Frames.** Every analytic frame vector stored with an edge curve or a
  face carrier now has the plane normal's length gate. That covers
  normals, axes and `u`/`v`/`x`/`y`/`z` directions. Every rational
  weight must be positive and normal.

The first two findings reproduce on main (`818e477`) at the helper level
(#2167). With the gate, the generator gives the same verdict, reason and
refusal for every case.

### Follow-ups

- **Parts past the placement envelope (#2165, #2164).** Resolved: see
  [Blend groups at any placement](#blend-groups-at-any-placement). Blend-group
  recognition refused any solid that stores a number past about 4.4e5.
  Reading such parts again needs bounds that hold at any placement,
  including the third-face meet and the sharp-vertex weld below.
- **Sharp-vertex weld set by placement (#2164).** Resolved: see
  [Blend groups at any placement](#blend-groups-at-any-placement). Assembly compares
  predicted sharp vertices within `1e-6` of their distance from the
  origin. Since the fourth re-check it never merges two that are farther
  apart than their rounding, but it refuses them. A 1 mm chamfer on a box
  edge carried `2e7` out, and the narrow face above at `x = 2e7`, are
  refused where a weld set by the features' size and rounding would read
  them.

- **`undecided: surface`, the oracle's spline limit (191 cases on the
  branch).** Each case was replayed with the oracle printing why its
  distance query failed. Planar faces with a spline edge
  (`certified planar trim membership requires line or circle boundaries`)
  account for about 163 of them, including the 54 above and most of #2144's
  46. Edges other than lines and circles (`a certified edge minimum is
  currently supported only for line and circle carriers`) account for 20,
  and arc ray events at an arc's end for about 55; some cases hit more than
  one. A certified spline reading in `PlanarTrim`, using Bézier hulls split
  until each piece misses the ray or crosses it once, monotone and on one
  side, would decide most of them. `PlanarTrim` also serves the point
  classifier, which kernel operations use, so that change needs its own
  generator pass.
- **Chamfered foot rings whose sharp move refuses (10 `move_face` cases:
  seeds 112, 129, 304, 569, 620, 660 and 690 at their far rungs).** The sharp
  move past the boss is a topology change ("support-surface intersection
  produced 1 records and 0 replacement edges", a lost trim branch, or a
  collapsed edge, typed `limit`). This is the same bucket as #2144's foot
  rounds; a boolean rung that reports its sharp-edge images would serve
  both.
- **Foot rounds whose sharp move refuses (23) and the walked seam round
  (5)** stand as #2144 left them.

## Boss resizes whose wall meets the block

After the curved-face certificate, the largest `boss_radius` gap classes
are resizes whose swept wall really meets the block: the certificate
cannot clear them, so only the verify-after boolean rung
(`push_pull/wall_boolean.rs`) can build them, and on main its witness
construction failed inside the GFA. On main at `818e4774` (after #2157):

| Class (`boss_radius`, `gap`, `unproven`) | Main |
| --- | ---: |
| partial-wall sweep may contact a source edge | 94 |
| `cylinder-diameter-unbuildable` `wall_meets_face` | 35 |
| `partial_wall_side_tangency` | 26 |
| resized partial wall no longer cuts its side plane | 18 |

### Buckets

Each of the 174 cases of these classes on `83f47a40` was replayed with the
ladder's declines traced:

| Where the boolean rung stopped | Cases | Seeds |
| --- | ---: | --- |
| witness strip refused by the GFA | 67 | 31, 57, 125, 170, 441, 514, 561, 594, 749, 778, 869, 909, 992 and others |
| a wall neighbour is a blend (the twin re-solves the seam chamfer) | 40 | #2074 |
| no boolean rung: the journaled or group route (`wall_meets_face`) | 36 | #2073 |
| witness cutter refused by the GFA | 21 | 78, 213, 254, 369, 903 |
| witness fuse refused | 6 | 665 |
| a surface point could not be measured | 3 | 347 (#2075) |
| a face the new wall reaches is not a block face | 1 | 449 |

### Root causes and fixes

Shrinking seed 57 (a boss past the block's `x_max` side and over its
`y_min` side, twice the block's height) found three defects in its strip,
each needed:

- **Coplanar chords of arcs the target already carries**
  (`pave_filler/phase_ff_coplanar.rs`). The cutter's cap and the block's
  top are coplanar, and the coplanar phase sectioned the cap's rim arcs
  across the top by their chords, although phase FF had already sectioned
  the top with the cutter wall along the same circle, over a longer
  stretch. The splitter then met a lens of chord and arc. The phase now
  skips the chord only when one section of the target with the face the
  arc bounds lies on the arc's own circle and its parameter range holds
  the whole arc, read from the arc's two vertices in the section circle's
  own angle (no frame). Both comparisons are at rounding, not tolerance:
  each centre coordinate within 64 units of `f64::EPSILON` at its own
  magnitude (or the radius), radius at the radius's, and the range short
  of the arc by at most that bound at the circles' coordinate magnitude
  (sections often end at the arc's own end vertex; on the generator's
  cases the circles agree bit for bit or within `4e-15` and the
  shortfalls are below `1e-15`). Where that bound exceeds a sixteenth of
  the linear tolerance (coordinates beyond about `4e5`), the arithmetic
  cannot tell a short section from a covering one, and the chord is kept
  as on main; the generator's coordinates stay below `1e4`. That section is the bounding face's
  own trace along the edge, which later passes drop only where it is
  certified off the target, so the target keeps the edge's exact trace
  and the chord is only a wrong copy. Unlike the coverage proofs the
  [tangent-side review](#witness-strips-at-a-tangent-side) refused, it
  never pieces coverage together from sections of other faces, and a
  descending arc keeps the chord. Every repro from those four rounds still
  gets main's chord.
- **The unified boss wall's interior sample** (`builder/mod.rs`). A boss
  wall unified across the block's top is a band whose bottom rim steps
  round the block (two rulings and an arc on the top) and whose top rim is
  an inner circle. The boundary-centroid sample landed off it, in the part
  of the cylinder the block fills.
- **The unified boss wall in the ray classifier**
  (`classifier/ray_cast.rs`). No cylinder model read that band, so it fell
  to the planar polygon fallback and the disc piece of the strip was
  classified outside the source.

Both wall fixes read the face with a new exact model
(`crates/algo/src/ruling_trim.rs`): a cylinder face bounded only by
rulings and by arcs of circles across the axis is, along any ruling, the
set of levels with an odd number of arc crossings below them. That needs
no closed loop in the chart and counts a slit twice. Every breakpoint is
a vertex's own chart angle, so an arc ends exactly where its neighbouring
ruling stands, wherever the face is placed, and the reading declines a
face whose vertices disagree with its edges, or a rim tilted off the
axis's normal plane by more than its margin (a rim of radius `R` tilted
by `θ` rises and falls by `R sin θ`). Points within ten linear
tolerances plus a margin (the face's loosest stated tolerance and a
rounding bound at its coordinates' magnitude) of a ruling, an arc level
or an arc end are undecided, and so is any ruling the boundary crosses an
odd number of times: the ray is then flagged suspicious, as for the other
models. The sample is kept wherever the trim decides it is on the face;
otherwise it moves to the first gap between breakpoints, widest first,
whose ruling the trim decides is on the face, and with none the sample is
refused. A cylinder face the ruling trim does not read keeps its sample
only where its chart outlines (`chart_trim.rs`, the classifier's
outline model) put it inside the outer outline and outside every hole,
clear of each by ten linear tolerances plus twice its chord error. A
sample within the coarse outlines' chord error (the boundary-centroid
sample of a sliver face often is) is read again against outlines refined
until every chord is within a quarter of its clearance; else the middle of
the outer outline's parameter box is tried the same way, and with neither
decided the sample is refused. The refinement keeps main's sample: on the
hammer holder's letter pocket (`regress_entity_evolution_gate.rs`), which
reaches it on 72 faces, the test runs in 16.3 s against main's 15.2 s
(debug build). The classifier model is
tried only after every existing cylinder model has declined the face.

Seed 369's cutter showed the fourth: **a seam on the wall's mirror line**.
The witness puts its cylinders' seam on the clearest of sixteen
directions, and where the prism is symmetric about the wall that is the
mirror line, where the cylinder less the prism refuses (one of its loops
is discarded as incomplete). Any other seam builds. The plan now keeps the
three clearest directions, preferred first, and `construct_witness` retries
the whole construction on a fresh arena with the next only when the engine
refuses one. A seam only places a vertex on each circle, so every attempt
builds the same body, which the rung still accepts only against the edit's
reading.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile, on main at `818e4774` (after #2157), with the review's fixes
below. Both columns are fresh runs at the same time, 4 workers each; the
baseline is regenerated from the second.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 3,428 | 3,471 |
| `gap` | 741 | 698 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 395 | 395 |
| `wrong` | 0 | 0 |
| `inconclusive` | 344 | 344 |
| `skipped` | 1,092 | 1,092 |

The gap rate falls from 0.1624 to 0.1529. All 43 changed cases are
`boss_radius` gaps moving to `pass`; no case that passes on main stops
passing, and no other case changes class. Every new pass matches its
twin's census.

| Class (`boss_radius`, `gap`, `unproven`) | Main | With the fix | Newly passing |
| --- | ---: | ---: | --- |
| partial-wall sweep may contact a source edge | 94 | 81 | seeds 57, 213, 369, 385, 869, 909 (rungs 4–5), 383 (rung 5) |
| `partial_wall_side_tangency` | 26 | 4 | seeds 125 and 514 (all rungs), 254 (rungs 0–4), 105 (rungs 3–5), 585 (rungs 3–4) |
| rebuilt analytic edge lost its source trim branch | 3 | 2 | seed 734 (rung 0) |
| partial-wall vertex does not slide along an outward edge | 13 | 6 | seeds 435 and 526 (rungs 4–5), 830 (rungs 3–5) |

Of the 35 newly passing cases in the targeted classes, the three GFA fixes
alone build 26 and the seam retry 9 (seeds 213, 254 and 369). The other 8
are in classes whose rebuild refuses for its own reason, and the boolean
rung now builds them too. The review's tightening (the chord guard at
rounding, the ruling trim's margin and refusal) keeps all 43: the same
cases passed before it, on `83f47a40` and here.

Both runs pass the gate against main's committed baseline, and main's run
reproduces it exactly. The regenerated baseline differs from it only in
the four classes above, all lower, and the 43 passes.

Latency (edit under test), the two runs side by side:

| Cases | Main median | With the fix median |
| --- | ---: | ---: |
| `boss_radius` passing in both (1,958) | 61.7 ms | 60.2 ms |
| `move_face` passing in both (1,231) | 23.6 ms | 23.7 ms |
| `blend_radius` passing in both (239) | 123.8 ms | 123.3 ms |
| `boss_radius` refused in both (432) | 30.3 ms | 30.5 ms |
| newly passing (43) | refused | 406 ms (p90 527 ms) |
| every decided case (4,908) | 29.0 ms | 29.2 ms |

The per-case ratio for cases passing in both has median 1.00 (p10 0.96,
p90 1.05), the same for `move_face`, which this change does not reach, as
for `boss_radius`. The largest ratios (seeds 563 and 499, up to 2.4x in
the paired runs) were timed again alone, three times each with each
binary, and agree with main within 2 %. Earlier pairs of runs on
`76ed21d3`, `42a6d75d` and `83f47a40` gave 49, 43 and 43 gaps to pass,
none lost. The new passes pay for the boolean rung's witness and its
point-by-point check against the reading.

### Tests

- `crates/operations/tests/regress_boss_resize_wall_contact.rs`: seed 57
  rung 4 and seed 369 rung 4 through `resize_cylindrical_face`, against
  closed-form volumes (the block, the disc above it, and the disc's
  footprint outside it), an exact census, validation, a watertight mesh
  and ray-cast probes; seed 561 rung 2, whose strip still fails, refuses
  `unproven` with the arena's image (handle slots included) unchanged.
  The results carry one validator warning, that a boss wall unified
  across the block's top runs its seam both ways round a stepped rim; the
  part built fresh at seed 57's new radius carries it too.
- Unit tests in `phase_ff_coplanar.rs`: an arc within its own face's
  section of the target adds no chord at radii `1e-3` to `1e3`, centred at
  the origin and `1e4` out, with the section stored a period away; a
  section short of either end by `1e-5`, `8e-6` or `8e-7` radians, a
  concentric section `5e-7` or `1e-9` relatively larger, a section centred
  `5e-7` off the arc's plane, one of another face, and a descending arc
  keep main's chord; `1e6` and `1e9` out, or at radius `1e6`, every arc
  keeps its chord.
- Unit tests in `ruling_trim.rs`: a stepped band read by parity and its
  interior point, a slit with material on both sides, a stepped R2 wall
  read exactly or undecided (never wrong) just either side of its step's
  rulings with the wall at the origin and moved to `1e6`, `1e9` and
  `1e12`, a wall `1e-5` wide whose sample moves into its own angular
  range, a band thinner than the margin with no interior point, and an
  R `1e8` wall whose top rim tilts `5e-13` (not read; square or tilted
  `1e-17` it reads, and decides the point above the rim off the face).
- Unit tests in `builder/mod.rs`: a sample the ruling trim rejects moves
  onto the face, and where the trim decides no point the sample is
  refused (`ClassificationFailed`); a wall `5e-7` wide, which neither the
  ruling trim nor its chart outlines decide, refuses the sample off it,
  and a quarter wall keeps a sample its outlines decide (one `2e-4` from
  a ruling, inside the coarse chord error, once they are refined) and
  moves one off it to the middle. The hammer holder's letter-pocket
  booleans (`regress_entity_evolution_gate.rs`), whose sliver faces the
  unrefined check refused, keep their results.
- `crates/io/tests/gecko_boss_diameter_resize.rs`: the Gentle-Gecko boss
  grown to r18, r20 and r40 (past the block's back face, and at r40 over
  the whole block) refused on main; the plain resize now builds them
  through the boolean rung. Each is checked against the closed-form
  volume of the block fused with the new cylinder over the boss's height
  (to `1e-9`; at r40 `57600 π`), strict validation, a watertight mesh and
  material probes either side of the new wall below and above the block
  top and at the block's far corner, with the source unchanged. The
  journaled resize still refuses them, and zero or negative radii stay
  invalid input, each with the arena byte-identical.
- Tests that pinned these cases' refusals now check the built parts:
  seed 57 at r11 against its fresh twin
  (`regress_boss_resize_curved_clearance.rs`); seed 57 at r8.75 keeps the
  journaled refusal and builds the fresh part through the plain resize
  (`regress_boss_resize_verify_after.rs`); seed 514's strip builds at scale
  0.01 as at 1 and 100, and its resizes to r5.5 and r11 build against
  closed-form volumes and material (`regress_boss_tangent_witness_booleans.rs`).

### Review

An independent review (`gpt-6.2-sol`, high effort) of the first version
found three blocking defects, each fixed with a test that fails on it:

- **The ruling trim misread a translated wall.** Arc ends were rebuilt
  from the start vertex and the parameter sweep, rulings read from their
  vertices: moved to `1e12`, a ray `2.8e-5` short of a ruling fell between
  the two and counted an odd number of crossings as clean. Every
  breakpoint is now a vertex's own chart angle, the margin carries the
  rounding at the face's coordinate magnitude and its stated tolerances,
  and an odd count is undecided.
- **The chord guard accepted partial coverage and a nearby circle.** A
  section `8e-7` short of the arc, or concentric with a radius `5e-7`
  larger, suppressed the chord under the ten-tolerance slack. Both
  comparisons are now at rounding.
- **The sample repair could return the rejected sample.** It probed only
  the widest angular gap, the part of the cylinder a narrow face leaves
  out, and fell back to the sample. It now tries every gap, widest first,
  keeps only a point the trim decides is on the face, and refuses
  otherwise.

A re-check of those fixes (same reviewer) found three more holes, each
fixed with a test that fails on `e815e365`:

- **A tilted rim lost a crossing.** The ruling trim accepted a circle
  whose normal was within `1e-12` of the axis as one level. On an R `1e8`
  wall a top rim tilted `5e-13` rises `5e-5` at a quarter turn, and a ray
  at `10.00002` below it was counted as missing the wall. A rim is now one
  level only when its rise, `R sin θ` plus the cross product's rounding,
  fits inside the margin, so any point within it is undecided; otherwise
  the face is not read.
- **The chord guard's slack grew with world coordinates.** An R1 arc
  centred `1e9` out hid an `8e-6` shortfall under `1.4e-5` of rounding,
  and the centres' distance hid a `5e-7` shift in `z` under the large `x`.
  Centres are now compared coordinate by coordinate, each at its own
  magnitude, and the chord is skipped only while the rounding bound is at
  most a sixteenth of the tolerance; farther out it is kept, as on main.
- **The sample repair passed a point when the ruling trim declined.** A
  wall `5e-7` wide is narrower than the trim's slack, so the repair
  returned the boundary-centroid sample, `1e-4` off the face. Every other
  cylinder face's sample is now kept only where its chart outlines decide
  it is on the face (refined to the sample's clearance when the coarse
  ones cannot), else their box's middle, else it is refused.

A second re-check found two more, each fixed with a test that fails on
`8182a3aa`; the generator run after the fixes matched the run before them
case for case, and the baseline did not change:

- **The chart-outline sample could sit within a boundary tolerance.** The
  outlines' band (ten linear tolerances plus twice their chord error,
  about `4.35e-4` on an R1 quarter wall) is smaller than a ruling whose
  stated tolerance is `0.002001`, so a sample `0.001005` from the ruling
  was kept although its p-curve, bowing `0.002` into the face, puts the
  sample outside. The band now clears the largest tolerance any boundary
  edge or vertex states.
- **The chord guard read the arc from its vertices only.** An R1 arc with
  domain `[-0.8, 0.8]` and both vertices `8e-6` back along the circle
  (within their `8.1e-6` tolerance) let a section ending at `0.799993`
  skip the chord, leaving `7e-6` of the arc uncovered. The section must now
  also hold the arc the edge's own domain defines.

A third re-check found three more, each fixed with a test that fails on
`fa2911ce`; the generator run after the fixes again matched the run before
them case for case, and the baseline did not change:

- **The fallback could sample the other side of the face.** Rims stored as
  straight chords at `x = 0.1` of a unit cylinder, with p-curves running
  the other way round through `u = π` within their stated tolerance
  (`1.101`), put the projected outline on the short side and the face on
  the long one, and the projected box's middle was returned. A face whose
  largest boundary tolerance is over a sixteenth of its radius or chart
  extent is now refused, and any other sample must be decided on the face
  both by the projected outline and by an outline read from the stored
  p-curves (each with its own certified chord bound and the band).
- **A whole-turn section lost its arc at its parameter seam.** A section
  over `[0.799993 − 2π, 0.799993]` holds every arc, but the arc's end past
  the seam failed the range test. A section running the whole turn now
  holds any arc.
- **Each domain end was wrapped on its own.** Vertices half a turn from
  their arc's domain (tolerance `2.001`) put the two ends' offsets either
  side of the branch cut, both read as zero, and a section holding none of
  the domain's arc skipped the chord. The domain's start is now read
  beside the vertices' start and its end one sweep on, each end must lie
  within its vertex's tolerance (at most sixteen linear tolerances) of the
  vertices' end, and the section must hold both arcs.

A fourth re-check found three more, and an audit of the new certificate
code for the same hole classes found three of its own. Each is fixed with
a test that fails on `e65191a2`. The fixes shrink what is certified rather
than add to it, and the generator run after them matched the run before
them case for case; the baseline did not change.

- **A section short of a whole turn was read as one.** The whole-turn
  allowance in the contained-arc guard grew with the centre's coordinates.
  On a unit circle centred `1e5` out, a section over `[1 + 2e-9, 1 + 2π]`
  held an arc over `[0.5, 1.5]` that it misses by `2e-9`. No section is read
  as a whole turn any more, so the seam repros of the third re-check now
  keep their chord. The remaining slack was then at most `tol / 16` as a
  length on the circle; the fifth re-check cut it to the rounding of the
  angles computed.
- **A wire mixing p-curves and model curves was read with no bound.** Its
  p-curve outline took a model edge's projection with the 3D chord bound
  doubled. A line from chart `(0, 0)` to `(0.4, 1)` on a unit cylinder runs
  `6.8e-6` off its developed chord over a thirty-second of its length,
  which that bound did not see. Such a face is now refused. Refusing every
  face with an edge storing no p-curve was tried too. It breaks the
  hammer-holder letter-pocket booleans, which pass on `main`, so a wire
  storing no p-curve is still read only by its projection.
- **A p-curve grid could stop short of its trim.** Over `[-1e16, 1]` the
  last sample rounded to `0`, and a spike at `t = 0.5` (knots
  `[-1e16, -1e16, 0, 0.5, 1, 1]`) was never sampled or bounded. Each p-curve
  is now sampled over exactly its trim, through every knot inside it, and a
  grid that does not strictly increase is refused. The projected outline's
  grid ends exactly at its domain too, and has no bound when rounding
  breaks it.
- **Audit: the ruling trim turned lengths into angles as `d / R`.** A point
  `d` from a ruling in the model can be `2 asin(d / 2R)` round from it.
  With a stated tolerance of `0.5` on a unit wall, a point `0.503` round
  (`0.4977` away) was decided. The undecided band now uses the chord's angle.
- **Audit: the contained-arc guard lifted sections far out in their
  parameter.** A section over `[0.5 + 1e8 · 2π, 1.5 + 1e8 · 2π]` (as
  stored) really misses the arc's last `7.8e-8`, but the lift by whole turns
  read it as holding the arc. Sections more than two turns from zero now
  keep the chord, and only the lift's own rounding is allowed for it.

A fifth re-check found two more. Each is fixed by declining more, with a
test that fails on `5e1049b3`:

- **A loose ruling could empty a ray vote.** On a unit cylinder sector over
  world azimuths `[π/4 − 0.503, π/4 + 1]` whose lower ruling states a
  tolerance of `0.5`, every ray from a point at radius `0.9998` and azimuth
  `π/4` leaves through the wall inside that ruling's band, so every hit
  was undecided and the vote called the point outside. The ruling trim now
  reads a face only when its margin is small against it: within a
  sixteenth of the radius and of the arcs' height range, and spanning a
  chord whose angle is within a sixteenth of the widest arc's. Any other
  face takes the models it took on `main`.
- **The contained-arc guard still allowed `tol / 16` at a section's end.**
  On the unit circle centred `1e5` out, a section over
  `[1 + 2e-9, 1 + 2π]` held an arc over `[0.5, 1 + 1e-9]` within the
  `1.42e-9` of slack, `1e-9` short. The arc's ends are now compared with
  the section's range allowing only the rounding of the angles computed
  (the centre's subtraction at the operands' magnitude, the dot products,
  `atan2` and the lift by whole turns; about `9e-11` there).

### Follow-ups

- **Witness strips still refused (46 cases; seeds 31, 170, 441, 561, 594,
  749, 778 and 992).** Seeds 31 and 441 are the pinched block top that
  same-domain grouping joins (#2072); the others are not yet bucketed.
- **Witness cutters still refused (12; seeds 78 and 903).** No seam of the
  three tried builds.
- **Blend neighbours (40, #2074)**, **the journaled and group routes'
  `wall_meets_face` (35, #2073)**, **side planes the resized wall no
  longer cuts (18)**, **unmeasurable points (3, seed 347,
  #2075)** and **seeds 449 and 665** (a face the new wall reaches is not a
  block face) are unchanged.

## Face moves past a boss: straight splits in the chart rescues

Tier: core: the accepted result replaces the live body through the plain
move that runs the rung (`push_pull::move_faces`), as in the
[fourth slice](#fourth-slice-face-moves-past-a-boss-wall).

On main at `e6eab336` (after #2172) the largest gap class is still
`gap|move_face|unproven|topology_change|support-surface intersection
produced # records and # replacement edges`: 95 cases. They are the
rebuild's refusal for a block side moved outward past a boss wall it cut;
the move boolean rung (`push_pull/move_boolean.rs`) declined each of them.

### Buckets

Each of the 95 cases was replayed with the ladder's declines traced:

| Where the move boolean rung stopped | Cases |
| --- | ---: |
| a face the move extends meets a blend | 36 |
| the slab fuse fails under the exact-only policy | 26 |
| a selected face has an edge that is not a line | 14 |
| no candidate validates (inconsistent face orientations) | 11 |
| no candidate meshes closed | 7 |
| a boss wall has an edge off its rulings and rims | 1 |

This slice takes on part of the second bucket. The first one is left as
it was (see Follow-ups).

### Limit audit

The same message is 186 `limit` cases on main. Every one is an inward move
that leaves the boss off the block: the twin's `Params::impossible` holds
(`boss_detached`, the axis farther than the radius from the moved
footprint), proven in closed form. None is mislabelled. The refusal is
typed `unproven` where it could be typed `limit`: it understates a proven
limit, but does not claim a false one.

### Root cause and fix

The slab fuses were refused by the face splitter's chart rescues. The
rescue runs only when the established split of a face fails its own
checks; on these fuses it refused faces it could have partitioned. The
plane chart refused straight sections (a boss cap cut along the slab's
side), the periodic chart refused cylinder and cone rulings (a boss wall
cut by the slab's sides), and the trimmed-cylinder chart left a plain
partial-turn wall (two rulings, two arcs) to the rectangle path, which
admits only closed faces. Each now places them:

- a straight section is a chart segment, declined when a weld onto a
  boundary vertex would move an end past the tolerance;
- a ruling is placed only when both ends lie within the tolerance of one
  ruling, measured in model units, off a periodic seam and inside the
  chart's extent (`ruling_fits`: a ruling is affine in `v`, so its ends
  bound the whole segment).

Both checks measure in the face's own frame (the plane's origin, the
carrier moved to its origin or apex) and take the rounding of that reading
from the tolerance: a displacement is admitted only when it and the
rounding together fit within it, and a face whose rounding alone would
pass the tolerance is declined.

These admissions widen the established family, so a certificate they fail
leaves the face to the established split and is not reported to the
exact-only gate (`ChartSplit::widened`). The widening only adds certified
partitions. A first version reported those failures; it lost 61
`boss_radius` passes whose witnesses keep the established split.

### Review

The first version of this branch also kept blends beside a face the move
extends when their recognized group was clear of the slab (36 cases).
Three review rounds found unsound bounds in that clearance test (circle
reaches that cancel, near-parallel lines, sections a corner merge altered,
non-finite and non-unit values), and a fourth found two more. The
blend-clearance part was taken out of the slice; it is kept on the branch
`wip/move-face-blend-clearance` (`56afde36`) for a later slice.

The splitter fixes the reviews asked for, each with a regression test
that fails without it:

- **Rulings snapped onto one angle.** The periodic and trimmed-cylinder
  charts checked a ruling's ends against its middle's angle in chart
  units. On a cylinder of radius 1e6, a segment whose ends sit at the
  angles `2 ± 4e-7` passes within 8e-8 of the carrier at its middle, but
  placing it on the ruling at angle 2 moves each end 0.4 model units.
  Both charts now place a ruling only when each end lies within the
  tolerance of the placed ruling's end in model units.
- **Welded straight sections in the plane chart.** A straight section
  whose end welds onto a boundary vertex up to the 1e-6 merge radius away
  was certified as the welded segment. It is now declined when a weld
  moves an end past the tolerance.
- **Thresholds read from the world coordinates.** The weld guard and
  `ruling_fits` allowed `64ε` times the coordinates' magnitude, 1.4e-5 at
  `z = 1e9`, against a tolerance of 1e-7. Both now measure in the face's
  own frame and decline when the rounding alone would pass the tolerance.
- **Allowances added to the tolerance.** Both then admitted a displacement
  up to the tolerance plus the rounding of their local reading, 1.85e-7 at
  a distance of 6e6 from the face's origin. The rounding is now taken from
  the tolerance.

A fifth review found three more places where a rescue certified a split
whose emitted geometry differs from the section by more than the linear
tolerance. Each now declines, and the established split stands:

- **Sections attached to a partial wall's rims by the weld radius.** The
  trimmed-cylinder chart splits boundary pieces at section ends up to its
  1e-5 weld radius away. A ruling ending `3e-6` short of each rim (thirty
  times the tolerance) became a cut from rim to rim. For the widened
  family (plain partial-turn walls, ruling sections), a section end that
  attaches to a boundary vertex or curve now has to lie within the
  tolerance of it in model units, less the rounding allowance.
- **Rulings snapped onto a band's rims after they were measured.** The
  periodic chart checked a ruling against the section, then snapped its
  nodes onto the rims. A ruling `5e-7` past each rim got a p-curve ending
  on the rims while its 3D ends stayed outside. The check now runs on the
  emitted nodes after the snap. Both ends have to be at one angle, fit the
  emitted ruling, and lie within the tolerance of the section's own ends.
- **Straight sections off a planar face.** The plane chart's weld guard
  compared each end with itself, so a segment `5e-7` above the face's
  plane was certified on it. Each emitted node is now compared with the
  section's end, with the plane at its chart point, and with any boundary
  edge it cuts. A straight section is affine, so its ends bound its
  distance from the plane along its whole length.

A last re-check found a tilted planar face `2^34` from the world origin
whose section, `1e-6` off the plane, was still certified: the points
compared are world coordinates rounded at 3.8e-6, which no local reading
can undo. The rounding allowance of all three charts' checks now also
counts the world magnitude of the points and of the origin, so a face too
far out to resolve the tolerance is declined
(`a_straight_section_on_a_far_tilted_plane_is_declined`; true rulings and
clear sections at `z = 1e9` are now declined too).

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, `ci-test`
profile: main at `e6eab336` against the branch on it, both fresh runs at
the same time with 12 workers each. The baseline is regenerated from the
branch run (`baseline --ledger`), and the gate passes.

| Verdict | Main | With the fix |
| --- | ---: | ---: |
| `pass` | 3,522 | 3,537 |
| `gap` | 591 | 581 |
| `mislabelled_limit` | 0 | 0 |
| `limit` | 397 | 398 |
| `wrong` | 0 | 0 |
| `inconclusive` | 398 | 398 |
| `skipped` | 1,092 | 1,086 |

The gap rate falls from 13.1 % to 12.9 %. No case that passes on main
stops passing, and none is `wrong`. Every changed class:

| Class | Main | With the fix |
| --- | ---: | ---: |
| `gap` `move_face` support-surface intersection | 95 | 80 |
| `limit` `move_face` support-surface intersection | 186 | 187 |
| `gap` `move_face` rebuilt analytic edge lost its source trim branch | 29 | 28 |
| `gap` `boss_radius` `wall_boundary_curve` | 32 | 38 |
| `skipped` chamfer corner on a curved face | 48 | 36 |
| `skipped` blend trimming failure | 438 | 444 |

The 15 new passes: 8 `move_face` edits and 6 `boss_radius` edits whose
history move was the support-surface gap (seeds 238, 280, 592, 745 and
773), and 1 `move_face` edit whose history move refused with the lost
trim branch (seed 411). Seed 238 rung 0 moves from `gap` to `limit`: its
history move now builds, and the edit reaches the true `boss_detached`
limit. Seed 283's six cases move from `skipped` to `gap`: its chamfer
construction now builds through the widened split, and the boss resize
refuses (`wall_boundary_curve`). Seed 48's six chamfer constructions build
and then fail on a later round (`skipped`, trimming failure).

Latency (edit under test), the paired runs side by side:

| Cases | Main median | With the fix median |
| --- | ---: | ---: |
| `boss_radius` passing in both (2,025) | 89.8 ms | 91.9 ms |
| `move_face` passing in both (1,258) | 32.7 ms | 32.3 ms |
| `blend_radius` passing in both (239) | 176.3 ms | 169.5 ms |
| refused in both (810) | 21.8 ms | 22.8 ms |
| support-surface gaps and limits still refused (258) | 17.6 ms | 16.6 ms |
| newly passing (15) | refused | 9 ms (max 527 ms) |

The per-case ratio for cases passing in both has median 1.00 for each edit
kind (p10 0.75 to 0.83, p90 1.28 to 1.32: two 12-worker runs on one
machine). Cases still refused pay 0 ms at the median (mean +4.3 ms): the
chart rescues run only where the established split had already failed.

### Tests

- `crates/operations/tests/regress_move_face_past_boss_slab_fuse.rs`:
  seeds 592 and 280 (rung 5), built only through the widened chart
  rescues, each checked against its closed-form volume (box plus disc
  segment), a twin built fresh, strict validation, watertight meshes and
  ray-cast probes. Seed 756 (rung 4), a round along an edge the move
  extends, refuses with the rebuild's message. The arena it leaves is
  compared, slot for slot (the whole topology image), with the one the
  rebuild's own refusal leaves.
- `trimmed_cylinder_chart.rs` unit tests: a ruling across a plain
  partial-turn wall is certified into two walls; a ruling ending inside
  it stays `Unsupported`; on a radius-1e6 wall a segment across the
  rulings `2 ± 4e-7` stays `Unsupported` and the true ruling is certified.
- `periodic_face_chart.rs` unit tests: two rulings across a closed
  cylinder band are certified; a chord off the carrier, a ruling on the
  seam, one leaving the band and one ending inside it stay `Unsupported`;
  the radius-1e6 segment across the rulings stays `Unsupported`, as does a
  segment `2 ± 1.2e-8` on a band raised to `z = 6e6`.
- `plane_chart.rs` unit test: on the square `[0, 10]²`, translated to
  `z = 1e9` and to `x = 6e6`, a straight section welded onto a corner
  past its tolerance (`5e-7`, and `1.5e-7`) stays `Unsupported`; from
  `(0, 0.5)` it is certified into two parts.
- Fifth review, one unit test per chart, each failing without its fix:
  `a_ruling_short_of_the_rims_is_not_welded_onto_them` (a ruling `3e-6`
  short of a partial wall's rims is `Unsupported`; `5e-8` short is
  certified),
  `a_ruling_snapped_onto_the_rims_past_its_tolerance_is_declined` (a
  ruling `5e-7` past a band's rims beside an exact one is `Unsupported`;
  `5e-8` past is certified into three pieces), and
  `a_straight_section_off_the_plane_or_the_boundary_is_declined` (on the
  square `[0, 10]²`, the segment `(0, 3, 5e-7) → (10, 7, 5e-7)` and one
  starting `5e-7` outside a side are `Unsupported`; at `5e-8` above the
  plane it is certified).
- `regress_shelled_wall_rim_notch.rs`
  (`a_cutter_in_the_plane_of_the_inner_wall_is_exact_or_refused`): a
  cutter whose axis lies in a shelled box's inner wall and that runs
  through the floor used to refuse (`ExactOnlyUnattainable`, and the raw
  GFA "not bounded along the axis"), because the established split of its
  wall left a one-rim ring and an open half band. The half band is a plain
  partial-turn wall, and the trimmed-cylinder chart now partitions it, so
  these cuts build at scale 0.1 and, for r = 0.5, at scale 1. The test
  pinned the refusal. It now holds what its name says: every case is
  exact or refused by name, through the public boolean and the raw GFA,
  and the cut through the floor at scale 0.1, r = 0.5, must build.
  "Exact" means the closed-form volume, validation, edge uses, a closed
  mesh, and ray-cast probes in and beside the groove, through the floor
  too.

### Follow-ups

- **Blends beside an extended face** (36 of the 95 on main). A blend whose
  recognized group is clear of the slab could be kept as it stands. The
  clearance test on `wip/move-face-blend-clearance` needs a sound bound for
  every carrier first (circles with non-orthogonal axes, axis rescaling
  that must only refuse).
- **Unified boss walls in the chart rescue.** Seed 233's fuse fails on a
  boss wall unified across the block top (a lower part, a seam slit and a
  top ring that touch the outer wire). No chart rescue lifts that face.
- **Orientation errors.** Seed 138's fuse discards a wire-builder loop and
  attaches a five-edge hole to the largest sub-face.
- **Blends the slab reaches.** A reading that re-solves the blend, as the
  twin does (the fourth slice's "blended parts" follow-up).
- **Typed limits.** The 187 support-surface `limit` cases are proven
  `boss_detached` before any rebuild; typing them `limit` (or refusing
  them before the boolean) would report them as what they are.

## Blend groups at any placement

#2164, #2165 and #2167 were the follow-ups of the placement envelope: a part
read at the origin was refused, or read with less margin, once it was moved
away from it. Every tolerance in recognition, assembly and removal is now set
by the feature it reads (a band's radius or chamfer distance, a ball's
radius) plus the rounding of the coordinates actually read, so the
same part gives the same result up to rounding wherever it lies, until a
coordinate can no longer be stored to the rounding budget.

- **Local frames everywhere.** Assembly computes a band's sharp section,
  its midpoint and its third-face meets in the local frame at the band's
  reference (a chamfer's at its recorded anchor): a plane's stored offset is
  reduced in double-double arithmetic before it is normalised, a cylinder's
  origin is slid along its axis exactly, a sphere's centre subtracted. Only
  moving a result back into place rounds at the part's placement, by at most
  `ε·M` (`sharp::placement_rounding`). Sampled carriers (walked bands,
  corner patches) are projected in a frame at their first control point when
  they lie far from the origin, so the projection's Newton refinement
  converges at the carrier's own scale (the Gentle-Gecko corner patches were
  not read 1e6 out).
- **The envelope** is where that one rounding still fits the budget,
  `ε·M ≤ tol/16`: `M = tol/(16·ε)`, about 2.8e7 (it was `tol/(16·64·ε)`,
  about 4.4e5). Past it the solid is refused, typed, before anything is read.
- **The weld (#2164)** compares predictions within `1e-6` of the radius or
  chamfer distance of the band that predicts them (at least a unit), and
  joins two only within the tolerance plus their certified bounds (each
  prediction's conditioned bound and placement rounding). The part's size
  is never used: on a long, thin part it outgrew the thin side, so a
  `1 × 300 000 × 200` box rounded `R0.1` on its unit face was refused, and
  removal read corners `0.01` apart on a `0.01 × 200 000` box as one and
  returned half of it (review of #2189).
- **The third-face meet (#2165)** reads the third carrier in the local
  frame and carries the section's tilt over the travel from its base point
  (the reach), the third carrier's own rounding and the section's error.
- **Conditioning (#2167).** Quadratics (circle × plane, line × cylinder,
  line × sphere) are solved from the line's point nearest the carrier's
  centre or axis, so the constant term is `|offset|² − r²` with
  `|offset| ≤ r`. `arc_midpoint` counts only samples whose angle is decided
  (off the axis, clear of both ends by the tolerance plus the section's
  error) and refuses a tie. Removal projects onto a recorded sharp circle in
  that circle's frame, carrying the section's certified error (private
  recognition data beside the cluster; `SharpEdge` keeps its public
  fields), and holds retained edges to the removed blends' size and
  `is_corner_ledge` to the ball's, plus their rounding.

Evidence: the Gentle-Gecko and native shoulder groups and a 1 mm box
chamfer remove to the same sharp body (counts, strict validation, volume to
`1e-9`, vertices to the offset's rounding) at the origin and 1e3, 1e6, 1e7
and 2e7 out, and are refused at 1e8 (`tests/blend_cluster_placement.rs`).
Chamfered blocks with a bottom plane stored `(0, 0, −1.9)` restore their
corners on that plane to its rounding 2²⁰ to 2²⁴ down. #2167's public
foot-ring repro (main restored vertices up to `1.14e-5` off) restores
`(xc ± r, 0, 0.5)` exactly at `xc` 2e5 and 4e5. The review's thin
features on long parts restore the whole box (strict validation, closed-form
volume, the eight corners) at the origin, 1e3 and 1e6. A fresh 0..1000 generator
run gives the same verdict and reason as main for all 6,000 cases (3,537
passes, 581 gaps, 398 limits, wrong 0); the regenerated baseline is
byte-identical to the committed one.

## Witnesses through a tangent block side

After #2128 the largest gap class was still `boss_radius` `unproven`
"partial-wall sweep may contact a source edge", 81 cases in the committed
baseline (on main at `edfecf13`). Each was replayed with the ladder's
declines traced:

| Where the boolean rung stopped | Cases | Seeds |
| --- | ---: | --- |
| witness strip or cutter refused: a boss tangent to a block side | 58 | 31, 78, 170, 441, 561, 594, 749, 778, 903, 992 |
| a wall neighbour is a blend (#2074, [B319](../kernel-maturity/roadmap.md#b319)) | 18 | 45, 67, 266, 388, 415, 565, 691, 860 |
| a surface point could not be measured (#2075, [B363](../kernel-maturity/roadmap.md#b363)) | 3 | 347 |
| the built candidate's volume differs from the reading's | 1 | 449 (rung 5) |
| a face the new wall reaches is not a block face | 1 | 665 (rung 0) |

### Root cause and fix

All 58 of the first bucket are bosses whose wall is tangent to a block side
and which rise above the block. Unifying the fused source merges the
partial wall below the block top and the full turn above it into one face
whose boundary runs up the wall's sides, along the arcs where it meets the
block top, round the top rim by a seam slit, and back down. Its tangent
side pinches the block top to a point there. The witness's strip (the old
boss cut away outside the prism behind the side planes) puts a cap on that
pinched top, and the face splitter discards an incomplete loop. Splitting
the wall back is not enough: the strip still fails on the non-unified
body, because its cap meets the top at the tangency.

The witness (`push_pull/wall_witness.rs`) now builds the same body another
way when the engine refuses the strip and fuse, on a private copy of the
source:

- **The wall is split back** (`split_wall_at`) at the level where its
  sides stop. Every boundary edge must be a line, or an arc across the axis,
  that lies wholly above or wholly below the level. The boundary must
  alternate between upper and lower runs, and each upper run must start and
  end on the circle at that level. Gap arcs on that circle close the runs.
  Together the arcs and gaps must make exactly one turn, and the split solid
  must validate strictly. Where the seam runs through the partial wall
  (seeds 561, 594, 749 and 778) there are two lower runs and two gaps.
- **A wall that grows** contains the old boss, so the edit's reading
  `(S \ X) ∪ N` is `S ∪ N`, and the fuse with the new cylinder is the
  construction.
- **A wall that shrinks** is first grown by 1 % of its radius, which moves
  it off every plane it touched. That body is then stripped, with the plan's
  own reach (2 %), and fused at the new radius. The grown wall's sides are
  its crossings with the planes it touched, so the strip takes everything
  the growth added outside them.

Neither path changes what a rung accepts. The boolean rung still accepts
the candidate only against the edit's own reading, point by point, and the
rebuild rung only against the witness with `bodies_agree`.

### Results

Measured with the generator, seeds `0..1000`, 6,000 cases, release build,
3 workers, against the committed baseline:

| Verdict | Baseline | With the fix |
| --- | ---: | ---: |
| `pass` | 3,606 | 3,663 |
| `gap` | 601 | 544 |
| `wrong` | 0 | 0 |

The gate passes. All 57 changed cases are `boss_radius` gaps that now pass;
no case that passed before stops passing, and no other class changes. Every
new pass matches its twin's census, validates and meshes watertight.

| Class (`boss_radius`, `gap`, `unproven`) | Baseline | With the fix | Newly passing |
| --- | ---: | ---: | --- |
| partial-wall sweep may contact a source edge | 81 | 26 | seeds 78, 170 (rungs 0–3), 441, 561, 594, 749, 778, 903, 992 (all rungs), 31 (rungs 3–5) |
| partial-wall vertex does not slide along an outward edge | 6 | 4 | seed 170 (rungs 4–5) |

The newly passing cases take 677 ms per edit (median, p90 851 ms), almost
all of it the witness and the rung's check. The detour runs only after the
strip has been refused, so a case that built before is not slowed. Of the
cases still refused, only seed 31's three (below) reach the detour, which
adds about 200 ms to their refusal.

### Tests

- `crates/operations/tests/regress_boss_tangent_witness_booleans.rs`:
  - Seed 31 at r9.5 and r10.75, seed 441 at r11.25, and seed 561 (whose seam
    runs through the partial wall) at r7.75 and r11 build through
    `resize_cylindrical_face`. Each is checked against closed-form volumes,
    the face census and volume of the part built fresh at the new radius
    (to `1e-9`), strict validation, a watertight mesh and material probes.
  - Seed 31 at r5.5 still refuses as `unproven`, with the source unchanged.
- `crates/operations/tests/regress_boss_resize_wall_contact.rs`: the pinned
  refusal with the arena's image unchanged moves from seed 561 rung 2
  (which now builds) to seed 31 rung 1.
- Unit tests in `push_pull/wall_boolean.rs` and `wall_witness.rs`:
  - Seed 441 has a 0.1 × 0.1 pocket in the block top, 18.85 from the boss
    axis: inside the prism, between the old wall and the 1 % growth.
    Without the guard below, the detour fills it, which the test catches.
    With the guard, the detour declines.
  - `added_planes` compares one prism read in two frames, and an added,
    moved or missing plane, and other levels. Far from the model's origin
    it tells apart a plane turned 5e-10 off another.
  - A boss of radius 10 over a block `|x| ≤ 2`: the guard declines because
    the old wall's front lies inside the prism.
  - Seed 441 on a flange whose top is the wall's lower level: the detour
    declines rather than strip the flange beyond the added side.
  - Seed 441 moved 4e5 from the origin, where the level band is 5e-7
    wide: a flange reaching 3e-7 past the added side, and a pocket 3e-7
    deep in the block top within the growth, are each declined. Both fail
    when the guard reads its regions with the level band.
  - Seed 441 at the origin, 1e3 and 4e5 out, turned off the coordinate
    axes, and turned and moved: the guard passes it, read with the side its
    grown wall adds; 1e6, 6e6, 1e8 and 1e10 out it declines as past the
    placement envelope. The turned part fails when planar faces are read
    by their boxes.
  - The block top with its first vertex lifted 9e-8 is read at its plane
    (`z = 28.5`), not at the vertex.
  - A half-disc pad under the part, whose arc's circle reaches past the
    added side but whose arc does not, passes: the arc is read by its box
    as well as its disc.
  - The boss cap moved 5e-6 up its plane, its rim at `z = 43.5` with a
    stated tolerance of 1e-5: the cap is read over its plane and its rim,
    and the rim with its slack either side.

### Review

An independent review (`gpt-6.2-sol`, high effort) found one blocking
defect, fixed with the regression test above.

- **The shrink detour could fill a recess outside the edit.** The strip
  removes the growth outside the plan's prism but keeps it inside, so the
  growth could fill a recess or pocket the source has there. The re-plan
  on the grown body could also pick up a new side plane. The reviewer's
  exact fixture (`x_max` moved to 39.08 with a 6e-6 recess) is refused by
  the boolean engine in the detour's fuse. A 0.1 × 0.1 pocket inside the
  prism builds and is filled, so the hazard was real.
- **The fix.** Within the strip's reach the detour builds
  `((S ∪ G) ∩ P') ∪ N`, against the reading's `(S ∩ P) ∪ N`. Here `G` is
  the growth and `P'` the prism of the grown wall's sides.
  `detour_keeps_the_reading` takes the detour only when all of these hold:
  - `P'` keeps every plane of `P` at its levels and only adds planes the old
    boss lies wholly behind. A side the wall was tangent to is one.
  - No source face meets the growth inside `P'`.
  - No source face meets what the added planes cut off within reach.

  Faces on a side plane or a level are allowed. Plain equality of the
  prisms was too strict: on seeds 441 and 561 the grown wall crosses the
  side the old wall was tangent to, which adds that plane.
- **Re-check of the fix** (`gpt-6.2-sol`, high) found two more blocking
  holes and two non-blocking ones:
  - Skipping the old wall hid air inside the prism. A boss of radius 10
    over a block `|x| ≤ 2` has its front (`y = −10`) inside the prism, so
    growth there fills air.
  - A face on the wall's lower level was allowed, so it could hide
    material below the wall, beyond an added side, that the strip takes:
    a flange under the seed 441 part.
  - Planes were compared by their offsets from the model's origin, which
    matched a plane turned 5e-10 off another 1e9 away.
  - A box straddling its own plane on a rotated part declined a safe
    detour.

  The guard now reads two kinds of convex region, each shrunk by the level
  band. The region the growth keeps must hold no source face and no edge
  of the old wall. A point just outside the old wall in each arc of it the
  prism keeps must also classify inside the source, so the wall bounds no
  air there. Each region an added side strips, between the strip's own
  levels, must hold no source face, and a point in it must classify
  outside. Planar faces are read by their planes as well as their boxes.
  Planes are compared in the wall's frame over the strip's reach. Each
  hole is a regression test: the flange and turned-plane tests run the
  detour or the comparison; the boss-over-a-narrow-block test reads the
  guard by itself, because the boolean engine refuses that part's detour
  fuse.
- **Second re-check** (`gpt-6.2-sol`, high) found one blocking hole and one
  non-blocking one:
  - The level band grows with the part's distance from the origin
    (`1e-12` of it), so 1e8 out it hid a 5e-5 sliver of a flange beyond
    the added side and a pocket 5e-5 deep in the growth.
  - A ruling turned off the coordinate axes swelled into a box that
    declined a safe detour.

  The guard now reads its regions with the rounding band
  (`64 ε` of the part's scale plus the linear tolerance), not the level
  band. Lines are read by their ends, circles about the axis as discs
  (their side of a plane is exact), and planar faces by their outer
  wire's edges, not their boxes. A face's level is no longer grown by the
  band its region is shrunk by, which tied the block top with the growth's
  top level once the part was turned. The two far-out holes and the turned
  part are regression tests; the guard is read by itself there, with the
  added side given.
- **Third re-check** (`gpt-6.2-sol`, high) found two more blocking holes and
  one non-blocking one:
  - The rounding band still grows with the part's distance, so 1e10 out
    (band 1.4e-4) a 5e-5 sliver or pocket was still hidden. The detour now
    declines past the placement envelope, where the rounding passes the
    linear tolerance.
  - A planar face's level was read from one vertex, which may lie off the
    face by its tolerance. It is now read from the stored plane, and edges
    and vertices whose stated tolerance passes the linear one carry the
    excess as slack.
  - A circle read only as its whole disc declined an arc that stays behind
    an added side. A circle piece is now read by its disc and by its
    certified box, either proving its side.
- **Fourth re-check** (`gpt-6.2-sol`, high) found two blocking holes in
  that fix:
  - The envelope let the band grow to twice the tolerance, so 6e6 out a
    pocket 1.8e-7 deep, past the tolerance, was hidden. The envelope now
    stops where the rounding passes a sixteenth of the tolerance (about
    4.4e5 from the origin), so the band hides only what lies within the
    tolerance plus a sixteenth of it of a region's boundary.
  - A circle's levels were the disc's (with slack) intersected with its
    box's (without), and a planar face's levels were narrowed to its
    plane, so a cap stored 5e-6 off a rim whose stated tolerance is 1e-5
    read as level with the rim. The box now carries the slack too, the
    two are joined where rounding leaves them disjoint, and a planar face
    is read over both its edges and its plane.
- **Fifth re-check** (`gpt-6.2-sol`, high) found nothing blocking. Its
  note that the loose-rim test did not hold the union of a planar face's
  readings was taken: the test now asserts both slacks. Its note that a
  steep face reaching across the strip is read over its plane's whole
  spread, and may decline a detour that would have held, was left: that
  is a safe refusal.

### Follow-ups

The 26 cases that remain:

- **Blend neighbours (18, #2074, B319).** A seam chamfer or a chamfer run
  into the wall. The rung declines until blend-aware witnesses exist.
- **Seed 31's shrinks (3, rungs 0–2).** The boss is tangent to `x_min` and
  stands near the block's corner. The 1 % growth fuse crosses near that
  corner, and the engine refuses it. Growth factors of 0.5 % and 1.5 % fail
  the same way.
- **Unmeasurable points (3, seed 347, #2075, B363).**
- **Seed 449 rung 5 (1).** The candidate's volume differs from the reading.
- **Seed 665 rung 0 (1).** A face the new wall reaches is not a block face.

Outside the generator, the witness planner reads a side plane's normal from
its face at the angular tolerance (1e-12). A part both turned off the
coordinate axes and moved 1e6 out has side normals off by more, so the
planner declines it before the detour runs. That is a safe refusal. The
detour itself declines any part past the placement envelope (about 4.4e5
from the origin), also a safe refusal.

## Face moves off a rounded boss wall

Tier: core: the refusal is the blend-aware planar move's own
(`resize_blend::move_planar_faces_with_blends` and its prepared form), so
every face-move entry point reports it.

A block side rounded into a boss wall carries a seam fillet: a ball of the
fillet's radius `r` rolled along both, its centre at `r` from the side's
plane and at a fixed distance `D` from the wall's axis (`R + r` on the
outside of a wall of radius `R`, `R - r` on its inside). Moved along its
normal far enough, the side takes that centre farther than `D` from the
axis, and no ball of that radius touches both. All three routes of the
blend-aware move (remove and rebuild, rigid translation, the blend group)
refused such a move `unproven`, each with its own reason: the open
plane/cylinder contact, the non-invariant wall, and the sharp move's
`support-surface intersection produced # records and # replacement edges`.

### Fix

`resize_blend/wall_contact.rs` reads the distance in closed form from the
blend's own carrier: for every cylindrical blend band tangent to a moved
face whose other support is a cylinder with a parallel axis along the
face's plane, the ball's centre sits at `t` along the face's outward
normal, measured from the wall's axis, and has a position only while
`|t| <= D`. The limits are `D - t` outward and `-D - t` inward, with `D`
and `t` taken from the supports (the plane, the wall's axis and radius)
and the blend's radius; the band's measured place only says which side of
each it rolls on. When no route built the move and it is past a limit by
more than the linear tolerance, the refusal is a typed `limit` naming the
nearest one and nothing else: `the blend leaves the wall at a move of 3,
and 4 was asked`. A request short of the limit, at it, or within tolerance
of it states none: at the limit itself a fillet can still exist (a half
turn between a side and a wall `2r` apart).

The limit is the fillet's, not the sharp edge's. Pushed out, both end
together, where the plane is tangent to the wall. Pulled into the body, the
side leaves the wall's cylinder `2r` before the fillet does: in between,
plane and wall share no line, yet the fillet still bridges them (two of
them leave a neck between the boss and the block), and a body built there
keeps every face. The routes go through the sharp body and cannot build
it, so they refuse; the refusal stays `unproven` there and the verify-after
ladder still runs. A first version put the limit at the plane's tangent
position on both sides, and review showed the inward one `2r` early; the
re-check showed the endpoint itself, and a limit read from the band's
measured carrier, still too early.

The limit stands in for one translation refusal only: a carried blend
reaching a cylindrical support the move does not carry (`blend face #
reaches non-invariant cylinder support face #`). Any other translation
refusal keeps its own words: a distance that is not finite, selected faces
that do not move together, a collision.

The three-route refusal itself was typed `unproven` whatever its routes
said. It is now a `limit` when the rigid translation proved that a carried
blend reaches a fixed rim of the wall it rolls on (`axial_clearance`, on an
exact gap): past that rim the wall has no strip left for the blend,
whichever route carries it. The words are unchanged. The blended union (a
block and corner boss with the five junction edges rounded) shows it: its
top raised 4 or more runs the junction's toroidal band into the boss's top
rim, and refused `unproven` behind the remove/rebuild route's
`curved-carrier sharp termination ... is not implemented`
(`tests/regress_blend_move_limit.rs`).

The translation's other limit is not carried over. An edge with one moving
end that would collapse or turn round does so under the rigid carry; a
first version typed those refusals `limit` too, and seed 950 (rungs 0 and
1, a block top lowered through a seam round's reach, whose twin builds
with every face) became `mislabelled_limit`.

### Results

A fresh `0..1000` run: 25 cases are typed `limit` with the distance. 15
were limits already (`boss_detached`, refused `unproven`), and 10 were
gaps whose twin builds with another topology (the side past the boss: the
seam and its round are gone), which the oracle reads as a limit
(`twin_topology_changes`). No other case changes verdict or refusal kind
(3,606 passes, 408 limits, 591 gaps, wrong 0, no `mislabelled_limit`). The
baseline moves by those three class counts. Moving the inward limit to the
fillet's own reach changed the quoted distances and no verdict: the family
has no inward case that stops inside the `2r` stretch.

### Follow-ups

- **A reading that re-solves the blend.** The 10 former gaps have a result
  when the part is built fresh: the twin drops the round with its seam. A
  route that builds that result would lift this limit for them; until one
  exists the limit also keeps the verify-after ladder (which runs only on
  `unproven`) from these moves, and its boolean rung declines every blend
  beside the moved face today.
- **The neck.** A side pulled past the wall's cylinder by less than `2r`
  has a body with every face, and no route builds it. It refuses
  `unproven`; `resize_blend::wall_contact` pins the stretch on its fixture
  (the side 3 from an r6 wall's axis, r1 fillets: -9 to just short of
  -11).
- **Another face reached first.** Short of the limit a fillet can run into
  a face other than its wall. That distance is not read in closed form, so
  those moves keep the `unproven` three-route refusal.
- **Moves that keep the junction and are still refused.** A side through
  the boss's axis whose corner lies on the wall's seam edge (`moved source
  vertex # does not lie on every rebuilt incident edge`), and a boss level
  with the block top beside a later top-edge round (the group does not
  re-fillet), stay gaps.

## Seam rounds either side of a boss wall strip

Tier: core: the reading is the blend-cluster recognizer's
(`blend_cluster::recognize_blend_cluster`), so every route through a blend
group takes it (band radius, wall diameter, face move).

A boss as tall as its block that stands through a block side leaves part
of its wall outside the block: one cylinder strip under a half turn, with
a seam round at each end. Each round is tangent to the strip along a
ruling, and its ball's centre is at the round's radius from the wall. Read
from the strip's side the same contact says the opposite: the strip's own
axis is at the wall's radius from each round's cylinder, with its foot on
the shared ruling, which is the rolling-ball test a band passes against
its supports. The recognizer therefore counted the strip as a band rolling
on the two rounds. Assembly then found a member with no support outside
the group and asked for the corner it would close: `no band ends at the
corner, so its sharp vertex is unknown`. The group route declined, and the
edit kept the per-band refusal, `plane/cylinder support contacts are not
full closed loops`.

### Fix

A band rounds the edge its supports meet in. `Recognizer::facts_of` now
asks that of an exact cylinder strip whose supports are all planes and
cylinders along its axis: when every two of them stay clear of each other
(a plane farther from a cylinder's axis than its radius; two cylinders
farther apart than their radii reach, or one inside the other without
touching), the strip rounded no edge of theirs and is not a band. It then
enters the group as the support it is, and each round's sharp edge is the
wall's line on the block side.

The supports are read in the frame of each of the strip's vertices
(`sharp::Carrier::local`), so a carrier stored far along its axis is
placed where the strip is. Two planes are never called clear.

Clear means certainly clear, at every vertex, by more than everything the
stored surfaces leave open: each support was proven tangent to the strip
only to the strip's exact-form tolerance (twice, for a pair); each is an
exact form to its own tolerance and tangent to the exact angle, which
turns its axis by that angle times its radius; and the pair is read in
place, within the linear tolerance the placement envelope keeps every
rounding under. For an r9.25 strip between r1.5 rounds that is 2.55e-6.
The margin does not depend on where the part lies. A first version used
the rounds' own tolerance alone (1.5e-7), and review showed rounds that
cross by 1e-8 as built, stored 9e-8 farther out each, read as clear, and
a gap of 1.51e-7 read clear at the origin and not 2e7 out. The margin is
still a threshold: rounds built to within a few picometres of it (a gap of
2.5499996e-6 at the origin, 2.5500012e-6 as stored 1e4 out) read on either
side of it, as a contact residual at its tolerance does. Either reading is
sound there, since the margin already holds a whole linear tolerance for
rounding; the re-check raised it and it is left as it is.

Anything else leaves the strip's reading as it was. In particular a
strip so narrow that its rounds' cylinders cross (a boss r9.25 standing
0.08 past the side, rounds r1.5) could be the round of the edge they cross
in, so that group is refused as before rather than guessed, and so is one
whose rounds are apart by less than the margin (`tests/blend_cluster.rs`).

### Results

A fresh `0..1000` run: the 11 `blend_radius` cases of seeds 318 and 949
move from gap to pass, each against its twin, and no other case changes
verdict, refusal kind or refusal text (3,617 passes, 408 limits, 580 gaps,
wrong 0, no `mislabelled_limit`; 3,674 passes and 523 gaps once merged
with the tangent-side boss witness, #2230). The baseline's
`gap|blend_radius|unproven|resize-blend-failed|-` class drops from 39 to
28. `tests/regress_blend_group_seam_caps.rs` resizes all four rounds of the
shrunk part (r1.5 to r0.75 and to r2) and checks the result against its
twin and against the volume in closed form (block, the two boss segments
outside it, the four round fills) to `1e-9`.

### Follow-ups

- **A seam round beside a chamfered side** (seed 432, six cases): both
  rounds are recognized, each as a group of one; the round on the plain
  side resizes through its group, and for the round whose support is the
  chamfered side the group route declines, so the per-band refusal stands.
  Not yet traced further.
- **Wall diameter and face moves with the same per-band refusal.** Seeds
  272 and 547 (face move) stop later in their routes (the re-fillet on the
  moved body; the moved corner on the wall's seam edge). Seed 718 (boss
  radius) is not yet traced.
- **Strips on tori and spheres.** Only an exact cylinder strip between
  supports along its axis is tested.

## A boss's foot torus beside a band refit as NURBS (#2298, ask 2)

Tier: core: the reading is the blend-cluster recognizer's
(`blend_cluster::recognize_blend_cluster`), so every route through a blend
group takes it (band radius, wall diameter, face move).

A block with a corner boss is rounded R2 at the junction (both seams, the
arc on the block top, the two block-top edges running into the boss), then
R4 on a block-top edge that ends against the R2 band along the front top
edge. The fillet engine refits that whole R2 band, together with the corner
patch at the boss and the corner it makes with the R4 band, as one NURBS
face. Resizing the boss then refused with the plain partial wall's
`move-face does not support face … (torus): face is adjacent to selected
move boundary edge …`: the torus is the R2 round at the boss's foot, which
only the blend-group route rebuilds, and that route declined.

Recognition already read the NURBS face as a member: a sampled convex R2
band between the front and top faces, continuing the vertical round at the
far corner. Assembly then refused the foot torus: `the meeting of the sharp
edge with a plane has no line or circle form to rounding here`. A band's
sharp edge ends where it meets each neighbouring member, on that member's
roots widened by the roots of every member it rolls on or continues into.
For a corner patch those are the bands at one corner. The refit face spans
two corners, so the widened set also held the block's far side (`x = 60`,
from the R4 band and the vertical round), which the torus's sharp circle
never reaches.

When that reading refuses, it is read again without the third faces the
sharp edge certainly misses (`sharp::misses`): a closed-form gap between
the edge and the face's carrier (a line or circle against a plane or
sphere, a line against a cylinder) larger than the linear tolerance plus
the rounding of the numbers it is computed from. For the torus that drops
the far side (37.5 clear) and keeps the front side, and its sharp arc ends
at `(22.5, 0, 15)` as it does without the R4 fillet. A face the edge
meets, touches or comes near is never dropped, so the face it really ends
on is always kept; a kept face it meets elsewhere predicts another end,
which the count of ends refuses. The retry is taken only when the full
reading refuses, so every group recognized before reads as before; when
the retry refuses too, the full reading's refusal stands.

The first version of this change narrowed to the members sharing a vertex
with the band. Review (gpt-6.2-sol) pointed out that it could drop a face
the edge does end on, when the member setting the end is separated from
the band by a short transition, and report the wrong end. The certain-miss
rule cannot drop such a face.

### Results

`tests/regress_resize_wall_torus_beside_nurbs_band.rs`: the group is
recognized with the NURBS face as a member and the torus's sharp arc ending
on the block's front and left sides; the wall grown Ø45 → Ø46 and shrunk to
Ø44 (plain and journaled) builds through the group route and matches the
part built from scratch at the new radius (strict validation, closed
manifold mesh, face census, volume to `1e-9`, and in world space every
vertex, the foot torus's trim and its restored sharp arc's ends to `1e-6`,
the R4 band on the far side `x = 60`); the issue's controls (a later
R2 fillet, and none) still build. The three new route tests fail on main
with the issue's refusal.

### Follow-ups

- The face move on the side under the R4 band (ask 1, a curved-carrier
  termination) and the whole-band refit itself (ask 3) are separate.
- A group route that declines still leaves the caller's own refusal (the
  plain partial wall's adjacency message), not the group's reason.
