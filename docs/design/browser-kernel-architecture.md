# Browser kernel architecture

Status: **design, not implemented, and waiting for a benchmark**. No stage
starts until LupaBench has chosen the kernel. See
[decision 4](#4-the-benchmark-comes-first). Four decisions are made (three on
2026-12-23, one on 2026-12-24) and listed under [Decided](#decided). Everything
under [Open](#open), and every section marked *proposed*, is still undecided.
This note changes no behavior, default, API or limit. Each stage needs its own
roadmap rows, module tiers and pull requests before work starts.

- Goal: the best and fastest solid modeling kernel for the browser, with the
  whole kernel under 25 MB.
- Measured baseline: the committed packages v2026.3.59 on `main` at
  `0fe94c39f907afdccdfa64fd9d9eba037901f723`. See
  [How this was measured](#how-this-was-measured).
- Builds on [RFC 0002](rfc-0002-coedge-architecture.md) (coedges),
  [RFC 0004](rfc-0004-tolerant-modeling.md) (tolerances), the
  [UV-arrangement splitter](uv-arrangement-splitter.md), the
  [browser kernel size plan](kernel-wasm-size-architecture.md) and
  [E6b](deferred-e6b-arena-compaction-and-slot-reuse.md) (slot reuse).

## Decided

### 1. Tolerance

- Use doubles with exact predicates for flat geometry, and error-bounded
  checks for curved geometry. A curved check answers *apart*, *touching* or
  *undecided*. Undecided means refuse.
- An edge or vertex may carry a measured gap. Every increase is reported.
- The gap is capped at the smaller of a quarter of the shortest nearby edge
  and a small fraction of the part's size. That fraction is not chosen yet. A
  quarter of the edge alone would allow 2.5 mm beside a 10 mm edge. The cap
  today is a flat 1e-4 mm (`DEFAULT_MAX_ENTITY_TOLERANCE`).

Main risk: closeness does not carry over. If A touches B and B touches C, A and
C can still be apart, so chained operations can merge real features. The
decision is wrong if ten operations in a row on parts imported with measured
gaps merge a feature, or change the volume beyond the stated tolerance.

This extends RFC 0004, which already has the per-entity fields. The relative
cap and the three-way answer are new.

### 2. Storage: reuse deleted slots

- Keep flat arrays, coedges and the undo log that records only what changed.
- Reuse deleted slots. Each handle carries a version number, so a handle to
  deleted geometry is refused and never points at the slot's new occupant.
- Reuse a slot only once no undo step or checkpoint refers to it.
- Handles reach JavaScript as 32-bit numbers. The slot and its version should
  share those 32 bits, so the JavaScript calls stay the same. A slot that runs
  out of versions is retired for good.

**How this relates to E6b.** E6b keeps permanent tombstones, prefers copying
live roots into a new kernel, and lists this approach as its option C, to be
considered last and only as a separately versioned handle API. This decision
picks option C for ordinary modeling. E6b's native document copy and
`copyDocument` stay as they are. Its warnings still apply and have to be
answered in the stage 3 design:

- The split of 32 bits between slot and version is not chosen. It limits both
  the live entity count and how often a slot can be reused, and has to come
  from measured slot counts for each entity type.
- A version must never wrap to a value that a caller can still hold.
- Every typed ID, hash key, pcurve key, evolution map and binding conversion
  has to carry the version.
- Code that treats a handle as a plain index, here or in a consumer, would
  break.

E6b remains the contract until stage 3 lands, and that change should update it.

The decision is wrong if version checks slow the 72-cut test by more than 2%,
or if any old handle ever resolves to new geometry.

### 3. A cut never becomes a mesh

- No boolean call may return a mesh in place of an exact solid. The goal is
  that the cut succeeds exactly.
- Until it can, a refused cut leaves the part unchanged and says which faces
  stopped it.
- The plain `cut`, `fuse` and `intersect` calls already refuse. What changes is
  the calls that accept an approximate result, such as `booleanWithQuality`
  without `exact_only`, and `FallbackPolicy::AllowApproximate` for booleans.
  That is a public API change, so its pull request has to say so.

### 4. The benchmark comes first

Decided on 2026-12-24. LupaBench is developed before new kernel work starts,
and it chooses the kernel: Remus, Springrep or Open CASCADE. The rule is in the
kernel decision section of `docs/roadmap.md` in the LupaBench repository, which
is private. This document has no rule of its own.

- **Waits:** every stage below, including stage 1.
- **Does not wait:** Remus fixes already in progress on 2026-12-24, such as
  [#3009](https://github.com/esaueng/remus/pull/3009) and
  [#3023](https://github.com/esaueng/remus/pull/3023).
- **Ends:** when the kernel decision is made. If no kernel is good enough yet,
  the owner picks which one to develop, and that ends the wait too. The later
  benchmark phases do not hold these stages up.
- **Why:** stage 4 is the largest stage and depends on which kernel wins. The
  Remus fixes would not carry over to Springrep.

The cost is that Remus is judged before these stages improve it. LupaBench notes
which of its failures this plan already expects to fix, and gives no credit for
them.

## Open

| Question | Leaning | Waits for |
| --- | --- | --- |
| Does the 25 MB limit include the file translators? | Yes. That leaves about 2 MB. | Owner decision |
| Store shapes in three kinds? See [Geometry](#geometry-proposed). | Yes, starting with intersection curves. | Owner decision |
| Does stage 4a come before STEP import (stage 2)? | None yet. Every LupaBench job starts with an import, which speaks for stage 2 first. | LupaBench results |
| Which kernel does the new core build on: Remus, Springrep or Open CASCADE? | None yet. | The LupaBench kernel decision |

## What the measurements say

Remus is already fast on simple parts. It loses time and exact results on
curved and imported parts, for a few specific reasons. "Reference" is an
independent C++ kernel compiled to WASM.

| Job, both as WASM in Node | Remus | Reference |
| --- | ---: | ---: |
| Cut 144 holes in a plate at once | 1.9 ms | 195 ms |
| Cut 36 holes one at a time | 5.3 ms | 257 ms |
| Fillet all 12 edges of a box | 17 ms | 11 ms |
| Cut a torus from a box | 42 ms | 4.9 ms |
| Cut 20 cross-holes in a shaft, one at a time | 11.0 s | 0.57 s |
| Load the kernel | 48 ms | 210 ms |

- **Real parts:** of 72 cuts on 12 STEP fixtures, 42 stayed exact, 26 fell back
  to a mesh and 4 were refused. The reference returned a solid its own checker
  accepts in 69.
- **Chained cuts:** in ten cuts in a row on each part, 1 of 12 parts stayed
  exact to the end. The reference finished all 12.
- **The fallback is the slow path:** exact cuts took a median 46 ms. Cuts that
  fell back took 1,810 ms and left a median of 1,954 faces.
- **Cross-holes:** about 85% of the cutting time is in
  `crates/algo/src/chart_trim.rs`, which proves the same hole edges again on
  every cut.
- **Volume:** `volume()` reads 0.037% low after 5 cross-holes and 0.098% low
  after 20, with no warning
  ([#3013](https://github.com/esaueng/remus/issues/3013)).
- **Memory:** after 400 cuts in one plate, 1,478,086 of 1,485,368 slots held
  deleted geometry, and the kernel used 221 MB. After 200 cuts the store was
  32.9 MB. The same part in a fresh kernel took 0.47 MB.
- **Import:** many STEP files import with the right shape but no proof of
  accuracy. [#3009](https://github.com/esaueng/remus/pull/3009) counts 1,145 in
  one private set.

### Size

The kernel file is 17,400,236 bytes and the translators are 5,531,741 bytes, so
the whole kernel is 22.9 MB. The kernel file grew about 0.75 MB a week from
2026-11-04. At that pace, 25 MB lasts less than three weeks.

| Part of the kernel file | Share of code |
| --- | ---: |
| Operations (fillets, edits, meshing, sweeps) | 38% |
| Boolean engine (`algo`) | 14% |
| Math | 8% |
| JavaScript bindings | 6% |
| Fillet walker (`blend`) | 6% |
| Checking and measuring (`check`) | 5% |
| Everything else identified | 8% |
| Shared code not assigned | 15% |

Fillets, chamfers, shells and face edits together are about 25%, across three
crates. That is more than the boolean engine.

## Keep, reshape or replace

These are recommendations, apart from the two rows marked decided.

| Part | Recommendation | Why |
| --- | --- | --- |
| Face splitting and shell building (`algo/builder`) | Replace | `special_cases.rs` grew from 3,651 to 7,133 production lines while its general replacement was being designed. In the [October census](../kernel-maturity/gauntlet-approx-census-2026-10.md) of 50 parts, 22 of 26 fallbacks came from an open or rejected shell. |
| Automatic mesh fallback | Remove (decided) | See decision 3. |
| Topology store | Keep, and reuse deleted slots (decided) | See decision 2. |
| Finding where faces meet (`pave_filler`) | Reshape | It works for simple shapes. Curved edges are stored as fitted splines and proved again on every cut. |
| Fillets, chamfers and face edits | Reshape, later | About 25% of the code, across three crates. |
| STEP import | Reshape | Much of the gap is proof of accuracy, not wrong geometry. |
| Measuring and checking | Reshape | The volume error above. |
| Math, predicates, NURBS evaluation | Keep | Booleans on simple shapes matched closed-form volumes to within one part in a billion. |
| Meshing | Keep | A drilled plate meshed in 29 ms, against 292 ms for the reference. Cross-holed shafts need a fix. |
| Sketch solver, bindings, tests | Keep | Splitting them out saves little. |

## Stages

New parts are built beside the old ones and switched on one face type at a
time. The old code is deleted in the same release. No stage may turn a correct
result into a wrong or refused one, except for removing the mesh fallback, or
leave the kernel file larger than when it started.

The numbering is not a commitment to the order. The order after the kernel
decision is open. If Remus is not chosen, the stages have to be planned again or
dropped.

### 1. Fix the known faults and lock in the tests

- **Work:** prove each edge's accuracy once and store it with the edge. Correct
  `volume()` (#3013) and the STEP export of holes that cross a cylinder's seam
  ([#3012](https://github.com/esaueng/remus/issues/3012)).
- **Mesh fallback:** remove it from every boolean call (decision 3).
- **Tests to add:** the 72 cuts, ten cuts in a row on each part, the cross-hole
  run and the 400-cut memory run, against the browser package.
- **Pass:** 20 cross-holes in 2 s or less, from 11.0 s. The estimate is about
  1.7 s. Volume within one part in a million for 1 to 30 holes. The seam file
  reads as valid in an independent kernel. No boolean call returns a mesh, and
  every refused cut leaves its part as it was.
- **Risk:** low. **Needs:** the [kernel decision](#4-the-benchmark-comes-first).

### 2. STEP import that can prove its result

- **Work:** measure the gap between each edge and its faces, store it on that
  edge, and accept the part at that stated tolerance. Finish #3009 first.
- **Pass:** files that import today with the right shape but no proof are
  accepted at a stated tolerance, and none is accepted with a wrong shape.
- **Risk:** small gaps add up over later operations. **Needs:** decision 1.

### 3. Reuse deleted memory

- **Work:** decision 2, after a design that settles the open points listed
  there.
- **Pass:** after 400 cuts, memory stays under twice what the same part takes
  in a fresh kernel. A random test of old handles always gets a refusal.
- **Risk:** an old handle pointing at new geometry. **Needs:** the kernel
  decision.

### 4. New face splitter and solid builder

Draw every cut curve in the face's own flat coordinates and take the regions it
forms, for every surface type. The
[UV-arrangement splitter](uv-arrangement-splitter.md) is the design and a partly
built version, routed off today. This stage is what makes the refused cuts
work.

The table groups the 72 cuts by the hardest face each one touches. These are the
faces touched, not proven causes.

| Hardest face | Exact today | Mesh | Refused | Stage |
| --- | ---: | ---: | ---: | --- |
| Flat | 23 | 1 | 0 | 4a |
| Cylinder | 16 | 8 | 0 | 4a |
| Cone, sphere or torus | 1 | 7 | 0 | 4a |
| Freeform | 0 | 10 | 4 | 4b |
| None, no face changed | 2 | 0 | 0 | |

#### 4a. Flat and simple curved faces

- **Order:** planes, cylinders, cones, spheres, then tori.
- **Pass:** the 16 mesh cuts on these faces come out exact, which takes the
  72-cut test from 42 to 58. The refused ring grooves in
  [#2917](https://github.com/esaueng/remus/issues/2917) are solved. 20
  cross-holes take 0.6 s.
- **Risk:** high. The existing adapters were 12 to 17 times slower per face than
  the special cases, though that is tens of microseconds. They read
  intersection curves as stored today, so some of this changes if curve storage
  does.
- **Needs:** stage 1 and the kernel decision. It does not need stages 2 or 3.

#### 4b. Freeform faces

- **Work:** first settle how an intersection curve is stored, because the
  splitter reads it. Then add freeform faces.
- **Pass:** at least 69 of the 72 cuts exact. All 12 parts exact through ten
  cuts. Similar results on parts that were never used for tuning.
- **Risk:** highest, because it also needs better intersections. **Needs:** 4a,
  stage 2 and the geometry decision.

### 5. One engine for fillets and face edits

- **Work:** store a fillet as a ball rolling between two faces, and use it for
  fillets, similar edits and face moves.
- **Pass:** every current fillet and edit test keeps its result, and the kernel
  file ends smaller than it started.
- **Risk:** corners where several fillets meet. **Needs:** stage 4 and the
  geometry decision.

## Proposals by layer

None of these is decided.

### Geometry (proposed)

Three kinds of shape. Simple ones stay as formulas. Swept, offset and
rolling-ball surfaces, and the curves where two surfaces meet, are stored by how
they are made. NURBS is for true freeform shapes.

- **Reason:** two surfaces define their intersection curve exactly. Remus stores
  a fitted spline instead, then spends most of a cross-hole cut proving that the
  spline is close enough.
- **Main risk:** these shapes cost more to evaluate, and STEP export still needs
  a spline. Each one keeps a cached spline with a proven error.
- **Wrong if:** the 72 cuts get slower, or the kernel file ends larger once the
  old fitting code is gone.

Bézier patches with batched evaluation are a related open idea. They give tight
bounds, and Remus already proves its spline edges that way. That proof is also
the slow step in cross-hole cuts, so run a cheap floating-point test first,
prove only the close calls, and store each proof.

### Intersections (proposed)

Closed formulas for simple pairs. For the rest, split the surfaces until each
piece holds one provable crossing, then refine it.

- **Main risk:** near-tangent faces, which fillets create all the time. A fillet
  should record where it touches its faces, so nothing has to rediscover it.
  Imported fillets still need the hard test.
- **Wrong if:** more than 5% of tangency cases refuse at offsets of 0.01 mm or
  more.

### Booleans (proposed)

The general splitter in stage 4, and one combined cut for repeated features.

- **Main risk:** a general method is harder to debug than a special case.
- **Wrong if:** stage 4 cannot pass on cylinders without a new special case.

### Meshing (proposed)

Keep the mesher and its single buffer per part. Remesh only the faces that
changed.

- **Main risk:** gaps between remeshed and kept faces.
- **Wrong if:** a one-face edit on the 160-face hammer holder is not at least
  five times faster than a full remesh.

### Import and export (proposed)

Keep the translators in their own file, loaded only when needed.

- **Main risk:** that file repeats code from the kernel and may count toward
  25 MB.
- **Wrong if:** merging the two files saves more than 2 MB in total.

### Browser boundary (proposed)

One worker, one thread, whole-operation calls and binary buffers. Add threads
only after stage 4, if profiles still show parallel work.

- **Main risk:** threads need isolation headers that can break embedding.
- **Wrong if:** the browser gives a different verdict from native, or runs more
  than 2.5 times slower. The
  [December review](../performance/deepdive-2026-12-04.md) measured 1.3 to 1.7
  times on measurement and edit paths.

### Size (proposed)

Each new feature frees the space it needs. A wider feature set will not fit
unless stages 4 and 5 delete old code. The hard limits in the
[size plan](kernel-wasm-size-architecture.md) are per file and stay in force
either way.

## Remus or Springrep (open)

[Springrep](https://github.com/springcraft-ai/springrep) is an independent
B-rep kernel in Rust, under MIT or Apache-2.0. Whether the new core should start
from it is undecided.

| Both as WASM in Node, 2026-12-23 | Remus | Springrep |
| --- | ---: | ---: |
| File size with the same features | 15.7 MB | 6.8 MB |
| Shaft with 30 cross-holes | 72 s | 2.7 s |
| Plate with 400 holes, one at a time | 0.6 s | 5.3 s |
| Memory for that plate | 411 MB | 37 MB |

- **For Springrep:** less than half the size, and no mesh fallback. Its design
  already has coedges and typed handles.
- **For Remus:** faster on plates with many holes. It also has browser bindings,
  a sketch solver, an undo log and more file formats.
- **What Remus can still gain:** stage 1 targets the slow cross-holes, and stage
  3 the memory.
- **Not known yet:** real parts, STEP import at scale, long edit sessions and a
  real browser.
- **Project risk:** Springrep is young. Its public history starts on
  2026-11-17.
- **Rule:** LupaBench decides. See
  [decision 4](#4-the-benchmark-comes-first). Its cut test repeats the 72 cuts
  and the ten-cut chains on parts from more than one source, and does not count
  a kernel's own report that a result is exact or valid.
- **What carries over:** the tests from stage 1 and the layer decisions. The
  Remus fixes would not. Any code taken from Springrep needs its source and
  license named and the owner's certification, as
  [`CONTRIBUTING.md`](../../CONTRIBUTING.md#license-and-sign-off) requires.

## What not to do

- **Start from an empty repository.** The simple-shape speed, STEP reader and
  tests would all have to be earned again.
- **Replace the whole boolean engine.** The simple-shape half is accurate and
  fast.
- **Chase compiler settings.** Optimizing the shipped file again for speed gave
  no gain, and the size plan found that size settings slow steady work by 18 to
  70%.
- **Hand-write SIMD or add threads now.** The
  [SIMD evidence](../kernel-maturity/o33-simd-evidence.md) records a trial that
  made mass properties more than twice as slow.
- **Add more special-case splitters.** Each one makes stage 4 harder.
- **Raise the size ceiling again.** The raw hard limit is already 24 MiB.
- **Copy from another kernel's source, or from upstream v3 or later.** Design
  the new parts independently.

## How this was measured

- **Setup:** the committed v2026.3.59 packages and the reference kernel's WASM
  build, both in Node 22 on a 4-core cloud machine on 2026-12-23. This was not a
  real browser.
- **Simple parts:** median of five runs, with the part resized slightly each
  time so caches could not answer.
- **Cross-hole volume:** each hole has radius 2 mm and crosses a shaft of radius
  10 mm at right angles, so it removes 250.064412 mm³ (by quadrature).
- **Real parts:** 12 STEP fixtures from this repository, which favors Remus. Six
  cuts on each: two boxes, a half and three holes. Each cut ran once, through
  `booleanWithQuality`. On the filleted pipe tee the two kernels disagree on the
  starting volume by about 1%, and which is right is not settled.
- **Chained cuts:** exact results only. 83 of 120 cuts stayed exact. Some of the
  drilled holes miss the part.
- **Size by part:** read from source references inside the shipped file, so the
  shares are approximate.
- **Springrep table:** separate runs on the same day. Both kernels were built
  from source without `wasm-opt`, which is why the Remus size differs from the
  committed package. The volume of the 400-hole plate was not checked.
- **Not done:** why each of the 30 failed cuts failed. Finding that out is the
  first task in stage 4.
- The benchmark scripts are not in this repository yet. Stage 1 adds them as
  tests.
