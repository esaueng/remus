# Aventine kernel architecture

Status: **proposed** (design only, no code). Aventine is the codename for the
overhaul of this kernel. It is developed on `aventine/main` and is meant to
replace Remus on `main` when it is ready.

- **Goal:** the best solid modeling kernel for the browser. It gives right
  answers on real parts, stays under 25 MB, and is Apache-2.0 throughout.
- **Nothing here is built yet.** The benchmark chooses the kernel first. See
  [Decisions already made](#decisions-already-made).
- **Replaces** the note proposed in
  [#3022](https://github.com/esaueng/remus/pull/3022). Its four decisions are
  carried over. Where this document wants to change one, it says so.
- **Baseline:** `main` at `0fe94c39f`, packages v2026.3.59, and Springrep 2.5.0.

## Summary

1. The kernel is split in two: a **core** that does geometry, and a **session**
   around it that owns undo, history, references and the browser interface. ZCAD
   only talks to the session, so the core can be chosen now and replaced later.
2. [Ten rules](#ten-rules) say what a correct result is. Each has a test. They
   hold for any core.
3. **Recommendation: start the core from
   [Springrep](https://github.com/springcraft-ai/springrep)**, if the benchmark
   confirms it. On 180 imported parts it finished ten cuts in a row on 170. Remus
   finished 19.
4. Springrep does not meet all ten rules today. The
   [gaps](#what-springrep-has-to-change) are listed, and closing them is the
   first work after the decision.

## Decisions already made

| Decision | Status here |
| --- | --- |
| The benchmark comes first. LupaBench chooses the kernel, and no new kernel stage starts before that. | Kept. This document adds no rule of its own. |
| A cut never becomes a mesh. It succeeds exactly, or the part is unchanged. | Kept. It is part of rules 1 and 6. |
| Tolerance: exact checks for flat geometry, bounded checks for curved geometry, and measured gaps with a cap. | Kept, with a [change to the cap](#tolerance). |
| Storage: reuse deleted slots, with a version number in each handle. | [Change proposed](#bodies-undo-and-memory): share unchanged parts first. |

## The evidence

### Ten cuts in a row

Run on 2026-12-24 on 180 imported STEP parts, 60 from each of three collections.
Both kernels got the same ten cuts and were allowed exact results only.

| | Springrep | Remus |
| --- | ---: | ---: |
| Parts with all ten cuts built | **170 of 180** | **19 of 180** |
| Cuts built, of 1,800 | 1,790 | 1,098 |
| The same cuts, each on the original part | 1,800 | 1,470 |
| Wrong solids found | 0 | 0 |
| Wrong volume readings of a right solid | 1 | 14 |
| Same cut on the same body, median | 2.1 ms | 11.7 ms |
| Largest memory use | 50 MiB | 127 MiB |

- **The gap is not chance.** It is 84 percentage points (95% interval 78 to 89).
  On no part did Remus build more cuts.
- **The sample favors Remus.** It holds only parts that both kernels can read. Of
  640 files, Springrep read 592 as one valid solid and Remus 349.
- **Springrep's ten refusals** are all holes that exactly touch an earlier hole.
- **Remus's 702 refusals** have many causes. The largest, 211, is a curved wall
  that earlier cuts left in a state the next cut cannot use. The share of cuts
  built falls from 82% at the first cut to 42% at the tenth.

### Other results

| Test | Springrep | Remus |
| --- | --- | --- |
| Import a STEP file and drill it, 640 files | 591 | 251 |
| 1,651 core cases from the [conformance suite](https://github.com/springcraft-ai/brep-conformance) written by Springrep's makers | 100% | 73% |
| [brep-bench](https://brepbench.org), started by another kernel's author, 705 public cases | 669 | Not entered |
| The same suite's 528 secret values | 490 right, 35 refused, **3 wrong** | Not entered |
| WASM size with the same features | 6.8 MB | 15.7 MB |
| Plate with 400 holes, cut one at a time | 5.3 s | 0.6 s |

### What this does not show

- The ten-cut run was native, not in a browser. Its cuts were along the axes. It
  had no unions, fillets, face moves or shared faces, and about 15% of the tools
  missed the part.
- A wrong solid that differs by less than about one part in 100,000 of the volume
  could have been missed.
- Either kernel may have been tuned on similar parts.
- It was run by hand, so it informs this design. It does not replace the
  benchmark.

## Ten rules

A result is correct only if all ten hold. The tests are written before the code.

| | Rule | How it is tested |
| --- | --- | --- |
| 1 | **All or nothing.** A refused, failed or cancelled operation leaves every body, reference and undo step as it was. | Make every step fail in turn, and stop the worker part way. Compare the state, then use undo and the old references. |
| 2 | **One definition per shape.** Each curve and surface has one true definition. Anything computed from it states its error and the range it covers. | Compare each stored copy with its definition along its whole length. |
| 3 | **Stated accuracy holds everywhere.** An edge stays within its stated distance of both faces along its whole length. Features that should not touch stay apart. | Thin slots, thin walls and ten edits in a row, at several sizes and positions. |
| 4 | **No missed meetings.** For each pair of faces, the kernel shows that they are apart, finds everywhere they meet, or says it cannot tell. If that could change the result, it refuses. | Plant tiny closed loops and touching points with known answers. Cut a thin cap off a large ball at half a degree. Cut the work limit short and expect "cannot tell". |
| 5 | **Neighbors agree.** Two faces that share an edge use the same edge, including at seams and poles. | Turn the seam, move the part, and swap the two bodies in a union or a common part. The result must not change. |
| 6 | **Nothing is lost in a split.** The pieces cover the old face once, with no overlap and no dropped cut. No piece is a mesh. | Add up the pieces. Trace every cut line to a use or a stated reason. |
| 7 | **The right material is kept.** A face stays, once, only where the requested operation leaves material on one side and air on the other. | Test points placed by a method that does not use the kernel. Include a tool wholly inside the part, which must leave a cavity. Subtract the same tool twice in one operation, which must give the same part as once. |
| 8 | **Measurements state their error.** One that steers modeling carries a bound. Two values whose error ranges overlap are not told apart. A point is inside, outside, on the boundary or undecided. A display mesh never decides. | Compare with closed formulas and with independent estimates. |
| 9 | **Names never lie.** An old ID never points at something new. A reference finds one thing, several, nothing, or says it is unclear. | Edit, undo and branch at random with old IDs. Split a face evenly, then change a dimension under a fillet on one piece. |
| 10 | **The same input gives the same answer.** Warm or cold, saved or fresh, browser or native. | Run each case all of these ways and compare. |

"Exact" in this document means that a shape is a formula, or is proved to be
within a stated distance of its definition. It does not mean free of rounding.

## Shape of the kernel

```
ZCAD
 └─ browser package      whole operations in, results and binary buffers out
     ├─ session          bodies, undo, IDs, history, references, refusals
     │   └─ core         geometry, intersections, booleans, fillets, edits,
     │                   checks, measurement, meshing
     ├─ sketch solver    remus-sketch, as it is
     └─ translators      STEP, IGES, 3MF, GLB, in a separate file
```

- **The core is one kernel.** There is never a second kernel behind it that takes
  over when the first refuses. Two kernels would mean two sets of tolerances,
  histories and downloads.
- **The session calls the core through one narrow interface:** run an operation,
  describe a body, measure, mesh, save and load. No core type reaches ZCAD.
- **Gears, threads, wraps and sketch solving stay outside the core.** They build
  on it.

## The core

### Tolerance

The base distance is 1e-7 mm. Flat geometry uses exact checks on the stored
numbers. A curved check answers *apart*, *touching within a stated distance* or
*undecided*.

- **Being close does not pass along a chain.** If A is near B and B is near C, A
  and C can still be apart. Points are joined only as a group that has one
  position, with every member inside its limit of that position.

- **Undecided is not refused at once.** The kernel first refines, then uses what
  it already knows about the parts, then computes the intersection again. It
  refuses only if all three fail, and names the two entities.
- **Imported gaps are measured, not read from the file.** Most can be closed by
  computing the edge again from its two faces. Of 2,403 sampled edges with a gap
  above 1e-4 mm whose faces meet at 1° or more, 95% closed at every point checked.
  Below 1°, 23% did. The ends of the edges were not checked. What is left is
  stored on the edge and reported.
- **A closed gap can hide a large move.** Of the 2,334 sampled repairs that closed,
  25 moved the edge more than 0.01 mm, and 21 of those were below 1°. The largest
  move was 2.1 mm. So the distance moved from the original is limited too,
  including at the ends and corners.
- **Three amounts are kept apart, each with its own limit:** the gap in the file,
  the total distance moved by repairs, and the gap added by later operations.
  Every increase is reported.

**Proposed change to the cap.** The recorded decision is a quarter of the
shortest nearby edge and an unchosen fraction of the part's size. Use the smaller
of **an eighth of the shortest adjoining edge and 0.01 mm**. A quarter is where a
short edge can start to collapse, so an eighth leaves room. A fraction of the
part's size would allow too much on large parts. Of the 1,179 parts, 0.76% have a
gap above 0.01 mm before any repair, and 31% have one above today's limit of
1e-4 mm. Those files come from one exporter, so more need measuring.

A cap alone does not protect a thin slot between two long edges. Rule 3 also needs
a clearance check: tolerance zones may meet only where the shapes really join.

The file and save formats refuse a gap above today's limit, so they change
together with the cap.

**Wrong if:** ten edits in a row on parts with real gaps ever merge two features,
or leave a volume too far from the right one. The right volume after each edit is
worked out without the kernel. How far is too far is set in mm³ before the test:
the stated gaps times the areas of the faces that have them, plus the error of the
measurement. It covers all ten edits together, not each one.

### Geometry

Four kinds of shape:

| Kind | Used for | What is true |
| --- | --- | --- |
| Formula | Planes, cylinders, cones, spheres, tori, lines, conics | The formula |
| Made from others | Intersection curves, constant-radius fillets, later offsets | The recipe. A spline is kept beside it, with its proven error. |
| Spline | Freeform shapes, most imports, variable fillets | The spline |
| Edge with a gap | Imports that cannot be closed, and some touching faces | Its trace on each face, plus the stated gap |

- **An intersection curve stores more than its two surfaces.** A plane can cut a
  torus in two separate circles, so the curve also records which branch it is,
  its direction, its ends and its trace on both faces.
- **Surfaces are shared and never change.** A curve can keep using one after its
  face is deleted.
- **Closed formulas** cover every pair of planes, cylinders, cones and spheres.
- **STEP export** writes the spline and both traces, and loses the recipe.

**Wrong if:** computing from the recipe makes ordinary cuts slower.

### Intersections and booleans

The main change from Remus today is the order. First find and freeze **every**
place where the bodies meet, in one shared record. Only then split faces.

1. **Prepare.** Fix the inputs, the limits and how touching is treated.
2. **Skip the pairs that are far apart.** A face that meets nothing needs no
   splitting. It still goes through step 6, because one body can lie wholly inside
   another.
3. **Find every meeting:** crossings, touches, shared areas, and pairs that cannot
   be decided. Use known facts first, such as where a fillet meets its faces.
4. **Split and freeze the record.** Cut every edge and every new line at each point
   where another one crosses it, including where two tools cross each other. Each
   line then ends at a shared point or closes on itself, and appears on both
   faces. An undecided pair stops the operation here.
5. **Split each touched face** in its own flat coordinates. The splitter may read
   the record. It may not add, move or drop anything in it.
6. **Decide the material on both sides** of every piece, split or not. Start from
   how the faces cross. Where nothing crosses, use a point that is proved to be
   inside or outside. Two answers that disagree stop the operation.
7. **Keep a piece only where the operation leaves material on one side and air on
   the other,** and turn it to face the air. Where several pieces lie on top of each
   other, keep exactly one and record the history of all of them. Join the pieces
   by their shared edges, then place the cavities.
8. **Tidy up.** Merge faces on the same surface, and keep their history.
9. **Check, then publish** the body with its history, all at once.

- **A small angle calls for a more careful method. It never decides the answer.**
  A plane that meets a ball of radius 500 mm at half a degree cuts off a cap only
  0.02 mm deep, and that is still a real cut. Below about 1°, the kernel stops
  dividing the problem, which never ends at a touch, and proves a crossing or a
  touch from bounded distances. If it can do neither, it refuses.
- **Several tools are cut in one operation** where the caller has them, such as a
  hole pattern. The record marks which tool each piece belongs to.
- **No random nudging** to escape a hard case.
- **Prove the hard shapes first:** a cut across a cylinder's seam, through a
  sphere's pole, and across both seams of a torus. Flat parts would hide a wrong
  design for months.

**Wrong if:** any surface type needs its own splitter beyond a description of its
seams and poles.

### Fillets and direct edits

These are different constructions that share one way to extend faces and trim them
again: rolling-ball fillets, uneven chamfers, variable fillets, face moves and
offsets. A constant-radius fillet stores its radius and the two faces it rolls on,
so that it can be resized later.

This is where Remus is ahead of Springrep for ZCAD: resizing a fillet, moving a
face through its rounds, and reading a hole or pocket on an imported part.

### Measurement and checking

- Volume, area, center and inertia return a value **and** an error bound.
- One routine answers whether a point is inside a body, and every operation uses
  it.
- The kernel's own check is not proof. The tests also use independent points,
  closed formulas and other programs that read STEP.

### STEP import

Four separate steps: read the file, work out what it means, measure how accurate
it is, then repair if allowed. Every repair is reported.

A face with two outlines both marked "outer" is accepted only when exactly one
reading makes sense. That one problem stops 147 of 640 files in Remus today, and
a looser tolerance does not help it.

### Meshing

Meshes are for display and export only. Neighboring faces use the same points
along a shared edge. After an edit, the changed faces are meshed again, and so is
any neighbor whose edge points changed.

## The session

### Bodies, undo and memory

**Proposed change to the storage decision.** Make each body a value that never
changes, and let versions share the faces and face outlines they have in common.
Undo then keeps the old version, and a failed operation has nothing to put back.

| | Today | Proposed |
| --- | --- | --- |
| One small cut | Copies the whole part | Adds only what changed |
| Undo | Up to 33 saved states | Keep the earlier body |
| Deleted parts | Stay in memory | Freed when no version uses them |
| IDs seen by ZCAD | Numbers tied to a slot | 32-bit numbers, never used twice |

- **Why the change:** cutting 400 holes in a plate leaves 85,005 face IDs for 406
  faces, because each cut copies the part. Memory reaches about 218 MB. Reusing
  slots treats the result of that. Sharing removes the cause.
- **Sharing whole faces is not enough.** The two drilled faces of that plate carry
  every hole's outline. With 33 undo steps kept, sharing only faces is estimated to
  hold 12 times the finished part. Outlines have to be shared as well.
- **Slot reuse is still allowed inside the kernel** as a second step, hidden
  behind IDs that are never reused.
- **An ID is never used twice, even after an undo or a restart.** The counter only
  goes up. If the numbers run out, the kernel refuses.
- **Freed browser memory is not given back.** When a session passes a set size,
  the worker restarts from a saved session.
- **A saved session is more than its bodies.** It holds every undo step, the
  history, the references and the ID counter, and it is kept outside the worker
  that can be stopped. Today's snapshots leave out the contents of undo steps.

**Wrong if:** after 400 cuts with every undo step kept, memory is more than twice
that of the finished part in a fresh kernel.

### History and references

Every operation returns what happened to **each face, edge and vertex**: kept,
changed, split, merged, new or deleted. Pieces of a split are told apart. Only the
operation knows this, so it cannot be added afterwards. ZCAD runs some booleans
twice today to recover it.

- The model in [RFC 0003](rfc-0003-persistent-naming.md) is kept: a wrong
  reference is worse than none.
- **How each shape is divided into faces is a public promise.** Saved projects
  depend on it. Remus makes a ball from two faces and Springrep from one. The new
  layout is written down, and saved projects are converted once.

### Refusals and cancelling

- A refusal has a stable code, the entities involved, and the limit that would
  work when there is one. "Radius too large, at most 3.2 mm on this edge" can be
  shown to a user.
- Long operations check for a cancel request. The kernel runs on one thread, so
  the browser cannot deliver a message while it works. Restarting the worker from
  the saved session is the fallback.

## Browser limits

| Limit | Proposed |
| --- | --- |
| All kernel files together: core, translators and their JavaScript | Under 25,000,000 bytes |
| Any single file | Under 25 MiB, the hosting limit |
| First download, compressed | No larger than today's kernel file (5.1 MB with Brotli) |
| Threads and hand-written SIMD | None for now |
| Calls | One per operation. One call describes a body, in place of many small questions. |

Today's files total 23.4 MB, and the kernel file has grown by about 0.75 MB a week
since early November. No limit lasts at that rate, so each new feature must state
its cost and where the space comes from.

Time to a first cut on a real phone and peak memory are measured at every stage.
There is no real-phone figure for this kernel yet.

## Which core

| | For | Against |
| --- | --- | --- |
| **Springrep** (MIT or Apache-2.0) | Best results on real parts. Less than half the size. Bodies are already values. No dependencies, and no `unsafe` code. | Public for six weeks, with about two main developers. No browser layer, sketch solver or edge history. |
| **Remus** | Browser layer, history, references, more formats, edits through rounds. Fast on simple plates. | Refuses 39% of cuts in a row. Four times the code. The face splitter, shell builder and STEP reader all need replacing. |
| **Open CASCADE** (LGPL 2.1 with an exception) | Long history and a wide feature set. | An Apache-2.0 kernel cannot take in its code. Choosing it means ZCAD depends on it, and Aventine stops. |
| **A new core from nothing** | Full control. | Repeats work that is already published under a usable license. The slowest route to a working kernel. |

**Recommendation: Springrep, if the benchmark confirms it.** Remus's trouble is in
the parts that would be replaced anyway. What it does well is mostly in the
session, and that is kept.

[cad-kernel](https://crates.io/crates/cad-kernel) is the best fallback seen: the
same license, and 678 of 705 on brep-bench. It has not been tried here.

### What Springrep has to change

Read from the 2.5.0 source. Rows without a source reference are test results.

| Rule | Today | Needed |
| --- | --- | --- |
| 1 | A failed or cancelled operation returns an error and leaves its inputs alone. Errors are sentences (`error.rs`). | Codes, entities and limits. |
| 2, 3 | An intersection curve stores both surfaces and a spline. The spline is checked at three points in each span (`geom/intersection.rs`). | A bound over the whole span, and a record of which branch it is. |
| 3 | Tolerances are sized for models up to 1,000 mm (`tol.rs`). | Tests at 10 m and far from the origin, then a stated limit. |
| 4 | Harder pairs are traced from starting points, "which can miss a loop no seed lies on" (`boolean/ssi.rs`). | Proof that nothing was missed, or a refusal. |
| 5 to 7 | No wrong solid in 1,790 cuts. Three wrong answers on brep-bench, and an open report of a [wrong area that passes its check](https://github.com/springcraft-ai/springrep/issues/935). | Fix each one, and add a check that does not share its code. |
| 8 | Volume and area are plain numbers (`measure.rs`). | An error bound with each. |
| 9 | Only faces have names, and the pieces of a split face share one (`topo/names.rs`). | History for faces, edges and vertices. |
| 10 | Not tested here between browser and native. | Run the suite both ways. |

Also: 400 holes one at a time take nine times as long as in Remus. Whether that is
the copying or the geometry is not known, and it should be measured before the
storage work.

### What comes from Remus

- **Kept:** the sketch solver, the reference model, the browser package and its
  memory reports, the test parts, gears, threads and wraps.
- **Moved onto the new bodies:** IGES, 3MF and the mesh formats, and edits through
  rounds.
- **Left behind:** the face splitters, the shell builder, the mesh fallback, the
  older fillet code and the slot store.

ZCAD uses 229 kernel calls. Springrep covers 86 of them, 81 need a small addition,
40 need real work and 22 are not needed. The 40 are six jobs: the sketch solver,
edits through rounds, gears and threads, file formats, boolean history, and wraps.

### If the benchmark chooses Remus

The ten rules, the session and the browser limits stay as written. The core work
is then larger: the shared record of meetings, one face splitter, a new shell
builder, one inside-or-outside routine, and a new STEP reader. The curved-wall
refusal is the first target.

### Using outside code

- Start with an unmodified, pinned release as a dependency. Copy the source in only
  when a needed change is not accepted upstream.
- Copying it in needs its source and license named and the owner's certification,
  as [`CONTRIBUTING.md`](../../CONTRIBUTING.md#license-and-sign-off) says.
- **Everything that goes into Aventine gets an origin check,** including code that
  comes from Remus. No component moves over without a recorded source and license.

## Stages

No stage starts before the kernel decision. Every limit below is a proposal.

| Stage | Work | Done when |
| --- | --- | --- |
| **0. Decide** | LupaBench. | A kernel is chosen, or none is good enough and the owner picks one to develop. The reason is written down. |
| **1. One path, all the way through** | A thin session on the unmodified core, in a real browser. Import a STEP part, cut, fillet, move a face, change an early dimension, undo, cancel, export. Replay a few saved ZCAD projects with a changed dimension, and stop the worker in the middle of an edit. The tests for all ten rules. | The path works. Each rule passes, or its gap is written down with a plan. The three hard shapes work. It is known which saved references survive. |
| **2. A core that meets the rules** | The changes listed above, with history for every face, edge and vertex, and IDs that are never reused. | All ten rules pass. No wrong answer is open. No earlier score has dropped. 20 cross-holes in a shaft take under 2 s. |
| **3. The full session** | Shared faces and outlines, long undo, compact history, restart from a saved session. | The 400-cut memory test passes with every undo step kept. After a forced restart, undo and references still work, and old IDs are still refused. |
| **4. Everything ZCAD needs** | The remaining calls, edits through rounds, formats, and conversion of saved projects. | ZCAD's own tests pass. Saved projects open, and every reference that is lost is reported. |
| **5. Switch** | ZCAD offers both kernels, with Aventine off at first. Run the benchmark again. | Aventine is no worse on any group that ZCAD uses. Then `aventine/main` becomes `main`, and Remus moves to its own branch. |

**One exception to the "no regressions" test:** a result that turns out to be wrong
may become a refusal. It is recorded, and the lost case goes on the work list.

### The branch

- Pull requests target `aventine/main` and get the same checks as `main`.
- `main` is merged into it regularly until stage 2. After that, only tests and
  session fixes come across.
- The merge queue, dependency scan and package publishing follow `main` only. They
  are set up for Aventine before stage 5.

## Risks

| Risk | What we do |
| --- | --- |
| Springrep's developers stop, or take it another way. | Pin a release. Keep the narrow interface. Its size, about a quarter of Remus, can be maintained here if needed. |
| Its strong scores come from tuning to known tests. | LupaBench uses parts that no kernel's author has seen. |
| Proving every curve and meeting costs too much time. | Prove each once and keep the proof with the edge. Measure on the ten-cut parts in stage 2. |
| Saved projects lose references. | Convert them in stage 4, before any switch, and report every loss. |
| Remus needs work while Aventine is built. | Fix wrong answers on `main`. Put new features on Aventine. |

## Decisions needed

These are recommendations. Until the owner agrees, the recorded decisions stand.

| Question | Recommendation |
| --- | --- |
| Which core? | Springrep, if LupaBench confirms it. |
| Can Open CASCADE be Aventine's core? | No, because of its license. Keep it in the benchmark for comparison. |
| Change the gap cap to an eighth of the edge or 0.01 mm? | Yes, after measuring files from more exporters. |
| Share unchanged faces between bodies, before reusing slots? | Yes. |
| Does 25 MB include the translators and their JavaScript? | Yes. |
| Do two wrong-result bugs on `main` wait for the benchmark? | No. Fix [#3012](https://github.com/esaueng/remus/issues/3012) and [#3013](https://github.com/esaueng/remus/issues/3013) now. ZCAD ships with both. In #3012 the solid itself is wrong, not only its export. In #3013 the wrong volume can reach ZCAD's check for overlapping bodies. |

## How this was measured

- **Ten-cut parts:** drawn at random from the 344 files that both kernels read as
  one valid solid with matching volume. Native builds with the same settings, one
  core per case, 60 s limit. After a refusal, the run went on from the last good
  body.
- **Checking the cuts:** about 1.2 million rays per cut through a mesh of the
  original part, with the tools subtracted by formula. This uses neither kernel's
  booleans or volumes. The last body of 359 of the 360 runs matched. One Springrep
  body could not be meshed.
- **Wrong volume reading:** off by more than one part in a million of the part.
- **Interval:** 20,000 resamples of the parts within each collection.
- **Import and drill:** native, 2026-12-23. A success means valid results whose
  volumes add up. In some, the drill removed almost nothing. Counting only parts
  where it clearly removed material, the result is 479 against 193.
- **Conformance suite:** a build of Remus one day older than the baseline.
- **brep-bench:** counted from its public data on 2026-12-24, for Springrep 2.6.1.
- **WASM size and the 400-hole time:** from the runs in
  [#3022](https://github.com/esaueng/remus/pull/3022), in Node.
- **400-hole plate:** the committed v2026.3.59 package in Node.
- **Gaps in STEP files:** 1,179 parts with 259,429 edges, one exporter.
- **ZCAD's calls:** read from its source. Springrep's cover was judged by reading
  its public functions, not by running them.
- The part collections are private. Only totals are given here.
