# Aventine kernel architecture

Status: **proposed** (design only, no code). Aventine is a new solid modeling
kernel, written from scratch. It is developed on `aventine/main` and replaces
Remus on `main` when it is ready.

- **Goal:** the best solid modeling kernel that runs in a browser. It gives right
  answers on real parts, stays under 25 MB, and is Apache-2.0 throughout.
- **First user:** ZCAD.
- **Builds on** the three decisions recorded on 2026-12-23 in
  [#3022](https://github.com/esaueng/remus/pull/3022). That note planned a rework
  of Remus. This one plans a new kernel, and is meant to replace it.

## Summary

1. **The core is new.** No code is copied or translated from Remus's core or from
   any other kernel.
2. **One small engine** decides each question once. Joins, cuts, fillets, shells
   and face moves all use it.
3. **[Ten rules](#ten-rules)** say what a correct result is. Each has a test, and
   the tests are written first.
4. **The benchmark is developed first.** It then measures every stage.
5. **The bar is the best open kernel, not Remus.** See
   [the bar](#the-bar-to-beat).
6. **Speed has limits from stage 1,** measured in the browser. The time of an edit
   follows what it touches, not the size of the part. See [speed](#speed).

## Decisions already made

| Decision | What it means here |
| --- | --- |
| **From scratch** (2026-12-24). | The core is new code. [What may be reused](#what-may-be-reused) is short and listed. |
| **Benchmark first** (2026-12-24). LupaBench is its own product and can test any kernel. | Kernel work starts when it is ready. It measures Aventine. It does not choose another kernel to build on. |
| **Tolerance:** exact checks for flat geometry, bounded checks for curved geometry, and measured gaps with a cap. | [Tolerance](#tolerance), with the open number filled in. |
| **Storage:** flat arrays, coedges, an undo log that records only what changed, and deleted slots that are reused behind a version number. | [Bodies, undo and memory](#bodies-undo-and-memory). |
| **A cut never becomes a mesh.** It succeeds exactly, or the part is unchanged. | Rules 1 and 6. |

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
| 9 | **Names never lie.** An old ID never points at something new. A reference finds one thing, several, nothing, or says it is unclear. | Edit, undo, redo, branch, preview and restart at random with old IDs. Do it again with so few version numbers that they run out. Split a face evenly, then change a dimension under a fillet on one piece. |
| 10 | **The same input gives the same answer.** Warm or cold, saved or fresh, browser or native. | Run each case all of these ways and compare. |

"Exact" in this document means that a shape is a formula, or is proved to be
within a stated distance of its definition. It does not mean free of rounding.

## Shape of the kernel

```
ZCAD
 └─ browser package      whole operations in, results and binary buffers out
     ├─ session          undo, IDs, history, references, refusals
     │   ├─ features     fillets, chamfers, shells, offsets, face edits
     │   ├─ engine       intersect, split, decide, join
     │   ├─ checker      proves or rejects a result, and measures it
     │   ├─ mesher       triangles for display and export only
     │   └─ foundations  numbers, exact checks, shapes, body storage
     ├─ sketch solver    remus-sketch
     └─ translators      STEP first, then IGES, 3MF and GLB, in a separate file
```

- **Each layer uses only the ones below it.** A script enforces this, as it does
  for Remus today.
- **The checker does not trust the engine.** Both use the same shapes, numbers and
  exact checks, which have their own tests. The checker may read a curve that the
  engine found, but only as a claim to prove. See
  [checking](#checking-and-measurement).
- **ZCAD only talks to the session.** No inner type reaches it.
- **Gears, threads, wraps and sketch solving stay outside the core.**
- **New crates are named `aventine-*`** and live beside the old ones until the
  switch. None of them may depend on the old core.

## The core

### Tolerance

The base distance is 1e-7 mm. Flat geometry uses exact checks on the stored
numbers. A curved check answers *apart*, *touching within a stated distance* or
*undecided*.

- **The cheap test comes first.** Each decision tries what is already known, then a
  plain calculation whose largest possible error was worked out beforehand, then an
  interval, then exact numbers. For one spline point in the browser, the second step
  cost at most 5% more than a plain calculation, and intervals throughout cost 10 to
  13 times as much. Remus spends about 40% of its cut time proving curves with
  intervals.
- **Undecided is not refused at once.** The kernel first refines, then uses what
  it already knows about the parts, then computes the intersection again. It
  refuses only if all three fail, and names the two entities.
- **Being close does not pass along a chain.** If A is near B and B is near C, A
  and C can still be apart. Points are joined only as a group that has one
  position, with every member inside its limit of that position.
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

**The cap.** The recorded decision is the smaller of a quarter of the shortest
nearby edge and a small fraction of the part's size. The fraction was left open.
**Proposed: one part in 10,000 of the part's longest diagonal.** Of 1,179 imported
parts, 98.2% stay within that cap at every edge and corner that was measured, before
any repair. Today's limit in Remus, a flat 1e-4 mm, passes 69%.

- This is a first look, not proof. Gaps were sampled along each edge, some faces
  could not be measured in about one part in ten, and all the files come from one
  exporter. Stage 3 repeats it with proven bounds and more exporters before the
  number is final.
- A quarter is also where a short edge can start to collapse. Stage 1 tests whether
  it is safe. An eighth is the fallback, and costs few parts.
- A cap alone does not protect a thin slot between two long edges. Rule 3 also
  needs a clearance check: tolerance zones may meet only where the shapes really
  join.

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
- **The spline does the everyday work,** such as boxes, display and first tests. The
  recipe is used for final points and close calls.
- **A curve is traced first and proved once.** The proof is kept with the curve, for
  as long as neither changes.
- **Directions are stored as vectors, not angles.** Sine, cosine and the like took
  14% to 17% of the time of a cut in the fastest kernel measured. They are also a
  place where two machines give different answers.

**Wrong if:** computing from the recipe makes the ten-cut test slower than reading
the stored spline.

### Intersections and booleans

First find and freeze **every** place where the bodies meet, in one shared record.
Only then split faces. There is one engine, and every feature that joins, cuts or
splits uses it.

1. **Prepare.** Fix the inputs, the limits and how touching is treated.
2. **Skip the pairs that are far apart,** with a tree of boxes that is kept with the
   body and updated by each edit. A face that meets nothing needs no splitting. It
   still counts in step 6, because one body can lie wholly inside another.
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
   inside or outside. One such point settles a whole group of connected faces that is
   proved clear of the other body. Two answers that disagree stop the operation.
7. **Keep a piece only where the operation leaves material on one side and air on
   the other,** and turn it to face the air. Where several pieces lie on top of each
   other, keep exactly one and record the history of all of them. Join the pieces
   by their shared edges, then place the cavities.
8. **Tidy up.** Merge faces on the same surface, and keep their history.
9. **Check, then commit** the body with its history, all at once.

- **A small angle calls for a more careful method. It never decides the answer.**
  A plane that meets a ball of radius 500 mm at half a degree cuts off a cap only
  0.02 mm deep, and that is still a real cut. Below about 1°, the kernel stops
  dividing the problem, which never ends at a touch, and proves a crossing or a
  touch from bounded distances. If it can do neither, it refuses.
- **Several tools are cut in one operation** where the caller has them, such as a
  hole pattern. The record marks which tool each piece belongs to.
- **Many holes in one face are handled by a second tree,** of the outlines inside
  that face. Without it, every new hole in a plate reads all the earlier ones.
- **Known facts are used, not found again.** A fillet already knows the curves where
  it meets its faces. They enter the record as claims to be proved.
- **No random nudging** to escape a hard case.
- **Prove the hard shapes first:** a cut across a cylinder's seam, through a
  sphere's pole, and across both seams of a torus. Flat parts would hide a wrong
  design for months.

**Wrong if:** any surface type needs its own splitter beyond a description of its
seams and poles.

### Fillets and direct edits

These are different constructions that share one way to extend faces and trim them
again: rolling-ball fillets, uneven chamfers, variable fillets, shells, offsets and
face moves. The new faces then go through the same engine as a cut.

- A constant-radius fillet stores its radius and the two faces it rolls on, so
  that it can be resized or removed later.
- ZCAD needs edits on finished parts: resize a fillet, move a face through its
  rounds, and read a hole or pocket on an imported part. They are designed in from
  the start, even though they are built later.

### Checking and measurement

- **Every result is checked before it is saved.** If the check fails, or cannot
  decide, the operation refuses. A [preview](#previews-while-dragging) is not a
  result and cannot be saved.
- **The check compares the result with both original bodies,** not only with itself.
  A block that has lost its inner cavity is still a perfectly good block. So the
  checker accounts for the material on both sides of every region of every original
  and result face, including missing parts of faces that survive. Each has to match
  what the operation asked for.
- **It does its own search, and trusts nothing it is given.** It may read a curve
  that the engine found, but only as a claim. It proves all the meetings together,
  with single touching points and shared areas. Each branch has to be covered exactly
  once, with the right ends, order and uses on both faces. It also proves that nothing
  was missed, even inside a claimed curve's error band. It never reads the engine's
  answers about inside and outside.
- **It does not do the same work twice.** Checking every face on every edit would
  make 400 holes in a plate cost about 166,000 face checks. So one proven point settles
  a whole connected region of the old surface that the edit stays clear of, but only if
  all of these hold:
  - Both original bodies have a complete proof, made from scratch or carried forward by
    these same rules. Nothing in the region has changed since, tolerances included.
  - The region is proved to be connected, also across its gaps, and clear of the other
    body and of every new face. A touch, a changed use or a doubtful connection needs a
    fresh check.
  - The trees of boxes used to prove this are themselves proved to cover their
    contents, with gaps and tolerances. Every branch that changed is proved again.
  - Every separate shell gets its own point, every face that vanished is accounted for,
    and separate pieces and cavities are counted again.
- **A region can be part of a face.** The untouched part of a plate's top joins all the
  earlier holes, so one point settles them together. Going by whole faces, each earlier
  hole would need its own point, which is 79,800 points over 400 holes.
- **A point only tells which side a region lies on.** Where new lines run through a
  face, the checker also proves which pieces they make, with seams and poles taken into
  account. Then it proves which piece each old outline belongs to, and how it winds. It
  does this again after faces are merged. A ring-shaped pocket around an old hole shows
  why. Its lines touch nothing, but the hole now belongs to a separate island.
- **This shortcut has to earn its place.** The argument is written out and attacked in
  stage 1. Until then, and always for imports and in the tests, every face is checked.
  If the two ever disagree, the shortcut is wrong.
- **The checker is tested with planted mistakes:** a dropped cavity, a missing face,
  one of two separate pieces left out, a face turned the wrong way, an edge that runs
  round a circle twice, an old hole given to the wrong piece, a box that does not
  cover its face, and a repeated tool that wrongly removes more material than a single
  cut. It has to reject each one.
- Volume, area, center and inertia return a value **and** an error bound.
- **Proofs are kept with the shapes they are about,** and dropped when the shape
  changes.
- The checker is not proof on its own. The tests also use independent points,
  closed formulas, and other programs that read STEP.

### STEP import

Four separate steps: read the file, work out what it means, measure how accurate
it is, then repair if allowed. Every repair is reported.

A face with two outlines both marked "outer" is accepted only when exactly one
reading makes sense. That one problem stops 147 of 640 test files in Remus.

### Meshing

Meshes are for display and export only. Neighboring faces use the same points
along a shared edge. After an edit, the changed faces are meshed again, and so is
any neighbor whose edge points changed. In the browser, meshing a whole part took
longer than a cut: 12 ms against 7 ms, at the median.

- **Two levels of detail:** coarse for dragging and first display, fine when idle.
  Edge points are fixed for each level, so each is closed on its own.
- **Only changed faces are sent,** in one buffer that is handed over, not copied.
  In Node, copying 50 MB took 129 ms and handing it over 0.4 ms.

## The session

### Bodies, undo and memory

- **Bodies are flat arrays with coedges.** A coedge is one use of an edge by one
  face, with its own trace on that face. A cylinder's seam is one edge used twice by
  the same face, so it needs two. This is in place from stage 1.
- **An operation prepares its changes privately.** Both input bodies stay readable
  until the result has passed its check. Only then are the changes put in place, all
  at once. A failed or cancelled operation is dropped, and so is a preview.
- **The log records each change both ways,** including what was created and deleted,
  so undo and redo both work. A change is as small as one outline added to a face.
  Saving the face's whole list of outlines each time would store 159,600 old
  entries over 400 holes in a plate, where the finished plate has 800.
- **An edit costs what it touches.** Remus copies the whole part for each cut, so
  400 holes in a plate use 85,005 face IDs for 406 faces, and about 218 MB.
- **Deleted slots are reused.** Each handle carries a version number, and slot and
  version share 32 bits. The split is chosen from measured counts.
- **A slot is reused only when nothing can still refer to it:** no undo or redo
  step, saved state, history record or cache. A new edit after an undo ends the old
  redo steps, and their handles stay dead.
- **Versions and other counters are kept apart from undo and only go up.** Undo, a
  new branch of edits or a restart never winds one back. A slot that runs out of
  versions is retired. If the slots run out, the kernel refuses.
- **An edit counts as done only once it is saved outside the worker,** with its
  counters. The saved copy is the page's own memory. The worker sends the changes in
  the same message as the result, so no handle can arrive without them. If the worker
  stops before that, the edit never happened. If it stops after, the edit is there on
  restart.
- **The page accepts a reply only from the current worker, for the current request and
  the current saved version.** Accepting it saves the changes and counters together, and
  only then may the worker build on them. A cancel, an undo or a restart makes any reply
  still on its way worthless. An older disk write never replaces a newer one.
- **The disk follows in the background.** Sending a small edit to the page took
  0.04 ms. Waiting for the disk took about 9 ms, in all three browsers. So a closed
  tab can lose the last moments, but a stopped worker loses nothing. The app says
  "saved" only when the disk has it.
- **Freed browser memory is not given back.** When a session passes a set size, the
  worker restarts from that saved copy. It holds the bodies, undo and redo steps,
  history, references and counters. The copy is one full save and a limited list of
  changes since. The page keeps the compiled kernel. With a 2.8 MB kernel, a new worker
  made its first cut within 4 to 9 ms, and putting back 50 MB added 50 to 90 ms.
- **Keeping the old body as well** is a request for a copy. ZCAD needs this for
  feature inputs. Whether two bodies should then share the parts they have in common
  is measured in stage 1.

**The memory test:** make 400 cuts with every undo step kept. Count all the bytes
the session holds, with undo and history, and compare them with the finished part in
a fresh kernel. Peak browser memory is reported beside it.

**Wrong if:** an old handle ever finds new geometry, version checks slow the cut
tests by more than 2%, or the memory test comes out above twice.

### Previews while dragging

- **A preview is not a body.** It returns the changed faces to draw, the faces to
  hide, and whether it was checked. It gives out no handle, no history and no saved
  record, so it cannot be saved by mistake.
- **Letting go starts again** from the real body and the last value, with the full
  operation and its check. Any preview still on its way is ignored.
- **Opening a drag prepares what does not depend on the dragged value.** This may
  never change an answer: each value gives the same result cold or prepared.
- **The newest value wins.** The page keeps one waiting value, not a queue.

### Changing an early feature

ZCAD replays every later feature. So the session starts from the model just before the
changed one, found through the undo log, and runs only what follows.

- **The replay runs on a private branch.** The old model and its undo and redo steps
  stay as they are until the whole replay has passed. A cancelled replay drops the
  branch.
- **The replay is one undo step.** Inside it, keep each feature's changes so the next
  edit can recover the model before any feature.
- **An unchanged feature is not run again** when its inputs are exactly the same as last
  time. Its earlier result and history are put back. Rule 10 makes that safe.
- **One call per feature,** so that a cancel or a new value can arrive in between. The
  changed feature is shown first. Until the replay is saved, what is shown is a preview.
- Reusing one step's change on a different body is left out for now. In
  [the best study](https://doi.org/10.1145/3829340.3842251), the median edit took 54%
  of the time, but 26% of edits became slower.

### History and references

Every operation returns what happened to **each face, edge and vertex**: kept,
changed, split, merged, new or deleted. Pieces of a split are told apart. Only the
operation knows this, so it cannot be added afterwards. Only what changed is
listed, and anything not listed was kept.

- A wrong reference is worse than none. When it is unclear, the kernel says so.
- **How each shape is divided into faces is a public promise,** because saved
  projects depend on it. It is written down in stage 1. Remus makes a ball from two
  faces, for example, so a different choice means converting saved projects.

### Refusals and cancelling

- A refusal has a stable code, the entities involved, and the limit that would
  work when there is one. "Radius too large, at most 3.2 mm on this edge" can be
  shown to a user.
- **Every call has a work limit,** counted in steps and never in time. A time limit
  would build a part on a laptop and refuse it on a phone.
- **Charge each request the steps its cold calculation would take.** A stored proof
  covering more than the request must not change that charge. Otherwise a second try
  could succeed where the first one refused, or the other way round. Each item has a fixed allowance,
  or items are counted in a fixed order. The work really done is recorded separately.
  Tests run warm and cold, just above and just below each limit.
- **Every long loop asks one shared "should I stop?" check,** at most 10 ms apart on
  the reference desktop. A page with shared memory can set it at any time. Without
  that, a message only arrives between calls, and the page stops a long call by
  replacing the worker. That is the last resort:
  [some versions of Safari](https://bugs.webkit.org/show_bug.cgi?id=289686) kept the
  old worker running.

## Speed

Every limit is a target, measured in the browser on the reference desktop. An edit is
timed through its check. Phone limits are set in stage 1, after the first measurement
on a real phone.

| What | Limit |
| --- | --- |
| A preview while dragging, from input to display | 95% within 50 ms, all within 100 ms. A simpler picture is shown before the time runs out, not after. |
| One cut on a real part, with its check. The same for one join. | Half within 8 ms, and 95% within 60 ms |
| The same edit, with the changed faces on screen and the changes sent | 95% within 100 ms |
| The same small hole in a part with 50 faces and with 50,000 | At most twice the time |
| The check on its own | Reported in milliseconds and as a share. At most a third of the operation, at the median. |
| Browser against native | At most 1.5 times |

- **Where these stand today:** half of Springrep's cuts in Chromium took up to 7 ms, and
  95% up to 53 ms. That includes the check it does itself, which was a little over 40%
  of the time, but no separate one. Joins and previews have not been timed.
- **Nothing is left out of a report.** Refusals, misses and dropped frames are counted,
  with the longest gap between two pictures.
- **Work is counted as well as timed:** pairs tried, curves traced and proved, faces
  and outlines read, and how often the cheap test could not decide. Counts are the
  same on every machine, so they can fail a pull request. Times cannot.
- **What gives speed, in order:** touch less, do nothing twice, use the cheap test
  first, and only then tune. Gains from touching less can be tenfold. Tuning a mature
  kernel gave [about 20%](https://github.com/Open-Cascade-SAS/OCCT/discussions/1415).
- **Boxes are kept in flat lists of their own, as 32-bit numbers rounded outward.**
  Testing them that way was 8 to 11 times faster than reading each face's box in turn.
- **Working memory is one block that is reused by each operation.**

**One set of arithmetic for every machine.** This is what rule 10 needs, and it is
also faster. The same 450 cuts were run native and in three browsers. The browsers
agreed with each other on every cut. Springrep's native build differed on 2 and
Remus's on 9.

- **The core brings its own sine, cosine and similar functions.** With the same ones in
  both builds, Springrep's 2 differences went away.
- **No fused multiply-add.** Browsers have no such instruction with a fixed result.
  Doing it in software took 2.5 to 6 times as long as the plain way to the same
  answer, and takes about 19% of Remus's cut time.
- **No separate code for browser and native** in anything that decides a result. Remus
  has about 350 such places. They are the likely cause of its 9 differences, which the
  shared functions did not remove. This was not tested.
- **Not allowed to reach a result:** relaxed SIMD, the order of a hash map, the bits of
  an invalid number, or a clock.
- A test runs the same cases on x86, Arm and WebAssembly, and compares every bit.

## Browser limits

| Limit | Proposed |
| --- | --- |
| All kernel files together: core, translators and their JavaScript | Under 25,000,000 bytes |
| The core file alone | About 10,000,000 bytes, with joins, cuts, fillets, face edits and display. Compressed, at most 3,000,000. |
| Any single file | Under 25 MiB, the hosting limit |
| Threads and hand-written SIMD | None at first. Threads can be added later, as below. |
| Calls | One per operation. One call describes a body, in place of many small questions. |

Remus is at 23.4 MB and grew by about 0.75 MB a week. The cause was one special
case after another. So a fix that adds a lot of code is treated as a sign that it
is in the wrong place, and every pull request reports its size.

- **It fits.** Springrep's cuts, checks, display and STEP import come to 3.0 MB. With
  fillets and STEP export it is 6.5 MB.
- **The core is built for speed. Size is saved by having less code.** Compiler settings
  that make the file 14% or 25% smaller made cuts 1.3 or 2 times slower.
- **The total is a ceiling, not a first download.** The translators load when needed.
- **Threads might gain about two times,** by the
  [one published figure](https://dev.opencascade.org/content/parallelizing-bops), which
  is from 2014. They also need page settings that can break the app
  around the kernel. So they wait, but the design keeps the door open: inputs are never
  changed during an operation, work is a list of separate items, results are joined in a
  fixed order, and IDs are given out last. A test runs the items in random order.
- **Hand-written SIMD** made spline points 1.2 to 1.3 times faster, which is not worth
  it yet.
- **Not chosen:** a graphics card has no 64-bit numbers, so it can only draw. A server
  would end the promise of a local kernel. C++ and Zig use the same compiler and run in
  the same engines.

The browser build exists from stage 1. Time to a first cut on a real phone, and
peak memory, are measured at every stage.

## The bar to beat

Measured on 2026-12-24 on 180 imported STEP parts from three collections, with the
same ten cuts in a row on each part. The browser rows use 45 of those parts.
[Springrep](https://github.com/springcraft-ai/springrep) 2.5.0 is the strongest
open kernel tried. Exact results only. Native builds, except where it says Chromium.

| | Springrep | Remus |
| --- | ---: | ---: |
| Parts with all ten cuts built | **170 of 180** | 19 of 180 |
| Cuts built, of 1,800 | 1,790 | 1,098 |
| Wrong solids found | 0 | 0 |
| Same cut on the same body, median | 2.1 ms | 11.7 ms |
| In Chromium: half of the built cuts within / 95% within | 7 / 53 ms | 12 / 173 ms |
| Files read as one valid solid, of 640 | 592 | 349 |
| In Chromium: plate with 400 holes, cut one at a time | 4.0 s | 0.3 s |
| The last 20 of those holes against the first 20 | About 17 times slower | About 25 times slower |

- **Why the Remus core is not carried over:** it refuses 39% of cuts in a row, and
  each cut leaves the part harder to cut again. The share built falls from 82% at
  the first cut to 42% at the tenth.
- **Neither kernel keeps an edit local.** Every hole in the plate is the same, but the
  time grows with the holes already there. Aventine has to beat both on this.
- **Before the switch, Aventine has to match the better number in each row,** on
  these parts and on parts it was never tuned on. The limits in the stages are
  steps on the way.
- **Other kernels are for comparing answers only.** Where two disagree, the right
  answer is worked out without either.

## What may be reused

| Reused | Why |
| --- | --- |
| Test parts, known answers and descriptions of past failures. Not the test code. | They are what a new kernel usually lacks. Some Remus tests contain copies of its old algorithms. |
| `remus-sketch` | It does not depend on the old core. |
| The designs for coedges ([RFC 0002](rfc-0002-coedge-architecture.md)) and references ([RFC 0003](rfc-0003-persistent-naming.md)) | Their rules fit this kernel. The code is new. |
| ZCAD's list of 229 kernel calls | It says what the kernel has to do. 22 of them are no longer needed. |

- **Everything on this list gets an origin check first,** with its source and
  license recorded. Nothing else moves over by default.
- **Published papers, file formats and textbooks are fine to use.** Source code of
  other kernels is not, even where its license would allow it.
- **Whoever writes core code, a person or an AI agent, does not open the source of
  another kernel or of the old Remus core for it.** Each pull request says what its
  method is based on.
- The rule for outside code in
  [`CONTRIBUTING.md`](../../CONTRIBUTING.md#license-and-sign-off) still applies: it
  needs its source, its license and the owner's own certification.
- Gears, threads and wraps are rebuilt on the new core in stage 5, or moved after
  an origin check.

## Stages

Every limit below is a proposal. All ten rules apply from stage 1 to whatever
exists by then.

| Stage | Work | Done when |
| --- | --- | --- |
| **0. Benchmark** | LupaBench, as its own project. | It catches wrong answers planted on purpose, gives the same verdict twice, and covers cuts, joins and STEP files. |
| **1. Foundations** | Numbers, exact checks, simple shapes and splines, body storage with coedges, undo and redo, the checker with its stored proofs and box trees, private branches, measurement, basic meshing, saving, and the browser package. The rule tests. The arithmetic rules, the work counters and a first phone measurement. | Simple solids measure right within their stated error. Random edits, undos, redos, restarts and old handles never give a wrong answer. The checker rejects every planted mistake, with and without its shortcut. The same cases give the same bits on x86, Arm and WebAssembly. |
| **2. Joins and cuts on simple shapes** | The engine, for flat faces, cylinders, cones, spheres and tori, with full history. | The three hard shapes work. All ten rules pass. In the browser, 20 cross-holes in a shaft take under 2 s and the 400-hole plate under 1.2 s, and the last hole takes at most twice as long as the first. The memory test passes. |
| **Checkpoint** | Compare with the best open kernels on the same cases. | The owner decides to go on, change course or stop. |
| **3. Real files** | STEP import and export, freeform faces, imported gaps. | At least 592 of the 640 files are read, and 170 of the 180 parts finish ten cuts, with no wrong solid. |
| **4. Fillets and edits** | Fillets, chamfers, shells, offsets, drafts, and edits on finished parts. | A fillet stays on its edge after an early dimension changes. No worse than Remus on any edit that ZCAD uses. |
| **5. Everything ZCAD needs** | The other calls and formats, and conversion of saved projects. | ZCAD's tests pass. Saved projects open, and every lost reference is reported. |
| **6. Switch** | ZCAD offers both kernels, with Aventine off at first. | The benchmark shows Aventine no worse on any group that ZCAD uses. Then `aventine/main` becomes `main`, and Remus moves to its own branch. |

A later stage may turn an earlier result into a refusal only when that result was
wrong. It is recorded, and the case goes on the work list.

### How the work is done

- **Fix the engine, not the case.** Each failure is shrunk to its simplest form. The
  fix has to help every case like it. No surface type gets its own special path.
- **Old and new are never mixed.** Aventine does not fall back to Remus.
- Pull requests target `aventine/main` and get the same checks as `main`. The merge
  queue, dependency scan and package publishing are set up for it before stage 6.
- `main` stays in use for ZCAD. It gets fixes for wrong answers, and new features go
  to Aventine.

## Risks

| Risk | What we do |
| --- | --- |
| The first 90% is quick and the rest is not. The rare cases, such as faces that almost touch, are most of the work. | Build the hard cases first. Stop at the checkpoint after stage 2 and look at the evidence. |
| It takes longer than building on a kernel that already works. | Accepted, in return for full control and a design that fits. The checkpoint is where this is looked at again. |
| It becomes a pile of special cases, as Remus did. | One engine, a size report on every change, and no path for a single surface type. |
| It is tuned to its own tests. | The benchmark keeps parts hidden, and other people's kernels run on the same cases. |
| Proving every curve and meeting costs too much time. In [a similar problem](https://arxiv.org/abs/2401.17973), a proved path took about 9 times as long as a plain one. | Trace first, prove once, keep the proof. Measured in stage 2, with a limit of 5 times the tracing. |
| The checker's shortcut lets a wrong result through. | The full check stays in the tests, beside it. No shortcut is used until its argument is written out and has survived the planted mistakes. |
| Saved ZCAD projects lose references. | Fix the face layout in stage 1. Try a few saved projects in stage 4, before converting any. |

## Open questions

| Question | Recommendation |
| --- | --- |
| The size fraction in the tolerance cap | One part in 10,000 of the part's diagonal. Final after stage 3 measures it with proven bounds, on files from more exporters. |
| Do two live bodies share the parts they have in common? | Measure at the end of stage 1, with 50 saved versions of the 400-hole plate, and decide before the engine is built on it. |
| One face or two for a ball, and where seams fall | Decide in stage 1, with a list of what each choice does to saved projects. |
| Does 25 MB include the translators and their JavaScript? | Yes. |

## How this was measured

- **Ten-cut parts:** drawn at random from the 344 files that both kernels read as
  one valid solid with matching volume. The cuts were along the axes, with no
  unions, fillets or shared faces, and about 15% of the tools missed the part.
- **Checking the cuts:** about 1.2 million rays per cut through a mesh of the
  original part, with the tools subtracted by formula. This uses neither kernel's
  booleans or volumes. It could miss an error under about one part in 100,000 of
  the volume. One Springrep body could not be meshed.
- **In the browser:** Chromium 156, Firefox 157 and the Linux build of WebKit 27.2, on
  one desktop. No phone and no real Safari yet. Both kernels were built the same way,
  for speed. The 450 cuts are ten on each of 45 of the parts. Springrep built 448 and
  Remus 272, so their times do not cover the same cuts. Against its own native build,
  Springrep took 1.3 to 1.4 times as long, and Remus 2.0 to 2.3 times.
- **Shares of the time** are from a profile of 15 of those parts in Node.
- **Same answers:** compared by the number of faces after each cut. With shared
  functions, 3 of 90 display meshes still differed from the browser in both kernels, for
  a reason not found.
- **400-hole plate:** one hole at a time through a plain plate, with no display. The IDs
  and memory are from the committed v2026.3.59 package of Remus.
- **Gaps in STEP files:** 1,179 parts with 259,429 edges, one exporter.
- **ZCAD's calls:** read from its source.
- The part collections are private. Only totals are given here.
