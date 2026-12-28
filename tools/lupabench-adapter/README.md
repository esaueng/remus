# remus-lupabench-adapter

The Remus adapter for **lupabench**, a kernel-neutral real-part
qualification suite (a separate, private Apache-2.0 repository,
`esaueng/lupabench`). lupabench replays real CAD feature histories in a
kernel and judges each result against the B-rep the reference kernel built.
It talks to a kernel only through an adapter process speaking the
`lupabench/1` protocol: JSON requests on stdin, one line each, and one line on
stdout for each answer.

This crate is that adapter. Remus does not depend on lupabench: the adapter
keeps its own copy of the protocol types (`src/protocol.rs`), written from
lupabench's `docs/protocol.md`.

| Request | What Remus does |
|---|---|
| `hello` | Names the kernel, its capabilities and the requests of a job that it answers |
| `replay` | Builds a `lupabench.history/1`, `/2` or `/3` history: each extrude or revolve feature's profiles (lines, arcs, circles) become planar faces, swept along the sketch normal or about the axis, united, and combined with the body so far by exact-only booleans (`new`/`join` fuse, `cut`, `intersect`); each fillet or chamfer changes the edges it names in one step; patterns, mirrors, shells and edits by faces follow below; then measures the body |
| `reference` | Reads STEP files with `remus_io::step::reader::read_step` and measures their solids together |
| `open`, `edit`, `measure`, `export`, `cancel` | A [job](#jobs) |

## Version 2 features

- **Revolve** turns the sketch to the start angle and calls
  `remus_operations::revolve::revolve` from there.
- **Edges** are named by geometry (`src/select.rs`), read as the format
  describes the body and not as Remus stores it: adjoining faces on one
  surface count as one face (when the surface of one of them holds them all
  to 1e-6 mm), and adjoining edges between the same two faces as one edge.
  Only edges more than 0.1 rad from smooth can be named. A selector that
  names nothing, or that another kernel could read differently, is refused.
  So is any selector on a body where a short piece lies on each of two walls
  that are not on each other, since the format does not say which of them it
  belongs to. And so is any selector on a body whose box, as the adapter
  reports it, reaches more than 1 km from the origin along an axis: much
  farther out, rounding makes a flat wall and a slightly bent one the same.
- **`parallel`** takes an edge that Remus keeps in straight pieces to run
  from end to end when they all lie on that line to 1e-6 mm. When they do
  not, the edge is named if every piece runs along the direction, passed
  over if neither a piece nor that line does, and otherwise the selector is
  refused.
- **At a limit**, a part that differs from one of these limits by no more
  than double-precision rounding can fall on either side of it. In a tilted
  sketch frame the same part can then be read differently when its outline is
  written from another start or the other way round, since Remus rounds the
  direction of a wall differently.
- **Fillet** calls `fillet_cascade`. Where two runs meet beside an edge that
  stays sharp, the format has both run on until they meet, so
  `fillet_mitered` is called instead. A fillet that Remus would run on past
  a turn that ends it (Remus follows turns of up to about 10 degrees, the
  format up to 0.1 rad) is refused.
- **Chamfer** calls `chamfer_v2` with the same distance on both faces.

A blend that leaves any named edge undone is refused.

## Version 3 features

`draft`, `sweep`, `loft`, `extrude_to_face` and `unequal_chamfer` are not
replayed yet, and are `unsupported`.

- **Patterns and mirrors** (`src/copies.rs`) carry each copied feature out
  again on the body so far: the finished tool bodies are moved, not drawn
  again, and a blend goes along by the points that name its edges. A blend
  whose edges are named in another way cannot be copied. Tools that are all
  cut out go to `compound_cut` together, up to 64 at a time, and one by one
  when Remus refuses that. A copy of the whole body is united with it.
- **Shell** calls `shell_op::shell`.
- **Faces** are named by geometry like edges: adjoining faces on one surface
  are one, and a point names the face it lies on to 1e-6 mm. A point on an
  edge, or on two faces, is refused.
- **`move_faces`** is `edit_feature` with `Move` when the faces are all of a
  hole, a boss or a pocket. What the vector goes along the axis matters only
  to a floor or a top, which moves first. Other planes go along their normals
  by `push_pull::move_faces` or `move_faces_multi`, and anything else by
  `move_faces_rigid`. A chamfer beside a moved plane keeps its own plane
  (`AmbiguousRimResolution::TreatAsDraft`), as the format asks.
- **`delete_faces`** calls `delete_faces::delete_faces` with the named faces
  and the rounds beside them.
- **`resize_hole`** calls `push_pull::resize_cylindrical_face`,
  **`resize_fillet`** `resize_blend_with_quality`, and **`resize_chamfer`**
  `edit_feature`. Remus reads no chamfer with a hole in it, and neither of
  two that lie side by side. A flat one like that is resized by moving its
  plane.
- **Rounds that meet at a corner** are one feature to Remus, and several to
  the format. `resize_blend_with_quality` gives them all the new radius, so
  when only some are named the adapter calls `resize_band_through_group`.
  Neither keeps a corner where two rounds run on until they meet beside a
  sharp edge: Remus puts a ball there. That is another part, so the adapter
  refuses to resize a round with such a corner.

Several features are edited one after another. A face still to come is found
again in the new body by its surface and its place on it.

## Jobs

In a job (`src/job.rs`) the process keeps a part and changes it step by step.
`open` takes a history or STEP files, `edit` carries out features on the part,
`measure` measures it as `replay` does, and `export` writes a STEP file with
`write_step`, a solid for each piece. Every request works on a copy of the
topology, which takes its place only when all went well, so a refused or
cancelled request leaves the part as it was. An edit first makes one body of
the solids of a file. It is refused where Remus finds material that two of
them share, so an overlap of less than the 1e-7 mm within which Remus takes
two points for one counts as touching.

`cancel` arrives while Remus works. A thread reads the requests, and sets the
`CancellationToken` of the one before it. The adapter looks at the token
between steps and hands it to the exact booleans and the fillets. Other
operations end first. An intersection gets no token, because Remus then skips
its own test for bodies that lie apart.

**Files of other kernels.** A STEP file can say for each edge where it runs on
the surface of a face (a `PCURVE`). Other kernels write most of these as
splines, also for a straight edge on a plane, and Remus has no proof that such
a curve follows its edge: it then calls the body invalid and refuses to edit
it. So after reading a file, the adapter drops the curves of a face when Remus
cannot prove one of them and all lie within 1e-4 mm of their edges. Between
two knots a curve is a polynomial, so its distance at a few points per degree
bounds that along the whole piece (`places` in `src/job.rs`). Remus works the
curves out itself where there are none. When one strays further, or the
adapter cannot tell, as on a spline surface or where a curve jumps, all stay,
and the validators report the body.

## Measuring

Each solid is first validated whole by `remus_operations::validate`, the
validator that reads how the pieces of one shell lie against each other
(overlapping, nested, or meeting face to face), and is then split into its
lumps: an exact boolean whose result falls apart returns one solid whose
outer shell holds every piece, which `remus_check::validate` reads as
invalid although each piece is sound, so each piece (faces joined through
shared edges or vertices, so a body pinched at a point stays one piece) is
measured as its own solid, with the cavities inside it, and the results
summed, as the protocol sums a multi-body part. A cavity belongs to a piece
when every vertex and edge midpoint of it lies strictly inside that piece
and no other; a solid with a cavity no one piece holds is measured whole and
reported invalid. A body with no material is refused at the stage that
emptied it, since the protocol has no empty body, and a number that is not
finite is never written.

Each lump is measured with `solid_volume` and `solid_surface_area` at the
requested deflection; its box from its edges and the faces that bulge past
them (exact for all but splines, whose extremes are searched for); faces by
surface kind; `remus_check::validate`; and a display mesh from
`tessellate_solid`. Face, edge and vertex counts count each entity once.

## Refusals

Refusals name their stage: `profile`, `extrude`, `revolve`,
`boolean:fuse-profiles` (the profiles of one feature), `boolean:fuse-new`
(a new body with the body so far), `boolean:fuse`, `boolean:cut`,
`boolean:intersect`, `select` (the edges of a blend or the faces of an edit),
the type of any other feature, `import`, `export`, `measure:*`.

`by` says who refused: `kernel` when Remus was asked and answered with an
error, `adapter` when the adapter did not ask, because the request names
nothing, names too much or asks for something that Remus has no operation for.
The reason of a refused boolean also names what stopped the exact engine.

A sketch loop is built only as written: segments that do not meet within the
sketch tolerance (1e-7 mm), an arc whose ends are not on one circle, or an
arc of nearly a full turn whose ends coincide are refused at `profile`.

A replay with a well-formed envelope whose history uses a `type` the adapter
does not know (`sweep`, a spline segment, a new selector) is
`unsupported`, naming the type, wherever in the history it stands. A version 2
feature in a `lupabench.history/1` history is such a type, and a version 3
feature in an older one. A malformed request is an `error` whatever types it
names.

## Running

```sh
cargo build --release -p remus-lupabench-adapter
# in a lupabench checkout:
lupabench run --corpus <DeepCAD cad_json> \
  --adapter <remus>/target/release/remus-lupabench-adapter \
  --count 1000 --seed 1 --jobs 4 --output <results dir>
```

The feature `step`, on by default, reads and writes STEP files. Without it the
browser build is smaller:

```sh
cargo build --release --target wasm32-wasip1 -p remus-lupabench-adapter \
  --no-default-features --features remus-math/wasm-fused-arithmetic
```

A build for `wasm32` answers line by line, has no `cancel`, and refuses the one
fillet that `fillet_mitered` makes, which Remus does not build there.

Corpora, results and repro bundles hold third-party dataset content and are
never committed here. The adapter's tests use synthetic histories written
for them.

## CI

Not yet wired: a nightly job needs read access to the private lupabench
repository and a cached DeepCAD download. The planned job builds this
adapter and lupabench, runs a fixed seed's dev-split sample, and gates it
against a baseline of case ids and verdicts (no dataset content).
