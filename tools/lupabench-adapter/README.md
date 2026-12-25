# remus-lupabench-adapter

The Remus adapter for **lupabench**, a kernel-neutral real-part
qualification suite (a separate, private Apache-2.0 repository,
`esaueng/lupabench`). lupabench replays real CAD feature histories in a
kernel and judges each result against the B-rep the reference kernel built.
It talks to a kernel only through an adapter process speaking the
`lupabench/1` protocol: one JSON request on stdin, one JSON response on
stdout.

This crate is that adapter. Remus does not depend on lupabench: the adapter
keeps its own copy of the protocol types (`src/protocol.rs`), written from
lupabench's `docs/protocol.md`.

| Request | What Remus does |
|---|---|
| `hello` | Names the kernel and its capabilities |
| `replay` | Builds a `lupabench.history/1` or `/2` history: each extrude or revolve feature's profiles (lines, arcs, circles) become planar faces, swept along the sketch normal or about the axis, united, and combined with the body so far by exact-only booleans (`new`/`join` fuse, `cut`, `intersect`); each fillet or chamfer changes the edges it names in one step; then measures the body |
| `reference` | Reads STEP files with `remus_io::step::reader::read_step` and measures their solids together |

## Version 2 features

- **Revolve** turns the sketch to the start angle and calls
  `remus_operations::revolve::revolve_with_options` from there, with
  `AxisCorners::Shared`: a corner of the profile on the axis stays one vertex.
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
`boolean:intersect`, `select` (the edges of a blend), `fillet`, `chamfer`,
`import`, `measure:*`.

A sketch loop is built only as written: segments that do not meet within the
sketch tolerance (1e-7 mm), an arc whose ends are not on one circle, or an
arc of nearly a full turn whose ends coincide are refused at `profile`.

A replay with a well-formed envelope whose history uses a `type` the adapter
does not know (`shell`, a spline segment, a new edge selector) is
`unsupported`, naming the type, wherever in the history it stands. A version 2
feature in a `lupabench.history/1` history is such a type. A malformed request
is an `error` whatever types it names.

## Running

```sh
cargo build --release -p remus-lupabench-adapter
# in a lupabench checkout:
lupabench run --corpus <DeepCAD cad_json> \
  --adapter <remus>/target/release/remus-lupabench-adapter \
  --count 1000 --seed 1 --jobs 4 --output <results dir>
```

Corpora, results and repro bundles hold third-party dataset content and are
never committed here. The adapter's tests use synthetic histories written
for them.

## CI

Not yet wired: a nightly job needs read access to the private lupabench
repository and a cached DeepCAD download. The planned job builds this
adapter and lupabench, runs a fixed seed's dev-split sample, and gates it
against a baseline of case ids and verdicts (no dataset content).
