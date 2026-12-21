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
| `replay` | Builds a `lupabench.history/1` history: each extrude feature's profiles (lines, arcs, circles) become planar faces, extruded along the sketch normal, united, and combined with the body so far by exact-only booleans (`new`/`join` fuse, `cut`, `intersect`); then measures the body |
| `reference` | Reads STEP files with `remus_io::step::reader::read_step` and measures their solids together |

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
requested deflection; its box from its edges (exact for lines, circles and
ellipses, 512 samples per other curve); faces by surface kind;
`remus_check::validate`; and a display mesh from `tessellate_solid`. Face,
edge and vertex counts count each entity once.

Refusals name their stage: `profile`, `extrude`,
`boolean:fuse-profiles` (the profiles of one feature), `boolean:fuse-new`
(a new body with the body so far), `boolean:fuse`, `boolean:cut`,
`boolean:intersect`, `import`, `measure:*`. A sketch loop is built only as
written: segments that do not meet within the sketch tolerance (1e-7 mm),
an arc whose ends are not on one circle, or an arc of nearly a full turn
whose ends coincide are refused at `profile`. A replay with a well-formed
envelope whose history uses a `type` the adapter does not know (`revolve`,
`fillet`, a spline segment) is `unsupported`, naming the type; a malformed
request is an `error` whatever types it names.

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
