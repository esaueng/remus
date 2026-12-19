# Imported feature editing ledger

Phase 0 of the [imported feature editing plan](../../docs/roadmap/imported-feature-editing.md).
The tool measures what can be edited on a STEP body that arrives with no
history, keeps the result as a ledger, and gates the nightly run against a
committed baseline so that nothing editable today stops being editable.

Tier: native. It links the kernel crates directly and ships nothing to the
browser.

```bash
cargo build -p remus-import-qualify --profile ci-test
Q=target/ci-test/remus-import-qualify

$Q run --output /tmp/iq --jobs 4 --baseline tools/import-qualify/baseline/ledger.json
$Q list                                   # every job
$Q job --job feature:through-slot         # one job in-process, rows as JSON
$Q job --job corpus:pipe-tee.step
$Q baseline --ledger /tmp/iq/ledger.json --output tools/import-qualify/baseline/ledger.json
$Q gate --ledger /tmp/iq/ledger.json --baseline tools/import-qualify/baseline/ledger.json
```

`run` writes `ledger.json` (every row) and `ledger.md` (summary tables, the
feature matrix, corpus refusal classes, and the latency of every edit that
built). Each job runs in its own worker subprocess under `--timeout-ms`
(default 600 s). `--only SUBSTRING` keeps the jobs whose name contains it
(`corpus:<file>` or `feature:<case>`, never a step), and gates only those
jobs' keys; a filter that selects no job is an error.

## Jobs

**`corpus:<file>`**: every `*.step` file in `crates/io/tests/data`, read
with no history. Rows, keyed `corpus/<file>/...`:

| Key | Succeeds when |
| --- | --- |
| `import` | the file reads |
| `s<i>/validate` | imported solid `i` passes strict validation (the operations validator and the check crate's, as every result here) (`invalid` otherwise: every edit on a source that fails it fails validation too) |
| `s<i>/f<j>/recognize` | face `j` of solid `i` (in `solid_faces` order) is a member of a recognized blend group; faces recognition calls plain get no row |
| `s<i>/f<j>/elementary` | the NURBS face reads as a plane, cylinder, cone, sphere or torus at `1e-6` |
| `s<i>/g<k>/remove` | the blend group whose smallest member face is `k` is removed to its sharp form and the result validates |
| `s<i>/g<k>/resize` | the group's first band is resized to 0.8 of its radius and the result validates |
| `s<i>/x<k>/delete` | the heuristic feature (hole, pocket, chamfer of `recognize_features`) whose smallest face is `k` is deleted by `defeature` and the result validates |
| `s<i>/x<k>/delete_faces`, `s<i>/g<k>/delete_faces` | the same feature, or the recognized blend group, is deleted by `delete_faces` on a copy normalized to elementary carriers where the normalization accepts it, and the result validates; the detail names the copy, the route that built the result and, on the closure route, the independent witness's verdict |

A corpus file has no twin, so a corpus result is `built` (valid), `invalid`
or `refused`. The one exception is a `delete_faces` result built by the
closure whose independent witness agreed: the witness is that row's twin,
so the row is `pass`.

**`feature:<case>`**: a feature built natively, written to STEP and read
back, its faces selected by region, then deleted by `defeature`,
`remove_blends`, blend-group removal and `delete_faces` (whose detail names
the route that built the result and, on the closure route, the independent
witness's verdict), and edited at one dimension
(`resize_cylindrical_face`, `move_faces` or `resize_blend`). Each result is
compared with the volume of the same part built fresh: without the feature
for a delete, at the new dimension for an edit. Within `1e-6` relative it is
`pass`; off it, with a valid body, `wrong`. A valid result whose fresh
twin fails to build is `inconclusive`, since its volume went unchecked. The two pipe-tee cases fillet the
outer seam of `pipe-tee.step`; the R10 case reads
`pipe-tee-10-mm-fillet.step`, a tee filleted at R10 in an OpenZCAD session
and exported through Remus.

## Gate

The gate fails on a run with no rows, a baseline key missing from the run
(a timeout or a crash loses a whole job's keys), any `worker` row (a worker
that crashed or timed out, also on a job the baseline does not know), a key
that succeeded and no longer does (a `pass` that is now only `built` or
`inconclusive` counts), and a `wrong` or `invalid` result where the baseline
had none. Keys that now
succeed are listed as improvements; refresh the baseline with `baseline`
when a change makes them.

## Findings

From the first baseline, on main at `deb8cc1d8`. All 47 jobs run in
under 3 s on four workers. No edit result is `wrong` or `invalid`.

**15 of the 46 importable fixtures fail strict validation as imported**, so
no edit on them can pass its own postcondition:

| Defect | Files |
| --- | --- |
| Shared edges with inconsistent face orientations | the three lip-fuse lips, both multicavity cavities, both scoop cavities, `oring_nested_holes.step` (which also fails nesting parity on two planar faces) |
| No SameParameter proof for a pcurve the check crate's validator reads (a NURBS pcurve on a plane or cone for a circle edge, a line pcurve on a cone for a circle edge) | `openzcad_e_analytic_fillet_plate.step`, `periodic_bspline_cap_cylinder.step`, `remus_2026_3_2_cone_spline_rim.step`, both `iso_cone_*_nappe.step` |
| A shell in many connected components | `scoop_scoop_0.step`, `wallcut_tool_0.step` |

The operations validator passes the plate and the cones, because it skips
uses whose proof is unavailable. Blend-group removal checks its result with
the check crate's validator (`blend_cluster/remove.rs`, `postconditions`),
which does not skip them. Two refusals the plan listed as unread are these
inherited defects, not removal bugs:

- **Analytic fillet plate** (4 groups, none removable): its bottom face
  keeps three of its four corner arcs with imported NURBS pcurves. The
  source already fails the check crate's validator on those uses, and so
  does every sharp restoration.
- **O-ring bands** (8 groups, none removable): the source has 20 shared
  edges with inconsistent orientations, and the restoration inherits them.

The other two unread refusals:

- **Chamfer resize.** `resize_blend` handles only torus, cylinder and
  sphere bands. Its blend-group fallback, `band_group_on`
  (`blend_cluster/edit.rs`), declines any member that is not a `Band`, so a
  `ChamferBand` never reaches the group route, although group removal and
  re-chamfering both handle chamfers. This holds on the straight-edge and
  hole-rim chamfers of the matrix and on the hammer holder's cone chamfers.
- **Chamfer on an inner wire.** The planar `chamfer` only re-trims outer
  boundaries. `chamfer_v2` (the walking engine) builds the hole-rim chamfer,
  which then deletes through `defeature` and group removal. Its resize is
  refused as above.

**Latency.** Medians of the edits that built are under 10 ms. The slowest
are deletes of pockets on the 160-face hammer holder (up to 401 ms), a
blend-group resize on the filleted Gentle Gecko (378 ms) and the hammer
holder's chamfer removals (267 ms), measured with four workers sharing the
machine. These are above the plan's 200 ms preview budget.
