# Blend qualification

Phase 1 of the [blend capability program](../../docs/roadmap/blend-capability-program.md).
The tool generates parts from seeded recipes, selects edges on them, applies
a fillet or an equal-setback chamfer over a ladder of sizes through the same
route the wasm bindings use, and judges the result against its own input:
no rebuilt twin, only checks that hold for every correct blend. It keeps a
ledger by refusal class that the nightly workflow gates against a committed
baseline.

Tier: native. It links the kernel crates directly and ships nothing to the
browser.

```bash
cargo build -p remus-blend-qualify --profile ci-test
B=target/ci-test/remus-blend-qualify

$B run --family block-boss --seeds 0..1000 --output /tmp/bq --jobs 8 \
  --baseline tools/blend-qualify/baseline/block-boss.json
$B recipe --family pipe-tee --seed 16 --case 0 > recipe.json  # one recipe
$B case --recipe recipe.json                                  # evaluate it in-process
$B case --family pipe-tee --seed 16 --case 0                  # the same, generated
$B baseline --ledger /tmp/bq/ledger.json --output tools/blend-qualify/baseline/block-boss.json
$B gate --ledger /tmp/bq/ledger.json --baseline tools/blend-qualify/baseline/block-boss.json
```

`run` writes `cases.jsonl` (one row per case, recipe included),
`ledger.json`, `ledger.md` and `repros/`. Each case runs in its own worker
subprocess under `--timeout-ms` (default 60 s); a timed-out or crashed case
is `inconclusive` with the phase it stopped in. A case that runs out of time
gets one retry at three times the budget first, so a slower runner does not
turn a finished case into a timeout.

## Recipes

A recipe is JSON and is reproducible from `(family, seed, case)`: the part,
the operation, the selection and the size. The six cases of a seed share
everything but the size, which climbs a ladder of `0.04, 0.08, 0.15, 0.3,
0.5, 0.8` times the part's scale, quantized to 1/32.

**`block-boss`** draws the part exactly as `tools/edit-qualify` does: a block
standing on `z = 0` and a vertical boss whose axis lies near a block corner,
inside or outside the footprint, with a top above or below the block's. The
scale is the smallest of the boss radius, the block's smaller side and the
boss height.

**`pipe-tee`** is the fitting `crates/io/tests/fillet_pipe_tee_runout.rs`
covers (#2429): a run cylinder along x and a branch cylinder up z from the
run's axis, fused, with equal outer diameters 45 % of the time and the branch
0.35–0.85 of the run otherwise. Sixty percent carry through bores at a wall
of 0.12–0.35 branch radii (at least 0.5): the run bore cut through, then the
branch bore cut from the run's axis up. A part away from the origin is
translated after it is built. The scale is the branch radius on the outer
seam; on the bore seam it is the smaller of 2.5 walls and the branch bore's
radius. The tee is not face-unified after its booleans, as in the regression
tests (see *Findings* below).

**`block-boss-step`** and **`pipe-tee-step`** draw their base family's
recipes for a seed, then write the built part to STEP and read it back before
it is measured, selected and blended. The blend then meets an imported body
with no construction history, as a part from another CAD system would arrive
(the first phase of
[imported feature editing](../../docs/roadmap/imported-feature-editing.md)).
A part that does not come back from STEP sound (written, read back, valid and
watertight) is a `gap` with refusal kind `import` (code `step_round_trip` or
`step_import_unverified`); the blend never runs.

Their first runs (block-boss-step seeds 0..1000, pipe-tee-step 0..300) brought
every part back from STEP sound. On the imported tee, three bore-seam fillets
were `wrong`: the reader reverses the seam's NURBS edges, the closed walk
started at the other split vertex, and the bore's rebuilt seam line cut
across it (fixed in #2506; the baselines are written with that fix). On the
block-and-boss part, imported and native bodies pass about as often (1670
and 1769 of 6000), but 724 cases change verdict. Of the 337 that flip
between `pass` and `gap` (194 one way, 143 the other), 269 are a `trimming
failure` the blend meets on one body and not the other: the trimmer depends
on the order and orientation of the edges it is handed, which a STEP round
trip changes.

Operations: `fillet` (65 % of tees, 60 % of block-boss parts) and `chamfer`
with equal setbacks.

| Selection | Block-boss | Pipe tee |
| --- | --- | --- |
| `one_edge` | one sharp edge anywhere, picked by the recipe's `pick` among the sorted candidates | one edge of the outer or bore seam |
| `tangent_chain` | a run of edges joined G1 (within 1e-3 rad), grown from a picked seed | the same, on one seam |
| `all_seams` | every edge where the boss wall meets the block (sides, and the top when the boss stands taller) | every edge of the outer seam, or of the bore seam |
| `feature` | every edge of the boss wall, or of the block top | every edge of the branch's outer wall, or of its bore |

## Routes

The blend runs exactly as the wasm bindings run it:

- **Fillet** (`fillet_solid`): `filter_filletable_edges` (an empty result is
  an `invalid_input` refusal), then `blend_ops::fillet_cascade`. A result with
  any failed edge is a partial blend.
- **Chamfer** (`chamfer_solid`): `planar_chamfer_with_origins` on a snapshot,
  kept only if its shell is closed; otherwise the arena is restored and
  `chamfer_v2` runs with equal distances, also kept only if closed.

The walking fillet rounds whole G1 ridgelines, not just the named edges
(`crates/blend/src/fillet_builder.rs` expands each seed through
`g1_chain::g1_chains`). The oracle applies the same expansion and judges the
fillet over the ridgeline, recording the edge count as `zone_edges`. The
chamfer route chamfers exactly the selection: `chamfer_v2` refuses a
selection that ends inside a tangent chain
(`chamfer-tangent-chain-required`), so the oracle holds a built chamfer to
leaving the chain's unselected edges in place (check 2 below).

## Verdicts

| Verdict | Meaning |
| --- | --- |
| `pass` | The blend built and every check agrees. |
| `limit` | The route refused with a refusal typed `limit` (`refusal_kind().code()`). |
| `gap` | The route refused with any other kind: `unproven`, `unsupported`, `invalid_input`. |
| `wrong` | The route returned a body a check decisively rejects, returned a partial blend, or refused after changing its input. P0. |
| `inconclusive` | A check was undecided, the result mesh is open, or the worker timed out or crashed. |
| `skipped` | The part could not be built or did not verify (validation errors or an open input mesh), or the selection found nothing. Not a blend verdict. |

A refused case is also checked for damage to its input. Every entity
reachable from the input solid is compared with an untouched copy of the
arena, by handle and by its full debug text: the solid, its shells, their
faces, each face's wires, loops and coedges (with their pcurves and
periodic winding), and every edge and vertex (geometry, tolerances,
orientation). An input that no longer reads after the refusal (deleted or
broken) is damaged. Entities the refusal allocated and left unreachable do not
count: many refusals leave such slots behind, and the input is what must
not change. A refusal that leaves the input changed in any way, a
translation or a replaced pcurve included, is `wrong`
(`refusal_changed_input`).

## Oracle

Every comparison is three-way, as in `tools/edit-qualify`: a quantity
*agrees* when it is within what the measurement resolves, *differs* when it
exceeds a provable bound on measurement error, and is undecided in between.
Only a decided difference (or an invalid result) is `wrong`; an undecided
one is `inconclusive`, never `pass`.

**Measurement.** Both bodies are meshed at a deflection of 1e-4 of the part
diagonal. A result must pass `validate_solid` (`result_invalid`) and mesh
closed and manifold (an open mesh is `inconclusive`, `result_mesh_open`).
Volumes come from `solid_volume` at that deflection.

**Analysis of the selection**, before the blend:

- *Convexity.* At seven stations of each edge (0.1 to 0.9 of its length)
  the oracle reads the exact dihedral sign `(n_A × n_B) · t`, from the
  faces' outward normals and the edge's tangent oriented as face A's loop
  runs along it (a loop winds about its surface's normal, so a reversed
  face's runs the other way). Positive is convex, negative concave. The
  tangent is the curve's exact derivative, never a unit fallback; a
  station whose derivative is slower than 1e-3 of the edge's length per
  parameter span, or runs more than about 8° off the chord through the
  station (a stationary parameter), has no direction. A station with no
  direction, a station whose sine is within 1e-4 of zero (faces near
  tangent), and an edge the two faces do not each use once in opposite
  senses are mixed; so is a selection whose stations disagree. No probes: a probe's step can pass a nearby wall and read the
  wrong side. Each station keeps its own label for the checks below.
- *Reach.* At seven points of each edge, the wedge angle θ between the faces
  gives the setback (`r·cot(θ/2)` for a fillet, the chamfer distance
  otherwise) and the depth the blend cuts into the corner
  (`r(1/sin(θ/2) − 1)` for a fillet, `d·cos(θ/2)` for a chamfer).
- *Zone.* The zone is every point within `ρ = 2 × max(size, largest
  setback) + 4 deflections` of the edges, measured to 256-segment polylines
  of each edge plus a bound on their chord sag.

**Checks on a built result:**

1. *No selected edge is left sharp.* Corner points whose blend depth is
   decisively measurable (over ten times the decided band plus mesh slack,
   and over 5 % of the size) must leave the result's surface. An edge whose
   every such point still lies on the result is `edge_left_sharp`. An edge
   is blended only where every such point is proven off the result. A point
   no surface reading places (a result with walked or NURBS carriers has no
   certified lower bound) is off it where both material classifiers agree
   it lies strictly on the side a correct blend leaves it (air beside a
   convex edge, material beside a concave one), clear of the result's mesh.
   A point proven off the result is blended only on that side: where both
   classifiers place it on the opposite side (material taken beside a
   concave edge, or added beside a convex one) the case is
   `blend_wrong_side` (`stations_wrong_side` counts them), and where they
   do not agree, or the station's convexity is mixed, it is undecided. Any
   other edge (some points on and some off, any undecided, or none deep
   enough to sample) is `undecided: edge_sharpness`; the checks count the
   unsampled edges apart (`edges_unsampled`). A station's mesh reading is
   taken half a clearance off it when the station's own parity is
   ambiguous (it lies in the planes beside it); the mesh is farther than
   the clearance, so the parity is the same.

   *Sharp spans between stations* (`sharp_spans`). Every result edge whose
   quarter, half and three-quarter points lie on a selected edge is
   checked, whatever the stations say. A point lies on the selected edge
   only where it is within the agreement band of it and projects strictly
   inside it, more than the agreement band from either end: an unchanged
   continuation on the same line or circle, just past the selected end, is
   not on it. A point beside the edge or past an end by more than the band
   is off it; one within the band of an end is neither, and leaves the span
   undecided, never sharp. On a line the projection is exact; on a circle
   so are the distance to the circle and the angle along the arc. Another
   curve is never certified on, and counts as off only beyond four times
   its polyline's chord sag. Where a correct blend there cuts
   deeper than the stations' floor, a result edge on the selected edge,
   longer than a deflection, whose two faces carry the input's two normals
   (within the tangent angle) is a sharp span, and the case is
   `edge_left_sharp`. A correct blend leaves no edge there. Any other such
   edge (not certified on, shorter, or with other normals) leaves the case
   `undecided: edge_sharpness` (`sharp_spans_undecided`). Where the blend
   cuts shallow (run-outs, the ends of an open chain) a short stub may be
   correct, and the check passes it over.
2. *The blend's cross-section, where it is exact* (`profile`). On a straight
   edge between two planes, or a circle where a plane square to a coaxial
   cylinder meets it, the blend's section in the plane normal to the edge is
   known exactly. For a fillet it is the arc of radius r tangent to both
   faces; for a chamfer, the chord between the points d back along each
   face. Three points of that section must lie on the result, at each of
   seven stations along the edge whose convexity is decided (the section
   lies on that station's side) and whose section no other edge comes
   within 1.5 setbacks of. This tells a chamfer from a fillet of the same area. An
   edge with an exact section where every station is too near another edge
   (a short edge between end caps) leaves the case undecided
   (`profile_unsampled`): its closed-form volume alone cannot tell the two
   apart.

   *Unselected continuations* (`unselected_edge_blended`): the chamfer
   route must leave in place the edges continuing the selection's G1 chain,
   so seven interior points of each must still lie on the result.
3. *Volume sign.* A convex selection must lose material and a concave one
   gain it (`volume_sign`). Mixed selections have no sign check.
4. *Closed form,* where it is exact (`volume_closed_form`):
   - `line_between_planes`: one straight convex edge between two planes,
     each end on a third plane square to the edge, the faces clear of other
     edges for 1.05 setbacks along them and 1.5 across the end caps. The
     change is the wedge's cross-section times the length:
     `r²(cot(θ/2) − (π − θ)/2)` for a fillet, `½d² sin θ` for a chamfer.
   - `circular_rim`: a full circle where a plane square to a coaxial
     cylinder caps it (θ = 90°), both faces clear for 1.5 setbacks. By
     Pappus, `(1 − π/4)r²` swept at a centroid `r(10 − 3π)/(12 − 3π)` in
     from the corner for a fillet, `d²/2` at `d/3` in for a chamfer, around
     the axis at `R ∓ x̄` (outer wall or bore).

   Elsewhere the volume is held only by its sign and the zone envelope.
5. *Zone envelope.* `|ΔV|` must not exceed the zone's volume, `πρ²` times
   the polyline length plus a ball of radius ρ at each open end
   (`volume_outside_zone`).
6. *Material outside the zone.* Probes are taken from three sources:
   - 48 surface samples per body, at ±10 deflections along the normal;
   - 32 uniform probes in the union's box (padded 5 %);
   - up to 240 probes at ±½ and ±1 reach about each edge along both normals,
     their bisector and `n₁ − n₂`.

   A probe is classified only when it is more than 2.5 deflections from both
   meshes and three-ray mesh parity agrees with the exact B-rep classifier.
   Outside the zone the two bodies must agree (`material_outside_zone`).
   Inside it, a convex selection may only remove material and a concave one
   only add it (`material_added_at_convex`, `material_removed_at_concave`).
   No classified probe outside the zone leaves locality undecided.
7. *Surface outside the zone.* Every B-rep vertex, three points of every
   edge, and the mesh vertices strided to 4,000 points in all, taken from
   each body beyond the zone (plus a band), must lie on the other body's
   boundary (`surface_outside_zone`). A zone wider than half the diagonal
   leaves this and check 6 undecided (`zone_too_wide`).

**Bands**, from `tools/edit-qualify`, D the part diagonal:

| Quantity | Agrees | Differs |
| --- | --- | --- |
| Surface distance | `≤ 1e-7·D + 2e-7` | `> 1e-6·D + 4 × the loosest vertex or edge tolerance of either body` |
| Volume, exact readings | `≤ 1e-12` relative | — |
| Volume after refinement at deflection/4 | `≤ 1e-10·V + drift` | `> 1e-5·V + 10 × drift` |

`drift` is how far each volume moved between the two deflections.

**Surface readings.** A point's distance to a body is known only as an
interval `[lo, hi]`, and uncertainty never widens agreement: a point agrees
only if `hi` is within the agreement band, differs only if `lo` is beyond
the decided band, and is undecided otherwise. The readings:

- *The body's mesh* gives `hi = d + 2δ`, δ the deflection, and no `lo`:
  a tessellation can stray from its surface by more than its deflection
  (in the block-boss sweep a boss wall read 3.4δ off a result it lies on,
  which the exact query confirms), so a mesh distance
  never decides a difference. A point that only the mesh reads stays
  undecided.
- *The exact query* (`remus_check::distance`, re-read from three nudged
  points with the nudge added back) gives `hi`. It gives `lo` only on a body
  whose faces are all analytic and whose edges are all lines and circles:
  on a NURBS face it is a local Newton projection, and on a NURBS trim a
  local boundary estimate, a real boundary point but not necessarily the
  nearest. It fails outright on a body with an ellipse edge.
- *These upper bounds*, each a real point of the boundary, are tried when
  the above leave `hi` above the band:
  - a coincident mesh vertex;
  - the single-face query (`point_to_face`) on each face that reads;
  - the foot of the perpendicular on each line or circle edge.
- *A shared entity.* A B-rep vertex or edge with the same handle and debug
  text in both bodies lies on both. The blend edits copy-on-write, so the
  entities it leaves alone keep their handles.

The body's own boundary test (`is_point_on_boundary`) is not a reading: it
decides trim membership against a 32-gon inscribed in each curved trim, so
it accepts points up to the chord's sag inside a bore. A geometric
witness (the exact query, a mesh vertex, a face or edge witness) nearer than
a proven lower bound means one of the two is wrong: the point is then
undecided, never agreed. A mesh distance below a proven lower bound is the
mesh straying and is ignored.

The judged quantity is the excess: a point's distance to the other body
minus its distance to its own body. Agreement takes the largest excess the
intervals allow, a difference the smallest. A boolean seam edge whose curve
strays from its faces by more than its tolerance then does not read as a
difference; the row counts such points as `surface_self_off`.

## Classes and the ledger

A class is `verdict|family|op|kind|code|cause`, where `cause` is the refusal
message with every number replaced by `#`. Non-refusals use `-|-` and their
reason. Timeouts and crashes collapse to one class each. `ledger.md`
tabulates:

- the verdicts by operation and by selection;
- the classes, each with an example seed and rung;
- every `wrong` case;
- the gap rate (gaps over pass, limit, gap and wrong);
- blend timing, and the passes held to a closed form.

`repros/` holds `recipe.json` and `row.json` for the first case of each
`wrong` and `gap` class (wrong first, at most `--repros`), with an
`index.json`. `case --recipe repros/<dir>/recipe.json` replays one.

## The gate

`.github/workflows/blend-qualify.yml` runs each family nightly and on
dispatch, one job per family, uploads the ledger, rows and repros, and fails
when:

- any case is `wrong`, or any worker crashed;
- the ledger is missing rows for the seed range;
- any case that passes in `baseline/<family>.json` no longer passes (the
  baseline lists passing cases as index ranges of `(seed − start) × 6 +
  rung`);
- any non-passing class (`gap`, `limit`, `inconclusive`, `skipped`,
  timeouts included) has more cases than the baseline allows; a new class
  counts against zero.

Generate baselines on Linux, as the nightly runner is. Some results differ
by platform below the bands: a walked tee fillet's surfaces differ slightly
between Windows and Linux builds, and the tessellator emits non-manifold
edges on some of them at some deflections, so whether such a result meshes
closed (and the case can be judged) depends on the platform.

A family whose baseline holds `wrong` cases cannot gate green until they are
fixed. The gate is meant to report them nightly, not to hide them. Raising a
baseline is a reviewed change to its file; lower it when the run reports
classes below baseline.

## Findings

The phase 1 baseline's findings are in the
[program's phase 1 results](../../docs/roadmap/blend-capability-program.md#phase-1-results).
In short, 12 block-boss cases are `wrong` at kernel main `62028648`, in two
groups:

- chamfers that spread silently along a G1 run of the selected edge, #2443;
- a chamfer that bevels a boss rim tangent to its edge's line, #2444.

A third group found at `0cf328e4`, 21 invalid bodies from boss-foot seam
chamfers and fillets (Euler characteristic off by one, #2442), no longer
reproduces at `62028648`.

18 more block-boss cases show the last two defects but stay
`inconclusive`: each result has an ellipse edge, and the exact distance
query refuses a body with one.

Equal-diameter tees mesh open once face-unified, and so do most of their
fillets. That is why tees are not unified here, and why 116 tee fillets are
`inconclusive`. Most other tee fillets are `inconclusive` too: no certified
reading places points on faces trimmed by walked or elliptic edges.

## Known limits

The edge-coverage checks (stations and sharp spans) sample the result;
they are not adversarially complete. Two constructions are known to
escape them (#2466):

- *A sharp NURBS span with an excursion between its probes.* A result
  edge on a NURBS selected edge is checked at its quarter, half and
  three-quarter points only. A span left sharp whose curve makes a local
  excursion off the selected edge at one of those points, and runs on it
  elsewhere, reads off the edge and is passed over.
- *A sharp tail merged into an unchanged continuation.* With [0, 1]
  selected on a line, a result that blends [0, 0.92], leaves [0.92, 1]
  sharp and merges it into the unchanged collinear continuation [1, 10]
  has one edge [0.92, 10], whose probes land on the continuation, past
  the selected end: off the edge. If no station falls on the sharp tail,
  nothing catches it.

## Later phases

Out of scope for phase 1:

- shrinking failing cases, and repro bundles beyond `recipe.json` +
  `row.json`;
- `resize_blend` sweeps over an existing blend;
- variable-radius blends;
- vertex blends beyond those the selections produce on their own;
- independent twins (rebuilding the expected blended part).
