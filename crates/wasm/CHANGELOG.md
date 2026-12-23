# Changelog

Remus package numbering starts at `2026.1.0`. Earlier `2.130.x` entries are
retained as historical records. See [Remus versioning](../../docs/VERSIONING.md).

## Unreleased

## 2026.3.3 (release candidate)

* **Rim fillets (#2129).** A fillet that reaches a cross-hole or
  another boundary on the boss wall now fails before changing the
  model. Earlier builds could return an open mesh and lose the hole.
  Reduce the radius below the available clearance or move the hole.
* **Oblique circular extrusions (#2400).** Sweeping a circle at an
  angle now produces an exact ruled B-spline wall. Axial sweeps still
  produce cylinders. If an edit selects the side by its cylinder type,
  update the selector to accept the ruled wall and verify saved face
  references after replay.
* **Boss edits (#2410).** A fillet beside a smooth boss corner can be
  resized again when its generating record matches both the stored
  corner surface and the rolling-ball radius. Keep the record when
  saving the model.
* **Session snapshots.** Upgrading from an earlier rehearsal or Git
  build, including 2026.3.2, changes the WASM build identity. On
  `build_mismatch`, rebuild from modeling history and save a fresh
  snapshot. Review the STEP and saved-face migration notes below too.

## 2026.3.1 (rehearsal)

* **STEP and arena documents (#2025).** The writer now refuses an edge
  or vertex tolerance outside the reader's existing range. A STEP import
  that needs more than the arena limit now reports the offending entity
  and limit at import time. Previously it could return bytes that failed
  on load or export. Correct the source geometry or work with the native
  STEP reader if you need its wider file-specific uncertainty. The writer
  never clamps a tolerance.
* **Upgrading from 2026.2.x.** The migration notes below still apply.
  Smooth boss corners can change the measured perimeter of a cylinder
  by enough to change a saved face fingerprint. Check rebuilt edits
  against the original model before exporting it.

## 2026.3.0 (rehearsal)

The kernel now handles exact concentric sphere cuts across a torus seam,
separates display triangles on nearly tangent cylinder walls, and accounts
for cylindrical walls in hidden-line views. Shallow drill breakthroughs
in the mesh fallback remain approximate. See the
[kernel changelog](../../CHANGELOG.md) for details.

**Migration from 2026.2.x (#2361).** Use the kernel and translator from
the same build. Session snapshots now use format 2. Older kernels cannot
read them. On `build_mismatch`, rebuild the session from modeling history.
Equal-radius boss corners now use a smooth, approximate fit. Preserve the
optional `generator` array on NURBS face surfaces in arena JSON for later
cap edits. A STEP round trip drops that record.

## 2026.2.15 (rehearsal)

Since the 2026.2.2 rehearsal, this pair improves small-scale boolean
intersections, volume measurements and fillets at boss walls. Failed stepped
fillets roll back their edits. STEP import now rejects closed shells with
overshared edges. See the [kernel changelog](../../CHANGELOG.md) for details.

The kernel and translator packages share the Rust release version. The Git
packages keep their existing names. The registry packages are
`@esaueng/remus` and `@esaueng/remus-io`. Rebuild sessions from modeling
history when a cached snapshot belongs to an earlier kernel build.

### Added

* `resizeCylindricalFaceJournaled`, `resizeBlendJournaled` and
  `commitPreparedGroupEditJournaled` (direct and batch) return
  `"route"` beside `"solid"` and `"op"`: `"local"` when the face was
  rebuilt in place, `"group"` when its blend group was removed, the sharp
  body edited and the group rebuilt.
* `filletVariable` (and its detailed and batch forms) accepts
  `"ballCorners": true` on any spec: every corner where three or more
  selected edges meet is closed with the exact ball tangent to their planar
  faces, each edge set back to it. Give no `startSetback`/`endSetback` with
  it. A non-boolean value throws `invalid input`.
* A blend refused for overflowing its support face
  (`details.kernelCode = "cliff-encountered"`) now also carries
  `details.requestedRadius` and `details.availableRadius`, the radius asked
  for and the width the face has there, so a caller can offer the limit
  without reading the message.
* `filletVariableDetailed` reports the variable band as exact
  (`quality: "exact"`, no `approximateFaces`) and `exactOnly: true` accepts
  it; it reported `"approximate"` and refused under `exactOnly` before.

* `filletVariable` (and `filletVariableDetailed`, which shares its parser)
  accepts optional interior control radii:
  `"stations": [{"at": t, "radius": r}]`, `t` strictly inside `(0, 1)` along
  the edge's own direction and increasing, under a `linear` or `scurve`
  law. `start`/`end` remain the end radii. An absent, `null` or empty
  `stations` means none, like the spec's other optional fields. Stations
  under a `constant` law, any other non-array value, or an entry without a
  numeric `at`/`radius` throw `invalid input`.

### Changed

* Moving a planar face past the reach of a fillet between it and a
  cylindrical wall (a block side rounded into a boss, pushed past the boss
  or pulled through it) now refuses as a typed limit
  (`details.refusalKind = "limit"`) that names the move past which the
  fillet has no position tangent to both, for example `the blend leaves the
  wall at a move of 3, and 4 was asked`. It refused as `unproven` with
  every route's own failure before. Moves up to that distance are
  unchanged.
* Resizing a boss wall now builds where it refused with `move-face does
  not support face … (torus): face is adjacent to selected move boundary
  edge …` once a larger fillet met the fillets at the boss's foot: a
  block-and-boss union rounded R2 at the junction and on the block-top
  edges beside the boss, then R4 on a block-top edge ending against the R2
  band, which the R4 fillet refits as one NURBS face reaching from the boss
  to the R4 band (esaueng/remus#2298). The blend-group route now rebuilds
  the foot torus there; it declined before, because recognition looked for
  the end of the torus's sharp circle on the far side of the block.
* Resizing a seam fillet beside a boss wall strip now builds where it
  refused with `resize blend: exact reconstruction refused: plane/cylinder
  support contacts are not full closed loops`: a boss as tall as its block
  standing through a block side leaves a wall strip under a half turn
  between two seam fillets, and blend-group recognition read that strip as
  a third fillet with no support of its own. It is now their support. A
  strip so narrow that the two fillets' cylinders cross keeps the old
  refusal.
* A face move through blends that no route builds now reports
  `details.refusalKind = "limit"` when a blend it carries would reach a
  fixed rim of the wall it rolls on (`moving blend reaches fixed rim
  face`, proven on an exact gap). The message still names every route's
  refusal; only the kind changes, from `unproven`.

* A wall or blend resize that goes through its blend group
  (`resizeCylindricalFaceJournaled`, `resizeBlendJournaled`,
  `resizeBlendWithEvolution`, `commitPreparedGroupEditJournaled`) reports
  construction history (`origin`/`provenance` `"construction"`) when the
  group's own records name every rebuilt member, where it always reported
  `"geometry"`/`"inferred"`. A member of several faces, members that share
  their supports and selections whose fillet keeps no record still report
  inferred history. A consumer that persisted names under the inferred
  history can tell these edits apart by the new `route` field above.
* A fillet over several touching features (built a step at a time) reports
  its face evolution from the composed records of its steps, as
  construction history, where it was read back from carriers.
* A blend refused for overflowing its support face
  (`details.kernelCode = "cliff-encountered"`) now reports
  `category: "unsupported"` instead of `"internal"` in the structured
  envelopes: the `executeBatchV2` blend ops and the `*Detailed` blend
  methods and their batch twins. `code`, `details.kernelCode`,
  `details.refusalKind` and the message are unchanged. **Contract change:**
  a caller that matched `category === "internal"` for this refusal no
  longer does; match `details.kernelCode` instead. Legacy direct methods,
  which throw a plain message, are unaffected.
* `chamferV2Detailed` and `chamferDistanceAngleDetailed` (direct, and the
  `executeBatch` / `executeBatchV2` ops of the same names) report the
  requested edges they left out because they have no dihedral to bevel (a
  closed face's seam, a tangent or flat join) as `details.skippedEdges:
  [{ edge, reason }]`, `reason` being `"seam"` or `"tangent"` (B290). The
  key is absent when nothing was skipped, so results that skipped nothing
  are unchanged. **Contract change (additive):** a chamfer over a
  cylinder's rims and its seam now carries `skippedEdges` naming the seam;
  before, the seam vanished from the result without a trace. The returned
  solid is the same.
* `filletVariable` refuses a selected edge with a curved spine or a
  non-planar support with `unsupported-variable-support: …` before building,
  and two or more selected edges meeting at a corner without qualified
  setbacks with `unsupported-vertex-blend: …`. Both used to throw
  `postcondition-failed: fillet postcondition validation failed with …`.
* `chamferV2`, `chamferDetailed` and the other bindings over `chamfer_v2`:
  a selection that does not build but ends inside a longer tangent chain
  whose chamfer builds is refused with `details.kernelCode =
  "chamfer-tangent-chain-required"` and `details.chainEdges` (the chain's
  edge handles). Chamfering those handles builds it. The selection is never
  propagated implicitly.
* `resizeBlend` and `resizeCylindricalFace` (and their prepared and
  journaled forms) now edit a body whose rounded cap was lowered into its
  shoulder with sampled permission; see the kernel changelog.

* `offsetSolid`, `offsetSolidV2`, `offsetDetailed` and `offsetJournaled`
  (direct and both batch envelopes) refuse a body with a trimmed
  curved edge between faces on two different analytic carriers (a plate
  bounded by arcs of a cut cylinder, a sphere octant cut into a box) before
  building anything, with the message `offset has no construction for
  trimmed circle edge ...` (or `nurbs_curve`). They used to build the whole
  offset first and then fail with `assembly failed: ... wire loop walk` or
  `no reconstructed wire loops`. The envelope (`operation_failed`,
  `internal`) and the rollback are unchanged, and no handle slot is spent.
  Edges between faces on one carrier, such as a sphere's equator, still
  offset (OpSeq 8.1).

### ⚠ BREAKING CHANGES

* A fillet or chamfer whose result fails its own validation postcondition
  on a valid input is now an engine failure, not an input error (#1814).
  The direct blend methods that prefix their message with
  `blend_failure_code` (`fillet`, `filletWithEvolution`, `filletV2`,
  `chamfer`, `chamferV2`, `chamferDistanceAngle`, `filletVariable` and
  their evolution forms) now throw `postcondition-failed: fillet
  postcondition validation failed with …` where they threw `invalid-input:
  invalid input: fillet postcondition validation failed with …`.
  `executeBatchV2` and the structured errors report `code:
  "operation_failed"`, `category: "internal"`, `details.kernelCode:
  "postcondition-failed"` and `details.errorCount`, where they reported
  `invalid_argument` / `invalid_input` (blend ops also carried `kernelCode:
  "invalid-input"`), and the typed `*Detailed` refusals (`filletDetailed`,
  `chamferDetailed`, `filletVariableDetailed`, …) report `code:
  "postcondition-failed"` where they reported `invalid-input` or
  `invalid_argument`. A request refused before the
  engine runs (a non-positive radius, no edges) keeps `invalid-input` /
  `invalid_argument`. **Migration:** a caller that branches on
  `invalid-input`, `invalid_argument` or `invalid_input` to detect a fillet
  or chamfer refusal must also accept `postcondition-failed` /
  `operation_failed`; one that retries with other edges or a smaller
  radius should treat it as a refusal of this request, not as a malformed
  argument.

* The detailed blend twins (`filletDetailed`, `chamferDetailed`,
  `filletV2Detailed`, `chamferV2Detailed`, `chamferDistanceAngleDetailed`,
  `filletVariableDetailed`, and the same-named `executeBatch` /
  `executeBatchV2` ops) no longer treat every new NURBS face as approximate
  (#1824). A NURBS face whose engine built it as an exact closed form is
  exact: it is not listed under `details.approximateFaces`, and with no
  other approximate face the result reports `quality: "exact"` and
  `exactOnly: true` accepts it. Today that is the elliptic cone band a
  chamfer lays over a leaning round (the top loop of a drafted box with
  rounded uprights, say): such a chamfer used to return `quality:
  "approximate"` with the four cones listed, or refuse with
  `exact_only_unattainable` under `exactOnly`. Fitted, sampled, lofted and
  walked NURBS faces are still listed and refused, including the fillet
  stripes over the same leaning rounds. A caller that read "any new NURBS
  face" as approximate should read `approximateFaces` instead.
* A move-face refusal outside the qualified cells
  (`OffsetError::UnsupportedMoveFace`) now projects as category
  `unsupported` with `details.kernelCode = "unsupported_move_face"`, plus
  `details.reason` (`unsupported_neighbor`, `partial_reversed_wall` or
  `unclassified`), `details.surfaceType` and, for a blocking neighbour,
  `details.neighborSurfaceType`. It was `operation_failed` / `internal` with no
  `kernelCode`. This changes the `executeBatchV2` errors of every op that
  reaches it (for example `resizeCylindricalFace`,
  `resizeCylindricalFaceJournaled` and `moveFaces`) and the `code` of the
  typed `moveFacesDetailed` / `moveFacesWithQualityDetailed` refusals, which
  is now `unsupported_move_face`. The wire `code` stays `operation_failed`,
  messages are unchanged, and legacy direct methods and `executeBatch` still
  throw or return the same text.

* Batch `getFaceNormal` (`executeBatch` / `executeBatchV2`) now returns a
  planar face's outward normal, flipped by the face's `reversed` flag, the
  same vector as the direct `getFaceNormal`. It used to return the stored
  plane normal, which points into the material on reversed faces such as the
  walls a `cut` leaves. Faces that are not reversed, including every
  primitive face, are unchanged.

* Batch `getFaceNormal` now refuses a face that is not planar (cylinder,
  cone, sphere, torus or NURBS) with the direct method's error, "invalid
  input: getFaceNormal only works on planar faces". It used to return the
  surface normal at `(u, v) = (0, 0)`, a point that need not lie on the face,
  without flipping it for a reversed face. For a curved face's outward normal
  at a chosen `(u, v)`, use the direct `evaluateSurfaceNormal` or the
  `outwardNormal` of `getFaceDraftAngle`, which a batch also runs.

* Batch `sewFaces` without a `tolerance` now sews at 1e-7, the default of
  every other batch tolerance, instead of 1e-6. Vertices between about 1e-7
  and 1e-6 apart are no longer joined unless the call passes `tolerance`
  explicitly. The direct `sewFaces` always required `tolerance` and is
  unchanged.

* The kernel class is renamed from `BrepKernel` to `RemusKernel`. The package
  still exports `BrepKernel` as a deprecated alias of the same class (ESM,
  CommonJS and TypeScript) for a transition period; switch to `RemusKernel`,
  since a later release removes the alias. Native Rust callers get no alias.

* `solidToSolidDistance` now requires complete native sphere pairs or
  straight-edged planar boundaries, including certified affine NURBS planes.
  Other curved pairs fail instead of returning sampled/chord estimates as
  global minima. Point queries also refuse unsupported boundary candidates
  that could determine the minimum. Point queries involving NURBS surfaces or trims retain local numerical
  estimates. Nested bodies measure boundary separation.

* Checkpoint IDs are opaque; retain the value returned by `checkpoint()`.
  `checkpointCount()` counts live checkpoints and must not be used to predict
  the next ID. For native Rust callers, `checkpoint`, `gcs_new`, `sketch_new`,
  and `assembly_new` now return `Result<u32, JsError>` to report exhaustion
  before allocation. JavaScript keeps its number-or-throw contract, and
  `RemusKernel::new` keeps its existing signature.

* `shell` is now exact-only: a solid whose kept faces include a NURBS face
  fails with category `unsupported` instead of returning a handle to a body
  whose inner skin was silently sample-refit. Use `shellWithQuality` (or
  batch `shellWithQuality`) with `approximationSpacing` to accept an
  approximation; its result discloses `quality` plus `deflection` and
  `sampledFaces`. `offsetFace` keeps its signature with a deprecated
  `samples` knob; `offsetFaceWithQuality` (exact-only by default, opt-in
  `approximationSamples`) discloses `quality` and `samples`.

* `fuse`, `cut`, `intersect`, `fuseAll`, `fuseWithOptions` /
  `cutWithOptions` / `intersectWithOptions`, `fuseWithEvolution` /
  `cutWithEvolution` / `intersectWithEvolution`, and the matching
  `executeBatch` ops are exact-only. A pair the exact engine cannot handle
  now fails with category `quality_refused` and
  `details.kernelCode = "exact_only_unattainable"` (rolling back) instead of
  returning a handle to a silently mesh-approximated solid. Use
  `booleanWithQuality` (or batch `booleanWithQuality`) without `exactOnly`
  to accept an approximation; its result discloses `quality` and
  `deflection`.

* `fillet`, `filletWithEvolution`, and batch `fillet` no longer fall back to
  the flat bevel. They run the kernel's one fillet cascade (walking engine,
  then the rolling-ball rebuild, each rolled back on rejection); a selection
  only the bevel could satisfy now fails with the walking engine's typed
  error instead of returning a chamfer-shaped solid. `chamfer` is unchanged.

### Features

* `sweepExactWithOptions` takes `"position"`: `"auto"`, `"intersection"`,
  `"closestPoint"` or `"closestEndpoint"`, where on the path the profile
  stands; from inside the path the sweep runs both ways.
* `sweepExactWithOptions` takes `"corner"`: `"mitre"` (default) or `"round"`
  with `"cornerRadius"`, the radius of the tangent arc replacing each corner,
  between straight runs or beside an arc in the corner's plane.
* `sweepExactWithOptions` takes `"orientation"`: `"normal"` (default) or
  `"parallel"`, which translates the profile along the path unturned, along
  any path curve and through corners.

* `loftWithOptions` takes `"guide"`: `{degree, knots, controlPoints:
  [[x, y, z], …], weights?}`, a clamped NURBS curve through one corner of
  every straight-edged section that the loft follows exactly. Not combined
  with `"connections"` or an apex point. An options string that is not
  valid JSON or not an object is now refused instead of building the default
  loft; an empty string still means no options.

* `loftWithOptions` takes `"connections"`: one `[x, y, z]` vertex per
  section, where its correspondence starts.

* Add `sweepExactWithOptions(face, edges, options)`: `sweepExact` with a JSON
  options object, `twist` (radians, total) and `endScale`, both linear along
  a straight path with the profile square to it; also a batch op of the same
  name (`options` optional). An unknown key or a non-number is refused, so a
  kernel never ignores an option it cannot build.

* Add whole-session snapshots: `snapshot()` returns the session as bytes and
  the static `RemusKernel.fromSnapshot(bytes)` restores it into a new kernel
  with identical handles (retired ones stay stale, the next allocation of
  every kind takes the same handle), attributes and journal, so a consumer can
  reopen a project without replaying its history. `snapshotDigest(bytes)` and
  `snapshotBuildId()` are static helpers. Snapshots carry no checkpoints,
  prepared drags or caches, are refused while a GCS sketch, legacy sketch or
  assembly is live, and are restored only by the same build identity; every
  refusal throws `snapshot:<code>: ...`. See `docs/kernel-snapshots.md`.
* `resizeCylindricalFaceDetailed(solid, face, radius, allowApproximate?)`
  (and the batch op's `allowApproximate`) carries a sphere-seam rolling-ball
  fillet through the resize and reports it in `details.reblend`. A sampled
  band is rebuilt only with `allowApproximate: true`; without it the twin now
  returns `quality_refused` / `exact_only_unattainable` with `details.reason
  = "approximate_reblend_not_permitted"` where it returned `unsupported` /
  `unsupported_neighbor` for such a wall. The legacy `resizeCylindricalFace`
  keeps the `unsupported_neighbor` refusal for it.
* Add `filletDetailedWithCancellation(solid, edges, radius, token,
  exactOnly?, maxWalkSteps?)` and `filletV2DetailedWithCancellation` with the
  same arguments: `filletDetailed` / `filletV2Detailed` on the same engines,
  bounded by an `OperationCancellationToken` and an optional cap on the blend
  walker's step attempts across every engine the cascade tries. A cancelled
  or over-budget call returns `status: "error"` with category `cancelled`
  (`kernelCode: "cancelled"`) or `resource_limit` (resource
  `blend_walk_steps`, `kernelCode: "resource-limit"`) and leaves the topology
  untouched; success is `filletDetailed`'s envelope plus `details.walkSteps`,
  the deterministic work it took. As with `booleanWithCancellation`, a
  single-threaded worker cannot deliver `cancel()` during a running call, so
  there `maxWalkSteps` is the bound. The unbounded methods are unchanged.
* Fillets whose input is a large curved body validate much faster: the
  volume postcondition no longer tessellates the whole input at a 0.01
  deflection to classify the blended edges (an r 2 seam fillet on an r 73.5
  sphere boss: 1.59 s to 0.18 s natively).

* Add `resizeCylindricalFaceDetailed(solid, face, radius)` (direct and
  batch), the typed O4.7 twin of `resizeCylindricalFace` on the same engine
  path, which is unchanged. Success is the solid envelope with
  `details.quality` (`exact`, or `approximate` with `approximateFaces` if
  the result gains a NURBS face) and `details.radius`. A refusal is data, never
  thrown, and rolls back. A wall outside the qualified cells refuses with code
  `unsupported_move_face` and category `unsupported`: a boss whose wall
  meets a sphere or NURBS face reports `reason: "unsupported_neighbor"`,
  `neighborSurfaceType` and the blocking face's `neighborFace` handle; a
  partial inward wall such as a blind bore reports
  `reason: "partial_reversed_wall"`. The batch op returns the same envelope
  as its `ok` value.

* Add `setDisplayOnlyBlends(enabled)` and `displayOnlyBlendsEnabled()`, a
  per-thread switch for live blend previews (off by default). When on,
  fillets and chamfers skip the whole-solid volume measurement and the
  convex material check, which take nearly all of a blend's time on a body
  with curved faces: the boss-seam selection with the block's top and
  corner edges drops from about 455 ms to about 8 ms natively. The
  structural checks still run. Results are for display only; rebuild with
  the switch off before keeping one.

* Fillet a selection whose features touch at a vertex no engine can blend
  (a boss's seam with the block edges that run into it) by building the
  features in turn, as they would be made by hand, instead of refusing it.

* Add `setStoreLocalCuts(enabled)` and `storeLocalCutsEnabled()` (direct and
  batch), the switch for store-local booleans (off by default; despite the
  name it covers cut, fuse and intersect). When on, a boolean whose second
  solid reaches only part of the first runs on that part and is spliced
  back onto the untouched faces: on a 576-hole drilled plate, a slot cut
  costs 46% less, a rib fuse 68% and a slot intersect 37%. The result is the same solid (faces,
  edges, vertices, volume) with faces and entities in a different order
  and numbering. The setting is per thread, so it applies to every kernel
  in the module instance.

* Add `transformDetailed` and `copyAndTransformSolidDetailed` (direct and
  batch), typed O4.7 twins of `transformSolid` and `copyAndTransformSolid`
  (B74). Same engine, matrix contract (16 row-major values), and validation
  order as the legacy methods, which are unchanged. Success discloses
  `details.quality` (`exact` with `carrierChanges`/`edgeChanges` naming
  every family change and its method, `approximate` with `fittedFaces`
  carrying the sampled evidence), plus `determinant`,
  `orientationReversed`, `similarity`, and `controlPoints`. With
  `exactOnly: true` a fitted-sphere need refuses as `quality_refused` /
  `exact_only_unattainable` before mutating, naming the refused faces.
  The batch ops return the same envelope as their `ok` value.
* Add `extrudeDetailed` and `revolveDetailed` (direct and batch), typed
  O4.7 twins of `extrude` and `revolve` with the same envelope and rollback
  as the boolean twins. The twins refuse profiles that the native engines
  would split into line chords (`exact_only_unattainable`); extrusion retains
  recognized NURBS circles on its analytic path, while revolution refuses
  curved fallback bands outside the true-circle torus and fully analytic
  full-turn paths. The torus path requires the revolution axis to lie in the
  profile plane. Every
  success discloses `details.quality: "exact"` and there is no `exactOnly`
  flag. Other refusals carry the legacy failure's code and category with
  `details.operation` naming the op. `revolveDetailed` preserves the
  degrees-in-`(0, 360]` to radians conversion exactly. The batch ops return
  the same envelope as their `ok` value. Legacy methods are unchanged.
* Add `filletV2Detailed`, `chamferV2Detailed`,
  `chamferDistanceAngleDetailed`, and `filletVariableDetailed` (direct and
  batch), typed O4.7 twins of the blend variants with the same envelope,
  `exactOnly` flag, and rollback as `filletDetailed`. `filletVariableDetailed`
  takes the same spec JSON (batch: `specs` array), reports malformed JSON as
  an `invalid_argument` result, and carries no `engine` detail. A
  constant-law variable fillet discloses its NURBS wall as `approximate`.
* `massProperties` (direct and `executeBatch`) accepts optional
  `adaptiveEps`, `maxDepth` (`0..=32`) and `gaussOrder` (`1..=20`) numerical
  controls, effective on every face family including trimmed, NURBS and
  torus-band faces. Omitting them reproduces the previous result exactly.
  Out-of-range or non-numeric values fail with `invalid_argument` naming the
  argument; the batch form previously ignored them silently. A tolerance the
  depth or work budget cannot meet refuses instead of returning an
  unconverged result.
* Add `filletDetailed`, `chamferDetailed`, `shellDetailed`, and
  `offsetDetailed` (direct methods and `executeBatch`/`executeBatchV2` ops of
  the same names), typed O4.7 twins of `fillet`, `chamfer`, `shell`, and
  `offsetSolid`. Each returns a `SolidOperationDetailedResult`: success
  discloses `details.quality` (`exact` or `approximate`, plus
  `approximateFaces`, `sampledFaces`, or `deflection`) and, for blends,
  `details.engine`; a refusal is data carrying the kernel code and category,
  with topology rolled back. `exactOnly` (fillet, chamfer, offset) refuses an
  approximate result with `quality_refused` / `exact_only_unattainable`;
  shell stays exact-only unless `approximationSpacing` is given. The batch
  ops return the same envelope as their `ok` value. Legacy methods are
  unchanged.
* `offsetJournaled` (direct, `executeBatch`, `executeBatchV2`) adds an
  `evolution` field beside `solid` and `op`. It lists every result face,
  edge and vertex as `modified`, `merged`, `generated`, or `unresolved`
  with `candidates` and a typed `reason` (`ambiguous_incidence`,
  `unmapped_incident_face`, `unresolved_face_origin`). It also carries a
  `completeness` report (`accounted`, `resolved`, per-kind `omitted`,
  `phantom` and `unresolved` lists) checked against the actual result. The
  journal entry now records edges and vertices, so a box offset journals
  26 events instead of 6, and edge and vertex references resolve across it.
* Add `offsetJournaled` to the direct and `executeBatch` APIs, returning the
  result solid and operation id while recording total construction-derived
  face evolution instead of an offset barrier.
* Expose the NURBS SSI `marchSteps`, `queueSize`, `segments`, and
  `branchesPerDirection` work budgets through `booleanWithQuality`,
  `booleanWithCancellation`, and batch `booleanWithQuality`, alongside the
  existing Newton and subdivision caps.
* Add the `booleanWithQuality` `executeBatch`/`executeBatchV2` operation so
  batch callers can require exact output or receive explicit approximation
  provenance.

### Bug Fixes

* `fuseAll` (direct and both batches) now unions cylinders whose axes cross.
  A bar crossed by a drill used to be read as two separate lumps and stitched
  together unsplit (six faces, one validation error), so a strict union gate
  refused every such union. Only cylinders proved apart or touching are kept
  as separate lumps now; parallel-cylinder clusters are unchanged.
* A box cut by a complete torus whose box face is normal to the torus axis
  (`cut`, `cutDetailed`, both batches) no longer returns the box unchanged
  with status ok: the face's two latitude sections are now exact circles,
  so the torus splits into bands and the cut keeps the right one. `fuse` in
  either order is exact too. `volume` and per-face tessellation now read a
  kept band wider than half the tube correctly (they read the whole tube or
  the opposite band). A tilted face, whose section is not a circle, now
  refuses with a typed error instead of dropping the torus.
* A box face that dips into a torus by only a few linear tolerances (the
  1e-3-scale sliver: 1e-6 deep) no longer leaves `cut` returning the box
  unchanged with status ok. Such a face was classified from a probe pushed a
  fixed 1e-6 off it, which landed on the torus; without a coplanar face on
  the other solid it is now classified on its own plane. A box face through
  the tube centre with the torus seam turned no longer refuses: its two
  section circles nest correctly, and the cut and both fuses are exact.
* `volume` and `massProperties` of equal-radius perpendicular cylinders
  (the Steinmetz bicylinder, its cross-drilled cut and its union) are exact:
  a bicylinder r = 10 reads 16r³/3 = 5333.3333 instead of 5333.2664. A
  cylinder face trimmed only by lines, circles and ellipses is now measured
  on its exact boundary instead of a 128-point sampled outline; centroids and
  inertia move with it. Faces with fitted (NURBS) trims, such as unequal
  crossing cylinders, are measured as before.
* `fuseWithEntityEvolution` and `cutWithEntityEvolution` (direct and batch)
  no longer report a round boss's kept seam piece as `unresolved` when a
  ring cuts the boss wall into bands: a cylinder boss fused into a block's
  top or into a sphere off its pole, or bored into that sphere. The piece now
  reads `modified` with `from` naming the boss's seam edge, so every result
  edge carries lineage; the ring pieces stay `generated` with the boss wall
  and the face it meets. The result body is unchanged.
* Display tessellation no longer draws a fan of inside-out wedges on a
  walked fillet band when Newton stalls on one boundary sample. The sample
  is re-charted from its neighbours (accepted only within the deflection), so
  the band keeps its constrained triangulation instead of falling back to the
  snapped rectangular mesh. Seen on a block's top edge rounded into a boss
  seam band at radii 3–3.25 against a 6 mm boss.
* Reject overflowing JSON edge and legacy sketch indices before they can
  alias another entity in wasm32. Variable fillets also reject unknown or
  non-string supplied radius laws across direct and batch APIs; omitted-law
  auto-detection and radius aliases retain their defaults. Deferred legacy
  arc constraints reject overflowing references when solved.
* Restore retires later opaque sketch, GCS entity, assembly, and component
  handles without reusing their numbers, including repeated restore. Restore
  and discard never reuse checkpoint IDs. Legacy sketch point and curve
  indices keep their dense-array
  semantics; use GCS when those entities need opaque handles. Batch `fuseAll`
  and `compoundCut` reject integer handles above `u32` before lookup or mutation.
* `loft` uses exact bilinear carriers for twisted quad walls; `loftSmooth`
  shares interpolated boundary rails and a common parameterization between
  adjacent walls. Both validate atomically and roll back failed construction.
  Fresh and installed-package regressions check independent volumes, boundary
  agreement, watertight meshes, and direct/batch parity.
* Distance queries honor planar holes and actual circular rims. Complete sphere
  pairs use analytic extrema; planar pairs include cavity walls and edge-face
  crossings. Direct and both batch envelopes have independent packaged distance
  and witness regressions.

* Fix reflected anisotropic sphere classification: a certified full NURBS
  hemisphere cap now uses its exact rim half-space, so direct and prepared
  ray casts agree with the ellipsoid material even near the sampled rim (B77).
* Return typed detailed-result envelopes for malformed transform/copy batch
  arguments, matching the direct refusal contract (B74).
* Optimize the distributed browser binary and fail package validation above
  the 8 MiB consumer budget.
* Keep exact-only refusals in the `quality_refused` category with stable
  `details.kernelCode = "exact_only_unattainable"`.
* `meshQuality` now reports `triangleCount`, returns `isWatertight: false` for
  an empty mesh, and accepts an optional `angularTolerance` matching
  `tessellateSolid` and `tessellateSolidGrouped`. Batch calls accept the same
  additive `angularTolerance` argument.
* `filletVariable` and batch `filletVariable` refuse a radius that reaches
  past a planar support face with the walking engine's support-cliff error
  (`operation_failed`, `details.kernelCode = "cliff-encountered"`, message
  naming the requested and available radius) and roll back (B63). On a
  10 mm box, radius 11 and 20 used to return valid-looking but wrong solids
  (474.0 and 427.7 mm³, against closed forms of 740.3 and 141.6), while
  radius 50 was refused later as `invalid_argument` / `invalid-input`. All
  three now get the cliff code.

## [0.4.0](https://github.com/andymai/brepkit/compare/v0.3.1...v0.4.0) (2026-03-04)


### Features

* **heal,validate:** P2.4 healing & validation hardening ([#44](https://github.com/andymai/brepkit/issues/44)) ([72a9dbd](https://github.com/andymai/brepkit/commit/72a9dbd1078fe3b205fc234edf8c3299e543248b))
* implement Phase 1 roadmap items (P1.1, P1.3, P1.4, P1.6) ([#40](https://github.com/andymai/brepkit/issues/40)) ([4d14169](https://github.com/andymai/brepkit/commit/4d14169a05db7e70d886d0d05ea8e3195906d0a5))
* **wasm:** feature-gate IO for core-only bundle under 400KB ([#46](https://github.com/andymai/brepkit/issues/46)) ([b3d72eb](https://github.com/andymai/brepkit/commit/b3d72ebda3fb0ab7cd47e45fbefa394b57f6f76e))

## [0.3.1](https://github.com/andymai/brepkit/compare/v0.3.0...v0.3.1) (2026-03-03)


### Bug Fixes

* **wasm:** face domain queries use actual wire bounds for cylinder/cone ([#26](https://github.com/andymai/brepkit/issues/26)) ([a9e696c](https://github.com/andymai/brepkit/commit/a9e696c137ad4589bd8866c8c8b8ea9649fbd0d4))

## [0.3.0](https://github.com/andymai/brepkit/compare/v0.2.0...v0.3.0) (2026-03-03)


### Features

* **fillet:** rolling-ball fillet with G1-continuous NURBS blend surfaces ([#11](https://github.com/andymai/brepkit/issues/11)) ([098966c](https://github.com/andymai/brepkit/commit/098966cd868d203b1131ea33897da9c198339e70))
* **operations:** exact analytic booleans preserving surface types ([e9e4a40](https://github.com/andymai/brepkit/commit/e9e4a40eeabb5f997455079212b186d61fe42705))
* **operations:** exact analytic booleans preserving surface types ([b110646](https://github.com/andymai/brepkit/commit/b11064666fcdf2fbc81aecdb2e563d27de1acafe))
* **sweep,wasm:** smooth NURBS sweep + WASM bindings for loftSmooth/sweepSmooth ([#15](https://github.com/andymai/brepkit/issues/15)) ([9741de3](https://github.com/andymai/brepkit/commit/9741de3023b12c1a5075fc373aa0672e4f50d8a6))
* **tessellate:** watertight solid tessellation with shared edge vertices ([#9](https://github.com/andymai/brepkit/issues/9)) ([25e2a17](https://github.com/andymai/brepkit/commit/25e2a176978b0f3fc8c50c6713b39a18ad244859))

## [0.2.0](https://github.com/andymai/brepkit/compare/v0.1.0...v0.2.0) (2026-03-03)


### Features

* add Phase 1 foundation for OCCT feature parity ([41aca1d](https://github.com/andymai/brepkit/commit/41aca1df884e4940ab1b64cbfc20dc7142a1f69f))
* initialize brepkit workspace ([e516477](https://github.com/andymai/brepkit/commit/e516477b9823748262e681c4679cbc72a9b2ff73))
* **io,wasm:** add STL mesh import and WASM bindings for IO ([347fb69](https://github.com/andymai/brepkit/commit/347fb6901aa49dbfcef7de2b77552367eacc6ca5))
* **io,wasm:** implement 3MF export with tessellation pipeline ([0557961](https://github.com/andymai/brepkit/commit/0557961288ee4451e813c7b5a139e612311ed826))
* **io:** add glTF 2.0 binary (.glb) writer ([e292970](https://github.com/andymai/brepkit/commit/e292970411a5c095f21138065121d4870aa4e501))
* **io:** add glTF binary (.glb) reader ([e1c029e](https://github.com/andymai/brepkit/commit/e1c029ec717b430bbbaf0d757dfa51e3740c87ed))
* **io:** add OBJ (Wavefront) reader and writer ([f944629](https://github.com/andymai/brepkit/commit/f944629745d5a47ba81b8d773163374c22ebca9c))
* **io:** add PLY reader and writer (ASCII + binary) ([4c96f6a](https://github.com/andymai/brepkit/commit/4c96f6aa85a92e97a608badc1291bc4b858e9bfa))
* **operations,wasm:** add edge/wire/face length measurement ([f858e83](https://github.com/andymai/brepkit/commit/f858e8336a13a8a25984cde9200eda3c0f540c84))
* **operations,wasm:** implement chamfer and expose boolean bindings ([469e437](https://github.com/andymai/brepkit/commit/469e4371e4793359c7cfffc082cc7d3e21c64b3b))
* **operations,wasm:** implement revolve operation with NURBS tessellation ([a34bb1c](https://github.com/andymai/brepkit/commit/a34bb1c5ffc1776207390a505132f03b03c87d67))
* **operations,wasm:** implement sweep operation along NURBS paths ([f5c9417](https://github.com/andymai/brepkit/commit/f5c9417fec5a94006cdd340b25ebe8b2659d4642))
* **operations:** add evolution tracking for boolean operations ([#4](https://github.com/andymai/brepkit/issues/4)) ([3c2ced9](https://github.com/andymai/brepkit/commit/3c2ced9e59ebc80bff4e275b28e159041a66d7e3))
* **operations:** add point-in-solid classification ([ef08826](https://github.com/andymai/brepkit/commit/ef08826ff83f9e69d026894cdf8d4cfe0a470a4b))
* performance optimizations — packed mesh transfer, fused copy+transform, analytic boolean fast path ([fd1ff7b](https://github.com/andymai/brepkit/commit/fd1ff7b554e1f48da0d97ea486630bbdb7fafe4f))
* **wasm:** add BrepKernel WASM bindings for JS API ([b399c02](https://github.com/andymai/brepkit/commit/b399c027662b02c05751abb870b4d95df917e3c1))
* **wasm:** add distance, sewing WASM bindings ([4f6ba5f](https://github.com/andymai/brepkit/commit/4f6ba5f471977fa113edfed3a393541d756e9a41))
* **wasm:** add semantic APIs for shape orientation and reversal ([#5](https://github.com/andymai/brepkit/issues/5)) ([d6561da](https://github.com/andymai/brepkit/commit/d6561dad4c6c95fc2db136f2815fba0379a30895))
* **wasm:** add split, draft, and pipe WASM bindings ([7a36e1b](https://github.com/andymai/brepkit/commit/7a36e1b986c5675ca3d3666d07c66b311fb40341))
* **wasm:** add STL export, copy, mirror, and pattern bindings ([7c1e43d](https://github.com/andymai/brepkit/commit/7c1e43df4bdaeb38d997f7ab9ef6dbe6fdb88442))
* **wasm:** add topology query bindings; fix review issues ([d05f03e](https://github.com/andymai/brepkit/commit/d05f03e3bb66bc7397784b01391a1b76eaa0fcdd))
* **wasm:** expose primitives, section, loft, shell, chamfer, fillet bindings ([51101f5](https://github.com/andymai/brepkit/commit/51101f5b2330055e314ac76dee4a940562659b2f))
* **wasm:** topology traversal exports for compounds, shells, wires ([#1](https://github.com/andymai/brepkit/issues/1)) ([ed38d5d](https://github.com/andymai/brepkit/commit/ed38d5d1955fd936c9cded9f03cc7596461fa4b5))


### Bug Fixes

* address code review issues; add WASM bindings for IGES/helix ([2be8ba0](https://github.com/andymai/brepkit/commit/2be8ba0932123b841946f034ebb74fa879eff5a5))
