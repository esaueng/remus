# Changelog

Remus numbering starts at `2026.1.0`. Entries numbered below it (the
`2.130.x`, `3.0.x` and earlier `2.x` series) are historical records from the
predecessor line, kept for provenance. They do not describe code in this
repository. The
[versioning policy](docs/VERSIONING.md) defines future Remus numbers.

## Unreleased

* **STEP solids with faces inside out.** `check_step_solids` and
  `repair_step_solids` turned only the faces they found to point into the
  material. Where others did too and were not found, the result was closed and
  its volume wrong. A solid is now turned as a whole, where some of its faces
  point inward and none outward, and that is counted (`turned_solids`),
  reported and a doubt of the repair. Any other solid with faces that point
  inward, or of which that cannot be told, is the new outcome
  `FaceSidesUndecided`, and the repair refuses it. This includes solids with a
  few faces inside out, which were turned before. Spheres and tori whose
  normal makes them the rest of their surface are found where they do not fit
  the body. Each separate part of a solid is told by itself, down to some
  millionths of a millimetre thick, and one that is not told keeps the others
  from being turned.
  Exact volumes of solids of several separate parts are the sum of theirs;
  they came from triangles before, off by up to some thousandths with a
  stated error of next to nothing.

* **Whether a STEP file holds closed solids.** `check_step_solids` (native
  Rust) reads a file's bytes and says whether it holds closed solids, loose
  faces, no solid, or nothing this reader can judge, with counts, volumes and
  the triangles of every face. A damaged file, one that contradicts itself
  and one that states something not supported get different answers. It also
  reads faceted B-reps, face-based surface models and faces no body owns.
  Where a whole file lacks entities some faces rest on, those faces are named
  and the outcome is that of the others; one that lacks what says which bodies
  it holds, where they stand or how large they are is damaged. Volumes are
  read from the triangles, with their error; exact ones are there on request.

  Every STEP reader now accepts surface models in a
  `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`, as most systems write them. They
  used to be refused.

* **Close the gaps of a STEP file.** `repair_step_solids` (native Rust) joins
  the faces outside a file's closed solids within a tolerance, covers what
  openings are left only where the file then holds no solid, and returns the
  solids, their exact STEP file and a report. New faces are always counted; a
  gap wider than the tolerance is refused, not stretched over. The report
  names every reason to doubt that the result is the part that was meant. The
  work on the faces is `remus_operations::solidify::close_faces`.

  No package exports either; both compile for wasm32 for programs that build
  the crates themselves.

* **One corner on the axis for partial revolves, on request.** A revolve of
  less than a full turn whose profile meets the axis gives every ring of the
  sweep its own copy of a corner on the axis, joined by arcs of no length.
  `revolve_with_options` with `AxisCorners::Shared` (WASM and batch:
  `revolveWithOptions` with `{"axisCorners": "shared"}`) keeps each such
  corner one vertex and each edge along the axis one edge. The solid is the
  same and cuts and fuses more reliably, but its faces, edges and vertices
  differ, so every existing entry point keeps the old layout. An
  application that finds faces again by their vertices asks for the new one
  on new features only.

  In the new layout a conical wall whose profile edge starts on the axis
  faces out. The old layout can still leave it turned inside out, as every
  release has. Such a body measures wrong: its mass by up to a third, and its
  volume by many times if it lies far from the origin for its size. Turning
  the wall reorders its vertices, which saved references depend on.

  In both layouts the boolean engine reads the wedge a pointed cone sector
  leaves out from the turns of its rim's edges, no longer from samples along
  them. The wedge between the two sides of any other cone wall, a frustum's
  too, comes from those sides. A tool in a wedge narrower than a quarter of
  the longest rim arc could come back whole from an intersection, and some
  tools in the wall were refused or cut wrongly.

* **Spherical pockets.** A tilted cut can leave a complete circular hole
  inside a spherical face bounded by two arcs. Area, volume and mass
  properties now include the inner rim when its entire cap is strictly
  inside both sides. A narrow opening could previously disappear from
  the numerical integration, or the volume query could refuse the solid.
  Before accepting that new volume, the kernel also checks that every
  edge of each shell is matched, and checks the shell's boundary and
  integral. A failed check leaves the volume unsupported.
  When a cut meets three sides at a corner, the kernel measures the
  spherical triangle directly. If a sphere seam divides it, the same
  rule handles a four-arc patch after checking the opposite sides
  stay apart.

* **Behavior change for boundary normals (`solid_boundary_normals`,
  `nearest_boundary_curvatures`).** A point within the linear tolerance
  (1e-7) of a sharp edge, or within the edge's tolerance where that is
  larger, now reads as a crease (`None`). Earlier versions read a
  crease only where the two faces' nearest points coincided to arithmetic
  rounding, so a point a few units in the last place off a corner (as a
  caller sampling its own copy of the profile lands) read as whichever face
  was nearer, and a point equally near both faces of the edge refused the
  whole batch. The band is a length and reads alike wherever the part lies;
  along an edge it is the edge's effective tolerance (RFC 0004: its own
  stored tolerance, or for an edge that stores none, its larger vertex
  tolerance, as sewing records closed gaps).
  Points farther than it from every sharp edge keep their face's normal,
  and an edge between tangent faces is never a crease. A point in the band
  of a sharp edge whose distance cannot be bounded either way refuses with
  a `crease band` error rather than guess.

* **Behavior change for sequential fillets (#2831).** When a new fillet's
  tangent chain runs over the end of an earlier, smaller round onto another
  edge, that edge now takes the new fillet's radius. A box rounded along
  its top front edge and then along the top right edge at a larger radius
  rounds the front-right upright at the larger radius, as it already did
  when the earlier round was built in (an extruded rounded outline).
  Earlier versions rebuilt such an edge at the earlier round's radius, so
  the same body rounded differently depending on how its first round was
  made. The earlier round itself keeps its radius.

* **Placing solids without matrices.** New `rotate` and `translate` batch
  ops (direct: `rotateSolid`, `translateSolid`; Rust: `Model::rotate`,
  `Model::translate`) build the placement matrix in the kernel, so a
  rotation is exact and every analytic face keeps its exact carrier. A
  hand-written rotation matrix with `cos`/`sin` rounded to a few digits is
  a slight stretch, and moving a filleted box with one was refused; such a
  `transform` refusal now ends with a hint naming `rotate`, also in
  `details.hint`. [Using Remus from an AI agent](docs/ai-agents.md) lists
  the operations and rules to give a model.

* **Boolean results on smooth lofts and split planes.** A box cutting a
  circular loft could leave a straight chord across its side. A cut could
  also split the box face and silently leave the whole box intact. The
  exact path now checks trims on periodic spline walls and looks for
  retained tool material when a cut adds faces that appear to reuse the
  blank's surfaces. The check follows the size of the overlap, even
  for a small tool on a large blank. It checks separate tool components
  against the whole result, so a remote bore cannot hide a missed cut.
  A ring tool is checked along its whole tube. The cut refuses a result
  whose own faces pass through the tube with material beside them, even
  when other arcs of the ring were removed or other features disappear.
  Shallow cuts
  also check the part of the tube just inside a stock plane, even if
  some faces from the ring survive. An approximate
  ring cut must also pass solid validation after the final winding
  correction. Sampling can miss defects between probes. The operation refuses
  an exact result when a plane loses a spline section and assembly
  discards an open shell fragment. The selected fallback policy still
  applies.

* **Box and sphere cuts (#2305).** When a sphere cuts through the sides
  of a box just below its top, the exact cut now keeps the four small
  corner pieces as separate solids alongside the lower piece. Earlier
  versions could omit those corners or refuse the cut. Point classification
  on reversed spherical patches now agrees with the shell orientation.

* **Editing rounded bosses.** Resizing a cylindrical boss after moving a
  neighbouring face now keeps both seam curves axial. Moving a shoulder
  after a boss resize updates the trims of stretched lines on stationary
  faces, including when the move reaches a rounded cap. Both edits could
  previously fail validation during history replay.

* Native intersections now recognize an empty result when a planar solid
  supports a complete pointed cone along a generator. A rotated pair could
  previously fail shell assembly. The check uses the apex, the entire base
  disk and all vertices of the planar solid, subject to the existing
  rounding limits. Region and history calls report `EmptyResult` for this
  contact without recording an operation. Several faces can be parallel
  to generators of the same cone. The check continues past faces that
  do not support it. When a whole generator could lie within the contact
  margin of a world-aligned box face, the box test alone now requires
  a strict gap. Another coordinate plane can independently establish
  support at the rim or apex. Comparing the rim with the plane accounts
  for rounding when storing the centre along the plane normal. A composed
  placement can also round the apex and face to adjacent coordinates.
  The check requires the disk to confirm that reading. An intentional
  one-step offset that produces the same stored geometry also reads as
  contact. At a corner on the supporting plane, errors within that plane
  do not count as motion along its normal. A sideways translation can
  no longer hide a locally resolved penetration in that band after an
  empty face selection. A triangulated planar side can also establish
  contact when its triangles are exactly coplanar and all independent
  corner intersections are bounded. A closed polygonal shell with a
  level cap at each vertex can establish support even with sloping
  side facets or a step away from the contact. A shallow ridge or
  step that prevents convex classification no longer restores the box
  contact margin. A slightly tilted step can also establish support
  when its complete boundary clears the cone within local rounding
  and the general carrier check agrees. At a level face, an inward
  offset within the existing arithmetic allowance (eight times machine
  epsilon times the slant length at the tip) can read as contact.
  If the centre has coarser spacing than the plane and the disk
  falls below an already lowered apex,
  nominal contact can still be refused.
  The exact engine may still refuse to build a thin wedge or to certify
  contact when placement prevents the cone from being classified.

* **Exact sweeps (#2033).** `volume()` now reads a disc or tube swept
  round a whole circle, and a hollow section swept round an arc, at its
  exact volume. It used to read 0 or close to it. A closed sweep of a
  holed profile now keeps each hole as a cavity, an inner shell of the
  solid, so STEP writes it as `BREP_WITH_VOIDS`. Code that reads only a
  solid's outer shell no longer sees the bore walls. Path edges now join
  within 10 linear tolerances plus an allowance for placement rounding
  that grows with each coordinate's magnitude (16 × `f64::EPSILON` ×
  |coordinate|, per coordinate), so the join distance is the same along
  every axis only near the origin. Gaps that used to be bridged far from
  the origin now stay open or are refused, so close them when you mean
  to. A closed path whose edges run past each other at a joint, even
  within the join distance, is refused, and so is an open path that
  turns past a whole turn about one axis, however its arcs are cut. Arcs
  are read on their curves between their trims, so a vertex a little off
  its arc no longer changes the sweep. A straight run must cross the
  profile's plane both as a motion and where its two sections are
  placed; a run along a tilted profile's plane far from the origin is
  refused. Round corners can now use up the straight between two rounds
  exactly, and a short straight they leave is kept wherever the path
  lies, for a profile square to it or tilted. Its display mesh is now
  closed and manifold: the two rims of a short straight no longer take
  each other's samples (a circle's sample is left out of a parallel
  circle's chain only when it lies off that circle past every tolerance
  stated there, so a vertex pinned onto it within any of its circles'
  tolerances still joins it), and a ruled band narrower than 1e-5 (an
  ellipse or spline edge along a short straight) is meshed as one strip
  between its rims, with every boundary sample, however the rims are
  sampled and wherever the trim lies on the band. The strip is used only
  when both rims run one way along the band, every triangle faces within
  60° of the band's normal at the triangle, and its measured distance from
  the band, rim chords included, is within the deflection; any other face
  keeps its usual mesh. Far
  from the origin,
  `solid_volume` can read a tilted profile's fitted faces about 3.5e-4
  low; `mass_properties` reads the tested bodies to within 3e-9 of their
  closed form (1e-8 for an ellipse along a run of 1e-6 or less).
* **STEP keeps boss-corner records.** STEP export now writes the
  generating record of an equal-radius boss corner's smooth carrier as a
  Remus property of its `B_SPLINE_SURFACE` (a shape aspect and a property
  definition, all within the declared AP203 schema; see the STEP
  conformance page), and
  STEP import attaches it again when it still regenerates the imported
  net. Cap edits through the corner of a part read back from a Remus STEP
  file no longer refuse with `UnrecordedCorner`. A record that does not
  verify is not written, and an edited, mismatched or malformed one is
  ignored on read. Files without the property import as before, and other
  readers ignore it. The structure and assembly readers skip a record's
  surface link whose assignment metadata cleanup removed, instead of
  failing; any other link whose definition is missing still refuses.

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

This rehearsal superseded the 2026.2.15 rehearsal. It covered all 15 Rust
crates and both npm packages at the same version. Registry publication is
pending. The cross-drill and STEP migration notes under 2026.2.15 still apply.

### Migration from 2026.2.x

* **Boss fillets (#2361).** Equal-radius boss corners now use a smooth,
  tangent-continuous surface. The fit remains approximate. Add a case for
  `BlendError::UnrecordedCorner` to exhaustive Rust matches. Rebuilding a
  cap can return this error if the fitted corner's generating record is
  missing or no longer matches. Preserve the optional `generator` array
  on NURBS face surfaces in arena JSON if you need to edit the cap later.
  STEP preserves the fitted surface but drops this record.
* **Session snapshots (#2361).** Writers now emit format 2. Upgrade readers
  before sharing new snapshots. The Rust decoder accepts formats 1 and 2
  with a matching build identity. The WASM kernel rejects snapshots from
  earlier builds with `build_mismatch`. Rebuild those sessions from
  modeling history.
* **Rust distance queries (#2389).** A point directly above the center of
  a planar face bounded by a complete ellipse can now return its distance
  to the face. Callers that used `DistanceFailed` to select a fallback
  should use the returned distance on success.

### Other fixes

* **Exact cuts.** Subtracting a concentric sphere from a torus can leave
  a band that crosses the angular seam. The kernel now follows the band
  across that seam and keeps the outer material. It measures shell
  orientation near the boundary so a small cavity far from the torus axis
  stays a cavity (#2399).
* **Display meshes.** A thin sliver between two nearly tangent cylindrical
  walls no longer joins the walls along a shared interior chord (#2391).
* **Mesh fallback.** A shallow drill breakthrough in a flat floor or
  ceiling now opens a slot across seam placements. This result remains
  approximate (#2392).
* **Projections.** Hidden-line views now account for cylindrical walls
  obscuring a bore rim or part of an edge behind a boss (#2389).

## 2026.2.15 (rehearsal)

This rehearsal covered all 15 Rust crates and both npm packages at
2026.2.15. It superseded the 2026.2.2 rehearsal and the Git package
refreshes through 2026.2.14.

### Changes since the 2026.2.2 rehearsal

* **Solids and measurement.** Cuts retain cylinder sections on both walls
  through a third cut (#2341). Hollow solids and blind pockets have more
  reliable volume and orientation results (#2349). Periodic trims and split
  wall rulings are counted once (#2378).
* **Modeling.** Inward offsets that collapse the solid are refused (#2348).
  Fillets can end at a boss wall (#2354, #2355). Refused stepped fillets
  roll back their edits (#2388).
* **Behavior change for cross-drilled holes (#2375).** A cut that pinches
  the solid at an internal cylinder tangency is now refused. For example,
  a radius-7 drill through a perpendicular radius-10 bar with the axes
  3 units apart returns `ExactOnlyUnattainable` in exact mode and
  `NonManifoldResult` with fallback enabled. When replaying such a model,
  adjust the offset to leave clearance or cut through the wall. A rim
  vertex that meets the face outline without pinching the solid remains
  supported.
* **STEP.** The reader rejects closed shells that share an edge across too
  many faces (#2379). Check non-manifold input if a previously accepted
  file now fails this check.

* **math:** Sphere–torus booleans at small scale find every section loop
  (B38). The general analytic marcher sized its step, seed-merge radius and
  fit residual for unit geometry. At 1e-3 the merge radius outgrew a radius
  8e-3 sphere, so of the two loops where a torus tube pierces it only one
  was marched: the fuse and sphere − torus cut came back Exact with a
  same-sense edge and the torus kept whole, and a sibling pair's intersect
  and cut came back invalid. The fit residual also sat outside the
  holed-hemisphere mesher's radius-relative tolerance below scale 2e-3, and
  the mesh opened. All three now follow the smaller carrier's physical size
  below 0.25 across (a narrow band of a large carrier is not small); larger
  carriers keep their old values, and the fit residual never drops under
  what the intersection corrector delivers or the coordinates' rounding
  allows, nor rises over its old 1e-9. Seeds now merge only within one
  march step where both carriers' normals and the section's direction
  agree (or where both are tangent points), at no extra corrections, and a marched loop claims only the seeds
  on its fitted curve, so two loops closer than
  the old ten-step radius, or than one step (a cylinder through a torus
  tube cuts it in two loops one tube diameter apart), both march; such
  pairs had lost a loop at every scale. A trace now closes on the step that
  returns to its seed the way it left it, not within five steps of it, which
  closed loops round a 0.1 torus tube halfway round, and loops round a
  1e-4 tube without going round it. A
  step that turns the section's oriented tangent by over 45 degrees is
  retried at half length, so a trace no longer slides onto a neighbouring
  loop whose facing arc runs the other way; so is a step that corrects back
  behind where it started, which doubled a trace back over its first arm
  round a tube far thinner than the step and marched that loop twice. At 1e-3, 22 of the
  24 seed matrix cells build and mesh as at unit scale; the rest refuse,
  typed. Stale ignores on four sphere–box, sphere–cone and sphere–torus
  regressions that already pass are lifted.
* **math:** Tilted sphere × cylinder booleans are exact again (#2374).
  Since the B38 change above, a marched loop closes on the step that passes
  its seed, and that step can stop any fraction of a step short of it. Round
  a tilted radius 7 cylinder through a radius 73.5 sphere it stopped 9.3e-5
  short after steps of 0.5, and the fit, which only splits spans, could not
  qualify the sliver span left at the seed: fuse, cut and intersect were
  refused with `exact_only_unattainable`. A last sample within half its
  step of the seed is now dropped, so the loop closes on a span of one to
  one and a half steps.

### Included from the 2026.2.2 candidate

* Cross-drilled rims round on the material side (#2332). Volume calculations
  retain small features on long planar prisms (#2331).
* Git packages omit the workspace README so consumers can verify the
  installed files against each manifest (#2334). Rust crates retain it.
* The kernel build identity changes. Rebuild cached sessions from their
  modeling history when an older snapshot reports `build_mismatch`. See
  [kernel snapshots](docs/kernel-snapshots.md).

* **Breaking Cargo manifest change.** The facade package is `remus-kernel`.
  Keep the dependency key `remus` and add `package = "remus-kernel"` to
  existing Git dependencies. Use `cargo test -p remus-kernel`. Rust imports
  stay `use remus::...`.
* The registry release pairs `@esaueng/remus` with `@esaueng/remus-io` at the
  same version. Existing Git consumers keep their package names. The local
  `wasm-publish` command now requires `--dry-run`. Only the manually approved
  registry workflow publishes.

* **algo:** A sealed torus cavity survives a boolean that leaves it whole
  (#2304). A clip, boss or pocket beside a ring-shaped void used to return a
  valid one-shell body with the void filled in (395 mm³ of material for an
  R5 × r2 ring), and a through hole beside it refused. The whole torus is one
  face bounded by two zero-length seam lines at one vertex, which shell
  assembly read as a sliver and dropped. It is now kept out of the edge
  cleaning passes, filed as its own shell, read as a cavity or a lump from
  its face's sense, and bounded by its carrier. The ray-cast classifier read
  the same face as a flat polygon no ray crosses, so a point in the tube
  read as material: a clip at the ring's mid-plane kept the section face
  across the tube and dropped the opened half torus. It now reads it as the
  whole torus. A whole torus that section arcs cross but the face splitter
  cannot cut now refuses instead of being kept whole and classified out.
  A cavity now goes to the innermost region whose outer shell contains it,
  read by the point classifier (nesting too, never by box size), not to the
  smallest region whose bounding box holds it:
  a region boolean fusing a bar that holds a cavity with a washer around it
  gave the washer the cavity and returned the bar solid (this predates the
  torus fix). A whole torus is bounded by its exact extent rather than its
  carrier's looser box, read from its ring plane's axes so a tilt below the
  axis's rounding is kept, and a lone whole ring torus (two distinct seams,
  major radius over minor) passes the boolean result's face-count floor (a
  ring intersected with a box about it is the ring).

* **operations:** Moving a block face or resizing its corner boss can now
  rebuild two chains of small fillets wrapping opposite ends of a larger
  round. If the combined stage fails at a two-stripe corner, the kernel
  tries the chain connected to the seam first, followed by the other
  edges, preserving each radius and the usual solid and mesh checks.

### Blend removal: bands ending on a NURBS face
* **operations:** `resize_blend` (and the band removals of the blend-aware
  face move and of face deletion) removes a plane-to-plane cylindrical band
  that ends on a NURBS face, where it used to refuse with `blend end face N is
  a nurbs surface; … needs a curved-carrier sharp termination …, which is not
  implemented` (#2298, ask 1). The end face's traces on the two supports must
  be iso-parametric curves of its carrier, one in each direction: the sharp
  edge then runs to their crossing, proven on both support planes, and each
  trace runs on to it along the carrier's exact iso-curve, certified in the
  support plane by its control net; the kept trace edge must be that iso
  span by certificate (control net), not by sampling. This also covers an
  end face tangent to a
  support, where the sharp line only touches it. Every other NURBS end
  refuses with `Unsupported` naming the measured reason (for example a trace
  that is not iso-parametric, which would need a fitted, approximate curve).
  Rebuilding the band at a new radius is still the fillet engine's work and
  refuses where that engine does not trim against the end face.

### Offsets of trimmed curved edges: typed refusal before construction
* **offset,operations,wasm:** `offset_solid`, `thick_solid` and
  `offset_solid_with_face_map` refuse a body with a curved edge between two
  distinct vertices joining faces on two different analytic carriers with
  `OffsetError::UnsupportedTrimmedCurvedEdge` (refusal kind `Unsupported`),
  before any topology is built. Phase 3 keeps the section of two such
  carriers whole, and no loop strategy trims it back, so these offsets used
  to build in full and then fail with an untyped `AssemblyFailed` (OpSeq 8.1
  seeds `3445327923265845438`, `8285370106379019900`,
  `12882733980404029808`). `offset_solid_v2`, its evolution forms and
  `shell_v2` return `OperationsError::Unsupported`. Edges between faces on
  one carrier (a sphere's equator) and NURBS carriers are unchanged.

### STL export: angular tolerance
* **io,wasm-io:** `write_stl_with_tolerance` takes the angular cap that
  `write_stl` fixes at `DEFAULT_ANGULAR_TOL`, and `RemusIo.exportStl` /
  `exportStlAscii` take an optional third argument, `angularTolerance` in
  radians. Without it the output is unchanged. The angle must be finite and
  in `(0, π/2]` (`MAX_ANGULAR_TOL`); anything else is `InvalidInput`
  (`OperationsError::InvalidInput` in Rust) rather than a silently disabled
  or coarsened cap. The Rust methods `RemusIo::export_stl` and
  `export_stl_ascii` keep their two-argument signatures; the angle is on
  `export_stl_with_tolerance` / `export_stl_ascii_with_tolerance`, which the
  JavaScript names map to. Binary output at the default angle is byte for
  byte what it was.

### Variable-radius fillets: station laws and an exactness gate
* **operations,wasm:** tangent-ball setback corners. `fillet_variable_with_corners`
  with `VariableCorners::TangentBall` (`"ballCorners": true` on any
  `filletVariable` spec) closes every undeclared corner of three or more
  selected stripes with the one ball tangent to their planar supports: each
  stripe is set back to that ball's station and the corner is its exact
  spherical cap. The qualification is the declared-setback one: radii that
  disagree at the corner or a law with a slope there refuse as
  `unsupported-setback-corner`, and declaring a setback beside tangent-ball
  corners is `InvalidInput`.
* **math,operations,wasm:** the variable-radius fillet's band records
  `ExactForm::VariableRollingBall`. Every band the engine builds is the
  exact rolling ball (straight convex spine, planar supports, tangent-ball
  sections, the law as its rows), so `filletVariableDetailed` now reports
  `quality: "exact"` with no `approximateFaces`, and `exactOnly: true`
  accepts it. **Contract change:** it reported `"approximate"` and
  `exactOnly` refused it.

* **blend,operations:** `StandardRadiusLaw::Stations { blend, stations }`
  (`FilletRadiusLaw`, with `FilletStationBlend::{Linear, SCurve}`) runs a
  radius through interior control stations, linear or S-curve on every
  piece. `fillet_variable` builds it exactly on a straight spine between
  planar supports: each row of the band is the law itself in cubic Hermite
  form, one Bézier piece per segment joined at triple knots, so every
  section is an exact circular arc of the law's radius. The law's extrema
  are its station radii, and the support-overflow check now also samples
  every station, so an overflow peaking between fixed sampling stations is
  refused as `cliff-encountered`. Malformed station lists are refused as
  `BlendError::InvalidInput`.
* **operations:** `fillet_variable` builds the exact rolling-ball section at
  every convex planar dihedral. It used to place the contacts `r` along each
  support with apex weight `cos(α/2)`, which is a circle of radius `r` only
  at 90°: at other angles it returned a valid solid with the wrong band, a
  constant r = 1 round on a 120° edge removing 13.697 mm³ against the
  closed form's 3.225. The contacts now lie `r·cot(α/2)` along each support
  with apex weight `sin(α/2)`, from the constant engine's exact planar
  section, so at 90° nothing changes.
* **operations:** the variable fillet's support-overflow check is exact per
  boundary segment instead of sampled at 33 stations: the worst overrun of
  each cubic law piece against each segment is found at its interval ends
  and the roots of its derivative. Curved boundary edges are replaced by
  regions that contain them (a lens per chord for a conic arc, the control
  hull for a NURBS curve), so near-limit radii there refuse conservatively.
* **operations:** a stripe ending on a planar cap that keeps a hole (a boss
  or bore rim in the cap) now takes the band's exact end arc. The cap's
  rebuilt outer wire used to mint a chord before the band published the arc,
  and the band shared the chord: the solid validated but its boundary left
  the band, and a 1→2 round on the vertical corner edge of a box carrying a
  boss measured 19.60 mm³ removed against the closed form's 10.01. Any
  engine that passes boundary curves to the mixed assembler gets the same
  arcs on rebuilt copied faces.
* **operations:** `fillet_variable` refuses, before building anything, a
  selected edge outside the exact family: a curved spine, a support that is
  not planar, or a concave edge, with the new
  `BlendError::UnsupportedVariableSupport`
  (`blend_failure_code`: `unsupported-variable-support`). Those stripes used
  to be interpolated from sampled sections and then fail late with a
  free-edge `postcondition-failed`; nothing approximate was returned, but
  the reason named the symptom instead of the cause.
* **operations:** two or more selected stripes meeting at a corner without
  declared, qualified setbacks are refused up front as
  `BlendError::UnsupportedVertexBlend` (`unsupported-vertex-blend`), naming
  the vertex and the stripe count, instead of a late `postcondition-failed`.
  Two stripes continuing one straight line are not refused here.

### ⚠ BREAKING CHANGES

* **blend,operations,wasm:** a blend result now names the requested edges
  it left out for having no dihedral (B290). `chamfer_v2` drops a closed
  face's seam and any tangent or flat join from its selection, as it did
  before, but it used to drop them silently: an r6 h6 cylinder asked for
  both rims and its seam came back `Ok` with two edges succeeded, none
  failed and not partial. `BlendResult` gains `skipped: Vec<(EdgeId,
  BlendSkip)>` (`BlendSkip::Seam` or `BlendSkip::Tangent`), filled by
  `chamfer_v2` and every entry point over it and by the normalized fillet
  entry points (`Model::fillet`, `fillet_journaled`); a skip does not make
  the result partial. `query::normalize_fillet_selection_with_skips` and
  `normalize_chamfer_selection_with_skips` return the dropped edges with
  their reasons. **Migration:** code that builds a `BlendResult` with a
  struct literal must add `skipped: Vec::new()`. The geometry of every
  result is unchanged.

* **operations,wasm:** a fillet or chamfer whose result fails its own
  validation postcondition on a valid input now refuses with the new
  `OperationsError::PostconditionFailed { operation, error_count, summary }`
  instead of `OperationsError::InvalidInput` (#1814). The input was not at
  fault: the engine built a result with validation errors the input did not
  have. The message text is unchanged apart from the `invalid input: `
  prefix (`fillet postcondition validation failed with 2 error(s): …`).
  `blend_failure_code` returns `postcondition-failed` for it, where it
  returned `invalid-input`; the JS projection is in the WASM changelog. Input
  refused before an engine runs (a non-positive radius, no edges) is still
  `InvalidInput`. **Migration:** code that matches `InvalidInput` (or the
  `invalid-input` code) to detect a blend refusal must also match
  `PostconditionFailed` (`postcondition-failed`). `chamfer_v2` treats it as
  it treated the `InvalidInput` it replaces, and the fillet cascades fall
  back on it as on any refusal, so no result that built before changes.

* **math,blend,wasm:** a NURBS face that a blend engine builds as an exact
  closed form is no longer reported as approximate (#1824). A
  `NurbsSurface` can now carry an `ExactForm`, recorded by the engine that
  constructs the net (`with_exact_form`), kept by clones, and absent from
  every other construction, from deserialization and from equality. The
  chamfer floor chain records it on its elliptic cone bands over leaning
  rounds (#1743), which are affine images of exact rational arcs. The
  detailed blend twins (`filletDetailed`, `chamferDetailed`,
  `filletV2Detailed`, `chamferV2Detailed`, `chamferDistanceAngleDetailed`,
  `filletVariableDetailed` and their batch ops) now list under
  `approximateFaces` only new NURBS faces that record no exact form. **Contract
  change:** a chamfer over the rounds of a drafted body now returns
  `quality: "exact"` with no `approximateFaces` (it was `"approximate"` with
  the four cones listed), and `exactOnly: true` accepts it (it was refused
  with `exact_only_unattainable`). Fitted, sampled, lofted and walked NURBS
  faces are unchanged and still refused, including the fillet stripes over
  leaning rounds from #1778, a loft through sampled sections. The chamfer
  distance over a leaning round still drifts from `d` by up to 0.06% at a 2°
  draft (#1743); that is a property of the constant-`ρ` construction, not
  of the surface, and is not disclosed in `details`.

### Fixed

* **blend:** a ridge-chain fillet keeps every run of its band that has a
  closed form exact, wherever it falls along the march (#2298). A block's
  top edge rounded into a boss seam band after a larger round was made on
  the block's next top edge wraps that round's end: down the block's
  vertical corner, round the larger round as a torus, along the top edge,
  and up onto the seam band. Only a run at the march's start was kept exact,
  so the band's straight run along the top edge, the R2 cylinder it had
  before the larger round was made, was refit with the wrap and the climb
  as one NURBS surface. The blend-group route builds that order whenever a
  larger round meets an earlier band, and both direct edits of the report
  were then refused: offsetting the side face under the larger round (it
  ended on the NURBS band) and resizing the boss (the shoulder torus beside
  it). The band now stores the fillet cylinder of two planes along their
  common edge and the torus round a cylinder square to a plane along their
  circle as exact faces anywhere along the march, and only the climb onto
  the seam band is walked; both edits take their exact routes. Each walked
  piece now leaves the exact run it meets along that run's tangent, so the
  smooth-edge (G1) query takes the join for smooth instead of offering it
  as an edge to fillet; linear between stations, it had left along the
  chord to its next station, creased 0.0015-0.0036 degrees on the report's
  part against the query's 0.0008 (and up to 0.6 degrees on the old
  start-only builder). That tangent column is kept only where the band
  built with it is certified: each contact trim still runs on along the
  run and crosses no other segment of itself (decided in exact arithmetic
  where rounding cannot decide it, so two nearly parallel segments that
  cross are not read as apart), the carried contacts and the new trim
  segments lie on the faces they actually trim (the next face at a
  handover; on a torus against a bound below the chord's own deviation,
  not above it), and the G1 query's own test passes at the shared circle,
  with a direct normal check between its samples, and again on the circle
  edge as assembled, whose ends may be boundary vertices a short way off
  the contacts. Where any of those fails, that join keeps its chord, the
  crease it had before, so the join is G1 only where certified. A band
  whose only exact run starts the march keeps the same pieces as before,
  and the report's equal-radius control (R2 made later), which another
  engine builds, is unchanged. A band wrapping a round barely larger than
  itself, whose runs
  would leave a piece shorter than a twentieth of the band's size along
  either contact, is also built as before from the march as walked: such a
  sliver's contact edges and section arcs left the mesh open.

* **operations:** `moveFaces` moves an end or side face of a rounded block
  whose foot is chamfered. Rounding a block's top and vertical edges and then
  chamfering its foot turns a cone round the foot of each vertical round. A
  planar move translates the moved end's blend cluster rigidly, and that
  cluster stopped at the chamfer, which is tangent to nothing it bevels, so
  every such move refused with `blend face … reaches non-invariant cone
  support face …`. The chamfer band at the moved end (its oblique planar
  strip and the cones it turns round the rounds) now travels with the
  cluster when everything it meets either moves too or is a face the move
  slides along. The result is the exact prismatic extension: the same
  topology, and the volume changes by the distance times the block's
  rounded cross-section. The band is swept with the moved face, so a move
  that would carry it through other material (a cavity in the foot) refuses.
  A plane square to the move, or a band that meets any other surface, is
  still left in place and refuses as before.

* **operations,wasm:** `section` keeps the closed-form curves of a cross
  section (#1826). Every curved piece of a section was chorded into `Line`
  edges, 64 or more to a circle or ellipse. An 80×40 plate with two r=3 holes cut at mid-thickness
  came back as 4 + 64 + 64 lines and measured 3143.542127 for the analytic
  3200 − 18π = 3143.451332, and a consumer that exports the section got
  polygons where the part has holes. **Behavior change:** a plane cuts a
  sphere in one `Circle` edge, a cylinder or cone (across every generator)
  in one `Circle` or `Ellipse` edge, and a torus on its symmetry planes
  (square to its axis, or through it) in `Circle` edges; a curve the face
  holds whole is one closed edge on one vertex with the trim `[0, 2π]`, and
  one the face's boundary clips is an arc whose trim is its parameter span.
  `face_area` / `faceArea` of the section is then the analytic area, and
  `getEdgeCurveType` reports `CIRCLE` / `ELLIPSE` where it reported 64
  `LINE`s, so a consumer that counted line edges or pinned the polygon's
  area sees different numbers. Inner wires are grouped by exact containment:
  a ray from the hole is counted against the outline's own lines and arcs
  (a wire of one closed circle has a single vertex), and is sent clear of
  every vertex and tangent of the outline.
  Still chorded, as `Line` edges that nothing marks as approximate: a torus
  off its symmetry planes, a NURBS face, and the parabola and hyperbola
  branches of a cone.
  One wrong crossing went with it: a closed rim traversed backwards was
  laid down ending, not starting, at its vertex, so the seam of a cone or
  torus face was crossed one rim sample off and its section carried a dent
  there (0.03 deep on a frustum of radius 7).

* **algo,operations:** a region wrapped onto a cylinder or cone with
  curved edges can now be embossed onto or engraved into the body it was
  wrapped on (#1847 follow-up). The exact boolean refused every such pair:
  marching the wrapped wall against the face stopped at the loop's turning
  points and left an open fragment, and a closed edge's wall, seamed by one
  ruling used twice, could not be split. The face–face intersection now
  takes a wall ruled between two offsets of a cylinder or cone exactly as
  its iso-curve at offset zero, shared by every ruling (only when every
  ruling crosses, the crossings agree and the curve lies on the surface
  within the fits' scale), and the wrap splits a closed profile edge into
  two halves so every wall is a four-sided patch. A disc engraved into or
  embossed onto a radius-10 post now matches the closed-form volume to
  1e-10, across the post's seam or beside it.

* **operations,wasm:** a thread cut at the default tolerance can be exported
  again (#1806). The edges of a thread from `cut_thread` /
  `cutThreadDetailed` hold their proven distance from the exact thread as
  their tolerance, and the default tolerance of `1e-4` of the pitch let that
  pass the kernel's entity cap of `1e-4`, which the arena document every
  export goes through refuses to read back (`arena edge 17 has invalid
  tolerance 0.000227…; maximum is 0.0000999…`): the flank trims of a
  chamfered or runout end from a pitch of 1 up (an M12×1.75 thread with 45°
  chamfers held 2.3e-4), and the helices of a plain thread at a pitch of 3
  (1.2e-4). **Behavior change:** the default tolerance is `1e-4` of the
  pitch up to the new `MAX_DEFAULT_TOLERANCE` (5e-5, half the cap), so a
  default thread coarser than a pitch of 0.5 is fitted tighter than before,
  with more spans (they grow with the fourth root of the ratio: about 1.4
  times as many at a pitch of 1.75), and no edge of it holds more than
  7.5e-5; a pitch of 0.5 or finer builds the surfaces it did. A coarser
  thread whose fits cannot hold 5e-5 within their span limits (flank trims
  that turn many times under a very shallow chamfer) is still built at the
  whole `1e-4` of its pitch when every edge then stays within the cap, so
  the default refuses nothing it used to build into an exportable body. A
  `tolerance`
  given by the caller is used as given, and one that would leave an edge
  over the cap refuses with the new `thread:tolerance-too-loose` (argument
  `tolerance`, `ThreadRefusal::ToleranceTooLoose`) where it used to return a
  body no export could read. A flank trim now holds the three bounds that
  separate it from its flank as measured (outline, sweep and its own fit),
  where it held the nominal tolerance in place of the outline's.
* **operations,wasm:** `fillet` no longer refuses two rounds that meet at a
  corner whose third edge stays sharp unless that corner is convex and
  square, nor a chain that crosses the tangent seam of an earlier round on
  a concave or drafted body (#1743). A pocket's floor loop, or two adjacent
  floor edges, and the top or bottom loop of a drafted box were refused at
  every radius with `unsupported-vertex-blend` ("2 stripes meet"); the same
  loops after rounding the pocket's wall corners or the box's drafted
  uprights were refused with `unsupported-seam-crossing`. The corner is now
  the ball tangent to its three faces at any angles, convex or concave: a
  sphere patch and a planar ledge where the sharp edge resumes. A floor loop
  under rounded wall corners builds as cylinders and tori, and a loop over
  rounds that lean builds each stripe over a round between that round's
  seams, bounded by the exact contact ellipses, with the stripe itself a
  NURBS surface (it has no closed form). Chamfering a loop over leaning
  rounds: see the next entry.
* **blend,operations,wasm:** a chamfer of a loop over rounds that lean, the
  top or bottom loop of a drafted box whose uprights are rounded or the
  floor loop of a pocket cut by a drafted rounded tool, no longer refuses
  with `trimming-failure` (#1743). Each band now sets its contacts the same
  distance `ρ` off the opposite face, `ρ = d·sin α` with `α` the angle
  between the floor and the flanking walls, which is the distance `d` along
  each face that the straight bands already used. Over a round the two
  contacts are exact ellipses and the band between them is an elliptic cone,
  stored as the rational surface that is exactly it; the straight bands
  beside it end on its first and last rulings, before or after the chain's
  vertex. Over the round the distance along each face is `ρ / sin α` at the
  local angle, within 0.06% of `d` on a 2° draft. Rounds whose two flanks
  meet the floor at different angles keep their refusal. The cones record
  their exact form, so `chamferDetailed` reports the result as exact and
  `exactOnly` accepts it (#1824, above).
* **algo,operations:** an exact cut of a drilled hole tangent to a wall, or
  crossing a fillet band, no longer depends on where the tool's seam sits
  (#1739). A hole tangent to a wall from the inside leaves a wall of zero
  thickness along a line; one orientation used to return it as `exact`,
  touching itself with every edge on two faces and validation passing. An
  exact result in which a tangent line of the two operands (a plane holding
  a cylinder ruling, or two parallel cylinders touching) runs through the
  interior of two faces of one piece is now refused, in both orientations and
  under both policies: `exact-only policy` when exact-only, `non-manifold
  result` otherwise, never an approximation. Two holes drilled tangent to
  each other are refused the same way. **Behavior change:** this includes
  a bore drilled exactly tangent to a blank's outer side (the tangent-boss
  Cut cell of `regress_boss_crossing_a_wall.rs`, d/r = 0), which used to
  return that body as exact; a bore any distance inside the side, down to
  1e-7, and the tangent fuse are unchanged. A hole whose rim vertex meets
  a wall or a fillet's spring line without pinching the solid builds
  exactly in both orientations. The rim joins its face's
  outline instead of becoming a hole wire that shares a vertex with it.
  Holes crossing an R4 fillet band build exact at every position but the
  wall tangency (x = 33, 34, 35 and 39 were refused): a section piece
  ending one rounding step past a spline knot no longer fails the chart
  certificate, and a cylinder patch whose sections meet at one point of its
  boundary is split there.
* **tessellate:** a planar face whose outline passes through one vertex
  twice (a hole's rim touching the face boundary at a point) is triangulated
  around its opening. The ear clipper counted the second visit of the vertex
  as a point inside every ear at it, and the fan fallback covered the
  opening with triangles whose signed areas cancel: the volume read right
  while the mesh had an edge on four triangles. This affected the
  point-contact cut that was already exact before #1739 as well.
* **operations,wasm:** resizing a filleted boss through its blend group
  (`resizeCylindricalFace`, `resizeCylindricalFaceDetailed`) and resizing a
  band of such a group (`resizeBlend`) no longer refuse a group whose
  removal restored a closed rim or an arc of a half turn or more. A boss on
  a block corner, its joint rounded R2 and its rim and the block edges R1
  (#1746), was refused at every diameter with
  `cylinder-diameter-unbuildable` / `group_reblend_failed`, because the
  restored rim and 270-degree bottom arc were single edges where the
  primitive had quarter arcs. When the planned re-fillet orders refuse, the
  group is now removed again with every restored arc cut below a half turn
  and re-filleted the same way. Groups that already rebuilt are unchanged.
* **operations,wasm:** `draft` and `draftJournaled` no longer refuse a
  planar face that has a corner on a blend. A 40 x 40 x 20 box with its
  vertical edges at R5, drafted by 2 degrees on four walls or on one
  (#1744), was refused with "corner N of a drafted face also lies on a
  curved face; re-trimming a curved neighbour against the drafted plane is
  not implemented". The draft now goes through the recognized blend groups
  in its way: each is removed to its sharp edges, the sharp body is drafted
  exactly, and the groups are re-filleted at their recorded radii, so a
  fillet between two drafted walls comes back as the exact cylinder of the
  same radius along their new section. Blends the draft does not reach are
  left alone, and a curved neighbour that is not a blend keeps the old
  refusal. Where a group does not remove to sharp or does not re-fillet on
  the drafted body, the draft refuses and names the step. A rounded top
  loop on a box drafted on all four walls is still refused that way: its
  corner patches sit over flat ledges that do not remove to sharp edges
  yet, and the loop would not re-fillet at corners the taper leaves out of
  square (#1743).
* **operations,wasm:** a tapered thread fitted to its cylinder (no
  `majorDiameter`) no longer depends on `gaugeOffset`: its radii are taken
  from the cylinder on the start plane, and the gauge plane changes only the
  reported gauge-plane `majorDiameter` and `minorDiameter`. A far gauge plane
  used to cancel two huge radii and build a valid body with the wrong taper
  (`gaugeOffset: 1e17` on an r6 boss cut a ratio-0.1 taper, 7% light). A
  `|gaugeOffset|` beyond 100 times the larger of the thread's length and the
  cylinder's radius now refuses with `thread:invalid-parameter`.
* **operations,wasm:** a thread run to the end of its face without a
  `length` decided whether that end stopped short from
  `offset + (faceLength − offset)`, which rounds a ulp either side of the
  face length for about 2% of two-decimal inputs: below it the end's
  `chamfer` was built as a runout (`details.geometry.end.kind` read
  `"runout"`), above it the thread was refused with
  `thread:span-outside-face`. Both are now read off the snapped span. A
  single chamfer or runout longer than the thread beside a plain end
  refuses with the new `thread:finish-too-long` (argument `length`) instead
  of `thread:ends-overlap`, and a runout's flank trims that need more spans
  than allowed refuse with `thread:tolerance-too-tight` instead of a bare
  resource error.
* **operations:** a chamfered thread end is valid on deep forms and wide
  flanks. The chamfer's cone loop read its winding off the midpoint of each
  flank trim, which loses a whole turn once a trim turns more than once
  about the axis (a form `0.8·P` deep under a 45° chamfer, as on a pipe
  thread): the cone's end circle came out wound the wrong way, which put a
  boss's volume 1.1% off on a body that still validated. A flank covering
  more than half a lead had its own angular run read the shorter way round,
  and its chamfered body did not mesh watertight. Both are now read from the
  trims' own turns and along the flank's edge.
* **operations:** a unified torus intersection can retain band boundaries
  and seam slits as closed wires touching at vertices. Display, grouped and
  per-face tessellation now join those cycles into the same boundary walk
  before charting. Separate winding holes and a nonclosing joined walk still
  refuse. OpenZCAD #1244 meshes after face unification through preview,
  commit, undo/redo, cold reload and STEP round trip.
* **algo:** circular-rim section clipping includes exact arc extrema in
  its face boxes. The sampled inscribed polygon could discard a genuine
  section after rotation, leaving a dangling graph that correctly refused.
  Translated cylinder cuts now remain exact, as do six more placed
  equal-frustum union cases under the unchanged geometry oracles.
* **operations,geometry,wasm:** a fillet on a cylinder rim that a boolean
  split into co-circular quarter arcs (a post fused onto a box corner) is
  now the exact torus at every radius. The rolling-ball engine took each
  arc's torus only as a ring torus (`R − r > r`); from half the rim radius
  up it lofted the arcs between straight edges: a square cap, seams
  ~1.1 mm inside the torus at R6 r3.8, 1.1–1.8 mm³ too much material
  removed, and a clean validation. It now takes the spindle torus too —
  which also makes exact the tori of later fillets that run over an
  earlier band's end arc at half its radius or more — and refuses to loft
  a curved planar contact between straight edges. `getEdgeCurveType` no
  longer calls a degree-1 polyline that is not straight (a walked blend
  contact) `LINE`, which made consumers read the walked contacts of the
  mixed-seam and union-junction corner fillets as chords 0.29 r off both
  faces, and `projectPointOnSurface` projects onto cylinders, cones,
  spheres and tori in closed form instead of grid-searching a fixed
  `v ∈ [−π, π]` box that put points on a cylinder's own rim tens of units
  off it.
* **algo,operations:** qualified swept-tube and torus Boolean sections
  (OpenZCAD #1242 and #1244) partition exact curves in a lifted chart.
  Adaptive curve enclosures certify noding and leaving directions; interior
  witnesses clear those enclosures. Closed section loops also take a single
  seam cut where a matching curve piece ends, and sub-trims retain their
  parent's direction at a loop closure. Failed certificates on admitted
  primary or rescue charts refuse exact results, including empty results,
  through the operation's transaction. Unsupported families retain their
  established routes. Decomposition must cover every boundary and trimmed
  section span with matching joints; knots below the decomposer's resolution
  and unresolved tiny spans decline instead of leaving geometry unchecked.
  The overlap scan also has a cumulative pair-check budget, so coincident
  meridians cannot grow a quadratic scan to the full subdivision limit.
* **algo:** trimmed-torus boxes include complete boundary knot spans and
  interior extrema instead of inferring bounds from uniform samples.
  Positive-weight Bezier hulls, continuous angular lifts and winding checks
  either bound the face or retain the whole carrier. Stable homogeneous
  interpolation and direct small blossom coefficients preserve extreme
  positive-weight and long-span trims; unrepresentable arithmetic declines.
  Marched band exits require a local corrected bracket on both surfaces and
  the exiting rim.
* **algo,math:** torus minor-angle bands carry explicit whole-tube proof,
  certified lifted hull, or uncertain provenance. Wrap-straddling partial
  faces retain their periodic membership band; only proved whole tubes skip
  the depth test or land marched exits on a wall rim. The marcher wrap snap
  uses declared boundary tolerances. The additive hinted intersection API
  carries coverage while the existing bounded entry point keeps its contract.
* **algo:** exact circular sections that retrace a real rim are omitted
  from the chart as duplicate boundaries, while seams and genuine cuts
  remain in its noding certificate. Analytic carrier, arc and identity
  checks restore split-rim cylinder resizing without bypassing the gate.
* **algo:** positive-weight NURBS sections whose complete control hull is
  separated from a face, or contained in a whole circular hole, no longer
  trigger a missing-section rescue. This restores exact cylinder gears;
  circular-hole trim authority and an in-plane separating direction are
  required. Crossing sections and failed certificates still refuse.
* **operations:** section-drop diagnostics are scoped per operation, including
  nested region and provenance routes. Material probes may reject a clear
  contradiction in an established result; probe agreement never certifies
  an incomplete section set.
* **operations:** a failed chart certificate still rejects and rolls back
  its exact Boolean candidate, while an explicit `AllowApproximate` context
  may use its declared mesh fallback and reports the requested deflection.
  Exact-only and construction-history routes retain their typed refusal.
* **operations:** cone apex fans retain level rim chords whose exact sagitta
  fits the display deflection, so rotated pointed-cone cuts tessellate with
  closed, consistently oriented boundaries.
* **algo:** closed fitted section windows refine from an interior anchor
  while retaining both face constraints. Only a full cylinder/cone rim
  lying in the partner carrier's plane within the existing linear tolerance
  receives fit-noise credit on its own band boundary. Rotated cone cuts
  reach the box edge, and nearby genuine partner-rim crossings stay clipped.
* **operations,check:** a loft between parallel circles whose centres are
  laterally offset (OpenZCAD #1253: r 25 at the origin, r 10 at (12, 0, 60))
  fell to the polygon path in both `loft` and two-section `loft_smooth`: 32
  planar side facets, 60 868.18 mm³ against the exact 61 261.06 (−0.64 %).
  Such a stack now lofts as an oblique frustum: one exact full-turn circle
  per section, planar caps, and per section pair one rational ruled band
  joining equal angles of its rims, so every section parallel to the
  profiles is the exact circle with linearly blended centre and radius. The
  input rims require authoritative full-turn domains, parallel axes within
  angular and radius-scaled linear bounds, and a control-net displacement
  proof for recognized NURBS circles. The band's closed form and outward
  normal are also checked on a grid; unqualified sections keep the old
  path. `remus-check` recognizes the band's full natural rectangle (whole
  circle rows on a straight seam), so `mass_properties` reads the exact
  volume (the issue case to 1e-14) and centroid; `solid_volume` still meshes
  NURBS bodies (1.6e-4 low at a 2.5e-3 deflection, converging). STEP keeps
  both rims as circles and the band as a rational B-spline surface.
* **io:** STEP export relocates a seam crossing a window in a qualified
  cylindrical band (OpenZCAD #1243: two overlapping axial cylinders, both
  union orders). The writer computes the window's angular extent from
  authoritative coaxial circular arcs and axial lines, then moves the seam
  into a free gap on a private copy. Full-turn circular rims and planar
  neighbours keep their geometry; stale p-curves are removed from moved
  uses. Unsupported boundary representations keep the existing route.
  Independent-reader checks cover validity, inside witnesses and closed
  meshes for the motivating fixture. This is a bounded cylinder repair;
  other periodic carriers and general spline windows remain unqualified.
* **io:** a whole sphere written as one `ADVANCED_FACE` whose only bound is
  a pole `VERTEX_LOOP` (OpenZCAD #1245) now imports as the native two-
  hemisphere sphere on the file's frame, including a spherical void.
  Other vertex-loop layouts are refused with a typed error naming the
  loop. Generated names count toward the cumulative import budget, and
  refusals leave the destination arena untouched.
* **offset,operations:** Shell now accepts reversed planar walls in an
  imported box (OpenZCAD #1247) and a native notched boolean result. The
  fold detector measures both traversal and normal in the face's effective
  sense; genuine folds still refuse. The imported 20 x 16 x 12 box at
  thickness 2 has open-top volume 1920 and closed volume 2304.
* **operations:** display meshes of a round in-place helical sweep folded
  inside out just before each end cap (dark streaks on the tube): 244
  facets on 2.5 turns of a unit circle 10 from the axis at pitch 2.5, 986
  on five, plus 1–3 % slivers up to 3.3 long. The non-planar CDT squared up
  each NURBS face's parameter box, but knot units are not lengths: a side
  face spanning `[0, 1]` across a half circle (π long) and `[0, 1]` along
  five turns (≈ 314) was triangulated in a chart that compressed it 94-fold
  along the coil, and each cap sample was fanned to the interior-grid column
  beside it. A NURBS chart now scales `v` by its averaged first fundamental
  form, `√(G/E)` (thread flanks keep their sheared metric chart, recovered
  cylinder walls the squared box). No grid or boundary point moves, so only
  connectivity changes (the coil keeps its exact triangle counts); it has no
  inward facets or slivers and its longest side edge is 0.30.
  Mesh-derived goldens moved with the connectivity: the hammer holder's
  approximate fillet areas at deflection 0.08 by at most 9e-4 relative
  (each still within 3e-3 of its exact integral), near-zero tangent edge
  angles in their last digits with every verdict unchanged, the synthetic
  fillet's area to 5π within 1e-15, and a 0.01-deflection measured volume
  by 1.4e-12.
* **algo,math:** exact booleans against a NURBS face of many spans (a
  helical sweep side covering every turn) silently dropped the tool: a box
  straddling a half-coil's wire fused into the coil alone and intersected
  into the whole box. The FF broad phase bounded a NURBS face by samples of
  its boundary, which on a tube half lie on the wire's middle radius, so the
  faces past it were never paired; it now adds the control-net box for a
  face that spans its whole carrier and bulges past that boundary. Plane ×
  NURBS sections seeded from a fixed 32 × 32 grid, under one sample a span
  on such a face, and chained into fragments; the grid now takes four
  samples a knot span per direction (32 at least, 4097 at most). A section
  loop lying wholly inside an open patch now comes back closed instead of
  open by a grid spacing. That pair now refuses typed: the exact pipeline
  still does not split a curved NURBS face by open sections. The letter-pocket
  gate fixture moved to a pocket the raw GFA still leaves open, since the
  original one now meets letter flanks the old box missed (they bulge up to
  0.036 past their sampled edges).
* **operations:** blend-group edits after a rounded cap was shortened into
  its shoulder. A cap lowered with sampled permission (A1) re-rolls its rim
  over the sampled corner patches, and those sampled rim bands made every
  later group edit refuse: a band radius (`resize_blend`, A2) with "blend end
  face .. is a nurbs surface", a boss diameter (`resize_cylindrical_face`, A7)
  with "move-face does not support face .. (nurbs)". The group route now
  lifts such a cap clear of its shoulder on its private copy, edits the
  lifted body, and lowers the cap back with the permission its own sampled
  rim bands were built with; planes, cylinders and tori stay analytic and no
  sampled face of a new kind is made. Lifting now also handles a walked
  corner (a smaller convex band run up the shoulder, after A2) and a boss
  foot a chamfer runs round (after A6), and group removal maps a seam ruling
  onto an open sharp arc. On the filleted Gentle-Gecko with its R1 rim the
  video's full order — z61.2, z26, A2 R1.9, A3, A4, A6, Ø14.6 -> 17 ->
  (21.1 preview) -> 14.7 — builds on one body, each group edit matching its
  fresh construction with the cap lowered last.
* **blend:** a plane-plane chamfer next to a reversed planar face (an earlier
  chamfer's stripe, a cut's tool face) put the band's contact on the face's
  extension: the contact direction read the wire flag without the face's
  reversal. The twelve-edge closed bottom outline after the free-end chamfer
  (A6 after A4) was refused with "trimming failure" for that reason; it now
  mitres round the chamfer stripes' feet.
* **blend:** the cap contour of a rounded cap lowered into its shoulder now
  crosses a walked corner (a smaller convex band's run into its seam round),
  solving on its resolved stations.
* **algo:** three overlapping boxes now fuse to the same exact 26748 mm³
  solid in every grouping and order (OpenZCAD #1246). A section ending at
  a planar wall's reflex corner could become an out-and-back spur in the
  greedy face walk, leaving the wall unsplit and the union open. A qualified
  one-section planar spur now uses the existing DCEL trace when it refines
  the partition and passes the boundary, winding and loop-health checks.

### Changed

* **operations:** `chamfer_v2` still chamfers exactly its selection, but when
  the selection does not build and ends inside a longer tangent chain whose
  chamfer does, the refusal is the new
  `OperationsError::ChamferTangentChainRequired { selected, chain, reason }`
  (code `chamfer-tangent-chain-required`) naming the chain, instead of the
  selection's own refusal. Other refusals are unchanged.

### Performance

* **operations:** a fillet's volume postcondition classifies the blended
  edges' convexity with the exact prepared classifier, falling back to the
  robust mesh classifier only for an edge it cannot answer. The mesh
  classifier tessellated the whole input at an absolute 0.01 deflection for
  these few probes: on an r 73.5 sphere carrying an r 6 boss that was a
  271 k-triangle mesh per engine attempt and 90% of an r 2 seam fillet,
  which drops from 1.59 s to 0.18 s natively (1.72 s to 0.20 s tilted).

### Added

* **operations,wasm:** choose where on its path an exact sweep's profile
  stands (`ExactSweepOptions::position`, `sweepExactWithOptions` option
  `"position"`: `"auto"`, `"intersection"`, `"closestPoint"` or
  `"closestEndpoint"`, measured from the profile's area centroid). The
  profile is never moved; from a point inside the path the sweep runs both
  ways, built as one exact sweep from the path's start with the profile
  carried rigidly back to it. A missing intersection, a closed path and an
  orientation-keeping sweep are refused by type.
* **operations,wasm:** round the corners of an exact sweep
  (`ExactSweepCorner::Round { radius }`, `sweepExactWithOptions` options
  `"corner": "round"` and `"cornerRadius"`): each corner between two
  straight runs is replaced by the arc of that radius tangent to both, so the
  profile turns about its axis as exact tori and cylinders instead of
  folding across a mitre. A corner beside an arc is rounded too when the
  arc lies in the corner's plane (the fillet centre is where the two sides,
  offset by the radius, meet). A radius that does not fit or lies inside
  the profile, and a corner out of the arc's plane, are refused by type.
* **operations,wasm:** an exact sweep can keep the profile's orientation
  (`ExactSweepOrientation::KeepProfile`, `sweepExactWithOptions` option
  `"orientation": "parallel"`): the profile is translated along the path,
  never turned, so every face is the exact translational surface of a
  profile edge along a path edge. The path may hold any curve the kernel
  holds exactly, splines included, and corners, which crease the body; it
  must run steadily away from the profile's plane, certified on its Bézier
  spans, or the sweep is refused.

* **operations,wasm:** loft along a guide curve (`loft::loft_with_guide`,
  `loftWithOptions` option `"guide"`: `{degree, knots, controlPoints,
  weights?}`). The guide passes through one corner of every straight-edged
  section, which becomes that section's connection start, and the loft
  follows it exactly: each corner's rail is the guide plus that corner's
  offset from it, interpolated between sections linearly (ruled) or smoothly.
  Polynomial and rational guides (arcs) are summed exactly, in homogeneous
  form for rational ones. Curved sections and unequal corner counts are
  refused as unsupported, as is a guide whose rails double back; a guide
  that misses a section, meets the sections out of order or is unclamped is
  refused as invalid. Each section is wound about the guide on its own, so
  opposite windings still pair corner for corner.

* **operations,wasm:** loft connections (`loft::loft_with_connections`,
  `loftWithOptions` option `"connections"`: one `[x, y, z]` vertex per
  section). Each section's correspondence starts at its chosen vertex: its
  outer loop is re-entered there, nothing moved, so vertex k of every section
  connects to vertex k of the next counted from those starts. A point that is
  not a vertex of its section, a count mismatch, and connections with an
  apex point are refused by type.

* **operations,wasm:** twist and scale an exact sweep along a straight path
  (`exact_sweep::sweep_exact_with_options`, `sweepExactWithOptions`). The
  profile, square to the path, turns about and scales uniformly about the
  path's line, both linearly in the distance travelled. Without a twist the
  result is exact planes, cones and ruled NURBS; with one the side faces are
  certified screw fits (`extrude::similar_twist` pairs each control point
  with its own offset from the axis, so a scale is an exact similarity). A
  twist or scale along an arc, a corner or a closed path, or with a tilted
  profile, is refused as `Unsupported`; unknown options are refused, never
  ignored. Default options are `sweep_exact` unchanged.

* **operations,wasm:** wrap a planar profile onto a cylinder
  (`wrap::wrap_profile_solid`, `wrapProfileOnCylinder`), preserving arc
  length, as the solid between two radii: the material an emboss adds or an
  engrave removes. A profile in a plane parallel to the axis maps its
  arc-length and axial coordinates to angle `s / R` and height. Inner and
  outer faces are exact cylinders; an edge along the axis walls a radial
  plane and one across it a plane square to the axis, with straight and
  circular edges. Every other edge (an oblique line wraps to a helix, an arc
  or spline to a curve with no rational form) is a cubic B-spline certified
  within `1e-7` of the wrap's scale by the Hermite remainder, from a
  fourth-derivative bound built from the profile curve's own derivative
  bounds, fitted span by span between a spline's knots and joined `C⁰`;
  its wall is the exact ruled surface between the inner and outer
  fits, every ruling radial. A wrapped region of area `A` encloses
  `A·(ro² − ri²)/(2R)`. A profile not parallel to the axis, one spanning a
  full turn (its angular extent certified from samples and a bound on how
  fast the angle moves between them), a rational curve other than a circle or ellipse and an empty
  radius range are refused, leaving the topology unchanged. Arc length is
  measured along the profile plane itself (`axis × normal`, the normal
  turned away from the axis), so turning the reference direction moves the
  wrap round the axis without scaling it, and a region lands under where it
  is drawn whichever way its plane faces.

* **operations,wasm:** wrap a planar profile onto a cone
  (`wrap::wrap_profile_on_cone`, `wrapProfileOnCone`), preserving arc length
  through the cone's development, as the solid between two normal offsets
  from it. The profile (in a plane parallel to the axis) is read as the
  flattened cone about its apex: its coordinates are arc length and length
  along the generator from the circle at a chosen axis point. Inner and
  outer faces are exact cones (a cone offset along its normal is a cone
  with the same axis and half-angle). Every edge is a cubic B-spline
  certified within `1e-7` of the wrap's scale, from a closed-form
  fourth-derivative bound: the development map is homogeneous about the
  apex, so its derivatives are bounded through Wirtinger derivatives of
  `w^p·w̄^q`. Each wall is the exact ruled surface between an edge's inner
  and outer fits, which share their spans; every ruling is the normal
  segment. An annular sector of the development encloses its closed form
  within `1e-6`. A profile reaching the apex, one spanning a full turn of
  the cone, an offset past an apex and a degenerate cone are refused,
  leaving the topology unchanged. Measured by `solid_volume`, a cone face
  trimmed by a curved `(u, v)` boundary still reads to the face
  integrator's boundary chording (a wrapped disc reads 1.3e-4 low; a fine
  mesh converges on the closed form).

* **operations,wasm:** exact path sweep along lines and circular arcs
  (`exact_sweep::sweep_exact`, `sweepExact(face, edges)`). The profile stays
  where it is and is carried by the path's rigid motions — a line translates
  it, an arc turns it about the arc's axis, which along a tangent-continuous
  chain is exactly the rotation-minimizing frame — so nothing is sampled: each
  profile edge sweeps into one face per path segment, a plane, cylinder, cone
  or torus where the pair has one and the exact rational tensor product of the
  edge with the motion otherwise. A circle swept 270° about r = 30 is one
  torus band and two caps at the closed-form volume (the sampled `sweep` built
  902 planes, 2.16% short); a line–arc–line bend is two cylinders and a torus
  quadrant. A corner between two straight runs is mitred exactly: the joint
  section is the profile projected onto the bisector plane, which both runs'
  prisms cut in the same curve (a round profile meets on an exact rational
  ellipse), so an L is two cylinders at the area times the centre-line
  length. Path edges may come in any order and direction; a closed chain
  builds a capless ring. A corner next to an arc, a path edge that is not a
  line or circular arc, a profile that reaches an arc's axis or lies along
  the path, a run too short for its mitres and a chain that passes closer to
  itself than the profile's reach are refused, leaving the topology
  unchanged. `sweep`,
  `sweepWithOptions` and `sweepAlongEdges` are unchanged.
* **operations:** `solid_volume` reads a body of planes and four-sided curved
  windows (every non-planar face an unholed cylinder, cone, torus or NURBS
  patch bounded by four edges, no sphere) off its certified face integrals,
  as it already did for caps and full-turn bands. The whole-solid mesh read a
  circle swept round a bend 5.7e-4 low; the certified reading is its closed
  form. Every guard of the certified route still applies; a declined body
  keeps the mesh.

* **topology,io,wasm:** whole-session snapshots. `Topology::image_view` /
  `to_image` / `from_image` (`remus_topology::image`) expose a topology as
  plain data, every arena slot verbatim with retired tombstones, the pcurve
  index, attributes and the whole journal with its recorded ticks, and
  rebuild it after structural validation with a fresh cache lineage.
  `remus_io::snapshot` encodes that image as a canonical little-endian binary
  with a magic, a format version, a build identity and a 128-bit digest, and
  refuses truncated, corrupt, foreign or inconsistent input before building
  anything. The kernel binds it as `snapshot()` / `fromSnapshot(bytes)`,
  carrying its handle counters too, so a restored session issues the same
  handles and journal entries as the original. Consumer guide:
  `docs/kernel-snapshots.md`.
* **operations,wasm:** exact in-place helical sweep
  (`helix::helical_sweep_in_place`, `helicalSweepInPlace`). The profile is
  screwed about an axis from where it sits (no radius parameter, no move to
  a helix start), and each profile edge sweeps into one round rational NURBS
  face over every turn instead of path-sweep facets: a radius-1.5 wire 12
  from the axis, pitch 5, three turns, is 2 planar caps and 2 NURBS sides
  and measures within 2e-10 of the exact screw volume. Only the axial rise
  along each rational arc span is approximated, within `1e-6·|pitch|` (70
  spans per turn). Profiles touching, straddling or encircling the axis and
  coils that would overlap are refused. `helicalSweep` is unchanged.
* **blend,operations:** two chamfer chains that meet now build on one body,
  in either order. The floor-chain assembler closes an open run of a
  straight band on planes that are not square to it (an earlier chamfer's
  45° stripe across the corner): the band runs on until its plane leaves the
  corner, wholly onto a wider stripe, or across a narrower stripe and into
  the face beyond, cutting each crossed plane once along an exact straight
  edge. Square ends are built as before. Blend-group recognition accepts a
  chamfer stripe whose end vertices lie between its contacts, and the
  re-blend planner retries the chamfer stages in reverse order. On the
  filleted Gentle-Gecko the free-end 0.7 and bottom 0.8 chamfer chains (A4
  and A6) now build together after A2 and A3, and the boss diameter
  12 -> 14.6 -> 17 -> 14.7 rebuilds both after each edit.
* **operations:** blend-group edits on the video's cumulative workflow. A
  recognized group now holds equal-distance chamfer stripes (planes along
  straight edges, cones along circles, read from their two supports' exact
  section; new `BlendMemberKind::{ChamferBand, ChamferCorner}` and
  `BlendMemberForm::{Plane, Cone}`), a walked transition that continues an
  exact band (reported with its measured deviation), and lofted arc patches
  such as a round's turn over a smaller band's end. Removal restores the
  chamfered sharp edges exactly, and the re-blend plan rebuilds chamfer
  chains after every fillet (`StageBlend`), as tangent-chain chamfers where
  the stripes were cut round blend feet. On the filleted Gentle-Gecko the
  boss diameter 12 -> 14.6 -> 17 -> 14.7 now resizes after the bottom 0.8
  chamfer chain, after A2 (band R4 -> 1.9), after the A3 R1 round and after
  the free-end 0.7 chamfer chain, each matching its fresh construction.
  `fillet_cascade` falls back to `blend_cluster::fillet_through_blend_group`
  when a chain runs into a group the reorder cannot take apart: an R2 round
  across an R1.9 band now builds, largest first.
* **operations,wasm:** direct edits through a recognized blend group
  (`blend_cluster::{plan_reblend, reblend_restoration,
  resize_band_through_group, resize_cylinder_through_group}`). When the
  per-band path refuses, `resize_blend` (WASM `resizeBlend`) removes the
  band's whole dependent group to its exact sharp parent and re-fillets it
  in planned stages with the band at its new radius, and the partial-turn
  `resize_cylindrical_face` (WASM `resizeCylindricalFace`) removes the group
  a boss wall supports, resizes the sharp wall exactly and re-fillets the
  group at its recorded radii. On the filleted Gentle-Gecko this rounds a
  convex top band R4 to 1.5 or 1.9 with the seams and shoulder at R4, and
  walks the boss diameter 12 to 14.6, 17, 21.1 and 14.7. An unbuildable
  radius set (a concave R2 seam under an R4 shoulder) or an oversized
  diameter is a typed refusal (`blend-cluster-reblend-failed`, or the sharp
  resize's topology change) that leaves the body unchanged; the route runs
  on a private arena, so a refusal allocates nothing.
* **operations,wasm:** a cylindrical wall whose seam with a sphere carries a
  rolling-ball fillet resizes with it (`resize_blend::
  resize_cylindrical_face_reblended`, WASM `resizeCylindricalFaceDetailed`
  with `allowApproximate`). The band is removed to the exact sharp seam, the
  wall is resized and the measured radius is rolled back on in one
  transaction. A coaxial (exact torus) band is rebuilt exactly; an off-axis
  sampled band is rebuilt at its own approximate quality only with explicit
  permission and is disclosed with both bands' measured envelope deviations.
  `resize_blend` accepts the cylinder × sphere support pair for a torus band,
  and the exact-only `resize_cylindrical_face` carries an exact seam torus.

* **blend,operations,wasm:** fillets answer to an operation context.
  `blend_ops::fillet_cascade_with_context` and `fillet_v2_with_context` run
  the same engines under the context's cancellation token and a new
  `WorkBudgets::blend_walk_steps` cap (default unbounded), polled at every
  walker step, engine attempt and validation, and refuse a cancelled or
  over-budget run as `MathError::Cancelled` / `ResourceLimitExceeded`
  (resource `blend_walk_steps`) with the topology rolled back. The WASM
  twins `filletDetailedWithCancellation` and
  `filletV2DetailedWithCancellation` take an `OperationCancellationToken`
  and optional `maxWalkSteps`, project refusals as `cancelled` /
  `resource_limit`, and report `details.walkSteps`.
* **offset,operations,wasm:** `OffsetError::UnsupportedMoveFace` carries a
  typed `cause` (`UnsupportedMoveCause`: `UnsupportedNeighbor` with the
  selected face, its surface type and the shared edge; `PartialReversedWall`;
  `Unclassified`), with stable `code()` names. The WASM boundary projects the
  refusal as `unsupported` / `unsupported_move_face` with that cause as
  `details.reason`, and `resizeCylindricalFaceDetailed` returns it as a typed
  result, so a resize of a boss on a sphere or a blind bore in one is told
  apart from other failures without parsing the message. Adding the field
  breaks native code that constructs the variant or matches it without `..`.
* **operations,math,wasm:** `cut_thread` / `cutThreadDetailed` cut tapered
  (pipe) threads: `CylinderThreadOptions::taper` / spec
  `taper: { ratio, smallEnd: "start" | "end", gaugeOffset? }`, with
  `majorDiameter` the major diameter on the gauge plane. The thread is cut
  from a cylindrical face (a male taper on a boss, a female one in a bore; a
  cone face still refuses with `thread:not-a-cylinder`), so the band proof
  stays exact and the kernel cuts the taper with the thread. Crest and root
  lands are exact cones; flanks are conical screw surfaces, certified fits
  of the sweep that carries every flank point along its own radius
  (`nurbs::conical_screw`, `extrude::conical_twist`). Flank angles are those
  of the axial section and the pitch is along the axis, as NPT (60°, 1:16)
  and BSPT R/Rc (55°, 1:16) measure them; `ThreadForm::npt` and
  `ThreadForm::bspt` give those forms. **The BSPT profile is approximate:**
  the standard's rounded crests and roots are flats at the standard's major
  and minor diameters (up to `0.024·P` off inside those arcs). A tapered
  thread takes chamfered and runout ends like a cylindrical one.
  `details.geometry` gains `taperAngle` (half-angle, degrees) and
  `majorDiameterAtStart|AtEnd`, `minorDiameterAtStart|AtEnd`. A ratio outside
  `[0.001, 0.25]` refuses with `thread:taper-out-of-range` (below 1 in 1000
  the lands' cone faces are too slender to evaluate to the reported bound);
  `thread:cylinder-too-small` is decided at an external thread's large end
  and `thread:bore-too-large` and `thread:too-deep` at the small end. Not
  covered: a pipe thread carried past where its major cone meets the pipe
  (the standard's imperfect threads), which refuses with
  `thread:cylinder-too-small`; parallel Rp / NPS threads are ordinary
  cylindrical threads. Native `CylinderThreadOptions` and `ThreadGeometry`
  gain fields.
* **operations,wasm:** a thread that stops short of the end of its face can
  run out against the collar. The existing `start` / `end`
  `{ "kind": "chamfer", "angle": 45 }` used to refuse there
  (`thread:invalid-parameter`); it now builds a runout: a cone that sits on
  the crest at the end plane and falls to the root `depth / tan(angle)` into
  the thread, so the groove fades out with no undercut. `ThreadEnd::Runout` /
  `{ "kind": "runout", "angle": 45 }` asks for that finish by name at either
  kind of end, for a thread that ends at the end of its face against a
  shoulder. The runout is built into the thread without a boolean: the cone
  over each groove is cut along its generators into pieces of at most half a
  turn. `details.geometry.start` / `.end` report the finish built and its
  axial reach, and `details.faceRoles` names every thread face (`crest`,
  `root`, `flank.upper`, `flank.lower`, `chamfer.start|end`,
  `runout.start|end`; `ThreadOutcome::face_roles`). Chamfers or runouts that
  reach past each other now refuse with `thread:ends-overlap` instead of
  `thread:invalid-parameter`; finishes that meet exactly build. Native
  `ThreadGeometry` and `ThreadOutcome` gain fields, which breaks code that
  builds them with a struct literal.
* **operations,wasm:** thread ends can be chamfered (`ThreadEnd::Chamfer`,
  spec `start` / `end` `{ "kind": "chamfer", "angle": 45 }`): a cone from just
  inside the root on the end plane tapers the first turn out instead of ending
  in a full-depth wedge, for clean prints and an easy start. The chamfer is
  built into the thread without a boolean, its flank–cone curves fitted as
  certified conical helices.
* **operations,wasm:** `cut_thread` / `cutThreadDetailed` cut a screw thread
  along a solid's boss (external) or bore (internal), over the whole face or a
  band of it from `offset`. The form is trapezoidal with independent flank
  angles, crest and root flats, any number of starts and either hand, which
  covers ISO metric and unified threads as well as print-oriented forms
  (steep lower flanks, square flanks, wide flats). Results report `quality: "approximate"` with a proven
  `deviationBound` and the thread's dimensions; a feature crossing the band,
  a span past the face, a thread larger than the boss or smaller than the
  bore refuse with typed `thread:<reason>` codes, and the input solid is kept.
* **operations,wasm:** `make_gear` / `makeGearDetailed` build involute external
  spur gears, internal (ring) gears and straight racks as one extruded outline.
  Involute flanks are certified cubic B-splines: results report
  `quality: "approximate"` with a proven `flankDeviationBound` (racks are
  exact). Dimensions, guideline warnings and typed `gear:<reason>` refusals
  are returned as data.
* **operations,wasm:** `cut_gear_teeth` / `cutGearTeethDetailed` cut gear
  teeth into a solid's boss (external) or bore (internal), keeping its
  diameter or using a given module; the input solid is kept. External teeth,
  spur, helical or herringbone, run along the whole face or over a band of it from `offset`, collars of the
  boss staying on either side, with tips flush or turned down below them;
  internal teeth likewise run along the whole bore or over part of it. A
  feature crossing the tooth band or a span reaching past an end of the face
  (`gear:span-outside-face`) refuses with a typed `gear:<reason>` code. Gear results now name every gear face
  (`faceRoles`, e.g. `tooth[3].flank.plus`) and report the `module`.
* **operations,wasm:** helical gears. `GearParams::helix_angle` and `hand`
  (`helixAngle` in degrees, `hand: "right" | "left"`) make external and
  internal helical gears, standalone or cut into a boss or bore (ISO 21771:
  normal module, pressure angle and coefficients). The transverse profile
  turns along the axis; lands concentric with the axis stay exact cylinders
  while they sweep less than a full turn (longer ones are swept, since a
  cylinder face cannot cover itself twice), and flanks and fillets are
  certified swept surfaces whose
  `flankDeviationBound` covers the exact involute helicoid. Results report
  `transverseModule`, `helixAngle`, `lead` and `spansAlongAxis`. Helical
  racks refuse for now.
* **operations,wasm:** herringbone gears. `GearParams::herringbone`
  (`herringbone: true`) reverses a helical gear's hand at the middle of the
  face width, standalone or cut into a boss or bore. The two twisted halves
  share their mid-plane edges and form one solid without a boolean. Each
  half's swept faces carry `.start-half` or `.end-half` on their role.
  `GearOutcome::face_roles` now pairs each face with a `GearFace` (its
  `GearFaceRole` and the half) instead of a bare `GearFaceRole`.
* **operations,wasm:** straight bevel gears. `make_bevel_gear` /
  `makeBevelGearDetailed` build a gear on a pitch cone set by its tooth
  count, its mate's and the shaft angle (default 90°), with teeth tapering to
  the cone apex and a flat heel and toe. Flanks are certified fits of the
  spherical involute (`quality: "approximate"`, with a proven
  `flankDeviationBound`); tip and root lands are exact cones. Results report
  the cone angles and distances; refusals carry them when the parameters
  admit them. The new tapered extrusion (`extrude::taper`) sweeps a planar
  profile toward an apex.
* **operations,wasm:** worm gears. `make_worm` / `makeWormDetailed` build a
  cylindrical involute (ZI) worm from its axial module, starts and diameter
  factor (lead angle up to 45°): its thread flanks are certified fits of the
  involute helicoid (`flankDeviationBound`). `worm_wheel` /
  `makeWormWheelDetailed` give the helical wheel that meshes with it at 90°
  (the worm's hand, helix angle equal to the lead angle) and its
  `centerDistance`. The pair is a crossed helical drive with point contact,
  not a hobbed throated wheel.
* **operations,wasm:** throated worm wheels. `make_throated_worm_wheel` /
  `makeWormWheelDetailed` with `throated: true` wrap the wheel's tips around
  the worm: across the throat they follow the torus that keeps the worm's
  root clearance, and either side of it they stand at the outside diameter.
  Built without a boolean: tip lands become two cylinder strips and an exact
  torus patch, and flanks stop at the throat along certified fits
  (`throatCurveBound`). The flanks stay the crossed helical wheel's.
* **operations,wasm:** double-enveloping (Hindley) worms.
  `make_enveloping_worm` / `makeEnvelopingWormDetailed` build the hourglass
  worm that wraps a wheel of `wheelTeeth` teeth, its thread swept by the
  wheel's straight-sided teeth. Lands and root floors are exact torus patches;
  flanks are certified ruled patches between fitted rails
  (`flankDeviationBound`). New face roles `tooth[k].flank.plus[p]`,
  `tooth[k].tip[p]` and `root[k][p]` name the patches from the start cap.
  `GearFaceRole` gains `FlankPiece`, `TipPiece` and `RootPiece`, which breaks
  exhaustive matches on it.
* **operations,wasm:** double-enveloping (Hindley) worm wheels.
  `make_enveloping_worm_wheel` / `makeEnvelopingWormWheelDetailed` build the
  wheel a Hindley worm drives. Its mid-plane teeth are exactly the
  straight-sided teeth the worm was swept by. Off the mid-plane each flank
  stays straight in every section and is fitted inside the tooth a hob of
  the worm's shape cuts; the hobbed tooth is creased along the mid-plane
  line, so each flank is two faces meeting there. The fit is sampled, not
  proven (`relief`, the largest sampled gap). Tips follow the throat torus
  and stand at the outside diameter beside it; flanks are certified ruled
  patches (`flankDeviationBound`).
* **math:** `nurbs::screw` fits helices and screw-motion swept surfaces as
  NURBS with a proven bound; fits sharing one plan share their knots, so
  neighbouring faces and edges match exactly.
* **math:** `nurbs::hermite_fit::fit_cubic_hermite` fits a parametric curve
  with uniform cubic Hermite spans and a proven remainder bound from a
  caller-supplied fourth-derivative bound.

* **wasm:** `getFaceDraftAngle` exposes signed carrier-local draft angles and
  outward normals; `getPlanarSolidDraft` reports constant angles for every
  planar outer/cavity face. Direct and legacy/V2 batch routes preserve the
  native query's radians, typed refusals and read-only state contract. Carrier
  samples do not test trimmed membership or global undercut/accessibility.

### Bug Fixes

* **blend:** a closed rolling-ball walk on analytic supports (the r 2 seam
  fillet of a cylinder boss fused into a sphere, esaueng/remus#1561) now
  builds its contacts as cubic curves re-solved at evenly spread stations,
  measured within 5e-8 of their supports, instead of chord polylines that
  recorded 1e-7 while sitting up to 0.11 mm off the boss. The blend surface
  shares those curves as its boundary rows, and spine corners are kept. A rim
  that cannot reach the linear tolerance records its measured deviation as
  the contact edges' tolerance (at most 1e-5, or 1e-6 of the rim length).
  The display mesh is closed at every measured setting (it had 286 open
  edges on the sphere's equator at OpenZCAD's 0.0294 / 0.06).
* **check,operations:** the natural-rectangle witness accepts blend bands of
  any degree along the rim, and the qualified face-integral volume re-reads a
  face at Gauss order 8 where orders 3 and 5 disagree, so this fillet's
  volume reads +32.38 mm³ from face integrals rather than a mesh.
* **blend:** a walking fillet on a closed seam whose edges run against their
  curve parameter (the boolean's sphere/cylinder section edges) rolled the
  ball inside the material: the concavity test and the spine tangent read
  the curve tangent instead of the edge's travel direction. The closed
  band's orientation compared normals taken at two different points, and its
  start sat off the cylinder's seam azimuth, which slanted the rebuilt seam
  line off the wall. The consumer's r 2 sphere/boss seam fillet now adds the
  corner material it should (32 mm³; it read +324 mm³ with the band inside
  the body), and an r 0.5 fillet that failed trimming builds. The closed
  band now closes on its own first section, so the face integrators measure
  it exactly.
* **operations:** a coaxial cylindrical resize against a sphere rim (a boss
  on a sphere's pole) is rebuilt by the sphere-rim cell as the exact latitude
  circle at its new station; the sleeve path left a ledge at the old station.
* **check:** the natural-rectangle face integral accepts a full-turn
  degree-(2, 1) band whose one seam arc covers both v-boundaries.

* **operations:** fillets on the edges a planar chamfer leaves on a box build
  as exact cylinder bands. The chamfer's lower contact line, whose ends are
  bounded by a wall and the neighbouring chamfer at once, was refused at every
  radius (an open shell); its band now runs out on both, with the end boundary
  kinked where it crosses their shared edge. The chamfer's upper contact line
  and the mitre between two chamfers no longer stop at the vertex's own
  section and leave a side face bent off its plane (the upper line removed 2%
  too much material at r = 0.25); their contacts run on to the side plane past
  the vertex.

### Versioning

* Adopt the `YYYY.RELEASE.PATCH` Remus scheme, beginning at `2026.1.0`.

### ⚠ BREAKING CHANGES

* **wasm:** batch `getFaceNormal` (`executeBatch` / `executeBatchV2`) now
  returns a planar face's outward normal, flipped by the face's `reversed`
  flag, the same vector as the direct `getFaceNormal`. It used to return the
  stored plane normal, which points into the material on reversed faces such
  as the walls a `cut` leaves (a 2×2×2 box cut by a 1×1×4 box reported `[1,0,0]`
  and `[0,1,0]` for its inner walls instead of `[-1,0,0]` and `[0,-1,0]`).
  Faces that are not reversed, including every primitive face, are unchanged.

* **wasm:** batch `getFaceNormal` now refuses a face that is not planar
  (cylinder, cone, sphere, torus or NURBS) with the direct method's error,
  "invalid input: getFaceNormal only works on planar faces". It used to
  return the surface normal at `(u, v) = (0, 0)`, a point that need not lie
  on the face, without flipping it for a reversed face. For a curved face's
  outward normal at a chosen `(u, v)`, use the direct `evaluateSurfaceNormal`
  or the `outwardNormal` of `getFaceDraftAngle`, which a batch also runs.

* **wasm:** the kernel class is renamed from `BrepKernel`, the predecessor
  line's name, to `RemusKernel`. JavaScript consumers keep a deprecated
  `BrepKernel` alias of the same class in `remus-wasm` (ESM, CommonJS and
  TypeScript) for a transition period; switch to `RemusKernel`, since a later
  release removes the alias. Native Rust callers of `remus-wasm` get no alias.

* **math (Rust callers):** `approximate_lspia` and
  `approximate_surface_lspia` now return `LspiaFit` and `LspiaSurfaceFit`.
  Read the fitted geometry from `.curve` or `.surface`, and inspect
  `.converged` and `.max_error`; reaching the iteration limit can return
  the best measured fit with `converged = false`.

* **check,operations,wasm:** solid-to-solid minimum distance now requires
  complete native sphere pairs or straight-edged planar boundaries (including
  certified affine NURBS planes). Other curved pairs return a typed distance
  failure instead of a sampled/chord result presented as a global minimum.
  Point queries use actual line/circle trim extrema and holes; an unsupported
  boundary that could determine the minimum also refuses. Point queries involving NURBS surfaces or trims retain local numerical
  estimates rather than global certificates.
  Nested bodies measure boundary separation, as point-to-solid queries do.

* **wasm (native Rust callers):** `RemusKernel::checkpoint`, `gcs_new`,
  `sketch_new`, and `assembly_new` now return `Result<u32, JsError>` so handle
  exhaustion fails before allocating. JavaScript keeps the number-or-throw
  contract. `RemusKernel::new` retains its existing signature. Checkpoint IDs
  are opaque: retain the returned ID; `checkpointCount` counts live checkpoints
  and is not an allocation cursor.

* **operations,wasm:** offset path consolidation (B25). `shell` /
  `shell_op::shell` is now exact-only: a solid whose kept faces include a
  NURBS face fails with a typed `Unsupported` refusal naming the face instead
  of silently running the sampled `offset_face` refit (cone/torus inner skins
  are now exact analytic offsets inlined in `shell_op`, never routed through
  the sampled path). `offset_face` keeps its signature but its `samples`
  knob is deprecated — analytic faces are exact as before, and a NURBS face
  now fails exact-only unless the caller opts in. Approximation is available
  only through the paths that disclose it: `shell_outcome_with_evolution` /
  `shell_journaled_with_quality` returning `ShellOutcome` (`Exact`, or
  `Approximate` with the model-unit spacing and sampled source-face indices),
  `offset_face_with_quality` returning `FaceOffsetOutcome`, and the new WASM
  `shellWithQuality` / `offsetFaceWithQuality` direct plus `executeBatch` ops.
  Callers that relied on the silent sampled shell/NURBS offset must opt in
  and read the disclosed quality. The OpenZCAD `kernel-adapter` uses only
  `shell` and `offsetSolidV2` (no `offsetFace` call sites), so no adapter
  change is required.

* **operations,wasm:** the plain boolean entry points are exact-only. Rust
  `boolean`, `boolean_transacted`, `boolean_with_options`,
  `boolean_with_evolution`, and `fuse_solids`/`fuse_all`, and the WASM
  `fuse`/`cut`/`intersect`, `fuseAll`, `*WithOptions`, `*WithEvolution`
  methods and their batch ops, now return the typed
  `ExactOnlyUnattainable` refusal (WASM: category `quality_refused`,
  `kernelCode: "exact_only_unattainable"`) when the exact pipeline cannot
  handle a pair, instead of silently returning a mesh-fallback solid with
  only a `remus_approx` log line as disclosure. Approximation is available
  only through the paths that disclose it: `boolean_with_context` /
  `booleanWithQuality` (without `exactOnly`) and the new
  `boolean_outcome_with_options`, which combines post-processing options
  with an explicit fallback policy and returns a `BooleanOutcome`. The
  `Model` facade is unchanged: it already returns the outcome. Callers that
  relied on the silent fallback must opt in and read the disclosed quality.

* **blend,operations,wasm:** one fillet cascade. `blend_ops::fillet_cascade`
  (walking engine, then the guarded rolling-ball rebuild, each transactional)
  is the policy behind the WASM `fillet` / `filletWithEvolution` / batch
  `fillet`, the facade `Model::fillet`, and `fillet_with_evolution`, so Rust
  and JS callers get the same geometry for the same request. The v1 flat
  bevel is no longer a fillet fallback: a request only a bevel could satisfy
  is refused with the walking engine's error instead of returning a
  chamfer-shaped solid. `remus_blend::BlendResult` gains `engine:
  BlendEngine` (`Walking`, `RollingBall`, `PlanarBevel`, `Mixed`) disclosing
  the engine that produced the result; code constructing `BlendResult` by
  struct literal must set it.

### Features

* **operations,wasm:** result-aware face, edge and vertex history for the
  default V2 offset (B18). `boundary_evolution` induces each result edge's
  and vertex's claim from an exact face map by incidence (`modified`,
  `merged`, `generated`, or `unresolved` with a typed `UnresolvedReason`)
  and checks every claim against the actual result entity sets
  (`EntityCompletenessReport`). `offset_solid_v2_with_entity_evolution` and
  `offset_journaled_with_entities` return it; `offset_journaled` now
  journals edges and vertices too, so their references follow an offset
  instead of severing. Torus seams and a sphere's equator ring stay typed
  unresolved (`ambiguous_incidence`). Offset geometry is unchanged.
* **offset,operations,wasm:** retain the default V2 offset builder's exact
  one-to-one source-face map, expose it as construction-derived evolution,
  journal offsets transactionally, and add direct plus batch
  `offsetJournaled` WASM contracts. Arc-joint and self-intersection-removal
  variants refuse the face-map API rather than publishing stale provenance.
* **wasm:** expose all six NURBS SSI work budgets through the direct
  quality/cancellation booleans and batch quality booleans, with shared bounded
  integer validation and unchanged defaults.
* **context:** make the caller's NURBS SSI Newton-iteration budget authoritative
  across seed discovery and marching, with cooperative cancellation inside the
  refinement loop.
* **context:** replace SSI seed subdivision's hard-coded recursion depth with
  the caller-owned `WorkBudgets::subdivision_depth` cap; depth 0 performs no
  recursive split and the default depth 6 preserves prior behavior.
* **wasm:** expose the Newton-iteration and seed-subdivision caps to JS — additive optional
  `newton_iterations` argument on `booleanWithQuality` and
  `booleanWithCancellation` alongside `subdivision_depth`, and optional
  `newtonIterations` / `subdivisionDepth` fields on the `executeBatch`
  `booleanWithQuality` op; values are validated as non-negative integers within
  the public work budget, and omitting them reproduces prior behavior exactly.

### Bug Fixes

* **algo:** a boss whose wall pokes 1e-9 to 5e-5 past a block side fuses
  exactly instead of refusing. Near-tangent line-cylinder crossings settle on
  the closed-form roots, and the planar splitter keeps the thin lens the
  side's chord cuts off the boss's disc: arcs on a plane keep a curved pcurve
  down to the linear tolerance, sections and material are judged against the
  true lines and circles along straight edges, and a thin loop that does not
  retrace itself is a region, not a sliver or a hole.
* **operations:** `solid_volume` measures a boss fused a hair (1e-7, 1e-8)
  past a block side exactly. The cylinder sliver along the side has seams
  that lean off their rulings, or rims written as lines, which the exact
  cylinder integral declined, so the volume came from a chorded mesh: 21712.33
  against 21713.27.
* **algo:** booleans whose coplanar caps put one body's outline inside the
  other's cap face — a prism standing on a cylinder's cap, a tooth ring fused
  into a groove of a boss — split that face exactly instead of refusing or,
  for a few tooth counts, returning a wrong volume. A straight section that
  crosses nothing on a planar face is kept when it lies in the face; a
  section circle that never enters a planar face's material no longer weaves
  a phantom region; vertex-on-edge incidence takes the exact foot on lines
  and circles; edge-edge crossings found between sampled polylines are
  settled on the true curves (a flank running up to a rim no longer crosses
  the rim's polygon short of it); an edge endpoint on a surface is no longer
  reported a little inside the edge; narrow partial-arc cylinder faces (gear
  tip and root lands) keep their section arcs; faces left unsplit take the
  split images of their curved edges; and a rim's quarter-turn arrangement
  station is not added beside a split already within 1/64 turn of it.
* **check:** a full-turn cylinder band whose rims arrive in many arcs (a
  collar beside flush gear teeth, its rim split at every tip) integrates over
  its exact `(u, v)` rectangle instead of refusing past the 4096-point trim
  budget, so `solid_volume` and `mass_properties` measure such bodies exactly.
* **algo,operations:** `resize_cylindrical_face` no longer refuses small radius
  changes. The resize sleeve leaves a thin annulus on each cap, and two
  boolean-builder tests read it against the chords of its circles: same-domain
  detection missed the hole around it and paired it with the coplanar face
  outside, and the split-cap interior search stepped past it into the hole.
  Both now decide line and circle boundaries on the curves. A bored cylinder
  of r 12.25 refused ±0.05 and one of r 24.5 refused ±0.1; every step now
  resizes to one analytic wall.
* **operations:** a bore whose rims are rounded onto perpendicular planar caps
  now carries its rounds to the new radius (remove the rounds, resize the sharp
  wall, roll the same radius back on) instead of leaving them at the old one.
  The sleeve cut met the round at its tangent boundary and refused: an r 6 bore
  with a 1 mm rim round refused every growth. Bosses keep the sleeve path.
* **operations:** growing a cylindrical boss now adds only the sleeve between
  the old and new radii. It fused a solid cylinder of the new radius, which
  also filled any bore inside the boss, so growing the outer wall of a turned
  part around a bore refused.
* **algo:** a plane holding one of a torus face's rim circles (a cylinder cap
  level with a fillet band's tangent rim) now takes that rim's exact boundary
  arcs as its section. The sampled plane × torus trace of the rim sat on the
  face boundary, where face restriction kept arbitrary pieces of it and
  slit the fillet face open.
* **algo:** the ray-cast point classifier tests planar faces against their
  circular edges exactly. It used inscribed polygons (17 points per full
  circle, four chords per arc), whose chords fall short of the rim by up to
  1.7% of a full circle's radius and more on a split rim, so points just
  inside a circular boundary could classify Outside.

* **algo:** the point classifier now reads a torus fillet band as its exact
  torus when a rim of the band is split into arcs, as STEP writers emit a
  full-revolution fillet whose rim meets a neighbouring face's seam. It used
  to fall back to a flat boundary polygon that horizontal rays never crossed,
  so points level with such a fillet classified Outside. A boolean then
  dropped the faces sampled there: resizing the bore or wall of an imported
  revolved part refused with `exact_only_unattainable`.

* **algo:** the ray-cast point classifier no longer double-counts crossings
  near the rims of a partial cylinder face whose trim is not a rectangle in
  its `(u, v)` chart (a helical gear's tip and root lands, bounded by
  helices): it tests the hit against the face's trim polygon instead of the
  rectangle spanning every angle the face reaches. Rectangular patches keep
  their model. A cut against a helical gear's bore discarded a coplanar cap
  and left an open shell.

* **algo:** exact booleans against coaxial tubes, the steps of cutting gear
  teeth into an existing cylinder. A turned groove whose tube caps lie inside
  the cylinder and whose outer wall stands outside it no longer refuses
  (the cap annulus outside the cylinder sampled its interior inside its own
  hole). A tube wall coincident with an existing cylinder no longer depends
  on the two seams lining up: a mismatched seam refused, or, for a cut whose
  caps lie inside the cylinder, returned the uncut body. A planar face whose
  inner wire is not a circle (an internal gear's tooth outline) now splits
  along nested coaxial section circles.
* **math:** point-to-surface projection no longer stalls where a partial
  derivative vanishes, as along a fitted involute flank leaving its base
  circle. `solid_volume` of a gear on its shaft read its clamp mesh, 1.6e-4
  low, at coarse deflections; it now takes the exact face integrals at every
  deflection.
* **operations:** `face_area` of a planar face bounded by polynomial NURBS
  edges (cubic flank traces, for example) integrates them exactly instead of
  sampling the whole boundary; a bored gear cap read 2.6e-5 high.
* **operations:** a fillet whose tangent chain runs over the end arc of an
  earlier convex fillet band of the same radius now rounds that stretch as an
  exact sphere triangle, bounded by three great circles, instead of a lofted
  NURBS patch. Filleting the edges of a part one at a time at one radius now
  gives the all-exact body that filleting them together gives, and
  `exactOnly` fillet requests on such parts no longer refuse with
  `exact_only_unattainable`.
* **io:** STEP export no longer uses `TRIMMED_CURVE` as edge geometry, which
  ISO 10303-42 advanced B-reps do not allow and other CAD readers reject
  (a cylinder's caps imported with no edges and the solid had no volume).
  Every `EDGE_CURVE` now names its basis line, conic or B-spline, with
  `same_sense` giving the edge's direction along it. A NURBS edge using only
  part of its carrier exports that carrier restricted to its span, so the
  knot domain keeps the exact parameter authority on reimport; such an edge
  comes back with the restricted carrier. Importing `TRIMMED_CURVE` edge
  geometry from other systems is unchanged.
* **wasm:** malformed optional naming and journaled-extrusion arguments
  refuse before mutation in both batch APIs; omitted and null values keep
  their existing defaults.
* **io:** arena carrier validation preserves scale-sensitive frame bounds
  and ellipse axis ordering on both encode and decode.
* **math:** re-orthogonalize nearly parallel analytic-frame references when
  cancellation amplifies roundoff, preserving valid arena round trips.
* **operations,io:** transformed cone-apex pcurves that lose their periodic
  lift are discarded together with their seam partner, preserving STEP
  export. Nonzero line pcurves survive valid scales below their constructor's
  direction floor without changing the mapped parameter range.

* **io:** validate analytic carrier frames and dimensions on arena encode
  and decode, and normalize STEP plane direction ratios before computing
  their offset so valid imports retain the arena contract (B216).

* **io:** mesh import welds far-from-origin parts in linear time: weld cells
  are keyed by the bits of an exactly scaled `f64` index instead of
  saturating `as i64` past 2^63 (B218, review IO-2). OBJ faces are triangulated as they are read, so a
  long `f` line is refused at the first triangle over `max_model_entities`
  instead of after its whole corner list is collected (B217, review IO-9).
* **io:** STEP B-spline attributes are split string-aware, so a name such as
  `'Curve (1)'` no longer shifts the control points and knots; a knot
  multiplicity that is not an integer, or a multiplicity list that does not
  pair one-to-one with its knot values, is refused instead of truncated
  (B219, review IO-10).

* **algo:** planar section loops that only share a span or endpoint with an
  existing hole retain the internal-loop path. Proper crossings still use the
  hole-weaving path. Exact boolean regressions cover both contacts with valid,
  watertight output and closed-form volumes (#1051).
* **topology,operations:** orientation-reversing transforms (`mirror`, and
  `transform_solid`, `copy_and_transform_solid` or `transform_face` with a
  negative determinant) reverse every boundary traversal of the transformed
  faces, so each wire still winds with its face's outward normal. A mirrored
  box reported six face-orientation warnings, and an exact boolean consuming
  it returned shared edges used the same way by both faces (finding F16).
  Surviving pcurves are re-expressed in the reflected chart and follow
  their reversed uses. `Topology::reverse_face_boundaries`
  reverses boundaries in place, keeping loop and coedge identities.
* **operations:** `make_cone` with a zero bottom radius (apex down) now uses
  its base circle in the lateral face opposite to the cap. The cone carried one
  shared edge used the same way by both faces and a lateral face wound against
  its normal, and fuses consuming it inherited the defect (finding F11).
* **algo,operations:** an exact box − pointed-cone cut whose cone crosses one
  box face returns the closed-form volume ([B261](docs/kernel-maturity/roadmap.md#b261)).
  With the base cap inside it removed the apex piece instead; with the apex
  inside it refused. The face splitter now bands a pointed cone lateral at the
  apex, and shell assembly and `remove_wire_spurs` keep the seam pair that
  turns at a cone face's apex instead of excising it as a spur; the holed
  cone mesher ignores that seam pair and synthesizes the apex chart as before.
  Adaptive mass integration evaluates cone volume flux relative to its apex,
  so a cavity apex at the integration reference converges without chasing
  cancellation noise; fixed quadrature and refinement limits are unchanged.
* **io:** STEP plane locations and reference directions follow the canonical
  chart for non-unit normals, including the normalized seed threshold.
  Unrepresentable canonical origins return a typed error instead of emitting
  non-finite placements.
* **algo,check,operations,wasm:** the sphere-minus-box cut in finding F6
  retains the seven spherical octants with closed meshes and correct material
  queries. Sphere primitives use exact circular equator arcs. The no-seam
  splitter accepts qualified complete equator partitions, spherical mesh
  charts check whole native arcs, and qualified great-circle trims use
  analytic containment for ray and boundary queries. Native and packaged
  direct/batch regressions compare volume and area with independent formulas.
  The related literal F8 sphere/box union shares the repair and is qualified
  in both operand orders.
* **algo,check,operations,wasm:** rotated finite-cylinder cuts retain the
  stock crescent in differential finding F3. Qualified circular caps clip
  complete ellipse intervals at boundary events. Oblique cap-plane lines use
  their common disc interval. Regular oblique cylinder sections interpolate
  their junctions with whole-span support and finite-face bounds. Certified cap
  events retain their endpoint authority through pave creation. Qualified full
  two-rim cylinder charts use a clear parameter seam; ellipse validation
  respects arc trims.
  Native and packaged direct/batch regressions check independent material
  grids, volume, opposing coedges, watertight meshes and unchanged operands.
* **algo,operations,wasm:** synthesized coplanar-overlap caps use their
  qualified line/conic boundary area for winding. The full-height
  cylinder-minus-box cut in finding F5 no longer carries eight same-sense
  shared edges around its major-arc caps; the translated cylinder-pair
  crescent in F12 also retains opposing shared boundaries. Signed trims and carriers stay
  intact; unsupported or numerically unresolved loops keep the existing path.
* **algo,operations,wasm:** planar closed line sections that cross or touch an
  existing line-boundary hole are partitioned with that boundary instead of
  becoming overlapping inner wires. Ribbed and pocketed plate booleans retain
  exact B-Rep results; disjoint and nested footprints keep their existing path.
* **wasm:** checkpoint restore retires later opaque sketch, GCS entity,
  assembly, and component handles without reusing their numbers. Restore and
  discard never reuse checkpoint IDs; repeated restore preserves the allocation
  high-water mark. The legacy sketch
  solver's inner point and curve indices retain their dense-array contract;
  use the GCS API when those entities need opaque handles. Batch `fuseAll` and
  `compoundCut` validate every integer handle before lookup or mutation instead
  of truncating values larger than `u32`.
* **operations,wasm:** ruled lofts use exact bilinear carriers for twisted quad
  walls. Smooth lofts share interpolated boundary rails and one parameterization
  across adjacent walls. Both builders validate atomically, rolling back failed
  construction. Independent volume, boundary/carrier, watertight mesh, and
  rollback regressions cover the repaired paths. Guide curves, explicit profile
  correspondence, periodic closure, and G1/G2 end conditions remain pending.
* **check,operations,wasm:** distance witnesses now respect planar holes and
  true circular rims, including closed circles whose endpoints coincide.
  Complete sphere pairs use analytic extrema rather than vertex probes;
  planar pairs include edge-face crossings and cavity walls. Nonfinite
  arithmetic fails instead of publishing an invalid witness. Independent
  regressions retain conservative pruning and repeated-query performance gates.

* **heal,operations,wasm:** make every public healing mutation disclose counted,
  typed repair categories and fail closed behind two independent validators.
  Raw L2 fixer results now explicitly say verification was not performed and
  carry typed refusals for detection-only repairs; verified native, direct
  WASM, and batch entry points roll back invalid, refused, or unverifiable
  results with stable healing diagnostic codes.
* **operations:** the blend volume oracle now has a floor as well as a
  ceiling. On a selection whose edges share one convexity and whose dihedrals
  can be read, a fillet or chamfer must move at least a quarter of the
  material its own cross-section sweeps along those edges (fillet
  `r²·(tan(φ/2) − φ/2)`, chamfer `½·d₁·d₂·sin φ`, angle clamped at 120°) —
  a closed, well-wound result that left the input's volume untouched was the
  one silent no-op every other postcondition accepted. Variable-radius
  fillets are floored at the law's minimum radius. Applies to every public
  fillet/chamfer entry point, v1 engines included.
* **boolean:** the mesh (co-refinement) fallback behind plain `boolean()` —
  and the JS `fuse`/`cut`/`intersect` bindings — now logs at `warn` on the
  `remus_approx` target instead of `debug`, so a caller that did not opt into
  the quality-disclosing entry points still sees when analytic faces were
  lost. Return values and the census probe are unchanged.
* **operations:** make every public fillet/chamfer mutation path fail closed.
  `fillet_variable`, the deprecated flat-bevel `fillet`, and
  `fillet_rolling_ball` are now individually transactional and validate the
  assembled result against the input before returning it: a requested edge
  that carries no blend is a typed `EdgesNotBlended` refusal naming it, a
  result that regresses validation (including face-orientation consistency)
  against the input baseline is refused, and the volume change must be one a
  blend of the requested size can physically produce. The previously
  reachable silent-wrongness outcomes are gone: an oversized variable fillet
  no longer returns a volume-inflated solid as success (r=50 on a 10 mm box
  reported 3242 mm³), a cylinder-edge selection no longer returns an invalid
  canal-surface solid as `Ok`, and a selection naming another solid's edge no
  longer returns a clone of the input with a fresh handle. The flat-bevel
  `chamfer`'s already-validated refusals are now transactional as well, and
  the journaled fillet/chamfer wrappers roll the blend back together with the
  journal if recording fails. The sign-rule oracle's convexity classification
  now retries at shrinking probes so an absurd radius (whose probe overshoots
  the part) still classifies, and its noise floor tracks the measured volumes
  instead of the request's size³ budget. Two results the old gates accepted
  surface as honest typed refusals: the blend-adjacent second-pass fillet and
  the gridfinity lip peak-rim fillet (both were closed, manifold, and
  non-orientable), pending the walking-trimmer completion tracked as bridge
  item B4.
* **wasm:** surface the stable blend failure codes uniformly: batch `fillet`
  now enforces the whole-selection rule identically to the direct binding,
  and the `fillet`, `chamfer`, `filletVariable`, `filletV2`, `chamferV2`,
  `chamferDistanceAngle`, and journaled blend operations attach the
  `blend_failure_code` as the `kernelCode` detail on the structured
  `executeBatchV2` contract and as the message prefix on the direct
  `filletVariable`/`filletV2`/`chamferV2`/`chamferDistanceAngle` bindings
  (previously bare messages).
* **wasm:** optimize the committed browser package and enforce its 8 MiB
  consumer budget against the actual distributed artifact.
* **measure:** integrate planar faces bounded by lines, circles, and parabolas
  exactly, including circular inner wires, instead of reporting a fixed
  256-segment polygon area.
* **algo:** keep thin-wall coaxial blind-bore cylinder seams unsplit across the
  wall/radius boundary and scale sweep.
* **operations:** refuse overlapping linear, circular, and grid pattern
  instances transactionally instead of returning a compound that double-counts
  material.
* **wasm:** preserve the `quality_refused` / `exact_only_unattainable`
  diagnostic through `executeBatchV2` and expose `booleanWithQuality` through
  batch dispatch.
* **topology:** split snapshot restoration into the two contracts its callers
  actually hold. Transactional rollback (`run_transacted` / `run_validated`,
  via the new `Topology::restore_for_rollback`) now undoes retirements staged
  inside the failed operation — previously a rolled-back re-derivation or
  `delete_solid` stayed retired, contradicting the transaction contract. The
  checkpoint barrier (`restore_preserving_handle_slots`) keeps retirements
  tombstoned and no longer restores the face-loop derivation map into
  referencing retired loops or faces.
* **io:** enable serde_json's `float_roundtrip` feature workspace-wide so
  arena documents replay arbitrary f64 values (vertex/edge tolerances, trim
  parameters) bit-exactly; the default float path rounded the last bit on
  parse for roughly one in five arbitrary doubles.

### CI

* `scripts/check-det-hash.sh` ratchets `std::collections::HashMap`/`HashSet`
  in the geometry crates (algo, blend, check, heal, offset, operations):
  the 84 production files that already use them are grandfathered in
  `scripts/det-hash-grandfather.txt`, unaudited; no new file may join, and a
  listed file that stops using them must leave the manifest, so the list only
  shrinks. New order-sensitive code uses `remus_math::det_hash`. The scan runs
  through `git grep` rather than `rg` (not installed on the runner) and treats
  any exit status above 1 as the gate failing to run, per the rules
  `check-remus-rename.sh` already paid for.

### Tests

* pin four mutants the scheduled mutation run found alive:
  `find_edge_surface_crossings`' duplicate window, which no test had asked
  for two crossings on one edge (a line through a cylinder now does);
  `pb_strictly_inside_circle`, reached only through whole booleans before,
  now exercised against a disc directly for both its bound and its rim; and
  `is_uniform_scale`, which needed a matrix that passes one of its two legs
  and fails the other (a shear, and an anisotropic scale). `ccw_arc_trim`'s
  redundant finiteness test — an unkillable mutant, since a non-finite `t0`
  makes `delta` non-finite too — is folded into the test on `delta`.
* **boolean:** qualify the historical tangent-boss operand-loss fix with a
  versioned WASM repro, closed-form ratio/scale oracles, and exact-or-disclosed
  fallback policy checks.
* **fuzz:** add bounded scheduled NURBS construction, evaluation, and
  surface-intersection fuzzing with independent plane-section oracles and a
  clustered-refit regression corpus.
* **fuzz:** add bounded scheduled topology-mutation fuzzing — derivation,
  rollback, checkpoint-restore, and deletion sequences over a bounded box
  against exact-state, stale-handle, atomic-refusal, and closed-form volume
  oracles, with a checkpoint re-derivation regression corpus.
* **fuzz:** add bounded scheduled native-serialization fuzzing — arena
  document round-trips with duplicate roots, shared-shell aliases,
  repeated/aliased compound members, hostile tolerances, and attributes,
  requiring per-position closed-form volumes, bit-exact state survival,
  byte-identical re-serialization, and typed non-mutating refusal of
  corrupted references.
* **fuzz:** add the four remaining bounded scheduled engine slices with
  independent oracles, committed geometric seeds, and native seed tests —
  unplaced-primitive tessellation against the closed-form volume (agreement
  plus no refinement divergence), curve-surface hits re-evaluated onto both
  geometries, solid offsets checked for closed-manifold volume direction
  under a one-sided convex ceiling, and converged GCS sketches re-checked
  by hand-written geometric residuals — all on the weekly schedule.

## 2.130.0

### Features

* **context:** add typed, transactional cooperative cancellation for GFA and NURBS SSI, including the WASM `OperationCancellationToken` contract.

### Bug Fixes

* **wasm,tessellate:** make mesh-quality reports non-vacuous and honor the
  render tessellation's angular tolerance, with cross-drilled ratio/scale
  qualification.

### CI

* Ratchet the semantic `approx_census` output so approximation-path, result
  topology, error, and revolve-surface drift requires explicit review.

### Licensing

* Establish the permanent Apache-2.0 line from the last pre-AGPL fork state.
* Incorporate the non-conflicting fixes from upstream v2.129.15, the final
  permissively licensed upstream release.
* Exclude upstream v3 and later code and regenerate distributable artifacts
  from this source lineage.

### Bug Fixes

* **operations:** rebuild simple analytic cylinders exactly when either cap is
  pushed or pulled, including inward top-cap edits that previously returned
  only the removed slab.

## [3.0.1](https://github.com/esaueng/brepkit/compare/v3.0.0...v3.0.1) (2026-08-08)


### Bug Fixes

* **algo:** band-split a lateral drilled clean through ([#115](https://github.com/esaueng/brepkit/issues/115)) ([f44a033](https://github.com/esaueng/brepkit/commit/c7267968339cf05b9b46ce99ea8ade12a850c827))
* **algo:** keep the protruding cap crescent when a cylinder fuses past a box corner ([#116](https://github.com/esaueng/brepkit/issues/116)) ([8caa538](https://github.com/esaueng/brepkit/commit/f1cef3a050e81191749923405ad5cddf325cc2f1))
* **algo:** veto line sections that only graze a plane face's rim ([#113](https://github.com/esaueng/brepkit/issues/113)) ([dbb033f](https://github.com/esaueng/brepkit/commit/a1b0d6e074af1f43bcaac858a60fb892484e31cb))
* **boolean:** parallel-cylinder sections, circular cap boundaries, and tangent-pinch fuse acceptance ([#117](https://github.com/esaueng/brepkit/issues/117)) ([1e37d75](https://github.com/esaueng/brepkit/commit/2a0a9c7337f67baa0964e21a1aaf2e130d8e5451))
* **math:** emit one breakout loop per angular window in cylinder-cylinder ([#112](https://github.com/esaueng/brepkit/issues/112)) ([db17ef6](https://github.com/esaueng/brepkit/commit/0f4f592e1e98e02ae978401999d60706d10e0b4e))
* **operations:** a corner-diagonal disjoint union is not debris ([#110](https://github.com/esaueng/brepkit/issues/110)) ([483883d](https://github.com/esaueng/brepkit/commit/f0c41846106eb8e91e000fe91286dfd58d048fa5))

## [3.0.0](https://github.com/esaueng/brepkit/compare/v2.129.0...v3.0.0) (2026-08-07)


### ⚠ BREAKING CHANGES

* **io:** STEP files containing `.F.` EDGE_CURVEs on circular, elliptical or NURBS edges — which is most real-world CAD output — now import with different geometry than before. The previous geometry was wrong, but anything pinned to it moves: OpenZCAD's parity corpus will shift, and ADR-011 fingerprints of open conic edges change because their length and midpoint change. Closed conic edges keep their fingerprints, since ADR-011 hashes a four-sample centre and a sign-canonicalized axis, and reversal preserves both. Files written by brepkit are unaffected — the writer never emits `.F.`.

### Features

* add multi-root arena serialization ([aacbd65](https://github.com/esaueng/brepkit/commit/7b0bc0339f1fde25568ade1d0ee4d27b91df62a0))
* add multi-root arena serialization v2 ([7b7197d](https://github.com/esaueng/brepkit/commit/6fa9c430e3b90046f9f5edc21b31128f2ffa53ce))
* add per-solid retirement ([d7c6e2e](https://github.com/esaueng/brepkit/commit/cf724e303601adcc8bb8a1bac9886b5a264d4957))
* add scoped batch operation parity ([579ba04](https://github.com/esaueng/brepkit/commit/4e5cd16cba8c9730b8434d4c74d5b31674b5708d))
* **blend:** chamfer closed circular rims ([#27](https://github.com/esaueng/brepkit/issues/27)) ([3d0c11c](https://github.com/esaueng/brepkit/commit/94a0ab20f037bb2982a098ee1b526e94af4db72f))
* **blend:** fillet drilled plates — corner chains, perimeters, and hole rims ([#38](https://github.com/esaueng/brepkit/issues/38)) ([95d38c2](https://github.com/esaueng/brepkit/commit/17d940ace09e31f9bb129250b37001384b562c6d))
* **blend:** follow G1 ridgelines when filleting, not just the named edges ([#23](https://github.com/esaueng/brepkit/issues/23)) ([638d141](https://github.com/esaueng/brepkit/commit/96660cafeeaedd358e2dc2e29f7afa0c977fe369))
* harden fillet and chamfer evolution ([5b192e1](https://github.com/esaueng/brepkit/commit/8a4a19859253b2941b365319e9936728c43a1cc3))
* harden fillet and chamfer evolution ([938fd11](https://github.com/esaueng/brepkit/commit/d8e134f36a7e6b71f3ab82d280fef9cba0827c2c))
* **io:** STEP import/export fidelity — surface curves, units, voids, swept surfaces ([#37](https://github.com/esaueng/brepkit/issues/37)) ([7f0d8b0](https://github.com/esaueng/brepkit/commit/6c3250dcf6f2f390b4e507df3f9fec02c01fbdde))
* **operations:** expose shell orientation consistency in solid validation ([#1365](https://github.com/esaueng/brepkit/issues/1365)) ([fa06b86](https://github.com/esaueng/brepkit/commit/fa06b860b55a4d28f24c8c25c2ce23600b869b6f))
* preserve rational STEP geometry ([d83dd25](https://github.com/esaueng/brepkit/commit/bb0472e067db04838e2c864ecea0b35565e88d7a))
* **sketch:** add five GCS constraints and truthful solve diagnostics ([2c048e9](https://github.com/esaueng/brepkit/commit/1ab6c11aea89af7e6d4cf0abee15c154599e3a2f))
* **step:** preserve rational STEP geometry exactly ([d491db1](https://github.com/esaueng/brepkit/commit/02457cfaccbbb935cdca7b48884c380ea73bf098))
* **wasm:** 2D polygon booleans, validated hole wires, makeFaceFromWires ([#63](https://github.com/esaueng/brepkit/issues/63)) ([0cb8661](https://github.com/esaueng/brepkit/commit/c96ccd63f2de820b09d962b49e63cae62c9469ae))
* **wasm:** add stable batch error codes ([1d99b1a](https://github.com/esaueng/brepkit/commit/f77e2ff9469cdb91f8b1449bd3701c228dc928ef))
* **wasm:** add stable batch error codes ([fa109f4](https://github.com/esaueng/brepkit/commit/78d8310faed8c9c1aaa32bd6e897e61a6f22d784))
* **wasm:** add structured validation diagnostics ([a7d61b5](https://github.com/esaueng/brepkit/commit/42ba77f42527f033f1eb565356ae56c79d2f060a))
* **wasm:** export several solids into one STEP file ([#36](https://github.com/esaueng/brepkit/issues/36)) ([5a12eaa](https://github.com/esaueng/brepkit/commit/3a3d116ccad471d740bfc2dbcbdbb98cadc353ee))
* **wasm:** report typed fillet errors instead of the silent no-op ([#35](https://github.com/esaueng/brepkit/issues/35)) ([0772969](https://github.com/esaueng/brepkit/commit/b6bd001c4d489752354f72bead6f675925140163))


### Bug Fixes

* **algo,operations:** clear the boundary in 2D interior sampling; miter a swallowed corner fillet ([08c4c0c](https://github.com/esaueng/brepkit/commit/c0662c330023bdfc9cb73442ce72327129f66e41))
* **algo:** analytic torus arm for the ray-cast classifier ([#1300](https://github.com/esaueng/brepkit/issues/1300)) ([8c0c530](https://github.com/esaueng/brepkit/commit/8c0c530a74b248fc1d1623601c20be584576b5af))
* **algo:** canonical same-domain key for closed edges ([#21](https://github.com/esaueng/brepkit/issues/21)) ([1dc4541](https://github.com/esaueng/brepkit/commit/38f8e267458b093df14ad132b71901493d3aaa85))
* **algo:** clip sections to true NURBS boundary arcs, perf-safe ([#1343](https://github.com/esaueng/brepkit/issues/1343)) ([c465e90](https://github.com/esaueng/brepkit/commit/c465e90c3031587cb43af77435a1763f0b53f2ff))
* **algo:** close the 2-tangency quadric-box fuse (parallel half-arc sections) ([#1257](https://github.com/esaueng/brepkit/issues/1257)) ([2024119](https://github.com/esaueng/brepkit/commit/3716b0912a84382843b34c1aa53b50b5c460b0a4))
* **algo:** close the 2-tangency quadric-box fuse (parallel half-arc sections) ([#1257](https://github.com/esaueng/brepkit/issues/1257)) ([b468fcc](https://github.com/esaueng/brepkit/commit/b468fccdc7183549c5ea22d228531b27f85bc365))
* **algo:** close the circle-outside cone∪box fuse (winding-chain band splitting) ([#1259](https://github.com/esaueng/brepkit/issues/1259)) ([c93d821](https://github.com/esaueng/brepkit/commit/7ec9f8abe90841fa1833dacea67a5c333515991e))
* **algo:** close the circle-outside cone∪box fuse (winding-chain band splitting) ([#1259](https://github.com/esaueng/brepkit/issues/1259)) ([4ac422d](https://github.com/esaueng/brepkit/commit/4ac422d81e44bbdeeeaca8a8e17bdf4bc32a689f))
* **algo:** close the kumiko lattice band fuse ([#1302](https://github.com/esaueng/brepkit/issues/1302)) ([719585c](https://github.com/esaueng/brepkit/commit/719585c9264f20c3aa3262f5934a496c215ef0e0))
* **algo:** close the quadric-box inscribed-rim fuse (4-tangency cone/cylinder ∪ box) ([#1254](https://github.com/esaueng/brepkit/issues/1254)) ([aeb752a](https://github.com/esaueng/brepkit/commit/75e7209feb75389674afd1caf54053a406e345da))
* **algo:** close the quadric-box inscribed-rim fuse (4-tangency cone/cylinder ∪ box) ([#1254](https://github.com/esaueng/brepkit/issues/1254)) ([20f2d44](https://github.com/esaueng/brepkit/commit/20f2d447ce432855bc772619fb48fe105fc07d1a))
* **algo:** drop tangency-graze section circles riding the plane-extent margin band ([#102](https://github.com/esaueng/brepkit/issues/102)) ([4f93fc4](https://github.com/esaueng/brepkit/commit/865fd616f028c50c8ff51af94eb09a885174cdce))
* **algo:** emit ellipse section arcs in sub-π spans ([#1262](https://github.com/esaueng/brepkit/issues/1262)) ([93b93bf](https://github.com/esaueng/brepkit/commit/d712982000d364f08b428d5b738bd385dbddb8df))
* **algo:** emit ellipse section arcs in sub-π spans ([#1262](https://github.com/esaueng/brepkit/issues/1262)) ([f427b46](https://github.com/esaueng/brepkit/commit/f427b46a84afb97eba9181484024fe1a2aefd2bc))
* **algo:** exact polygon clip for plane-plane lines in the FF prefilter ([#1267](https://github.com/esaueng/brepkit/issues/1267)) ([3d1ae24](https://github.com/esaueng/brepkit/commit/1f3d106cf2a9cf3ed5aaea1a8b45826b34f547f5))
* **algo:** exact polygon clip for plane-plane lines in the FF prefilter ([#1267](https://github.com/esaueng/brepkit/issues/1267)) ([c9847a4](https://github.com/esaueng/brepkit/commit/c9847a44e968a0c0d751c4c4502502d490b0f871))
* **algo:** expand NURBS boundary images so coaxial revolve cuts split ([#1352](https://github.com/esaueng/brepkit/issues/1352)) ([6e2a55d](https://github.com/esaueng/brepkit/commit/6e2a55d316bb0e880c8755a7fd35f00e2cf1a915))
* **algo:** keep exact operand geometry through arrangement emission and welds ([#1277](https://github.com/esaueng/brepkit/issues/1277)) ([2b676ed](https://github.com/esaueng/brepkit/commit/084498b9c5c3b983c6c9fa97713d5e32ae0f7f11))
* **algo:** keep exact operand geometry through arrangement emission and welds ([#1277](https://github.com/esaueng/brepkit/issues/1277)) ([dd152bd](https://github.com/esaueng/brepkit/commit/dd152bd6f057cb18408dcab24e924b9ef840cb86))
* **algo:** line splits return the foot; pin the weld-band contract ([#1272](https://github.com/esaueng/brepkit/issues/1272)) ([db4c48f](https://github.com/esaueng/brepkit/commit/8d168606424a57a1f5ced117faa56a8d2bfd06b8))
* **algo:** line splits return the foot; pin the weld-band contract ([#1272](https://github.com/esaueng/brepkit/issues/1272)) ([56de1ee](https://github.com/esaueng/brepkit/commit/56de1ee7e9bf3d716167d77e1e71300bd33f95b6))
* **algo:** re-cast grazed cardinal rays when clean rays unanimously disagree ([#1357](https://github.com/esaueng/brepkit/issues/1357)) ([2f10967](https://github.com/esaueng/brepkit/commit/2f1096716e683ce949b74fe5f5066702ff3e0407))
* **algo:** respect face holes in the EF containment test ([#25](https://github.com/esaueng/brepkit/issues/25)) ([d108788](https://github.com/esaueng/brepkit/commit/0f10444f5ac91ea6e16cf8587062c80df50ba01b))
* **algo:** split plane faces carrying several closed section loops ([#24](https://github.com/esaueng/brepkit/issues/24)) ([9ce6cce](https://github.com/esaueng/brepkit/commit/30b0a595ddcc5e2e1276a0344f34288808c17786))
* **algo:** unify cross-solver junction anchors in the kumiko lattice fuse ([#1284](https://github.com/esaueng/brepkit/issues/1284)) ([887e6ad](https://github.com/esaueng/brepkit/commit/1a41dc3f26f61e308007fd87476046704edb4ea3))
* **algo:** unify cross-solver junction anchors in the kumiko lattice fuse ([#1284](https://github.com/esaueng/brepkit/issues/1284)) ([0a7837e](https://github.com/esaueng/brepkit/commit/0a7837ecf8b7ab73f046df5aa7fe3a38fa53679a))
* **algo:** unwrap periodic wire UV per edge, not across the whole loop ([#106](https://github.com/esaueng/brepkit/issues/106)) ([772b817](https://github.com/esaueng/brepkit/commit/43abe920c8f9d0fe936910f2b37f525bc07ea90f))
* **algo:** weld-scale boundary anchoring for line splits ([#1270](https://github.com/esaueng/brepkit/issues/1270)) ([84360d9](https://github.com/esaueng/brepkit/commit/a553d9669148b5422f9673c8ccef3b5d41c7277b))
* **algo:** weld-scale boundary anchoring for line splits ([#1270](https://github.com/esaueng/brepkit/issues/1270)) ([5fbb836](https://github.com/esaueng/brepkit/commit/5fbb83612b5fc714fe9c3aa1399f20d95888a724))
* **algo:** within-rank SD dedup must not drop a cross-shell coincident face ([#1360](https://github.com/esaueng/brepkit/issues/1360)) ([5997727](https://github.com/esaueng/brepkit/commit/599772784bc20583ba974282c7f2c807b12d1fbc))
* **blend:** a bore rim in the selection refused a corner it never touched ([#47](https://github.com/esaueng/brepkit/issues/47)) ([c8557ed](https://github.com/esaueng/brepkit/commit/3f3d80bac05972cde85dac0956973e9e890ea5b2))
* **blend:** a cap rim refused every radius past half, and seamed its wall across the axis ([#50](https://github.com/esaueng/brepkit/issues/50)) ([06eb9ce](https://github.com/esaueng/brepkit/commit/48f76f755c563d4a404d2b2b84ae2cd27d2b222a))
* **blend:** chamfer a bore mouth, and mesh the band it leaves ([#29](https://github.com/esaueng/brepkit/issues/29)) ([1565f0a](https://github.com/esaueng/brepkit/commit/6ceb94fc483eb3983828dd9998e00a4f37176b77))
* **blend:** exact tangent-ball vertex blends, fence unsupported corners ([#34](https://github.com/esaueng/brepkit/issues/34)) ([08fa4d9](https://github.com/esaueng/brepkit/commit/0530ad67bd8a7c16f3419b2b6a94d52840822be5))
* **blend:** fill concave edges on the correct side of the analytic fillet ([#1319](https://github.com/esaueng/brepkit/issues/1319)) ([b0d6ed7](https://github.com/esaueng/brepkit/commit/b0d6ed7e8cf11d4cfbb0735a3b651a90a458d0ce))
* **blend:** material-oriented chamfer contacts on concave edges ([#1312](https://github.com/esaueng/brepkit/issues/1312)) ([4996331](https://github.com/esaueng/brepkit/commit/499633177f707feec95bc0b4fd8aba1409a1238e))
* **blend:** notch end caps with the fillet end cross-section arcs ([#1309](https://github.com/esaueng/brepkit/issues/1309)) ([453a7be](https://github.com/esaueng/brepkit/commit/453a7be9cd63a2f1e238f9a6c598eb0cfe98eed1))
* **blend:** reuse trimmer contact edges in the v2 blend face ([#1305](https://github.com/esaueng/brepkit/issues/1305)) ([cc34788](https://github.com/esaueng/brepkit/commit/cc34788f0911cedf3d06ca1b8c528aedeaa0a75e))
* **blend:** rim chamfer on a cap that carries holes ([#28](https://github.com/esaueng/brepkit/issues/28)) ([9117219](https://github.com/esaueng/brepkit/commit/2f42d6d35ff97e9835f6862958c801bd026cc7c0))
* **blend:** rim fillet on a cap that carries holes ([#30](https://github.com/esaueng/brepkit/issues/30)) ([580badc](https://github.com/esaueng/brepkit/commit/822b7691daaad148e1ac4822e91d3d6ec9d6246b))
* **blend:** the corner patch was inside out, and the binding returned a silent subset ([#44](https://github.com/esaueng/brepkit/issues/44)) ([80e78f3](https://github.com/esaueng/brepkit/commit/cb5ceea54f07929e04ce6302f63bc0caee4c3c5a))
* **blend:** thread chamfer trims into shared contact edges ([#1307](https://github.com/esaueng/brepkit/issues/1307)) ([243db8f](https://github.com/esaueng/brepkit/commit/243db8fa884945fc15ae27beee20b3414e1d3b2e))
* **blend:** use the material wedge half-angle in the analytic plane fillet ([#1321](https://github.com/esaueng/brepkit/issues/1321)) ([b516ed4](https://github.com/esaueng/brepkit/commit/b516ed4381ba9cf010e946119bb5d0f3fd7b6bfe))
* bound a solid's box by its faces, not their surfaces ([0ad93a1](https://github.com/esaueng/brepkit/commit/ebe45180aa14512cc620182158f2dc80fdc852b6))
* bound a solid's box by its faces, not their surfaces ([b2100d8](https://github.com/esaueng/brepkit/commit/2c66a0212d9467e931ed05f41c568c723cdb9c31))
* **check:** a hole in a curved face was material, and a bore wall measured nothing ([#49](https://github.com/esaueng/brepkit/issues/49)) ([a33d557](https://github.com/esaueng/brepkit/commit/c68c70b81681f7d741b4517fd998fdb130ef2e5f))
* **check:** a wire's orientation flags must not change what a face measures ([#46](https://github.com/esaueng/brepkit/issues/46)) ([725610a](https://github.com/esaueng/brepkit/commit/54668e7e8b04d64efebfe31812d81857a191c9a3))
* **check:** planar fan triangulation uses signed areas ([#1385](https://github.com/esaueng/brepkit/issues/1385)) ([76e5054](https://github.com/esaueng/brepkit/commit/76e505450d70c549d23a78e008377ef63dde6a47))
* decline unsupported conic band rims ([ebb6ff7](https://github.com/esaueng/brepkit/commit/287cc70dc2a91b6288ebff6f4f56b5fc9a0e6dad))
* **fillet:** emit straight-edge plane-to-plane blends as exact cylinders ([#40](https://github.com/esaueng/brepkit/issues/40)) ([2d0b76f](https://github.com/esaueng/brepkit/commit/f2f51b4fc007069809bbe522efa4b1fbc67824ee))
* **io:** honour EDGE_CURVE same_sense on STEP import ([8ea9522](https://github.com/esaueng/brepkit/commit/154b9b4dd04884b3a309ac9fc578446c1e78cd3d))
* keep disconnected coaxial blind holes separate ([6114aad](https://github.com/esaueng/brepkit/commit/16a570f1fae71c05d9edf3d0702c814455b796d8))
* **math:** CDT edge recovery must not claim success without the edge ([#1362](https://github.com/esaueng/brepkit/issues/1362)) ([a878bad](https://github.com/esaueng/brepkit/commit/a878bad644b2ce18b95247cb414ed2d9fd94ad5f))
* **math:** extend plane-cone section chains to the v_max boundary ([#1379](https://github.com/esaueng/brepkit/issues/1379)) ([c6dbc14](https://github.com/esaueng/brepkit/commit/c6dbc14af736f9493acd81edd21798fad5cbaf47))
* **math:** guard CDT constrained-crossing split against welded intersection vertices ([#1391](https://github.com/esaueng/brepkit/issues/1391)) ([4c72b07](https://github.com/esaueng/brepkit/commit/4c72b0742d10f0b78950598678df2c52cbc51359))
* **measure:** volume must not depend on how a solid was decomposed ([#42](https://github.com/esaueng/brepkit/issues/42)) ([84ffa5f](https://github.com/esaueng/brepkit/commit/906a0435371546ac5b989d688662d93876ecd959))
* **operations:** a sweep asked for round corners got smooth ones instead ([#52](https://github.com/esaueng/brepkit/issues/52)) ([6d9e45b](https://github.com/esaueng/brepkit/commit/0290871ee986de93fc249440d1cca9ca1137fb6a))
* **operations:** accept multi-region booleans with rotated or ring pieces ([5399030](https://github.com/esaueng/brepkit/commit/fb7d2ad497affb7664c83bf398374b61cda8ee71))
* **operations:** accept multi-region booleans with rotated or ring pieces ([#1239](https://github.com/esaueng/brepkit/issues/1239)) ([c35c99a](https://github.com/esaueng/brepkit/commit/c35c99af840ef7d341fea37e217d1a6b768feb31))
* **operations:** analytic revolve rim senses must account for face reversal ([#1367](https://github.com/esaueng/brepkit/issues/1367)) ([53c9063](https://github.com/esaueng/brepkit/commit/53c90631d4d2544bf9a8dcc4de023c97ad18e766))
* **operations:** chamfer must keep the holes and close the shell ([#43](https://github.com/esaueng/brepkit/issues/43)) ([abe6da5](https://github.com/esaueng/brepkit/commit/ddd92b915e7b976bb62180c5b172f6bc733613bd))
* **operations:** close the orientation-emission campaign; check_orientation defaults on ([#1377](https://github.com/esaueng/brepkit/issues/1377)) ([15fadd5](https://github.com/esaueng/brepkit/commit/15fadd58d8812b4051e3282cc3678e6451960494))
* **operations:** close the shell on asymmetric chamfers ([2e4018d](https://github.com/esaueng/brepkit/commit/0d27e76cf0297abc0d774f902e6519bbb1871140))
* **operations:** collapse a shell fillet the thickness swallows to a sharp corner ([#1243](https://github.com/esaueng/brepkit/issues/1243)) ([dea642f](https://github.com/esaueng/brepkit/commit/dea642fb745a6825864310919607c38905705e9c))
* **operations:** draft must close the shell it opens, and keep the holes ([#41](https://github.com/esaueng/brepkit/issues/41)) ([1f52d5e](https://github.com/esaueng/brepkit/commit/116724ac9b2ab34b2587a18d47efd60e913b0429))
* **operations:** exact sphere corner caps for rolling-ball fillets ([#33](https://github.com/esaueng/brepkit/issues/33)) ([6071fd6](https://github.com/esaueng/brepkit/commit/0f98dbf4a26069c889c078141439d449be48c584))
* **operations:** extrude side wires must match cap traversal senses ([#1371](https://github.com/esaueng/brepkit/issues/1371)) ([fa78e5f](https://github.com/esaueng/brepkit/commit/fa78e5f4cc64acd2b71d7b8f6b56d4d4cff37984))
* **operations:** face provenance changed answer with the modelling unit, and most operations had none ([#51](https://github.com/esaueng/brepkit/issues/51)) ([6fea227](https://github.com/esaueng/brepkit/commit/b4f625e0f7768b6a75b07ee2f8123ffa5a8ae621))
* **operations:** measure NURBS-faced solids off the closed mesh ([#26](https://github.com/esaueng/brepkit/issues/26)) ([55f2d51](https://github.com/esaueng/brepkit/commit/5b479c82c162660d92d0f38f067c8b82e10ce2bd))
* **operations:** per-face tessellation and classification of wavy-band faces ([#1265](https://github.com/esaueng/brepkit/issues/1265)) ([5c600cd](https://github.com/esaueng/brepkit/commit/77d2430f55c153e33a386cd5b334088300d36e59))
* **operations:** per-face tessellation and classification of wavy-band faces ([#1265](https://github.com/esaueng/brepkit/issues/1265)) ([458d0f7](https://github.com/esaueng/brepkit/commit/458d0f72276743b78c7443bce5dbcd972be23fd6))
* **operations:** reject chamfer setbacks that do not fit the face ([3e7932d](https://github.com/esaueng/brepkit/commit/7023484e607e6a9974f0400a1d4d872c14649640))
* **operations:** reversed-traversal boundary samplers no longer drop polygon corners ([#1383](https://github.com/esaueng/brepkit/issues/1383)) ([7866b9e](https://github.com/esaueng/brepkit/commit/7866b9e7a02a29e5fca659b6ccef5e0dc09e77d6))
* **operations:** segmented revolve side wires must reverse with the face ([#1369](https://github.com/esaueng/brepkit/issues/1369)) ([fe645a4](https://github.com/esaueng/brepkit/commit/fe645a44bd278e9bc3934cb892b6ee66c7842cd0))
* **operations:** shell dropped the holes it hollowed and left the result open ([#48](https://github.com/esaueng/brepkit/issues/48)) ([04e3692](https://github.com/esaueng/brepkit/commit/ed784af4848beae2dfd221a66fef86de93bb4c88))
* **operations:** split must cut the topology, not the vertex positions ([#45](https://github.com/esaueng/brepkit/issues/45)) ([be781ee](https://github.com/esaueng/brepkit/commit/e02f2d6faebc974483057aeb505c5f3c176ec901))
* **operations:** sweep and shared-cap wires reverse with their faces; strict orientation validation by default ([#1373](https://github.com/esaueng/brepkit/issues/1373)) ([e5f1109](https://github.com/esaueng/brepkit/commit/e5f1109edcf5879894d026160613fd693611c5d0))
* **operations:** validate multi-component shells per component ([#103](https://github.com/esaueng/brepkit/issues/103)) ([c6d855e](https://github.com/esaueng/brepkit/commit/7fce100942e6014c39b7682385fa32f7cce4e657))
* **operations:** veto materially-overlapping genus-0 outer-shell components in validate ([#104](https://github.com/esaueng/brepkit/issues/104)) ([7619ae2](https://github.com/esaueng/brepkit/commit/3b08f1c3f8ca313e249b02e187759cd309f380c1))
* place a truncated cone's apex from its declared radius ([#101](https://github.com/esaueng/brepkit/issues/101)) ([60bd81b](https://github.com/esaueng/brepkit/commit/246d834471654c4998a6376280f0a0829875d6c6))
* preserve exact cylindrical bore resize ([3f5f552](https://github.com/esaueng/brepkit/commit/7fdac06cc9cf3792080268d25c9954a30af52eda))
* preserve exact cylindrical bore resize ([5ce060f](https://github.com/esaueng/brepkit/commit/e90b8ba54e30ace30ae4e5332f98d0af2f4d46df))
* preserve fork curve kinds in sync ([e33f083](https://github.com/esaueng/brepkit/commit/45bd09dd8a5b59f12846f3f9b277e2d36ea0d87c))
* preserve fork geometry invariants in sync ([d01d024](https://github.com/esaueng/brepkit/commit/22b1ae1481f94df3d7b5bc0df6c285d4a808f6d7))
* preserve solid retirement lifecycle ([c5c0e68](https://github.com/esaueng/brepkit/commit/ed1fc8379362b1d9a8a79b13f7175f95322d9106))
* read STEP placement attributes by position ([ebbc774](https://github.com/esaueng/brepkit/commit/5a9d4719638ff2340c668a13f4ef588c00529219))
* read STEP placement attributes by position ([37a1d96](https://github.com/esaueng/brepkit/commit/c202346b143898d1f9eca4a6d743752745355d1e))
* **shell:** emit the chamfer strip a swallowed corner fillet collapses to ([#1324](https://github.com/esaueng/brepkit/issues/1324)) ([b7f4cd3](https://github.com/esaueng/brepkit/commit/b7f4cd3dfad683fe5f3756addc60da8fc108b80e))
* **sphere:** a disjoint cut is an identity; offsetting a sphere emits geometry ([#65](https://github.com/esaueng/brepkit/issues/65)) ([46fbcc7](https://github.com/esaueng/brepkit/commit/a83a6e933492472679b23ac26182c704c6500687))
* **step:** honour the declared AXIS2_PLACEMENT_3D ref_direction on conics ([8eced00](https://github.com/esaueng/brepkit/commit/590cb8fe39e8712a215a4a9371d018acafe834f4))
* **step:** honour the declared AXIS2_PLACEMENT_3D ref_direction on conics ([7cab66f](https://github.com/esaueng/brepkit/commit/13060ec5d85b9e5b3f9a8608e569f2596033d38e))
* **tessellate:** close sphere equatorial seam ([4979931](https://github.com/esaueng/brepkit/commit/db292e31f7118a9e99951a8b1c93ba4121ec6a35))
* **tessellate:** close sphere equatorial seam ([b8c839e](https://github.com/esaueng/brepkit/commit/70df6e81357b08a957074978b98635a6c5337d57))
* **tessellate:** preserve cylinder inner wires ([3ba4f3b](https://github.com/esaueng/brepkit/commit/1fdf4f113b4ee2da53d8559e5013b26d07900c54))
* two operations that returned wrong-but-plausible solids ([#39](https://github.com/esaueng/brepkit/issues/39)) ([e5db439](https://github.com/esaueng/brepkit/commit/5ec6a03c04afaba756f35b0e47044784bc162c27))
* **wasm:** route batch chamfer through the same engine chain as the binding ([0f6dbc6](https://github.com/esaueng/brepkit/commit/f2bc25b7f8010ffca681f9796a80eb5a7c0d9a86))


### Performance

* **fillet:** clear the degeneracy guard on a cheap boundary area first ([f4c3202](https://github.com/esaueng/brepkit/commit/e8afe90ebea38158a7d0dcedf90c3c639cd6c992))
* **fillet:** stop tessellating every face to check for degeneracy ([#1248](https://github.com/esaueng/brepkit/issues/1248)) ([73a4c2c](https://github.com/esaueng/brepkit/commit/73a4c2cefa253bae9133c07b872412c9be9f33bf))
* **operations:** exact sag bound for display sphere tessellation ([#1389](https://github.com/esaueng/brepkit/issues/1389)) ([7fa1f35](https://github.com/esaueng/brepkit/commit/7fa1f356c1d4fdc8745ba7b1566825f7afca946b))
* **operations:** short-circuit disjoint Cut to a target copy ([#1252](https://github.com/esaueng/brepkit/issues/1252)) ([6047363](https://github.com/esaueng/brepkit/commit/c781358d93e55b76d5fe47bdc817ce477eebdacd))
* **operations:** short-circuit disjoint Cut to a target copy ([#1252](https://github.com/esaueng/brepkit/issues/1252)) ([47ef2cb](https://github.com/esaueng/brepkit/commit/47ef2cbf6afb04f8274d7d4b6b3b6f1d77061625))

## [2.129.0](https://github.com/esaueng/brepkit/compare/v2.128.5...v2.129.0) (2026-07-26)


### Features

* **algo:** faithful shape-evolution via GFA face provenance ([#962](https://github.com/esaueng/brepkit/issues/962)) ([267fedf](https://github.com/esaueng/brepkit/commit/267fedf486f0e2ac2df808e885b93f51223d7167)), closes [#863](https://github.com/esaueng/brepkit/issues/863)
* **fillet:** round NURBS-blend-adjacent edges via the fillet binding ([#839](https://github.com/esaueng/brepkit/issues/839)) ([d4a46ea](https://github.com/esaueng/brepkit/commit/d4a46ea53a7b9a11e750d4a04fcc3f4ac4765a4b))
* **fillet:** watertight fillet of edges adjacent to a NURBS blend face ([#837](https://github.com/esaueng/brepkit/issues/837)) ([2cde8f5](https://github.com/esaueng/brepkit/commit/2cde8f55d58c3318d9e527032bb0a1ef3727f73f))
* **heal:** implement duplicate-face removal in the fix pipeline ([#849](https://github.com/esaueng/brepkit/issues/849)) ([fa06bb4](https://github.com/esaueng/brepkit/commit/fa06bb4dbc0b76ebb6ca42bc60628c562ccae610))
* **loft:** preserve curved corners for two-profile lofts ([#797](https://github.com/esaueng/brepkit/issues/797)) ([29ea1b3](https://github.com/esaueng/brepkit/commit/29ea1b307963e5df98942733129b3cec2d8388ae))
* **math:** add robust 2D polygon boolean (union/intersection/difference) ([#889](https://github.com/esaueng/brepkit/issues/889)) ([8e4f0d4](https://github.com/esaueng/brepkit/commit/8e4f0d475664c8e4d3ceb5f204d9189242bc1487))
* **math:** solve parallel-axis cone × cylinder in closed form ([#1125](https://github.com/esaueng/brepkit/issues/1125)) ([8dd92c4](https://github.com/esaueng/brepkit/commit/8dd92c47453437f700bebd8bad7e852550719d9f))
* N-way GFA fuse — 3.9x faster kumiko compound_cut ([#1202](https://github.com/esaueng/brepkit/issues/1202)) ([679f9de](https://github.com/esaueng/brepkit/commit/679f9de5bb58bf42cdafa872eb90e6065829471a))
* **operations:** convex Minkowski sum of two solids ([#815](https://github.com/esaueng/brepkit/issues/815)) ([#828](https://github.com/esaueng/brepkit/issues/828)) ([488c3d9](https://github.com/esaueng/brepkit/commit/488c3d94b16bd3df2df7d2943920ddb1152ada50))
* **operations:** edge projection with hidden-line removal ([#815](https://github.com/esaueng/brepkit/issues/815)) ([#830](https://github.com/esaueng/brepkit/issues/830)) ([7d6cfd5](https://github.com/esaueng/brepkit/commit/7d6cfd5b7f8fcc36757a40b261f99a7c517dc1f9))
* **operations:** merge analytic revolve segments — apex cone, annulus caps, partial-turn torus ([#1062](https://github.com/esaueng/brepkit/issues/1062)) ([8b783b7](https://github.com/esaueng/brepkit/commit/8b783b78e5721a63a894e82c6ea0413b69b674ae))
* **operations:** native push/pull and cylindrical-face resize ([#18](https://github.com/esaueng/brepkit/issues/18)) ([b660886](https://github.com/esaueng/brepkit/commit/ac922ccae6bf14fab353d790cb7e632580b46b12))
* **operations:** non-planar profiles in smooth, options, and multi-section sweeps ([#988](https://github.com/esaueng/brepkit/issues/988)) ([2f4cec5](https://github.com/esaueng/brepkit/commit/2f4cec5d9afce16e9d701c03d4963c82fe829e4d))
* **operations:** recover analytic surfaces of revolution + exact volume ([#1012](https://github.com/esaueng/brepkit/issues/1012)) ([45c1375](https://github.com/esaueng/brepkit/commit/45c1375881609a08edd6cdf906066954b3c58797))
* **operations:** support non-planar profiles in loft ([#974](https://github.com/esaueng/brepkit/issues/974)) ([2f1b11d](https://github.com/esaueng/brepkit/commit/2f1b11de32a0e17f100ab4a9ad62097508007523))
* **operations:** support non-planar profiles in revolve ([#979](https://github.com/esaueng/brepkit/issues/979)) ([4c708ad](https://github.com/esaueng/brepkit/commit/4c708ad6671432f8ba8f2ed2777d0dbad24a7b3d))
* **operations:** support non-planar profiles in sweep and pipe ([#976](https://github.com/esaueng/brepkit/issues/976)) ([67cdd5e](https://github.com/esaueng/brepkit/commit/67cdd5e9c4acb18289a09043c4281cc18118c7dc))
* **render:** brepkit-render M1 — offscreen wgpu renderer ([#1013](https://github.com/esaueng/brepkit/issues/1013)) ([f7d3000](https://github.com/esaueng/brepkit/commit/f7d30008e660d233acbd0727eeaa9f12c3f96c99))
* **render:** compute-shader quadric mesher for cylinders (M2) ([#1017](https://github.com/esaueng/brepkit/issues/1017)) ([cf1dc6e](https://github.com/esaueng/brepkit/commit/cf1dc6e0c6c845f8e43f1f5a28e44bb936f3f5a1))
* **render:** interactive viewer — orbit, pan, zoom, click-to-pick (M1.5) ([#1016](https://github.com/esaueng/brepkit/issues/1016)) ([362d8a7](https://github.com/esaueng/brepkit/commit/362d8a71c2edffb8d39d10404b4fdbcf01e169c6))
* **sweep:** native multi-section sweep with RMF frame transport ([#814](https://github.com/esaueng/brepkit/issues/814)) ([#825](https://github.com/esaueng/brepkit/issues/825)) ([ec76f16](https://github.com/esaueng/brepkit/commit/ec76f16a1594ce1b387ce3048490abb0f72b72db))
* **topology:** add make_ellipse_arc trimmed-ellipse-arc constructor + wasm export ([#865](https://github.com/esaueng/brepkit/issues/865)) ([e1a7e71](https://github.com/esaueng/brepkit/commit/e1a7e7134d0e282da553e71b22613c5fa2f453d9))
* **wasm:** add binary tessellateSolidGrouped (packed buffers, no JSON) ([#817](https://github.com/esaueng/brepkit/issues/817)) ([574aa9a](https://github.com/esaueng/brepkit/commit/574aa9a6fd587bf5d731d9c884a820d101abed4a))
* **wasm:** add filletWithEvolution face-provenance tracking ([#815](https://github.com/esaueng/brepkit/issues/815)) ([#822](https://github.com/esaueng/brepkit/issues/822)) ([d4cac8c](https://github.com/esaueng/brepkit/commit/d4cac8c75e81baf6b368ab664e5be2757c0c7842))
* **wasm:** add fuseAll binding (batched balanced fuse + disjoint-merge) ([#934](https://github.com/esaueng/brepkit/issues/934)) ([33c2cfc](https://github.com/esaueng/brepkit/commit/33c2cfc0982a4f00f169c238df70b7e06ca9ff7f))
* **wasm:** add getSolidShells to enumerate a solid's shells ([#805](https://github.com/esaueng/brepkit/issues/805)) ([880771e](https://github.com/esaueng/brepkit/commit/880771e9bdeaa6ed16aae138037e8a2f06950901)), closes [#802](https://github.com/esaueng/brepkit/issues/802)
* **wasm:** capture panic text for post-poison diagnosis ([#1059](https://github.com/esaueng/brepkit/issues/1059)) ([4fe072f](https://github.com/esaueng/brepkit/commit/4fe072fc086c3ebc2094b24c13e715884b2baf89))
* **wasm:** configurable healing — per-fix config and custom pipelines ([#5](https://github.com/esaueng/brepkit/issues/5)) ([2659e0a](https://github.com/esaueng/brepkit/commit/dd07f9f8d9a9c993b50699c879fec8d2ece47bc5))
* **wasm:** default fillet engine order flips to v2-first ([#10](https://github.com/esaueng/brepkit/issues/10)) ([ca3a7d9](https://github.com/esaueng/brepkit/commit/a44dc1525f52d684a3940ca0fb4fcdcf33363af6))
* **wasm:** expose mass properties, mesh quality, boolean options, and bounded imports ([#3](https://github.com/esaueng/brepkit/issues/3)) ([b1bc4ef](https://github.com/esaueng/brepkit/commit/8f725de2207b897376a478b734763ccefe5a1895))
* **wasm:** typed GCS sketch bindings with the full 19-constraint surface ([#4](https://github.com/esaueng/brepkit/issues/4)) ([b98aae0](https://github.com/esaueng/brepkit/commit/43ea79552550fc08ee119cb605a7a00be6d30028))


### Bug Fixes

* **algo,operations:** coincident-contact Intersect classifier + flatten normal fixes ([#941](https://github.com/esaueng/brepkit/issues/941)) ([7a202d6](https://github.com/esaueng/brepkit/commit/7a202d6fe7c2e7c543a873bd7775ee5416aa3cbd))
* **algo:** accept reversed NURBS sub-spans and run lens interior search as a last resort ([#1099](https://github.com/esaueng/brepkit/issues/1099)) ([95b899a](https://github.com/esaueng/brepkit/commit/95b899ad2077e58e916a25cb627cb2b252887238))
* **algo:** analytic gridfinity bin — multi-section loft, coaxial cone cut, shelled-lip fuse ([#871](https://github.com/esaueng/brepkit/issues/871)) ([1544e4c](https://github.com/esaueng/brepkit/commit/1544e4c6550c0af042a5fd29d16812bbc6eac82a))
* **algo:** anchor closed-rim splits at the edge's own start angle ([#1123](https://github.com/esaueng/brepkit/issues/1123)) ([6dc0388](https://github.com/esaueng/brepkit/commit/6dc03885deb64240bb0ae2ead1c2146aa8c5228b))
* **algo:** arc-aware planar arrangement for rounded U-notch wall cuts ([#903](https://github.com/esaueng/brepkit/issues/903)) ([94aa1b7](https://github.com/esaueng/brepkit/commit/94aa1b7dddcc4e02fd9feed65df2a67d210182ea))
* **algo:** arc-true hole polygons for the region classifier seed search ([#1037](https://github.com/esaueng/brepkit/issues/1037)) ([43bda38](https://github.com/esaueng/brepkit/commit/43bda38c8876379ee2596cbba7457fa29f35f876))
* **algo:** arc-true hole-promotion containment on plane faces ([#1156](https://github.com/esaueng/brepkit/issues/1156)) ([936c007](https://github.com/esaueng/brepkit/commit/936c0073ab8556f621dbd439c67a5f46a7e3b358))
* **algo:** assemble perpendicular cyl∪cyl Fuse analytically ([#1008](https://github.com/esaueng/brepkit/issues/1008)) ([0dadfc9](https://github.com/esaueng/brepkit/commit/0dadfc9d982bf59243eb2495c94d8737a76fba13))
* **algo:** assemble the label-tab attach fuse analytically ([#1194](https://github.com/esaueng/brepkit/issues/1194)) ([c775c0e](https://github.com/esaueng/brepkit/commit/c775c0e6bddf6a8d03127c6de0278dc0a117f4db))
* **algo:** base EF containment margin on curved boundary edges only ([#919](https://github.com/esaueng/brepkit/issues/919)) ([8ae47cc](https://github.com/esaueng/brepkit/commit/8ae47cc007914e60fb8c47abfe62622788364ca8))
* **algo:** bound sphere/torus faces by surface extent in boolean broad-phase ([#1003](https://github.com/esaueng/brepkit/issues/1003)) ([e034ed0](https://github.com/esaueng/brepkit/commit/e034ed0013a8c01c779647b9a7f9b690e243a7ca))
* **algo:** classify thin coincident-band ring by absolute-nudge probe ([#1209](https://github.com/esaueng/brepkit/issues/1209)) ([0e09413](https://github.com/esaueng/brepkit/commit/0e09413d5e3f4c8e7c037fbee66bff32cb88ba90))
* **algo:** clip curved-face sections to the outer region (deepened-notch stranded rim) ([#1102](https://github.com/esaueng/brepkit/issues/1102)) ([f0f8e0e](https://github.com/esaueng/brepkit/commit/f0f8e0e1911924effce9b9f73e060fccfdfc48b6))
* **algo:** clip straight FF sections to the mutual AABB exactly ([#1224](https://github.com/esaueng/brepkit/issues/1224)) ([84e445b](https://github.com/esaueng/brepkit/commit/84e445b236c5f1e7868d89666b5de85546eb16e2))
* **algo:** close dovetail corner-clip intersect chord/arc lens ([#1054](https://github.com/esaueng/brepkit/issues/1054)) ([bb9b1c9](https://github.com/esaueng/brepkit/commit/bb9b1c9248ea701c6d60895dac914810b294702c))
* **algo:** close the dovetail tongue-relief cut family ([#1063](https://github.com/esaueng/brepkit/issues/1063)) ([a633c5f](https://github.com/esaueng/brepkit/commit/a633c5fc947315c7a4fe69b03672b22beff84412))
* **algo:** close torus−box boolean analytically (plane×torus seam + toroidal band) ([#1010](https://github.com/esaueng/brepkit/issues/1010)) ([ead6f71](https://github.com/esaueng/brepkit/commit/ead6f717904265047b3af89b9871d8b5d9828444))
* **algo:** coaxial cylinder/cone same-domain overlap (3×3 lip fuse + mismatched segmentation) ([#913](https://github.com/esaueng/brepkit/issues/913)) ([e1a0e56](https://github.com/esaueng/brepkit/commit/e1a0e56d7ddba07dc1262d17a8774001847c0070))
* **algo:** coincident-coplanar classification for clipped-away corner wedges ([#948](https://github.com/esaueng/brepkit/issues/948)) ([1b16e32](https://github.com/esaueng/brepkit/commit/1b16e32a6ac63aabe6ea1644a38f46f30c78da92))
* **algo:** correct interior-point displacement for multi-hole frame faces ([#891](https://github.com/esaueng/brepkit/issues/891)) ([22d64e0](https://github.com/esaueng/brepkit/commit/22d64e015986d8b48a49a626f24a279d0623f20e))
* **algo:** correct sequential multi-tool cuts on thin-walled solids ([#779](https://github.com/esaueng/brepkit/issues/779)) ([45e8fb4](https://github.com/esaueng/brepkit/commit/45e8fb4c71e5f66d8867e83d63832792cc885a8e))
* **algo:** cylinder-band arrangement rescue for partial-overlap pocket cuts ([#1112](https://github.com/esaueng/brepkit/issues/1112)) ([28569d6](https://github.com/esaueng/brepkit/commit/28569d668edb5587a038040b12acf4ae9a99a84d))
* **algo:** decide planar hole nesting from the whole loop boundary ([#1039](https://github.com/esaueng/brepkit/issues/1039)) ([c709987](https://github.com/esaueng/brepkit/commit/c709987ab100e8c50d62ba5cf81b99e16f84f841))
* **algo:** detect partial-overlap coincident faces in same-domain pass ([#895](https://github.com/esaueng/brepkit/issues/895)) ([e65de65](https://github.com/esaueng/brepkit/commit/e65de6527f9b29020039b603fb0c2149137d5596))
* **algo:** deterministic interior-point classification + collinear-disjoint section dedup ([#901](https://github.com/esaueng/brepkit/issues/901)) ([1607637](https://github.com/esaueng/brepkit/commit/160763784037408a388b353bf91e9f204ee696da))
* **algo:** deterministic iteration in GFA pipeline ([#774](https://github.com/esaueng/brepkit/issues/774)) ([4b84679](https://github.com/esaueng/brepkit/commit/4b84679aa1b80054b7c294b4429d7234de10a477))
* **algo:** dovetail tangency caps, compound relief cuts, and the fit-offset groove-mouth sliver family ([#1078](https://github.com/esaueng/brepkit/issues/1078)) ([59cad4d](https://github.com/esaueng/brepkit/commit/59cad4d661df0439b1c99045fed17e16b29788e4))
* **algo:** drop boundary-collinear line sections on plane faces ([#1174](https://github.com/esaueng/brepkit/issues/1174)) ([f39e843](https://github.com/esaueng/brepkit/commit/f39e8430f28b2659e4224619789277c85703e1d5))
* **algo:** drop boundary-re-tracing sections and weave straight NURBS hole rims ([#1035](https://github.com/esaueng/brepkit/issues/1035)) ([0132c1e](https://github.com/esaueng/brepkit/commit/0132c1e8d6b25125077645559cca9e55876fdd77))
* **algo:** drop cap circles emerging inside holes; gate salvage early ([#1121](https://github.com/esaueng/brepkit/issues/1121)) ([2599a0d](https://github.com/esaueng/brepkit/commit/2599a0d4e68fa86d2792f208d14a32659d16a171))
* **algo:** drop doubled faces in solid assembly (baseplate dovetail groove cut) ([#938](https://github.com/esaueng/brepkit/issues/938)) ([5f1e89b](https://github.com/esaueng/brepkit/commit/5f1e89b6a370211d1a137601c4fb0d304426219a))
* **algo:** drop hole-nested section edges; fix(operations): genus-aware boolean acceptance ([#768](https://github.com/esaueng/brepkit/issues/768)) ([3abebe1](https://github.com/esaueng/brepkit/commit/3abebe16f12644d768ffb50a68d5530c5caa7cc1))
* **algo:** drop redundant hole-retrace + degenerate arc sections (non-square lip fuse) ([#911](https://github.com/esaueng/brepkit/issues/911)) ([0a2f25a](https://github.com/esaueng/brepkit/commit/0a2f25a60d60be90e0ab03269157258b50b8f0db))
* **algo:** drop zero-span degenerate curve sections + arena-serialization tooling (3×3 lip fuse) ([#915](https://github.com/esaueng/brepkit/issues/915)) ([db470de](https://github.com/esaueng/brepkit/commit/db470de8280191557b10c7b563d9eb438cc3fd67))
* **algo:** emit every in-face window of a closed section curve ([#1144](https://github.com/esaueng/brepkit/issues/1144)) ([b2f062e](https://github.com/esaueng/brepkit/commit/b2f062efb4b2c04df10cb6ca308743d89c3838ad))
* **algo:** excise out-and-back spurs and slit faces before assembly ([#1187](https://github.com/esaueng/brepkit/issues/1187)) ([83ca006](https://github.com/esaueng/brepkit/commit/83ca006154e0d0b9f7ae1bf108dc6a30aae0f33e))
* **algo:** filter section curves to mutual face footprints; fix(operations): loft cap winding ([#766](https://github.com/esaueng/brepkit/issues/766)) ([90d48be](https://github.com/esaueng/brepkit/commit/90d48bef877cef2397ba6a8077c13a4121d21aca))
* **algo:** four section-machinery gaps behind the snap-slot hole-cut fallback ([#1085](https://github.com/esaueng/brepkit/issues/1085)) ([de23c25](https://github.com/esaueng/brepkit/commit/de23c2528d71191d3c714f772ccfb52af836c88e))
* **algo:** gate EF-IN pave blocks on surface deviation vs chord ([#1168](https://github.com/esaueng/brepkit/issues/1168)) ([0535912](https://github.com/esaueng/brepkit/commit/0535912c844f3d11e2e6a6885eb0238d5c60f8d6))
* **algo:** keep chord crossings at a closed rim's seam angle ([#1176](https://github.com/esaueng/brepkit/issues/1176)) ([b7abf6b](https://github.com/esaueng/brepkit/commit/b7abf6bbd72298e3e6ce434b66a798fa53b57033))
* **algo:** keep coincident same-domain cap faces in fuse/intersect ([#790](https://github.com/esaueng/brepkit/issues/790)) ([89f218c](https://github.com/esaueng/brepkit/commit/89f218c65a4b5a9fccbef3a0ef23c4adccb66706))
* **algo:** keep convex boundary arcs whole in plane arrangement (2×2 compartments+scoop fuse) ([#917](https://github.com/esaueng/brepkit/issues/917)) ([47259d9](https://github.com/esaueng/brepkit/commit/47259d90539afd5b6d0431dd4df8a2309b283d3f))
* **algo:** keep cylinder slot-cut analytic (closed-circle section AABB) ([#997](https://github.com/esaueng/brepkit/issues/997)) ([c53af2f](https://github.com/esaueng/brepkit/commit/c53af2f637bf7d93c1c3039157294547c93cf41a))
* **algo:** keep exact section endpoints on flush-face FF clip (stacking-lip fuse) ([#909](https://github.com/esaueng/brepkit/issues/909)) ([766af79](https://github.com/esaueng/brepkit/commit/766af79d9142ad2e21c6f16072b409d9e1f7618f))
* **algo:** keep minuend wall for opposite-oriented coincident Cut pair ([#923](https://github.com/esaueng/brepkit/issues/923)) ([57fd0b5](https://github.com/esaueng/brepkit/commit/57fd0b5cc168966abeb35ed58501a8c6e9974b09))
* **algo:** keep the completed socket-junction disc when its traced loop samples degenerate ([#1082](https://github.com/esaueng/brepkit/issues/1082)) ([c5fc0cd](https://github.com/esaueng/brepkit/commit/c5fc0cd2d897fa790f66c9298babe2a9cf437392))
* **algo:** make plane-plane FF section clipping robust to collinear boundary edges ([#1069](https://github.com/esaueng/brepkit/issues/1069)) ([c9626ea](https://github.com/esaueng/brepkit/commit/c9626ea7ac66bcea8de12c06cb5b8c52eaa640c4))
* **algo:** merge overlapping deepened wall openings in the internal-loops splitter ([#1104](https://github.com/esaueng/brepkit/issues/1104)) ([ac46c58](https://github.com/esaueng/brepkit/commit/ac46c583649d85f303d98e7dcfef67780cf1255d))
* **algo:** never attach a hole to its own reversed-twin outline ([#1185](https://github.com/esaueng/brepkit/issues/1185)) ([9bf9d1f](https://github.com/esaueng/brepkit/commit/9bf9d1f30f3e4a71cc03c9331d9b5a79448ed8b2))
* **algo:** never silently drop a non-trivial open growth shell ([#1146](https://github.com/esaueng/brepkit/issues/1146)) ([8326473](https://github.com/esaueng/brepkit/commit/83264739a97dbb5d98563aae9029374c278db732))
* **algo:** normalize inner-wire winding at the face splitter entrance ([#1041](https://github.com/esaueng/brepkit/issues/1041)) ([0a77a63](https://github.com/esaueng/brepkit/commit/0a77a6346016a2b194d662c47b49b9354693cc06))
* **algo:** order-independent coincident-face selection in fuse ([#907](https://github.com/esaueng/brepkit/issues/907)) ([c638c26](https://github.com/esaueng/brepkit/commit/c638c262b857d783fd22f7ba89de47fab8724d9e))
* **algo:** orient partial-overlap cap wire by Newell normal ([#946](https://github.com/esaueng/brepkit/issues/946)) ([fffa034](https://github.com/esaueng/brepkit/commit/fffa03410de9f4931d239ebc379299924799c9ee))
* **algo:** orient solids by surface normal so extrude-down operands fuse (baseplate dovetail hang) ([#875](https://github.com/esaueng/brepkit/issues/875)) ([8f1981d](https://github.com/esaueng/brepkit/commit/8f1981db9ab0082fa54c2d6f905041cde1fb92f0))
* **algo:** orientation-safe interior points for plane sub-faces ([#1049](https://github.com/esaueng/brepkit/issues/1049)) ([90d0c6a](https://github.com/esaueng/brepkit/commit/90d0c6a8beac14e8b5a2e3c6c15e2b938bfa2c01))
* **algo:** post-merge review follow-ups for rounded-rect booleans ([#783](https://github.com/esaueng/brepkit/issues/783)) ([e433a81](https://github.com/esaueng/brepkit/commit/e433a8150c58f3a923d77cc4021391f740628494))
* **algo:** prefer deeper interior samples on plane faces ([#1189](https://github.com/esaueng/brepkit/issues/1189)) ([03c0a9a](https://github.com/esaueng/brepkit/commit/03c0a9aa9559b7714d82eade829cf39f825264c7))
* **algo:** preserve untouched holes in the holed-cap arrangement split ([#950](https://github.com/esaueng/brepkit/issues/950)) ([b0b3144](https://github.com/esaueng/brepkit/commit/b0b314433b016d9d6fe436b485d29c1a926aec07))
* **algo:** re-vote ray-cast classification when all cardinal rays graze degenerate structure ([#1088](https://github.com/esaueng/brepkit/issues/1088)) ([c89739e](https://github.com/esaueng/brepkit/commit/c89739e14630962951fd9e0b41f60398a1bd13f3))
* **algo:** refine closed circle rims at mate-partition vertices in assembly ([#1166](https://github.com/esaueng/brepkit/issues/1166)) ([d222c85](https://github.com/esaueng/brepkit/commit/d222c85cf90632c20122910cdb3daf5e08f85980))
* **algo:** require mutual containment for boundary-tolerant same-domain merge ([#772](https://github.com/esaueng/brepkit/issues/772)) ([31de678](https://github.com/esaueng/brepkit/commit/31de6785562201675cfaa52947939734b5270e8c))
* **algo:** require real containment in dedup_collinear_sections (honeycomb cap watertight) ([#928](https://github.com/esaueng/brepkit/issues/928)) ([f772f86](https://github.com/esaueng/brepkit/commit/f772f86e4093ef5129a926c99625f3ec53074d3e))
* **algo:** rescue corner-window cone-cylinder sections and accept multi-piece fuses ([#1136](https://github.com/esaueng/brepkit/issues/1136)) ([8d626c7](https://github.com/esaueng/brepkit/commit/8d626c74e46c118800ac826e7ce8cc4ed04a93bd))
* **algo:** resolve d4 shelled-box + lip fuse (holed-face & section-arrangement splitting) ([#792](https://github.com/esaueng/brepkit/issues/792)) ([3535f0b](https://github.com/esaueng/brepkit/commit/3535f0bfdbfc9b899776b6ae90e553f4b73646ca))
* **algo:** resolve disconnected section loops in the planar arrangement splitter ([#1043](https://github.com/esaueng/brepkit/issues/1043)) ([7522187](https://github.com/esaueng/brepkit/commit/75221875982746a3c2a7ccdf0181a08136d3682d))
* **algo:** salvage closed-circle cap sections in the planar face splitter ([#1119](https://github.com/esaueng/brepkit/issues/1119)) ([79a82f0](https://github.com/esaueng/brepkit/commit/79a82f05041fa0d5f306cf9875badebd5e6ee791))
* **algo:** sample a closed rim circle's full period in the line-clip polygon ([#1142](https://github.com/esaueng/brepkit/issues/1142)) ([f50ac30](https://github.com/esaueng/brepkit/commit/f50ac308888fad9c6ab9974a74bd9f90ff5013bd))
* **algo:** sample concave face interiors via point-in-polygon (thin-shell fuse) ([#799](https://github.com/esaueng/brepkit/issues/799)) ([6bd1ff6](https://github.com/esaueng/brepkit/commit/6bd1ff6e1decc6b8125617a733440b17adef05ff))
* **algo:** scale the EF endpoint-contact window by crossing angle ([#1033](https://github.com/esaueng/brepkit/issues/1033)) ([b6e21e5](https://github.com/esaueng/brepkit/commit/b6e21e5d37d7a2769cea35011d85ca0db7256e02))
* **algo:** SD midpoint discriminator + sector rescue for under-split periodic strips ([#1178](https://github.com/esaueng/brepkit/issues/1178)) ([2c18ac7](https://github.com/esaueng/brepkit/commit/2c18ac79e7c93f8e11bcaa0a31c61b29b375575d))
* **algo:** seam-edge flush pocket cut drops the entire slab top ([#1076](https://github.com/esaueng/brepkit/issues/1076)) ([4505072](https://github.com/esaueng/brepkit/commit/45050725d08925e23e0a35120296d4c548e4bedf))
* **algo:** skip point-tangency sections instead of aborting the boolean ([#1172](https://github.com/esaueng/brepkit/issues/1172)) ([1105412](https://github.com/esaueng/brepkit/commit/11054124f54e3692ca1fd07e090e7fb52e405d41))
* **algo:** split circle-boundary disc faces cut by chords ([#1109](https://github.com/esaueng/brepkit/issues/1109)) ([8574739](https://github.com/esaueng/brepkit/commit/85747395e443c089bb74882bba1d60fb529544b6))
* **algo:** split co-endpoint lens arc in disc-chord split (funnel watertight) ([#1114](https://github.com/esaueng/brepkit/issues/1114)) ([f8c46fa](https://github.com/esaueng/brepkit/commit/f8c46fa47829ad9b8b67035f106be51f0834226d))
* **algo:** split ellipse sections with the shorter-arc convention on both twins ([#1150](https://github.com/esaueng/brepkit/issues/1150)) ([a5e35d3](https://github.com/esaueng/brepkit/commit/a5e35d36b8252a9cc737963b6eccb19e8e96b62b))
* **algo:** split grand-tour cylinder loops at pinch vertices ([#1140](https://github.com/esaueng/brepkit/issues/1140)) ([3221f79](https://github.com/esaueng/brepkit/commit/3221f7978347c2d375829dd619b49a521fbc4472))
* **algo:** split holed planar cap whose cut bridges material between holes ([#921](https://github.com/esaueng/brepkit/issues/921)) ([09455d0](https://github.com/esaueng/brepkit/commit/09455d0b3c338e5ea3a9116aa8d6463301acca40))
* **algo:** split marched-NURBS boundary edges at neighbor partition anchors ([#1094](https://github.com/esaueng/brepkit/issues/1094)) ([a991f79](https://github.com/esaueng/brepkit/commit/a991f79ea71e0f60dfcf2d23b4f202dc50448854))
* **algo:** split shelled-wall notch side faces via planar arrangement ([#899](https://github.com/esaueng/brepkit/issues/899)) ([59c055e](https://github.com/esaueng/brepkit/commit/59c055e1234297029e951d0950612da9e15ae27e))
* **algo:** synthesize cap for partial coplanar same-domain overlap (compartmented bin) ([#944](https://github.com/esaueng/brepkit/issues/944)) ([9328e9c](https://github.com/esaueng/brepkit/commit/9328e9cda7f3e4d2a46fb93a8935e2e9cf50e90b))
* **algo:** toggle orientation of flipped cut tool faces, reject open hole shells ([#1030](https://github.com/esaueng/brepkit/issues/1030)) ([a20df55](https://github.com/esaueng/brepkit/commit/a20df5536da8a7dda1a49c9ecc892e8271480e73))
* **algo:** total-order float comparison in collinear cut sort ([#776](https://github.com/esaueng/brepkit/issues/776)) ([21fd3cd](https://github.com/esaueng/brepkit/commit/21fd3cd9ee4b90e3b78e655def8866ece46cdedd))
* **algo:** trace full-period cylinder partitions with the seam-glued DCEL ([#1152](https://github.com/esaueng/brepkit/issues/1152)) ([f253b52](https://github.com/esaueng/brepkit/commit/f253b52ad6cb5db7e3f94de1ee4651acd52c8fd3))
* **algo:** treat near-collinear wire-builder junctions as continuations ([#879](https://github.com/esaueng/brepkit/issues/879)) ([87d30f4](https://github.com/esaueng/brepkit/commit/87d30f44ee6ed600e44e4fa8113ba2fc5a3ee683))
* **algo:** trim closed-section windows against the margin-free face window ([#1148](https://github.com/esaueng/brepkit/issues/1148)) ([bd8cfb9](https://github.com/esaueng/brepkit/commit/bd8cfb965c1fe826e84989e8af00072bd49663bf))
* **algo:** trim coincident closed-circle sections per face ([#767](https://github.com/esaueng/brepkit/issues/767)) ([213330b](https://github.com/esaueng/brepkit/commit/213330bfc789ec2541afcbf5356b417f249bbf49))
* **algo:** trim coplanar sections to face boundaries + recognise flat NURBS (scoop fuse) ([#905](https://github.com/esaueng/brepkit/issues/905)) ([b46141f](https://github.com/esaueng/brepkit/commit/b46141f59b4b42792160c29f46c6ab46d2636527))
* **algo:** trim plane-cone circle sections to exact boundary-crossing arcs ([#1106](https://github.com/esaueng/brepkit/issues/1106)) ([5bf9534](https://github.com/esaueng/brepkit/commit/5bf95348773bad782e3182b7d503ff1fd492787e))
* **algo:** true line-arc crossings and slit-free region emission in the planar arrangement ([#1092](https://github.com/esaueng/brepkit/issues/1092)) ([5902a82](https://github.com/esaueng/brepkit/commit/5902a821c29ac7b72ad277bfa011bf21f4452619))
* **algo:** valid GFA booleans for rounded-rect prisms at coplanar interfaces ([#778](https://github.com/esaueng/brepkit/issues/778)) ([c31888d](https://github.com/esaueng/brepkit/commit/c31888d1624eb07532e2a89f623045756ea3e2b4))
* **algo:** weld near-coincident vertices in solid assembly ([#859](https://github.com/esaueng/brepkit/issues/859)) ([877ca43](https://github.com/esaueng/brepkit/commit/877ca433c1867d93e2468fc7914614a5cc0d6060))
* **algo:** weld section endpoints onto line interiors; widen arrangement on-plane band ([#1090](https://github.com/esaueng/brepkit/issues/1090)) ([5801702](https://github.com/esaueng/brepkit/commit/5801702d9c2569e10c3163788a9049f0ac0b62c2))
* **blend:** build circular-arc blend surface for any section count ([#835](https://github.com/esaueng/brepkit/issues/835)) ([ef06ec7](https://github.com/esaueng/brepkit/commit/ef06ec7811701b4b2abfafd7941905860d6df566))
* **blend:** propagate trimmer edge splits into neighbor face wires ([#1060](https://github.com/esaueng/brepkit/issues/1060)) ([f44d487](https://github.com/esaueng/brepkit/commit/f44d487a9bf4615fdc34e62a60961dfca5fceac2))
* **blend:** stop failed fillets corrupting the model, and close fillet ends ([#14](https://github.com/esaueng/brepkit/issues/14)) ([63294ee](https://github.com/esaueng/brepkit/commit/610422fd0874c1076c9bf26ffa173c2f5e59ed1e))
* **boolean:** restrict analytic FF curves + merge coincident junction edges ([#795](https://github.com/esaueng/brepkit/issues/795)) ([b52fa56](https://github.com/esaueng/brepkit/commit/b52fa56140ab2c18f675e64cf2c43b82ade09102))
* **boolean:** strip out-and-back wire spurs from fused faces ([#801](https://github.com/esaueng/brepkit/issues/801)) ([#811](https://github.com/esaueng/brepkit/issues/811)) ([841661c](https://github.com/esaueng/brepkit/commit/841661cd54f111610421926517caed34c53451c4))
* **check,operations:** classify trimmed-torus bands correctly ([#1068](https://github.com/esaueng/brepkit/issues/1068)) ([6e21bdf](https://github.com/esaueng/brepkit/commit/6e21bdfab809f4d54288a5678aed398b1e2cfeac))
* **check:** subtract face holes in point classification ([#13](https://github.com/esaueng/brepkit/issues/13)) ([10556c4](https://github.com/esaueng/brepkit/commit/e8813f8fbf597017246b5c37f39421808a259a1f))
* cone/torus curved-boolean bugs (volume integration + contained-cut) + parity corpus ([#803](https://github.com/esaueng/brepkit/issues/803)) ([8c903f2](https://github.com/esaueng/brepkit/commit/8c903f20e40ccba2669428edabc01160a3a1e463))
* **deps:** upgrade quick-xml to 0.41 for RUSTSEC-2026-0194/0195 ([#1024](https://github.com/esaueng/brepkit/issues/1024)) ([262676d](https://github.com/esaueng/brepkit/commit/262676d5e280a8dbf0947bac8fb6d9f0fd6f0aba))
* **fillet:** round a cylinder rim into an exact quarter-torus ([#967](https://github.com/esaueng/brepkit/issues/967)) ([#972](https://github.com/esaueng/brepkit/issues/972)) ([3d17fb8](https://github.com/esaueng/brepkit/commit/3d17fb838a4230c3aeeab2af15f3d52256d5ffdc))
* **fillet:** skip edges bordering NURBS blend faces instead of emitting garbage ([#813](https://github.com/esaueng/brepkit/issues/813)) ([#821](https://github.com/esaueng/brepkit/issues/821)) ([bc13671](https://github.com/esaueng/brepkit/commit/bc13671ebf904e8bfb77530529a21f087c524f0d))
* **fillet:** watertight rolling-ball fillet of two edges sharing a corner ([#842](https://github.com/esaueng/brepkit/issues/842)) ([2548611](https://github.com/esaueng/brepkit/commit/2548611180ada9c730a0f3657cfb703f0ea59d4c)), closes [#841](https://github.com/esaueng/brepkit/issues/841)
* **geometry:** document the per-segment span invariant on arc conversion ([#1183](https://github.com/esaueng/brepkit/issues/1183)) ([cd8b757](https://github.com/esaueng/brepkit/commit/cd8b7576a2ad466693727abca7d9a6716e16e905))
* **geometry:** recognize circular NURBS arcs as CIRCLE ([#816](https://github.com/esaueng/brepkit/issues/816)) ([#819](https://github.com/esaueng/brepkit/issues/819)) ([8571527](https://github.com/esaueng/brepkit/commit/8571527d338dc8e7478a048ab8c31dba7eb55eb5))
* **heal:** revert a unify pass that would orphan edges ([#1131](https://github.com/esaueng/brepkit/issues/1131)) ([dd47ed2](https://github.com/esaueng/brepkit/commit/dd47ed29ffa2b520de99981de0223e35198a3226))
* **heal:** stop unify_same_domain discarding closed-curve boundary loops ([#1129](https://github.com/esaueng/brepkit/issues/1129)) ([d9a0400](https://github.com/esaueng/brepkit/commit/d9a0400b8101152ce1fa8bc21f60f1691bcb6d0f))
* **io:** reject invalid imported mesh data ([eb2c94c](https://github.com/esaueng/brepkit/commit/eb2c94cae8f114fd2154236e84c58da7ed9d6cdc))
* **math,algo:** exact tangential intersections at socket-outline wall tangencies ([#1051](https://github.com/esaueng/brepkit/issues/1051)) ([190419a](https://github.com/esaueng/brepkit/commit/190419ae8d55a10bbc04c4146246549235ca27f7))
* **math:** bezier-clip hull vertex check defeated straight-line clips ([#8](https://github.com/esaueng/brepkit/issues/8)) ([e8e073a](https://github.com/esaueng/brepkit/commit/77728da51f558edbd1c0190f9e95f5ccfd90a065))
* **math:** bounded oblique plane-cone conic (was unbounded both-nappe sweep) ([#936](https://github.com/esaueng/brepkit/issues/936)) ([f1efd8e](https://github.com/esaueng/brepkit/commit/f1efd8e3d849ae78f989fc168c869e45dd110ee6))
* **math:** pad bezier-clip AABB early-exit by intersection tolerance ([#7](https://github.com/esaueng/brepkit/issues/7)) ([ddb1d43](https://github.com/esaueng/brepkit/commit/b114b384e7cf4a18f764ee98a24777593af4b26c))
* **measure:** clamp volume tessellation deflection for accurate curved-face volume ([#959](https://github.com/esaueng/brepkit/issues/959)) ([a41d03b](https://github.com/esaueng/brepkit/commit/a41d03b22d90da6966f0c8fe8b72611080b87ea0))
* **offset:** assemble torus offsets analytically (doubly-periodic seam wire) ([#999](https://github.com/esaueng/brepkit/issues/999)) ([6327ebe](https://github.com/esaueng/brepkit/commit/6327ebe977f9d7a12ef0b503422bca20a085b811))
* **offset:** restrict torus-wire rebuild to full untrimmed torus faces ([#1001](https://github.com/esaueng/brepkit/issues/1001)) ([2a8d97d](https://github.com/esaueng/brepkit/commit/2a8d97dc1e2fae79c5960b135dc41657c9ec1d67))
* **operations:** admit Intersect to the multi-region acceptance gate ([#1154](https://github.com/esaueng/brepkit/issues/1154)) ([5345412](https://github.com/esaueng/brepkit/commit/5345412600776fbaf8273c1e3f725688989aac21))
* **operations:** apply the hole correction in the multi-region boolean gate ([#1127](https://github.com/esaueng/brepkit/issues/1127)) ([3f8d1c2](https://github.com/esaueng/brepkit/commit/3f8d1c2d7fee700181a678010e5de68c9cb067c1))
* **operations:** assemble and render sphere−cyl Cut analytically ([#1005](https://github.com/esaueng/brepkit/issues/1005)) ([78887da](https://github.com/esaueng/brepkit/commit/78887da7756da191be667986daad745ec4a16372))
* **operations:** build shell arc edges along wire traversal direction ([#781](https://github.com/esaueng/brepkit/issues/781)) ([f771eb9](https://github.com/esaueng/brepkit/commit/f771eb90c0039d2b56bae17785834f396660b406))
* **operations:** close arc-runout corners in rolling-ball fillet ([#873](https://github.com/esaueng/brepkit/issues/873)) ([bea3e89](https://github.com/esaueng/brepkit/commit/bea3e89582213036382f6bf75529dc55cf7c1dae))
* **operations:** close box∩sphere boolean analytically (seam split + collar render/volume) ([#1006](https://github.com/esaueng/brepkit/issues/1006)) ([6b4e781](https://github.com/esaueng/brepkit/commit/6b4e781988f377a3decc5b5c441f95a955bd13d7))
* **operations:** correct sweep_smooth side-face rails and orientation ([#981](https://github.com/esaueng/brepkit/issues/981)) ([b59cb64](https://github.com/esaueng/brepkit/commit/b59cb640ed2f9c93b956a161eed7c99d6e901a50))
* **operations:** curve-preserving loft for sketch arcs and downward stacks ([#1045](https://github.com/esaueng/brepkit/issues/1045)) ([c8d644b](https://github.com/esaueng/brepkit/commit/c8d644b3137bf1c821b510f4719008c2c5eb77ec))
* **operations:** drop absorbed hole wires when unify_faces merges faces ([#11](https://github.com/esaueng/brepkit/issues/11)) ([863fe9c](https://github.com/esaueng/brepkit/commit/959dbec43ca088d5f17f95df8d3d43b87e3e3856))
* **operations:** exact analytic volume for revolved circular and line profiles ([#968](https://github.com/esaueng/brepkit/issues/968)) ([#970](https://github.com/esaueng/brepkit/issues/970)) ([830a633](https://github.com/esaueng/brepkit/commit/830a633fc19dc9ead0b6230242018affa6b0f30f))
* **operations:** exact analytic volume for swept circles and extruded circular holes ([#969](https://github.com/esaueng/brepkit/issues/969)) ([a0f2f10](https://github.com/esaueng/brepkit/commit/a0f2f10074949189b92df6aab8a12d055229a4e2)), closes [#965](https://github.com/esaueng/brepkit/issues/965) [#966](https://github.com/esaueng/brepkit/issues/966)
* **operations:** extrude elliptical-arc edge over the trimmed arc, not the full ellipse ([#869](https://github.com/esaueng/brepkit/issues/869)) ([#930](https://github.com/esaueng/brepkit/issues/930)) ([70535b9](https://github.com/esaueng/brepkit/commit/70535b9795de4132d383bf85a3c2874f53d83c64))
* **operations:** fold a multi-component fuse tool in piece by piece ([#1138](https://github.com/esaueng/brepkit/issues/1138)) ([f5ef4df](https://github.com/esaueng/brepkit/commit/f5ef4df7f3490bdfb993e3024c1220409c7282b6))
* **operations:** guard fuse_cluster against empty input ([#1207](https://github.com/esaueng/brepkit/issues/1207)) ([4625701](https://github.com/esaueng/brepkit/commit/4625701129b132bbeb8f51c8526f12f2e0f2b009))
* **operations:** hard-fail free boundary edges in the strict boolean gate ([#1192](https://github.com/esaueng/brepkit/issues/1192)) ([69fd392](https://github.com/esaueng/brepkit/commit/69fd392066f6d342ee4b5570ded2ac1ae9f4df0b))
* **operations:** imprint grazing edge contacts in the mesh boolean co-refinement ([#1162](https://github.com/esaueng/brepkit/issues/1162)) ([8eafbe0](https://github.com/esaueng/brepkit/commit/8eafbe0966ef3ff3526cf15f8cdf4f4f198ea825))
* **operations:** make mesh-boolean fallback output conforming and manifold ([#1061](https://github.com/esaueng/brepkit/issues/1061)) ([5011607](https://github.com/esaueng/brepkit/commit/5011607dfdb1b142005b532627d944287bbdd67b))
* **operations:** preserve corner arcs on cylindrical fillet pass-through faces (gridfinity 26/26) ([#878](https://github.com/esaueng/brepkit/issues/878)) ([ec5f66f](https://github.com/esaueng/brepkit/commit/ec5f66fbf83dadf45f1165d28d24c24bd8f94a8d))
* **operations:** real winding number, consolidate classify onto check ([#17](https://github.com/esaueng/brepkit/issues/17)) ([eec77c4](https://github.com/esaueng/brepkit/commit/0ec24e62fc4abd7d1fa0bc67a9e3c1f8a8ef0321))
* **operations:** recognize spline-encoded profile edges before extruding walls ([#1080](https://github.com/esaueng/brepkit/issues/1080)) ([d1a1c08](https://github.com/esaueng/brepkit/commit/d1a1c08a8583cbac4a229a31f8c05a0d63cebe44))
* **operations:** reverse periodic-curve parameterization for reversed extrude edges ([#932](https://github.com/esaueng/brepkit/issues/932)) ([cf4935e](https://github.com/esaueng/brepkit/commit/cf4935ec40dd443e7b035d37786afb52e215ec1f))
* **operations:** route trivial operand pairs around the evolution GFA path ([#1057](https://github.com/esaueng/brepkit/issues/1057)) ([d2a98fc](https://github.com/esaueng/brepkit/commit/d2a98fcd5f2b4b43b706b35681ca247433303382))
* **operations:** sweep miter joins collapsed after sub-curve split ([#6](https://github.com/esaueng/brepkit/issues/6)) ([df532ee](https://github.com/esaueng/brepkit/commit/67a45eda362c5a32919eed9249ad3eca7e629605))
* **operations:** sweep profiles perpendicular to the path regardless of orientation ([#985](https://github.com/esaueng/brepkit/issues/985)) ([7c8c96b](https://github.com/esaueng/brepkit/commit/7c8c96b4f0c5a23c55ca4e9cc18273efd3fd9783))
* **operations:** tessellate nested inner wires by even-odd nesting depth ([#1212](https://github.com/esaueng/brepkit/issues/1212)) ([8126072](https://github.com/esaueng/brepkit/commit/8126072ccd0ff5add6eeb409a0506ac6397fb375))
* **operations:** watertight, parity-density tessellation for cylinder/cone bands ([#1029](https://github.com/esaueng/brepkit/issues/1029)) ([e209d0c](https://github.com/esaueng/brepkit/commit/e209d0cf3555b6cc4f0d18b13628156fc9670db9))
* preserve cavity classification semantics ([d7ac223](https://github.com/esaueng/brepkit/commit/d7ac2232ee6f65b82754a6bb90c5513144b026c3))
* refine bowed curve sampling ([5b0ca80](https://github.com/esaueng/brepkit/commit/5b0ca801449f7f334105f72322c8674b9a195984))
* **review:** address skipped review on [#828](https://github.com/esaueng/brepkit/issues/828) + [#830](https://github.com/esaueng/brepkit/issues/830) ([#832](https://github.com/esaueng/brepkit/issues/832)) ([18fc3d6](https://github.com/esaueng/brepkit/commit/18fc3d6ae3b5873b69e784094300ab618fa21aa8))
* **section:** collapse coincident section curves so sphere slices aren't degenerate ([#864](https://github.com/esaueng/brepkit/issues/864)) ([ec98f09](https://github.com/esaueng/brepkit/commit/ec98f09d5a82519cd6c44a99f56d45f9b2d1fe09))
* support high-degree NURBS evaluation ([4d64472](https://github.com/esaueng/brepkit/commit/4d64472defe961eb9342c13471fc7b006055b1bd))
* **sweep:** densify long spine spans so non-square sweeps don't overshoot ([#854](https://github.com/esaueng/brepkit/issues/854)) ([1330de8](https://github.com/esaueng/brepkit/commit/1330de84082f449d999d95a93092dc3ef84e4d0f))
* **tessellate:** build drilled-hole cylinder/cone bands from shared rim vertices ([#696](https://github.com/esaueng/brepkit/issues/696)) ([#809](https://github.com/esaueng/brepkit/issues/809)) ([4a7337b](https://github.com/esaueng/brepkit/commit/4a7337b1ff6cb2a119d46b48ca538e3fd52fd47f))
* **tessellate:** honor angularTolerance in meshEdges/meshEdgesAll ([#953](https://github.com/esaueng/brepkit/issues/953)) ([5962901](https://github.com/esaueng/brepkit/commit/5962901cdf90e107bc2af48c0b7988874c1ddb08))
* **tessellate:** keep self-intersecting planar caps watertight via fan fallback ([#1117](https://github.com/esaueng/brepkit/issues/1117)) ([54aa016](https://github.com/esaueng/brepkit/commit/54aa016771e1a64c6a5b492d31c48ebb8ca258e7))
* **tessellate:** route grouped solid tessellation through the watertight shared-edge pipeline ([#780](https://github.com/esaueng/brepkit/issues/780)) ([ba4f07b](https://github.com/esaueng/brepkit/commit/ba4f07bcc60d49ab59b126c724c60771507ab5ea))
* **topology:** trim NURBS edge domains to validated forward endpoint sub-spans ([#1097](https://github.com/esaueng/brepkit/issues/1097)) ([c3575af](https://github.com/esaueng/brepkit/commit/c3575af0d02263d954db772a4095494a7ba25e1e))
* **wasm:** validate feature and batch inputs ([2217bf5](https://github.com/esaueng/brepkit/commit/2217bf5dd0c7d413f73318d907319c89f0f44dc6))


### Performance

* **algo:** batch edge sampler for the same-domain polygon builders ([#1160](https://github.com/esaueng/brepkit/issues/1160)) ([b517d4f](https://github.com/esaueng/brepkit/commit/b517d4fca52269806eff552460c266f66130fa50))
* **algo:** broad-phase culls + analytic line-circle in GFA pave-filler ([#881](https://github.com/esaueng/brepkit/issues/881)) ([d4813a6](https://github.com/esaueng/brepkit/commit/d4813a65d959b94bcd3f6c87f34e586ae6975539))
* **algo:** hoist the NURBS section domain out of the split-finder eval loop ([#1158](https://github.com/esaueng/brepkit/issues/1158)) ([51d7d8f](https://github.com/esaueng/brepkit/commit/51d7d8f9965ebe213895b6a2352ed3135a0258f1))
* **algo:** make Cut producing many holes near-linear ([#987](https://github.com/esaueng/brepkit/issues/987)) ([#990](https://github.com/esaueng/brepkit/issues/990)) ([f0bb20f](https://github.com/esaueng/brepkit/commit/f0bb20fe1a60ed151e3d12ddaa49d48f65e26f74))
* **algo:** reject coplanar-but-disjoint SD pairs with an oriented box ([#1200](https://github.com/esaueng/brepkit/issues/1200)) ([6e28fce](https://github.com/esaueng/brepkit/commit/6e28fce6832276bbb1e842e2eaaa888860897bd8))
* **algo:** spatial-hash the builder's O(N²) collinear-split + same-domain passes ([#926](https://github.com/esaueng/brepkit/issues/926)) ([5b48f0f](https://github.com/esaueng/brepkit/commit/5b48f0f48fb343e5952a6ded13ffcbbbdb584124))
* **operations:** batch compound_cut when the tools form one cluster ([#1198](https://github.com/esaueng/brepkit/issues/1198)) ([a795086](https://github.com/esaueng/brepkit/commit/a79508646899b472a4e79091de0f8b0e96a7c717))
* **operations:** batch pairwise-disjoint compound_cut tools into one cut ([#1164](https://github.com/esaueng/brepkit/issues/1164)) ([7c7a49f](https://github.com/esaueng/brepkit/commit/7c7a49ffb781b3361b939a3f2f9681d04d1bf1b9))
* **operations:** cluster-batch overlapping compound_cut tools ([#1170](https://github.com/esaueng/brepkit/issues/1170)) ([c577faa](https://github.com/esaueng/brepkit/commit/c577faab5c02c5dacb4aab6257f426e5c9afee8b))
* **operations:** fuse_all uses the N-way fuse for connected clusters ([#1205](https://github.com/esaueng/brepkit/issues/1205)) ([59c7dec](https://github.com/esaueng/brepkit/commit/59c7decbe929ace9d44e17765b3aa96755f802a2))
* **operations:** keep disjoint flat-faced solids out of fuse_all's boolean groups ([#982](https://github.com/esaueng/brepkit/issues/982)) ([c60aa9a](https://github.com/esaueng/brepkit/commit/c60aa9accebff2329b4aea29b091921a2751628d))
* **operations:** memoize boolean post-processing traversals + cut-fragmentation root-cause report ([#885](https://github.com/esaueng/brepkit/issues/885)) ([85d2b03](https://github.com/esaueng/brepkit/commit/85d2b03842d50c03e594a5ad9f818bb93973f07e))
* **operations:** short-circuit disjoint Fuse to a cheap shell merge ([#893](https://github.com/esaueng/brepkit/issues/893)) ([66e52fd](https://github.com/esaueng/brepkit/commit/66e52fdac840bedd74584ab2f647f29c62c1f26e))
* **tessellate:** skip curvature floor for constant-curvature circular faces ([#886](https://github.com/esaueng/brepkit/issues/886)) ([c3fa8a7](https://github.com/esaueng/brepkit/commit/c3fa8a73e0595996c4463f836e5cc34a9beda9e4))

## [2.128.5](https://github.com/andymai/brepkit/compare/v2.128.4...v2.128.5) (2026-07-25)


### Bug Fixes

* **algo:** clip straight FF sections to the mutual AABB exactly ([#1224](https://github.com/andymai/brepkit/issues/1224)) ([84e445b](https://github.com/andymai/brepkit/commit/84e445b236c5f1e7868d89666b5de85546eb16e2))

## [2.128.4](https://github.com/andymai/brepkit/compare/v2.128.3...v2.128.4) (2026-07-24)


### Bug Fixes

* **operations:** tessellate nested inner wires by even-odd nesting depth ([#1212](https://github.com/andymai/brepkit/issues/1212)) ([8126072](https://github.com/andymai/brepkit/commit/8126072ccd0ff5add6eeb409a0506ac6397fb375))

## [2.128.3](https://github.com/andymai/brepkit/compare/v2.128.2...v2.128.3) (2026-07-24)


### Bug Fixes

* **algo:** classify thin coincident-band ring by absolute-nudge probe ([#1209](https://github.com/andymai/brepkit/issues/1209)) ([0e09413](https://github.com/andymai/brepkit/commit/0e09413d5e3f4c8e7c037fbee66bff32cb88ba90))

## [2.128.2](https://github.com/andymai/brepkit/compare/v2.128.1...v2.128.2) (2026-07-24)


### Bug Fixes

* **operations:** guard fuse_cluster against empty input ([#1207](https://github.com/andymai/brepkit/issues/1207)) ([4625701](https://github.com/andymai/brepkit/commit/4625701129b132bbeb8f51c8526f12f2e0f2b009))

## [2.128.1](https://github.com/andymai/brepkit/compare/v2.128.0...v2.128.1) (2026-07-24)


### Performance

* **operations:** fuse_all uses the N-way fuse for connected clusters ([#1205](https://github.com/andymai/brepkit/issues/1205)) ([59c7dec](https://github.com/andymai/brepkit/commit/59c7decbe929ace9d44e17765b3aa96755f802a2))

## [2.128.0](https://github.com/andymai/brepkit/compare/v2.127.33...v2.128.0) (2026-07-24)


### Features

* N-way GFA fuse — 3.9x faster kumiko compound_cut ([#1202](https://github.com/andymai/brepkit/issues/1202)) ([679f9de](https://github.com/andymai/brepkit/commit/679f9de5bb58bf42cdafa872eb90e6065829471a))

## [2.127.33](https://github.com/andymai/brepkit/compare/v2.127.32...v2.127.33) (2026-07-24)


### Performance

* **algo:** reject coplanar-but-disjoint SD pairs with an oriented box ([#1200](https://github.com/andymai/brepkit/issues/1200)) ([6e28fce](https://github.com/andymai/brepkit/commit/6e28fce6832276bbb1e842e2eaaa888860897bd8))

## [2.127.32](https://github.com/andymai/brepkit/compare/v2.127.31...v2.127.32) (2026-07-24)


### Performance

* **operations:** batch compound_cut when the tools form one cluster ([#1198](https://github.com/andymai/brepkit/issues/1198)) ([a795086](https://github.com/andymai/brepkit/commit/a79508646899b472a4e79091de0f8b0e96a7c717))

## [2.127.31](https://github.com/andymai/brepkit/compare/v2.127.30...v2.127.31) (2026-07-23)


### Bug Fixes

* **algo:** assemble the label-tab attach fuse analytically ([#1194](https://github.com/andymai/brepkit/issues/1194)) ([c775c0e](https://github.com/andymai/brepkit/commit/c775c0e6bddf6a8d03127c6de0278dc0a117f4db))

## [2.127.30](https://github.com/andymai/brepkit/compare/v2.127.29...v2.127.30) (2026-07-23)


### Bug Fixes

* **operations:** hard-fail free boundary edges in the strict boolean gate ([#1192](https://github.com/andymai/brepkit/issues/1192)) ([69fd392](https://github.com/andymai/brepkit/commit/69fd392066f6d342ee4b5570ded2ac1ae9f4df0b))

## [2.127.29](https://github.com/andymai/brepkit/compare/v2.127.28...v2.127.29) (2026-07-23)


### Bug Fixes

* **algo:** prefer deeper interior samples on plane faces ([#1189](https://github.com/andymai/brepkit/issues/1189)) ([03c0a9a](https://github.com/andymai/brepkit/commit/03c0a9aa9559b7714d82eade829cf39f825264c7))

## [2.127.28](https://github.com/andymai/brepkit/compare/v2.127.27...v2.127.28) (2026-07-22)


### Bug Fixes

* **algo:** excise out-and-back spurs and slit faces before assembly ([#1187](https://github.com/andymai/brepkit/issues/1187)) ([83ca006](https://github.com/andymai/brepkit/commit/83ca006154e0d0b9f7ae1bf108dc6a30aae0f33e))

## [2.127.27](https://github.com/andymai/brepkit/compare/v2.127.26...v2.127.27) (2026-07-22)


### Bug Fixes

* **algo:** never attach a hole to its own reversed-twin outline ([#1185](https://github.com/andymai/brepkit/issues/1185)) ([9bf9d1f](https://github.com/andymai/brepkit/commit/9bf9d1f30f3e4a71cc03c9331d9b5a79448ed8b2))

## [2.127.26](https://github.com/andymai/brepkit/compare/v2.127.25...v2.127.26) (2026-07-22)


### Bug Fixes

* **geometry:** document the per-segment span invariant on arc conversion ([#1183](https://github.com/andymai/brepkit/issues/1183)) ([cd8b757](https://github.com/andymai/brepkit/commit/cd8b7576a2ad466693727abca7d9a6716e16e905))

## [2.127.25](https://github.com/andymai/brepkit/compare/v2.127.24...v2.127.25) (2026-07-22)


### Bug Fixes

* **algo:** SD midpoint discriminator + sector rescue for under-split periodic strips ([#1178](https://github.com/andymai/brepkit/issues/1178)) ([2c18ac7](https://github.com/andymai/brepkit/commit/2c18ac79e7c93f8e11bcaa0a31c61b29b375575d))

## [2.127.24](https://github.com/andymai/brepkit/compare/v2.127.23...v2.127.24) (2026-07-22)


### Bug Fixes

* **algo:** keep chord crossings at a closed rim's seam angle ([#1176](https://github.com/andymai/brepkit/issues/1176)) ([b7abf6b](https://github.com/andymai/brepkit/commit/b7abf6bbd72298e3e6ce434b66a798fa53b57033))

## [2.127.23](https://github.com/andymai/brepkit/compare/v2.127.22...v2.127.23) (2026-07-22)


### Bug Fixes

* **algo:** drop boundary-collinear line sections on plane faces ([#1174](https://github.com/andymai/brepkit/issues/1174)) ([f39e843](https://github.com/andymai/brepkit/commit/f39e8430f28b2659e4224619789277c85703e1d5))

## [2.127.22](https://github.com/andymai/brepkit/compare/v2.127.21...v2.127.22) (2026-07-22)


### Bug Fixes

* **algo:** skip point-tangency sections instead of aborting the boolean ([#1172](https://github.com/andymai/brepkit/issues/1172)) ([1105412](https://github.com/andymai/brepkit/commit/11054124f54e3692ca1fd07e090e7fb52e405d41))

## [2.127.21](https://github.com/andymai/brepkit/compare/v2.127.20...v2.127.21) (2026-07-22)


### Performance

* **operations:** cluster-batch overlapping compound_cut tools ([#1170](https://github.com/andymai/brepkit/issues/1170)) ([c577faa](https://github.com/andymai/brepkit/commit/c577faab5c02c5dacb4aab6257f426e5c9afee8b))

## [2.127.20](https://github.com/andymai/brepkit/compare/v2.127.19...v2.127.20) (2026-07-22)


### Bug Fixes

* **algo:** gate EF-IN pave blocks on surface deviation vs chord ([#1168](https://github.com/andymai/brepkit/issues/1168)) ([0535912](https://github.com/andymai/brepkit/commit/0535912c844f3d11e2e6a6885eb0238d5c60f8d6))

## [2.127.19](https://github.com/andymai/brepkit/compare/v2.127.18...v2.127.19) (2026-07-22)


### Bug Fixes

* **algo:** refine closed circle rims at mate-partition vertices in assembly ([#1166](https://github.com/andymai/brepkit/issues/1166)) ([d222c85](https://github.com/andymai/brepkit/commit/d222c85cf90632c20122910cdb3daf5e08f85980))

## [2.127.18](https://github.com/andymai/brepkit/compare/v2.127.17...v2.127.18) (2026-07-22)


### Performance

* **operations:** batch pairwise-disjoint compound_cut tools into one cut ([#1164](https://github.com/andymai/brepkit/issues/1164)) ([7c7a49f](https://github.com/andymai/brepkit/commit/7c7a49ffb781b3361b939a3f2f9681d04d1bf1b9))

## [2.127.17](https://github.com/andymai/brepkit/compare/v2.127.16...v2.127.17) (2026-07-22)


### Bug Fixes

* **operations:** imprint grazing edge contacts in the mesh boolean co-refinement ([#1162](https://github.com/andymai/brepkit/issues/1162)) ([8eafbe0](https://github.com/andymai/brepkit/commit/8eafbe0966ef3ff3526cf15f8cdf4f4f198ea825))

## [2.127.16](https://github.com/andymai/brepkit/compare/v2.127.15...v2.127.16) (2026-07-22)


### Performance

* **algo:** batch edge sampler for the same-domain polygon builders ([#1160](https://github.com/andymai/brepkit/issues/1160)) ([b517d4f](https://github.com/andymai/brepkit/commit/b517d4fca52269806eff552460c266f66130fa50))

## [2.127.15](https://github.com/andymai/brepkit/compare/v2.127.14...v2.127.15) (2026-07-21)


### Performance

* **algo:** hoist the NURBS section domain out of the split-finder eval loop ([#1158](https://github.com/andymai/brepkit/issues/1158)) ([51d7d8f](https://github.com/andymai/brepkit/commit/51d7d8f9965ebe213895b6a2352ed3135a0258f1))

## [2.127.14](https://github.com/andymai/brepkit/compare/v2.127.13...v2.127.14) (2026-07-21)


### Bug Fixes

* **algo:** arc-true hole-promotion containment on plane faces ([#1156](https://github.com/andymai/brepkit/issues/1156)) ([936c007](https://github.com/andymai/brepkit/commit/936c0073ab8556f621dbd439c67a5f46a7e3b358))

## [2.127.13](https://github.com/andymai/brepkit/compare/v2.127.12...v2.127.13) (2026-07-21)


### Bug Fixes

* **operations:** admit Intersect to the multi-region acceptance gate ([#1154](https://github.com/andymai/brepkit/issues/1154)) ([5345412](https://github.com/andymai/brepkit/commit/5345412600776fbaf8273c1e3f725688989aac21))

## [2.127.12](https://github.com/andymai/brepkit/compare/v2.127.11...v2.127.12) (2026-07-21)


### Bug Fixes

* **algo:** trace full-period cylinder partitions with the seam-glued DCEL ([#1152](https://github.com/andymai/brepkit/issues/1152)) ([f253b52](https://github.com/andymai/brepkit/commit/f253b52ad6cb5db7e3f94de1ee4651acd52c8fd3))

## [2.127.11](https://github.com/andymai/brepkit/compare/v2.127.10...v2.127.11) (2026-07-21)


### Bug Fixes

* **algo:** split ellipse sections with the shorter-arc convention on both twins ([#1150](https://github.com/andymai/brepkit/issues/1150)) ([a5e35d3](https://github.com/andymai/brepkit/commit/a5e35d36b8252a9cc737963b6eccb19e8e96b62b))

## [2.127.10](https://github.com/andymai/brepkit/compare/v2.127.9...v2.127.10) (2026-07-21)


### Bug Fixes

* **algo:** trim closed-section windows against the margin-free face window ([#1148](https://github.com/andymai/brepkit/issues/1148)) ([bd8cfb9](https://github.com/andymai/brepkit/commit/bd8cfb965c1fe826e84989e8af00072bd49663bf))

## [2.127.9](https://github.com/andymai/brepkit/compare/v2.127.8...v2.127.9) (2026-07-21)


### Bug Fixes

* **algo:** never silently drop a non-trivial open growth shell ([#1146](https://github.com/andymai/brepkit/issues/1146)) ([8326473](https://github.com/andymai/brepkit/commit/83264739a97dbb5d98563aae9029374c278db732))

## [2.127.8](https://github.com/andymai/brepkit/compare/v2.127.7...v2.127.8) (2026-07-21)


### Bug Fixes

* **algo:** emit every in-face window of a closed section curve ([#1144](https://github.com/andymai/brepkit/issues/1144)) ([b2f062e](https://github.com/andymai/brepkit/commit/b2f062efb4b2c04df10cb6ca308743d89c3838ad))

## [2.127.7](https://github.com/andymai/brepkit/compare/v2.127.6...v2.127.7) (2026-07-21)


### Bug Fixes

* **algo:** sample a closed rim circle's full period in the line-clip polygon ([#1142](https://github.com/andymai/brepkit/issues/1142)) ([f50ac30](https://github.com/andymai/brepkit/commit/f50ac308888fad9c6ab9974a74bd9f90ff5013bd))

## [2.127.6](https://github.com/andymai/brepkit/compare/v2.127.5...v2.127.6) (2026-07-21)


### Bug Fixes

* **algo:** split grand-tour cylinder loops at pinch vertices ([#1140](https://github.com/andymai/brepkit/issues/1140)) ([3221f79](https://github.com/andymai/brepkit/commit/3221f7978347c2d375829dd619b49a521fbc4472))

## [2.127.5](https://github.com/andymai/brepkit/compare/v2.127.4...v2.127.5) (2026-07-21)


### Bug Fixes

* **operations:** fold a multi-component fuse tool in piece by piece ([#1138](https://github.com/andymai/brepkit/issues/1138)) ([f5ef4df](https://github.com/andymai/brepkit/commit/f5ef4df7f3490bdfb993e3024c1220409c7282b6))

## [2.127.4](https://github.com/andymai/brepkit/compare/v2.127.3...v2.127.4) (2026-07-21)


### Bug Fixes

* **algo:** rescue corner-window cone-cylinder sections and accept multi-piece fuses ([#1136](https://github.com/andymai/brepkit/issues/1136)) ([8d626c7](https://github.com/andymai/brepkit/commit/8d626c74e46c118800ac826e7ce8cc4ed04a93bd))

## [2.127.3](https://github.com/andymai/brepkit/compare/v2.127.2...v2.127.3) (2026-07-20)


### Bug Fixes

* **heal:** revert a unify pass that would orphan edges ([#1131](https://github.com/andymai/brepkit/issues/1131)) ([dd47ed2](https://github.com/andymai/brepkit/commit/dd47ed29ffa2b520de99981de0223e35198a3226))

## [2.127.2](https://github.com/andymai/brepkit/compare/v2.127.1...v2.127.2) (2026-07-20)


### Bug Fixes

* **heal:** stop unify_same_domain discarding closed-curve boundary loops ([#1129](https://github.com/andymai/brepkit/issues/1129)) ([d9a0400](https://github.com/andymai/brepkit/commit/d9a0400b8101152ce1fa8bc21f60f1691bcb6d0f))

## [2.127.1](https://github.com/andymai/brepkit/compare/v2.127.0...v2.127.1) (2026-07-19)


### Bug Fixes

* **operations:** apply the hole correction in the multi-region boolean gate ([#1127](https://github.com/andymai/brepkit/issues/1127)) ([3f8d1c2](https://github.com/andymai/brepkit/commit/3f8d1c2d7fee700181a678010e5de68c9cb067c1))

## [2.127.0](https://github.com/andymai/brepkit/compare/v2.126.22...v2.127.0) (2026-07-19)


### Features

* **math:** solve parallel-axis cone × cylinder in closed form ([#1125](https://github.com/andymai/brepkit/issues/1125)) ([8dd92c4](https://github.com/andymai/brepkit/commit/8dd92c47453437f700bebd8bad7e852550719d9f))

## [2.126.22](https://github.com/andymai/brepkit/compare/v2.126.21...v2.126.22) (2026-07-19)


### Bug Fixes

* **algo:** anchor closed-rim splits at the edge's own start angle ([#1123](https://github.com/andymai/brepkit/issues/1123)) ([6dc0388](https://github.com/andymai/brepkit/commit/6dc03885deb64240bb0ae2ead1c2146aa8c5228b))

## [2.126.21](https://github.com/andymai/brepkit/compare/v2.126.20...v2.126.21) (2026-07-19)


### Bug Fixes

* **algo:** drop cap circles emerging inside holes; gate salvage early ([#1121](https://github.com/andymai/brepkit/issues/1121)) ([2599a0d](https://github.com/andymai/brepkit/commit/2599a0d4e68fa86d2792f208d14a32659d16a171))

## [2.126.20](https://github.com/andymai/brepkit/compare/v2.126.19...v2.126.20) (2026-07-19)


### Bug Fixes

* **algo:** salvage closed-circle cap sections in the planar face splitter ([#1119](https://github.com/andymai/brepkit/issues/1119)) ([79a82f0](https://github.com/andymai/brepkit/commit/79a82f05041fa0d5f306cf9875badebd5e6ee791))

## [2.126.19](https://github.com/andymai/brepkit/compare/v2.126.18...v2.126.19) (2026-07-18)


### Bug Fixes

* **tessellate:** keep self-intersecting planar caps watertight via fan fallback ([#1117](https://github.com/andymai/brepkit/issues/1117)) ([54aa016](https://github.com/andymai/brepkit/commit/54aa016771e1a64c6a5b492d31c48ebb8ca258e7))

## [2.126.18](https://github.com/andymai/brepkit/compare/v2.126.17...v2.126.18) (2026-07-18)


### Bug Fixes

* **algo:** split co-endpoint lens arc in disc-chord split (funnel watertight) ([#1114](https://github.com/andymai/brepkit/issues/1114)) ([f8c46fa](https://github.com/andymai/brepkit/commit/f8c46fa47829ad9b8b67035f106be51f0834226d))

## [2.126.17](https://github.com/andymai/brepkit/compare/v2.126.16...v2.126.17) (2026-07-18)


### Bug Fixes

* **algo:** cylinder-band arrangement rescue for partial-overlap pocket cuts ([#1112](https://github.com/andymai/brepkit/issues/1112)) ([28569d6](https://github.com/andymai/brepkit/commit/28569d668edb5587a038040b12acf4ae9a99a84d))

## [2.126.16](https://github.com/andymai/brepkit/compare/v2.126.15...v2.126.16) (2026-07-18)


### Bug Fixes

* **algo:** split circle-boundary disc faces cut by chords ([#1109](https://github.com/andymai/brepkit/issues/1109)) ([8574739](https://github.com/andymai/brepkit/commit/85747395e443c089bb74882bba1d60fb529544b6))

## [2.126.15](https://github.com/andymai/brepkit/compare/v2.126.14...v2.126.15) (2026-07-17)


### Bug Fixes

* **algo:** trim plane-cone circle sections to exact boundary-crossing arcs ([#1106](https://github.com/andymai/brepkit/issues/1106)) ([5bf9534](https://github.com/andymai/brepkit/commit/5bf95348773bad782e3182b7d503ff1fd492787e))

## [2.126.14](https://github.com/andymai/brepkit/compare/v2.126.13...v2.126.14) (2026-07-17)


### Bug Fixes

* **algo:** merge overlapping deepened wall openings in the internal-loops splitter ([#1104](https://github.com/andymai/brepkit/issues/1104)) ([ac46c58](https://github.com/andymai/brepkit/commit/ac46c583649d85f303d98e7dcfef67780cf1255d))

## [2.126.13](https://github.com/andymai/brepkit/compare/v2.126.12...v2.126.13) (2026-07-17)


### Bug Fixes

* **algo:** clip curved-face sections to the outer region (deepened-notch stranded rim) ([#1102](https://github.com/andymai/brepkit/issues/1102)) ([f0f8e0e](https://github.com/andymai/brepkit/commit/f0f8e0e1911924effce9b9f73e060fccfdfc48b6))

## [2.126.12](https://github.com/andymai/brepkit/compare/v2.126.11...v2.126.12) (2026-07-17)


### Bug Fixes

* **algo:** accept reversed NURBS sub-spans and run lens interior search as a last resort ([#1099](https://github.com/andymai/brepkit/issues/1099)) ([95b899a](https://github.com/andymai/brepkit/commit/95b899ad2077e58e916a25cb627cb2b252887238))

## [2.126.11](https://github.com/andymai/brepkit/compare/v2.126.10...v2.126.11) (2026-07-17)


### Bug Fixes

* **topology:** trim NURBS edge domains to validated forward endpoint sub-spans ([#1097](https://github.com/andymai/brepkit/issues/1097)) ([c3575af](https://github.com/andymai/brepkit/commit/c3575af0d02263d954db772a4095494a7ba25e1e))

## [2.126.10](https://github.com/andymai/brepkit/compare/v2.126.9...v2.126.10) (2026-07-17)


### Bug Fixes

* **algo:** split marched-NURBS boundary edges at neighbor partition anchors ([#1094](https://github.com/andymai/brepkit/issues/1094)) ([a991f79](https://github.com/andymai/brepkit/commit/a991f79ea71e0f60dfcf2d23b4f202dc50448854))

## [2.126.9](https://github.com/andymai/brepkit/compare/v2.126.8...v2.126.9) (2026-07-17)


### Bug Fixes

* **algo:** true line-arc crossings and slit-free region emission in the planar arrangement ([#1092](https://github.com/andymai/brepkit/issues/1092)) ([5902a82](https://github.com/andymai/brepkit/commit/5902a821c29ac7b72ad277bfa011bf21f4452619))

## [2.126.8](https://github.com/andymai/brepkit/compare/v2.126.7...v2.126.8) (2026-07-17)


### Bug Fixes

* **algo:** weld section endpoints onto line interiors; widen arrangement on-plane band ([#1090](https://github.com/andymai/brepkit/issues/1090)) ([5801702](https://github.com/andymai/brepkit/commit/5801702d9c2569e10c3163788a9049f0ac0b62c2))

## [2.126.7](https://github.com/andymai/brepkit/compare/v2.126.6...v2.126.7) (2026-07-17)


### Bug Fixes

* **algo:** re-vote ray-cast classification when all cardinal rays graze degenerate structure ([#1088](https://github.com/andymai/brepkit/issues/1088)) ([c89739e](https://github.com/andymai/brepkit/commit/c89739e14630962951fd9e0b41f60398a1bd13f3))

## [2.126.6](https://github.com/andymai/brepkit/compare/v2.126.5...v2.126.6) (2026-07-17)


### Bug Fixes

* **algo:** four section-machinery gaps behind the snap-slot hole-cut fallback ([#1085](https://github.com/andymai/brepkit/issues/1085)) ([de23c25](https://github.com/andymai/brepkit/commit/de23c2528d71191d3c714f772ccfb52af836c88e))

## [2.126.5](https://github.com/andymai/brepkit/compare/v2.126.4...v2.126.5) (2026-07-16)


### Bug Fixes

* **algo:** keep the completed socket-junction disc when its traced loop samples degenerate ([#1082](https://github.com/andymai/brepkit/issues/1082)) ([c5fc0cd](https://github.com/andymai/brepkit/commit/c5fc0cd2d897fa790f66c9298babe2a9cf437392))
* **operations:** recognize spline-encoded profile edges before extruding walls ([#1080](https://github.com/andymai/brepkit/issues/1080)) ([d1a1c08](https://github.com/andymai/brepkit/commit/d1a1c08a8583cbac4a229a31f8c05a0d63cebe44))

## [2.126.4](https://github.com/andymai/brepkit/compare/v2.126.3...v2.126.4) (2026-07-16)


### Bug Fixes

* **algo:** dovetail tangency caps, compound relief cuts, and the fit-offset groove-mouth sliver family ([#1078](https://github.com/andymai/brepkit/issues/1078)) ([59cad4d](https://github.com/andymai/brepkit/commit/59cad4d661df0439b1c99045fed17e16b29788e4))

## [2.126.3](https://github.com/andymai/brepkit/compare/v2.126.2...v2.126.3) (2026-07-16)


### Bug Fixes

* **algo:** seam-edge flush pocket cut drops the entire slab top ([#1076](https://github.com/andymai/brepkit/issues/1076)) ([4505072](https://github.com/andymai/brepkit/commit/45050725d08925e23e0a35120296d4c548e4bedf))

## [2.126.2](https://github.com/andymai/brepkit/compare/v2.126.1...v2.126.2) (2026-07-10)


### Bug Fixes

* **algo:** make plane-plane FF section clipping robust to collinear boundary edges ([#1069](https://github.com/andymai/brepkit/issues/1069)) ([c9626ea](https://github.com/andymai/brepkit/commit/c9626ea7ac66bcea8de12c06cb5b8c52eaa640c4))

## [2.126.1](https://github.com/andymai/brepkit/compare/v2.126.0...v2.126.1) (2026-07-10)


### Bug Fixes

* **check,operations:** classify trimmed-torus bands correctly ([#1068](https://github.com/andymai/brepkit/issues/1068)) ([6e21bdf](https://github.com/andymai/brepkit/commit/6e21bdfab809f4d54288a5678aed398b1e2cfeac))

## [2.126.0](https://github.com/andymai/brepkit/compare/v2.125.2...v2.126.0) (2026-07-10)


### Features

* **operations:** merge analytic revolve segments — apex cone, annulus caps, partial-turn torus ([#1062](https://github.com/andymai/brepkit/issues/1062)) ([8b783b7](https://github.com/andymai/brepkit/commit/8b783b78e5721a63a894e82c6ea0413b69b674ae))


### Bug Fixes

* **algo:** close the dovetail tongue-relief cut family ([#1063](https://github.com/andymai/brepkit/issues/1063)) ([a633c5f](https://github.com/andymai/brepkit/commit/a633c5fc947315c7a4fe69b03672b22beff84412))

## [2.125.2](https://github.com/andymai/brepkit/compare/v2.125.1...v2.125.2) (2026-07-10)


### Bug Fixes

* **operations:** make mesh-boolean fallback output conforming and manifold ([#1061](https://github.com/andymai/brepkit/issues/1061)) ([5011607](https://github.com/andymai/brepkit/commit/5011607dfdb1b142005b532627d944287bbdd67b))

## [2.125.1](https://github.com/andymai/brepkit/compare/v2.125.0...v2.125.1) (2026-07-10)


### Bug Fixes

* **blend:** propagate trimmer edge splits into neighbor face wires ([#1060](https://github.com/andymai/brepkit/issues/1060)) ([f44d487](https://github.com/andymai/brepkit/commit/f44d487a9bf4615fdc34e62a60961dfca5fceac2))

## [2.125.0](https://github.com/andymai/brepkit/compare/v2.124.13...v2.125.0) (2026-07-10)


### Features

* **wasm:** capture panic text for post-poison diagnosis ([#1059](https://github.com/andymai/brepkit/issues/1059)) ([4fe072f](https://github.com/andymai/brepkit/commit/4fe072fc086c3ebc2094b24c13e715884b2baf89))

## [2.124.13](https://github.com/andymai/brepkit/compare/v2.124.12...v2.124.13) (2026-07-08)


### Bug Fixes

* **operations:** route trivial operand pairs around the evolution GFA path ([#1057](https://github.com/andymai/brepkit/issues/1057)) ([d2a98fc](https://github.com/andymai/brepkit/commit/d2a98fcd5f2b4b43b706b35681ca247433303382))

## [2.124.12](https://github.com/andymai/brepkit/compare/v2.124.11...v2.124.12) (2026-07-08)


### Bug Fixes

* **algo:** close dovetail corner-clip intersect chord/arc lens ([#1054](https://github.com/andymai/brepkit/issues/1054)) ([bb9b1c9](https://github.com/andymai/brepkit/commit/bb9b1c9248ea701c6d60895dac914810b294702c))

## [2.124.11](https://github.com/andymai/brepkit/compare/v2.124.10...v2.124.11) (2026-07-08)


### Bug Fixes

* **math,algo:** exact tangential intersections at socket-outline wall tangencies ([#1051](https://github.com/andymai/brepkit/issues/1051)) ([190419a](https://github.com/andymai/brepkit/commit/190419ae8d55a10bbc04c4146246549235ca27f7))

## [2.124.10](https://github.com/andymai/brepkit/compare/v2.124.9...v2.124.10) (2026-07-08)


### Bug Fixes

* **algo:** orientation-safe interior points for plane sub-faces ([#1049](https://github.com/andymai/brepkit/issues/1049)) ([90d0c6a](https://github.com/andymai/brepkit/commit/90d0c6a8beac14e8b5a2e3c6c15e2b938bfa2c01))

## [2.124.9](https://github.com/andymai/brepkit/compare/v2.124.8...v2.124.9) (2026-07-08)


### Bug Fixes

* **operations:** curve-preserving loft for sketch arcs and downward stacks ([#1045](https://github.com/andymai/brepkit/issues/1045)) ([c8d644b](https://github.com/andymai/brepkit/commit/c8d644b3137bf1c821b510f4719008c2c5eb77ec))

## [2.124.8](https://github.com/andymai/brepkit/compare/v2.124.7...v2.124.8) (2026-07-08)


### Bug Fixes

* **algo:** resolve disconnected section loops in the planar arrangement splitter ([#1043](https://github.com/andymai/brepkit/issues/1043)) ([7522187](https://github.com/andymai/brepkit/commit/75221875982746a3c2a7ccdf0181a08136d3682d))

## [2.124.7](https://github.com/andymai/brepkit/compare/v2.124.6...v2.124.7) (2026-07-08)


### Bug Fixes

* **algo:** normalize inner-wire winding at the face splitter entrance ([#1041](https://github.com/andymai/brepkit/issues/1041)) ([0a77a63](https://github.com/andymai/brepkit/commit/0a77a6346016a2b194d662c47b49b9354693cc06))

## [2.124.6](https://github.com/andymai/brepkit/compare/v2.124.5...v2.124.6) (2026-07-07)


### Bug Fixes

* **algo:** decide planar hole nesting from the whole loop boundary ([#1039](https://github.com/andymai/brepkit/issues/1039)) ([c709987](https://github.com/andymai/brepkit/commit/c709987ab100e8c50d62ba5cf81b99e16f84f841))

## [2.124.5](https://github.com/andymai/brepkit/compare/v2.124.4...v2.124.5) (2026-07-07)


### Bug Fixes

* **algo:** arc-true hole polygons for the region classifier seed search ([#1037](https://github.com/andymai/brepkit/issues/1037)) ([43bda38](https://github.com/andymai/brepkit/commit/43bda38c8876379ee2596cbba7457fa29f35f876))

## [2.124.4](https://github.com/andymai/brepkit/compare/v2.124.3...v2.124.4) (2026-07-07)


### Bug Fixes

* **algo:** drop boundary-re-tracing sections and weave straight NURBS hole rims ([#1035](https://github.com/andymai/brepkit/issues/1035)) ([0132c1e](https://github.com/andymai/brepkit/commit/0132c1e8d6b25125077645559cca9e55876fdd77))

## [2.124.3](https://github.com/andymai/brepkit/compare/v2.124.2...v2.124.3) (2026-07-07)


### Bug Fixes

* **algo:** scale the EF endpoint-contact window by crossing angle ([#1033](https://github.com/andymai/brepkit/issues/1033)) ([b6e21e5](https://github.com/andymai/brepkit/commit/b6e21e5d37d7a2769cea35011d85ca0db7256e02))

## [2.124.2](https://github.com/andymai/brepkit/compare/v2.124.1...v2.124.2) (2026-07-07)


### Bug Fixes

* **algo:** toggle orientation of flipped cut tool faces, reject open hole shells ([#1030](https://github.com/andymai/brepkit/issues/1030)) ([a20df55](https://github.com/andymai/brepkit/commit/a20df5536da8a7dda1a49c9ecc892e8271480e73))
* **operations:** watertight, parity-density tessellation for cylinder/cone bands ([#1029](https://github.com/andymai/brepkit/issues/1029)) ([e209d0c](https://github.com/andymai/brepkit/commit/e209d0cf3555b6cc4f0d18b13628156fc9670db9))

## [2.124.1](https://github.com/andymai/brepkit/compare/v2.124.0...v2.124.1) (2026-07-02)


### Bug Fixes

* **deps:** upgrade quick-xml to 0.41 for RUSTSEC-2026-0194/0195 ([#1024](https://github.com/andymai/brepkit/issues/1024)) ([262676d](https://github.com/andymai/brepkit/commit/262676d5e280a8dbf0947bac8fb6d9f0fd6f0aba))

## [2.124.0](https://github.com/andymai/brepkit/compare/v2.123.0...v2.124.0) (2026-06-26)


### Features

* **render:** compute-shader quadric mesher for cylinders (M2) ([#1017](https://github.com/andymai/brepkit/issues/1017)) ([cf1dc6e](https://github.com/andymai/brepkit/commit/cf1dc6e0c6c845f8e43f1f5a28e44bb936f3f5a1))

## [2.123.0](https://github.com/andymai/brepkit/compare/v2.122.0...v2.123.0) (2026-06-26)


### Features

* **render:** interactive viewer — orbit, pan, zoom, click-to-pick (M1.5) ([#1016](https://github.com/andymai/brepkit/issues/1016)) ([362d8a7](https://github.com/andymai/brepkit/commit/362d8a71c2edffb8d39d10404b4fdbcf01e169c6))

## [2.122.0](https://github.com/andymai/brepkit/compare/v2.121.0...v2.122.0) (2026-06-26)


### Features

* **render:** brepkit-render M1 — offscreen wgpu renderer ([#1013](https://github.com/andymai/brepkit/issues/1013)) ([f7d3000](https://github.com/andymai/brepkit/commit/f7d30008e660d233acbd0727eeaa9f12c3f96c99))

## [2.121.0](https://github.com/andymai/brepkit/compare/v2.120.7...v2.121.0) (2026-06-26)


### Features

* **operations:** recover analytic surfaces of revolution + exact volume ([#1012](https://github.com/andymai/brepkit/issues/1012)) ([45c1375](https://github.com/andymai/brepkit/commit/45c1375881609a08edd6cdf906066954b3c58797))

## [2.120.7](https://github.com/andymai/brepkit/compare/v2.120.6...v2.120.7) (2026-06-26)


### Bug Fixes

* **algo:** close torus−box boolean analytically (plane×torus seam + toroidal band) ([#1010](https://github.com/andymai/brepkit/issues/1010)) ([ead6f71](https://github.com/andymai/brepkit/commit/ead6f717904265047b3af89b9871d8b5d9828444))

## [2.120.6](https://github.com/andymai/brepkit/compare/v2.120.5...v2.120.6) (2026-06-26)


### Bug Fixes

* **algo:** assemble perpendicular cyl∪cyl Fuse analytically ([#1008](https://github.com/andymai/brepkit/issues/1008)) ([0dadfc9](https://github.com/andymai/brepkit/commit/0dadfc9d982bf59243eb2495c94d8737a76fba13))

## [2.120.5](https://github.com/andymai/brepkit/compare/v2.120.4...v2.120.5) (2026-06-25)


### Bug Fixes

* **operations:** close box∩sphere boolean analytically (seam split + collar render/volume) ([#1006](https://github.com/andymai/brepkit/issues/1006)) ([6b4e781](https://github.com/andymai/brepkit/commit/6b4e781988f377a3decc5b5c441f95a955bd13d7))

## [2.120.4](https://github.com/andymai/brepkit/compare/v2.120.3...v2.120.4) (2026-06-25)


### Bug Fixes

* **algo:** bound sphere/torus faces by surface extent in boolean broad-phase ([#1003](https://github.com/andymai/brepkit/issues/1003)) ([e034ed0](https://github.com/andymai/brepkit/commit/e034ed0013a8c01c779647b9a7f9b690e243a7ca))
* **operations:** assemble and render sphere−cyl Cut analytically ([#1005](https://github.com/andymai/brepkit/issues/1005)) ([78887da](https://github.com/andymai/brepkit/commit/78887da7756da191be667986daad745ec4a16372))

## [2.120.3](https://github.com/andymai/brepkit/compare/v2.120.2...v2.120.3) (2026-06-25)


### Bug Fixes

* **offset:** restrict torus-wire rebuild to full untrimmed torus faces ([#1001](https://github.com/andymai/brepkit/issues/1001)) ([2a8d97d](https://github.com/andymai/brepkit/commit/2a8d97dc1e2fae79c5960b135dc41657c9ec1d67))

## [2.120.2](https://github.com/andymai/brepkit/compare/v2.120.1...v2.120.2) (2026-06-25)


### Bug Fixes

* **offset:** assemble torus offsets analytically (doubly-periodic seam wire) ([#999](https://github.com/andymai/brepkit/issues/999)) ([6327ebe](https://github.com/andymai/brepkit/commit/6327ebe977f9d7a12ef0b503422bca20a085b811))

## [2.120.1](https://github.com/andymai/brepkit/compare/v2.120.0...v2.120.1) (2026-06-25)


### Bug Fixes

* **algo:** keep cylinder slot-cut analytic (closed-circle section AABB) ([#997](https://github.com/andymai/brepkit/issues/997)) ([c53af2f](https://github.com/andymai/brepkit/commit/c53af2f637bf7d93c1c3039157294547c93cf41a))

## [2.120.0](https://github.com/andymai/brepkit/compare/v2.119.3...v2.120.0) (2026-06-24)


### Features

* **operations:** non-planar profiles in smooth, options, and multi-section sweeps ([#988](https://github.com/andymai/brepkit/issues/988)) ([2f4cec5](https://github.com/andymai/brepkit/commit/2f4cec5d9afce16e9d701c03d4963c82fe829e4d))


### Performance

* **algo:** make Cut producing many holes near-linear ([#987](https://github.com/andymai/brepkit/issues/987)) ([#990](https://github.com/andymai/brepkit/issues/990)) ([f0bb20f](https://github.com/andymai/brepkit/commit/f0bb20fe1a60ed151e3d12ddaa49d48f65e26f74))

## [2.119.3](https://github.com/andymai/brepkit/compare/v2.119.2...v2.119.3) (2026-06-23)


### Bug Fixes

* **operations:** sweep profiles perpendicular to the path regardless of orientation ([#985](https://github.com/andymai/brepkit/issues/985)) ([7c8c96b](https://github.com/andymai/brepkit/commit/7c8c96b4f0c5a23c55ca4e9cc18273efd3fd9783))

## [2.119.2](https://github.com/andymai/brepkit/compare/v2.119.1...v2.119.2) (2026-06-23)


### Performance

* **operations:** keep disjoint flat-faced solids out of fuse_all's boolean groups ([#982](https://github.com/andymai/brepkit/issues/982)) ([c60aa9a](https://github.com/andymai/brepkit/commit/c60aa9accebff2329b4aea29b091921a2751628d))

## [2.119.1](https://github.com/andymai/brepkit/compare/v2.119.0...v2.119.1) (2026-06-23)


### Bug Fixes

* **operations:** correct sweep_smooth side-face rails and orientation ([#981](https://github.com/andymai/brepkit/issues/981)) ([b59cb64](https://github.com/andymai/brepkit/commit/b59cb640ed2f9c93b956a161eed7c99d6e901a50))

## [2.119.0](https://github.com/andymai/brepkit/compare/v2.118.0...v2.119.0) (2026-06-23)


### Features

* **operations:** support non-planar profiles in revolve ([#979](https://github.com/andymai/brepkit/issues/979)) ([4c708ad](https://github.com/andymai/brepkit/commit/4c708ad6671432f8ba8f2ed2777d0dbad24a7b3d))

## [2.118.0](https://github.com/andymai/brepkit/compare/v2.117.0...v2.118.0) (2026-06-23)


### Features

* **operations:** support non-planar profiles in sweep and pipe ([#976](https://github.com/andymai/brepkit/issues/976)) ([67cdd5e](https://github.com/andymai/brepkit/commit/67cdd5e9c4acb18289a09043c4281cc18118c7dc))

## [2.117.0](https://github.com/andymai/brepkit/compare/v2.116.1...v2.117.0) (2026-06-23)


### Features

* **operations:** support non-planar profiles in loft ([#974](https://github.com/andymai/brepkit/issues/974)) ([2f1b11d](https://github.com/andymai/brepkit/commit/2f1b11de32a0e17f100ab4a9ad62097508007523))

## [2.116.1](https://github.com/andymai/brepkit/compare/v2.116.0...v2.116.1) (2026-06-23)


### Bug Fixes

* **fillet:** round a cylinder rim into an exact quarter-torus ([#967](https://github.com/andymai/brepkit/issues/967)) ([#972](https://github.com/andymai/brepkit/issues/972)) ([3d17fb8](https://github.com/andymai/brepkit/commit/3d17fb838a4230c3aeeab2af15f3d52256d5ffdc))
* **operations:** exact analytic volume for revolved circular and line profiles ([#968](https://github.com/andymai/brepkit/issues/968)) ([#970](https://github.com/andymai/brepkit/issues/970)) ([830a633](https://github.com/andymai/brepkit/commit/830a633fc19dc9ead0b6230242018affa6b0f30f))
* **operations:** exact analytic volume for swept circles and extruded circular holes ([#969](https://github.com/andymai/brepkit/issues/969)) ([a0f2f10](https://github.com/andymai/brepkit/commit/a0f2f10074949189b92df6aab8a12d055229a4e2)), closes [#965](https://github.com/andymai/brepkit/issues/965) [#966](https://github.com/andymai/brepkit/issues/966)

## [2.116.0](https://github.com/andymai/brepkit/compare/v2.115.9...v2.116.0) (2026-06-23)


### Features

* **algo:** faithful shape-evolution via GFA face provenance ([#962](https://github.com/andymai/brepkit/issues/962)) ([267fedf](https://github.com/andymai/brepkit/commit/267fedf486f0e2ac2df808e885b93f51223d7167)), closes [#863](https://github.com/andymai/brepkit/issues/863)

## [2.115.9](https://github.com/andymai/brepkit/compare/v2.115.8...v2.115.9) (2026-06-23)


### Bug Fixes

* **measure:** clamp volume tessellation deflection for accurate curved-face volume ([#959](https://github.com/andymai/brepkit/issues/959)) ([a41d03b](https://github.com/andymai/brepkit/commit/a41d03b22d90da6966f0c8fe8b72611080b87ea0))

## [2.115.8](https://github.com/andymai/brepkit/compare/v2.115.7...v2.115.8) (2026-06-22)


### Bug Fixes

* **tessellate:** honor angularTolerance in meshEdges/meshEdgesAll ([#953](https://github.com/andymai/brepkit/issues/953)) ([5962901](https://github.com/andymai/brepkit/commit/5962901cdf90e107bc2af48c0b7988874c1ddb08))

## [2.115.7](https://github.com/andymai/brepkit/compare/v2.115.6...v2.115.7) (2026-06-22)


### Bug Fixes

* **algo:** preserve untouched holes in the holed-cap arrangement split ([#950](https://github.com/andymai/brepkit/issues/950)) ([b0b3144](https://github.com/andymai/brepkit/commit/b0b314433b016d9d6fe436b485d29c1a926aec07))

## [2.115.6](https://github.com/andymai/brepkit/compare/v2.115.5...v2.115.6) (2026-06-22)


### Bug Fixes

* **algo:** coincident-coplanar classification for clipped-away corner wedges ([#948](https://github.com/andymai/brepkit/issues/948)) ([1b16e32](https://github.com/andymai/brepkit/commit/1b16e32a6ac63aabe6ea1644a38f46f30c78da92))

## [2.115.5](https://github.com/andymai/brepkit/compare/v2.115.4...v2.115.5) (2026-06-22)


### Bug Fixes

* **algo:** orient partial-overlap cap wire by Newell normal ([#946](https://github.com/andymai/brepkit/issues/946)) ([fffa034](https://github.com/andymai/brepkit/commit/fffa03410de9f4931d239ebc379299924799c9ee))

## [2.115.4](https://github.com/andymai/brepkit/compare/v2.115.3...v2.115.4) (2026-06-21)


### Bug Fixes

* **algo:** synthesize cap for partial coplanar same-domain overlap (compartmented bin) ([#944](https://github.com/andymai/brepkit/issues/944)) ([9328e9c](https://github.com/andymai/brepkit/commit/9328e9cda7f3e4d2a46fb93a8935e2e9cf50e90b))

## [2.115.3](https://github.com/andymai/brepkit/compare/v2.115.2...v2.115.3) (2026-06-21)


### Bug Fixes

* **algo,operations:** coincident-contact Intersect classifier + flatten normal fixes ([#941](https://github.com/andymai/brepkit/issues/941)) ([7a202d6](https://github.com/andymai/brepkit/commit/7a202d6fe7c2e7c543a873bd7775ee5416aa3cbd))

## [2.115.2](https://github.com/andymai/brepkit/compare/v2.115.1...v2.115.2) (2026-06-21)


### Bug Fixes

* **algo:** drop doubled faces in solid assembly (baseplate dovetail groove cut) ([#938](https://github.com/andymai/brepkit/issues/938)) ([5f1e89b](https://github.com/andymai/brepkit/commit/5f1e89b6a370211d1a137601c4fb0d304426219a))

## [2.115.1](https://github.com/andymai/brepkit/compare/v2.115.0...v2.115.1) (2026-06-20)


### Bug Fixes

* **math:** bounded oblique plane-cone conic (was unbounded both-nappe sweep) ([#936](https://github.com/andymai/brepkit/issues/936)) ([f1efd8e](https://github.com/andymai/brepkit/commit/f1efd8e3d849ae78f989fc168c869e45dd110ee6))

## [2.115.0](https://github.com/andymai/brepkit/compare/v2.114.20...v2.115.0) (2026-06-20)


### Features

* **wasm:** add fuseAll binding (batched balanced fuse + disjoint-merge) ([#934](https://github.com/andymai/brepkit/issues/934)) ([33c2cfc](https://github.com/andymai/brepkit/commit/33c2cfc0982a4f00f169c238df70b7e06ca9ff7f))

## [2.114.20](https://github.com/andymai/brepkit/compare/v2.114.19...v2.114.20) (2026-06-20)


### Bug Fixes

* **operations:** reverse periodic-curve parameterization for reversed extrude edges ([#932](https://github.com/andymai/brepkit/issues/932)) ([cf4935e](https://github.com/andymai/brepkit/commit/cf4935ec40dd443e7b035d37786afb52e215ec1f))

## [2.114.19](https://github.com/andymai/brepkit/compare/v2.114.18...v2.114.19) (2026-06-20)


### Bug Fixes

* **operations:** extrude elliptical-arc edge over the trimmed arc, not the full ellipse ([#869](https://github.com/andymai/brepkit/issues/869)) ([#930](https://github.com/andymai/brepkit/issues/930)) ([70535b9](https://github.com/andymai/brepkit/commit/70535b9795de4132d383bf85a3c2874f53d83c64))

## [2.114.18](https://github.com/andymai/brepkit/compare/v2.114.17...v2.114.18) (2026-06-20)


### Bug Fixes

* **algo:** require real containment in dedup_collinear_sections (honeycomb cap watertight) ([#928](https://github.com/andymai/brepkit/issues/928)) ([f772f86](https://github.com/andymai/brepkit/commit/f772f86e4093ef5129a926c99625f3ec53074d3e))

## [2.114.17](https://github.com/andymai/brepkit/compare/v2.114.16...v2.114.17) (2026-06-20)


### Performance

* **algo:** spatial-hash the builder's O(N²) collinear-split + same-domain passes ([#926](https://github.com/andymai/brepkit/issues/926)) ([5b48f0f](https://github.com/andymai/brepkit/commit/5b48f0f48fb343e5952a6ded13ffcbbbdb584124))

## [2.114.16](https://github.com/andymai/brepkit/compare/v2.114.15...v2.114.16) (2026-06-20)


### Bug Fixes

* **algo:** keep minuend wall for opposite-oriented coincident Cut pair ([#923](https://github.com/andymai/brepkit/issues/923)) ([57fd0b5](https://github.com/andymai/brepkit/commit/57fd0b5cc168966abeb35ed58501a8c6e9974b09))

## [2.114.15](https://github.com/andymai/brepkit/compare/v2.114.14...v2.114.15) (2026-06-19)


### Bug Fixes

* **algo:** split holed planar cap whose cut bridges material between holes ([#921](https://github.com/andymai/brepkit/issues/921)) ([09455d0](https://github.com/andymai/brepkit/commit/09455d0b3c338e5ea3a9116aa8d6463301acca40))

## [2.114.14](https://github.com/andymai/brepkit/compare/v2.114.13...v2.114.14) (2026-06-19)


### Bug Fixes

* **algo:** base EF containment margin on curved boundary edges only ([#919](https://github.com/andymai/brepkit/issues/919)) ([8ae47cc](https://github.com/andymai/brepkit/commit/8ae47cc007914e60fb8c47abfe62622788364ca8))

## [2.114.13](https://github.com/andymai/brepkit/compare/v2.114.12...v2.114.13) (2026-06-19)


### Bug Fixes

* **algo:** keep convex boundary arcs whole in plane arrangement (2×2 compartments+scoop fuse) ([#917](https://github.com/andymai/brepkit/issues/917)) ([47259d9](https://github.com/andymai/brepkit/commit/47259d90539afd5b6d0431dd4df8a2309b283d3f))

## [2.114.12](https://github.com/andymai/brepkit/compare/v2.114.11...v2.114.12) (2026-06-19)


### Bug Fixes

* **algo:** drop zero-span degenerate curve sections + arena-serialization tooling (3×3 lip fuse) ([#915](https://github.com/andymai/brepkit/issues/915)) ([db470de](https://github.com/andymai/brepkit/commit/db470de8280191557b10c7b563d9eb438cc3fd67))

## [2.114.11](https://github.com/andymai/brepkit/compare/v2.114.10...v2.114.11) (2026-06-19)


### Bug Fixes

* **algo:** coaxial cylinder/cone same-domain overlap (3×3 lip fuse + mismatched segmentation) ([#913](https://github.com/andymai/brepkit/issues/913)) ([e1a0e56](https://github.com/andymai/brepkit/commit/e1a0e56d7ddba07dc1262d17a8774001847c0070))

## [2.114.10](https://github.com/andymai/brepkit/compare/v2.114.9...v2.114.10) (2026-06-18)


### Bug Fixes

* **algo:** drop redundant hole-retrace + degenerate arc sections (non-square lip fuse) ([#911](https://github.com/andymai/brepkit/issues/911)) ([0a2f25a](https://github.com/andymai/brepkit/commit/0a2f25a60d60be90e0ab03269157258b50b8f0db))

## [2.114.9](https://github.com/andymai/brepkit/compare/v2.114.8...v2.114.9) (2026-06-18)


### Bug Fixes

* **algo:** keep exact section endpoints on flush-face FF clip (stacking-lip fuse) ([#909](https://github.com/andymai/brepkit/issues/909)) ([766af79](https://github.com/andymai/brepkit/commit/766af79d9142ad2e21c6f16072b409d9e1f7618f))

## [2.114.8](https://github.com/andymai/brepkit/compare/v2.114.7...v2.114.8) (2026-06-18)


### Bug Fixes

* **algo:** order-independent coincident-face selection in fuse ([#907](https://github.com/andymai/brepkit/issues/907)) ([c638c26](https://github.com/andymai/brepkit/commit/c638c262b857d783fd22f7ba89de47fab8724d9e))

## [2.114.7](https://github.com/andymai/brepkit/compare/v2.114.6...v2.114.7) (2026-06-18)


### Bug Fixes

* **algo:** trim coplanar sections to face boundaries + recognise flat NURBS (scoop fuse) ([#905](https://github.com/andymai/brepkit/issues/905)) ([b46141f](https://github.com/andymai/brepkit/commit/b46141f59b4b42792160c29f46c6ab46d2636527))

## [2.114.6](https://github.com/andymai/brepkit/compare/v2.114.5...v2.114.6) (2026-06-18)


### Bug Fixes

* **algo:** arc-aware planar arrangement for rounded U-notch wall cuts ([#903](https://github.com/andymai/brepkit/issues/903)) ([94aa1b7](https://github.com/andymai/brepkit/commit/94aa1b7dddcc4e02fd9feed65df2a67d210182ea))

## [2.114.5](https://github.com/andymai/brepkit/compare/v2.114.4...v2.114.5) (2026-06-18)


### Bug Fixes

* **algo:** deterministic interior-point classification + collinear-disjoint section dedup ([#901](https://github.com/andymai/brepkit/issues/901)) ([1607637](https://github.com/andymai/brepkit/commit/160763784037408a388b353bf91e9f204ee696da))

## [2.114.4](https://github.com/andymai/brepkit/compare/v2.114.3...v2.114.4) (2026-06-18)


### Bug Fixes

* **algo:** split shelled-wall notch side faces via planar arrangement ([#899](https://github.com/andymai/brepkit/issues/899)) ([59c055e](https://github.com/andymai/brepkit/commit/59c055e1234297029e951d0950612da9e15ae27e))

## [2.114.3](https://github.com/andymai/brepkit/compare/v2.114.2...v2.114.3) (2026-06-17)


### Bug Fixes

* **algo:** detect partial-overlap coincident faces in same-domain pass ([#895](https://github.com/andymai/brepkit/issues/895)) ([e65de65](https://github.com/andymai/brepkit/commit/e65de6527f9b29020039b603fb0c2149137d5596))

## [2.114.2](https://github.com/andymai/brepkit/compare/v2.114.1...v2.114.2) (2026-06-17)


### Performance

* **operations:** short-circuit disjoint Fuse to a cheap shell merge ([#893](https://github.com/andymai/brepkit/issues/893)) ([66e52fd](https://github.com/andymai/brepkit/commit/66e52fdac840bedd74584ab2f647f29c62c1f26e))

## [2.114.1](https://github.com/andymai/brepkit/compare/v2.114.0...v2.114.1) (2026-06-17)


### Bug Fixes

* **algo:** correct interior-point displacement for multi-hole frame faces ([#891](https://github.com/andymai/brepkit/issues/891)) ([22d64e0](https://github.com/andymai/brepkit/commit/22d64e015986d8b48a49a626f24a279d0623f20e))

## [2.114.0](https://github.com/andymai/brepkit/compare/v2.113.7...v2.114.0) (2026-06-17)


### Features

* **math:** add robust 2D polygon boolean (union/intersection/difference) ([#889](https://github.com/andymai/brepkit/issues/889)) ([8e4f0d4](https://github.com/andymai/brepkit/commit/8e4f0d475664c8e4d3ceb5f204d9189242bc1487))

## [2.113.7](https://github.com/andymai/brepkit/compare/v2.113.6...v2.113.7) (2026-06-17)


### Performance

* **operations:** memoize boolean post-processing traversals + cut-fragmentation root-cause report ([#885](https://github.com/andymai/brepkit/issues/885)) ([85d2b03](https://github.com/andymai/brepkit/commit/85d2b03842d50c03e594a5ad9f818bb93973f07e))
* **tessellate:** skip curvature floor for constant-curvature circular faces ([#886](https://github.com/andymai/brepkit/issues/886)) ([c3fa8a7](https://github.com/andymai/brepkit/commit/c3fa8a73e0595996c4463f836e5cc34a9beda9e4))

## [2.113.6](https://github.com/andymai/brepkit/compare/v2.113.5...v2.113.6) (2026-06-17)


### Performance

* **algo:** broad-phase culls + analytic line-circle in GFA pave-filler ([#881](https://github.com/andymai/brepkit/issues/881)) ([d4813a6](https://github.com/andymai/brepkit/commit/d4813a65d959b94bcd3f6c87f34e586ae6975539))

## [2.113.5](https://github.com/andymai/brepkit/compare/v2.113.4...v2.113.5) (2026-06-17)


### Bug Fixes

* **algo:** treat near-collinear wire-builder junctions as continuations ([#879](https://github.com/andymai/brepkit/issues/879)) ([87d30f4](https://github.com/andymai/brepkit/commit/87d30f44ee6ed600e44e4fa8113ba2fc5a3ee683))
* **operations:** preserve corner arcs on cylindrical fillet pass-through faces (gridfinity 26/26) ([#878](https://github.com/andymai/brepkit/issues/878)) ([ec5f66f](https://github.com/andymai/brepkit/commit/ec5f66fbf83dadf45f1165d28d24c24bd8f94a8d))

## [2.113.4](https://github.com/andymai/brepkit/compare/v2.113.3...v2.113.4) (2026-06-17)


### Bug Fixes

* **algo:** orient solids by surface normal so extrude-down operands fuse (baseplate dovetail hang) ([#875](https://github.com/andymai/brepkit/issues/875)) ([8f1981d](https://github.com/andymai/brepkit/commit/8f1981db9ab0082fa54c2d6f905041cde1fb92f0))

## [2.113.3](https://github.com/andymai/brepkit/compare/v2.113.2...v2.113.3) (2026-06-17)


### Bug Fixes

* **operations:** close arc-runout corners in rolling-ball fillet ([#873](https://github.com/andymai/brepkit/issues/873)) ([bea3e89](https://github.com/andymai/brepkit/commit/bea3e89582213036382f6bf75529dc55cf7c1dae))

## [2.113.2](https://github.com/andymai/brepkit/compare/v2.113.1...v2.113.2) (2026-06-16)


### Bug Fixes

* **algo:** analytic gridfinity bin — multi-section loft, coaxial cone cut, shelled-lip fuse ([#871](https://github.com/andymai/brepkit/issues/871)) ([1544e4c](https://github.com/andymai/brepkit/commit/1544e4c6550c0af042a5fd29d16812bbc6eac82a))

## [2.113.1](https://github.com/andymai/brepkit/compare/v2.113.0...v2.113.1) (2026-06-16)


### Bug Fixes

* **algo:** weld near-coincident vertices in solid assembly ([#859](https://github.com/andymai/brepkit/issues/859)) ([877ca43](https://github.com/andymai/brepkit/commit/877ca433c1867d93e2468fc7914614a5cc0d6060))

## [2.113.0](https://github.com/andymai/brepkit/compare/v2.112.1...v2.113.0) (2026-06-16)


### Features

* **topology:** add make_ellipse_arc trimmed-ellipse-arc constructor + wasm export ([#865](https://github.com/andymai/brepkit/issues/865)) ([e1a7e71](https://github.com/andymai/brepkit/commit/e1a7e7134d0e282da553e71b22613c5fa2f453d9))


### Bug Fixes

* **section:** collapse coincident section curves so sphere slices aren't degenerate ([#864](https://github.com/andymai/brepkit/issues/864)) ([ec98f09](https://github.com/andymai/brepkit/commit/ec98f09d5a82519cd6c44a99f56d45f9b2d1fe09))

## [2.112.1](https://github.com/andymai/brepkit/compare/v2.112.0...v2.112.1) (2026-06-15)


### Bug Fixes

* **sweep:** densify long spine spans so non-square sweeps don't overshoot ([#854](https://github.com/andymai/brepkit/issues/854)) ([1330de8](https://github.com/andymai/brepkit/commit/1330de84082f449d999d95a93092dc3ef84e4d0f))

## [2.112.0](https://github.com/andymai/brepkit/compare/v2.111.1...v2.112.0) (2026-06-15)


### Features

* **heal:** implement duplicate-face removal in the fix pipeline ([#849](https://github.com/andymai/brepkit/issues/849)) ([fa06bb4](https://github.com/andymai/brepkit/commit/fa06bb4dbc0b76ebb6ca42bc60628c562ccae610))

## [2.111.1](https://github.com/andymai/brepkit/compare/v2.111.0...v2.111.1) (2026-06-15)


### Bug Fixes

* **fillet:** watertight rolling-ball fillet of two edges sharing a corner ([#842](https://github.com/andymai/brepkit/issues/842)) ([2548611](https://github.com/andymai/brepkit/commit/2548611180ada9c730a0f3657cfb703f0ea59d4c)), closes [#841](https://github.com/andymai/brepkit/issues/841)

## [2.111.0](https://github.com/andymai/brepkit/compare/v2.110.0...v2.111.0) (2026-06-15)


### Features

* **fillet:** round NURBS-blend-adjacent edges via the fillet binding ([#839](https://github.com/andymai/brepkit/issues/839)) ([d4a46ea](https://github.com/andymai/brepkit/commit/d4a46ea53a7b9a11e750d4a04fcc3f4ac4765a4b))

## [2.110.0](https://github.com/andymai/brepkit/compare/v2.109.2...v2.110.0) (2026-06-15)


### Features

* **fillet:** watertight fillet of edges adjacent to a NURBS blend face ([#837](https://github.com/andymai/brepkit/issues/837)) ([2cde8f5](https://github.com/andymai/brepkit/commit/2cde8f55d58c3318d9e527032bb0a1ef3727f73f))

## [2.109.2](https://github.com/andymai/brepkit/compare/v2.109.1...v2.109.2) (2026-06-15)


### Bug Fixes

* **blend:** build circular-arc blend surface for any section count ([#835](https://github.com/andymai/brepkit/issues/835)) ([ef06ec7](https://github.com/andymai/brepkit/commit/ef06ec7811701b4b2abfafd7941905860d6df566))

## [2.109.1](https://github.com/andymai/brepkit/compare/v2.109.0...v2.109.1) (2026-06-15)


### Bug Fixes

* **review:** address skipped review on [#828](https://github.com/andymai/brepkit/issues/828) + [#830](https://github.com/andymai/brepkit/issues/830) ([#832](https://github.com/andymai/brepkit/issues/832)) ([18fc3d6](https://github.com/andymai/brepkit/commit/18fc3d6ae3b5873b69e784094300ab618fa21aa8))

## [2.109.0](https://github.com/andymai/brepkit/compare/v2.108.0...v2.109.0) (2026-06-15)


### Features

* **operations:** edge projection with hidden-line removal ([#815](https://github.com/andymai/brepkit/issues/815)) ([#830](https://github.com/andymai/brepkit/issues/830)) ([7d6cfd5](https://github.com/andymai/brepkit/commit/7d6cfd5b7f8fcc36757a40b261f99a7c517dc1f9))

## [2.108.0](https://github.com/andymai/brepkit/compare/v2.107.0...v2.108.0) (2026-06-15)


### Features

* **operations:** convex Minkowski sum of two solids ([#815](https://github.com/andymai/brepkit/issues/815)) ([#828](https://github.com/andymai/brepkit/issues/828)) ([488c3d9](https://github.com/andymai/brepkit/commit/488c3d94b16bd3df2df7d2943920ddb1152ada50))

## [2.107.0](https://github.com/andymai/brepkit/compare/v2.106.0...v2.107.0) (2026-06-15)


### Features

* **sweep:** native multi-section sweep with RMF frame transport ([#814](https://github.com/andymai/brepkit/issues/814)) ([#825](https://github.com/andymai/brepkit/issues/825)) ([ec76f16](https://github.com/andymai/brepkit/commit/ec76f16a1594ce1b387ce3048490abb0f72b72db))

## [2.106.0](https://github.com/andymai/brepkit/compare/v2.105.2...v2.106.0) (2026-06-15)


### Features

* **wasm:** add filletWithEvolution face-provenance tracking ([#815](https://github.com/andymai/brepkit/issues/815)) ([#822](https://github.com/andymai/brepkit/issues/822)) ([d4cac8c](https://github.com/andymai/brepkit/commit/d4cac8c75e81baf6b368ab664e5be2757c0c7842))

## [2.105.2](https://github.com/andymai/brepkit/compare/v2.105.1...v2.105.2) (2026-06-15)


### Bug Fixes

* **fillet:** skip edges bordering NURBS blend faces instead of emitting garbage ([#813](https://github.com/andymai/brepkit/issues/813)) ([#821](https://github.com/andymai/brepkit/issues/821)) ([bc13671](https://github.com/andymai/brepkit/commit/bc13671ebf904e8bfb77530529a21f087c524f0d))

## [2.105.1](https://github.com/andymai/brepkit/compare/v2.105.0...v2.105.1) (2026-06-15)


### Bug Fixes

* **geometry:** recognize circular NURBS arcs as CIRCLE ([#816](https://github.com/andymai/brepkit/issues/816)) ([#819](https://github.com/andymai/brepkit/issues/819)) ([8571527](https://github.com/andymai/brepkit/commit/8571527d338dc8e7478a048ab8c31dba7eb55eb5))

## [2.105.0](https://github.com/andymai/brepkit/compare/v2.104.2...v2.105.0) (2026-06-15)


### Features

* **wasm:** add binary tessellateSolidGrouped (packed buffers, no JSON) ([#817](https://github.com/andymai/brepkit/issues/817)) ([574aa9a](https://github.com/andymai/brepkit/commit/574aa9a6fd587bf5d731d9c884a820d101abed4a))

## [2.104.2](https://github.com/andymai/brepkit/compare/v2.104.1...v2.104.2) (2026-06-14)


### Bug Fixes

* **boolean:** strip out-and-back wire spurs from fused faces ([#801](https://github.com/andymai/brepkit/issues/801)) ([#811](https://github.com/andymai/brepkit/issues/811)) ([841661c](https://github.com/andymai/brepkit/commit/841661cd54f111610421926517caed34c53451c4))

## [2.104.1](https://github.com/andymai/brepkit/compare/v2.104.0...v2.104.1) (2026-06-14)


### Bug Fixes

* **tessellate:** build drilled-hole cylinder/cone bands from shared rim vertices ([#696](https://github.com/andymai/brepkit/issues/696)) ([#809](https://github.com/andymai/brepkit/issues/809)) ([4a7337b](https://github.com/andymai/brepkit/commit/4a7337b1ff6cb2a119d46b48ca538e3fd52fd47f))

## [2.104.0](https://github.com/andymai/brepkit/compare/v2.103.2...v2.104.0) (2026-06-14)


### Features

* **wasm:** add getSolidShells to enumerate a solid's shells ([#805](https://github.com/andymai/brepkit/issues/805)) ([880771e](https://github.com/andymai/brepkit/commit/880771e9bdeaa6ed16aae138037e8a2f06950901)), closes [#802](https://github.com/andymai/brepkit/issues/802)

## [2.103.2](https://github.com/andymai/brepkit/compare/v2.103.1...v2.103.2) (2026-06-14)


### Bug Fixes

* cone/torus curved-boolean bugs (volume integration + contained-cut) + parity corpus ([#803](https://github.com/andymai/brepkit/issues/803)) ([8c903f2](https://github.com/andymai/brepkit/commit/8c903f20e40ccba2669428edabc01160a3a1e463))

## [2.103.1](https://github.com/andymai/brepkit/compare/v2.103.0...v2.103.1) (2026-06-14)


### Bug Fixes

* **algo:** sample concave face interiors via point-in-polygon (thin-shell fuse) ([#799](https://github.com/andymai/brepkit/issues/799)) ([6bd1ff6](https://github.com/andymai/brepkit/commit/6bd1ff6e1decc6b8125617a733440b17adef05ff))

## [2.103.0](https://github.com/andymai/brepkit/compare/v2.102.13...v2.103.0) (2026-06-14)


### Features

* **loft:** preserve curved corners for two-profile lofts ([#797](https://github.com/andymai/brepkit/issues/797)) ([29ea1b3](https://github.com/andymai/brepkit/commit/29ea1b307963e5df98942733129b3cec2d8388ae))

## [2.102.13](https://github.com/andymai/brepkit/compare/v2.102.12...v2.102.13) (2026-06-13)


### Bug Fixes

* **boolean:** restrict analytic FF curves + merge coincident junction edges ([#795](https://github.com/andymai/brepkit/issues/795)) ([b52fa56](https://github.com/andymai/brepkit/commit/b52fa56140ab2c18f675e64cf2c43b82ade09102))

## [2.102.12](https://github.com/andymai/brepkit/compare/v2.102.11...v2.102.12) (2026-06-13)


### Bug Fixes

* **algo:** resolve d4 shelled-box + lip fuse (holed-face & section-arrangement splitting) ([#792](https://github.com/andymai/brepkit/issues/792)) ([3535f0b](https://github.com/andymai/brepkit/commit/3535f0bfdbfc9b899776b6ae90e553f4b73646ca))

## [2.102.11](https://github.com/andymai/brepkit/compare/v2.102.10...v2.102.11) (2026-06-13)


### Bug Fixes

* **algo:** keep coincident same-domain cap faces in fuse/intersect ([#790](https://github.com/andymai/brepkit/issues/790)) ([89f218c](https://github.com/andymai/brepkit/commit/89f218c65a4b5a9fccbef3a0ef23c4adccb66706))

## [2.102.10](https://github.com/andymai/brepkit/compare/v2.102.9...v2.102.10) (2026-06-10)


### Bug Fixes

* **algo:** correct sequential multi-tool cuts on thin-walled solids ([#779](https://github.com/andymai/brepkit/issues/779)) ([45e8fb4](https://github.com/andymai/brepkit/commit/45e8fb4c71e5f66d8867e83d63832792cc885a8e))

## [2.102.9](https://github.com/andymai/brepkit/compare/v2.102.8...v2.102.9) (2026-06-10)


### Bug Fixes

* **algo:** post-merge review follow-ups for rounded-rect booleans ([#783](https://github.com/andymai/brepkit/issues/783)) ([e433a81](https://github.com/andymai/brepkit/commit/e433a8150c58f3a923d77cc4021391f740628494))
* **operations:** build shell arc edges along wire traversal direction ([#781](https://github.com/andymai/brepkit/issues/781)) ([f771eb9](https://github.com/andymai/brepkit/commit/f771eb90c0039d2b56bae17785834f396660b406))
* **tessellate:** route grouped solid tessellation through the watertight shared-edge pipeline ([#780](https://github.com/andymai/brepkit/issues/780)) ([ba4f07b](https://github.com/andymai/brepkit/commit/ba4f07bcc60d49ab59b126c724c60771507ab5ea))

## [2.102.8](https://github.com/andymai/brepkit/compare/v2.102.7...v2.102.8) (2026-06-10)


### Bug Fixes

* **algo:** valid GFA booleans for rounded-rect prisms at coplanar interfaces ([#778](https://github.com/andymai/brepkit/issues/778)) ([c31888d](https://github.com/andymai/brepkit/commit/c31888d1624eb07532e2a89f623045756ea3e2b4))

## [2.102.7](https://github.com/andymai/brepkit/compare/v2.102.6...v2.102.7) (2026-06-10)


### Bug Fixes

* **algo:** total-order float comparison in collinear cut sort ([#776](https://github.com/andymai/brepkit/issues/776)) ([21fd3cd](https://github.com/andymai/brepkit/commit/21fd3cd9ee4b90e3b78e655def8866ece46cdedd))

## [2.102.6](https://github.com/andymai/brepkit/compare/v2.102.5...v2.102.6) (2026-06-10)


### Bug Fixes

* **algo:** deterministic iteration in GFA pipeline ([#774](https://github.com/andymai/brepkit/issues/774)) ([4b84679](https://github.com/andymai/brepkit/commit/4b84679aa1b80054b7c294b4429d7234de10a477))

## [2.102.5](https://github.com/andymai/brepkit/compare/v2.102.4...v2.102.5) (2026-06-10)


### Bug Fixes

* **algo:** require mutual containment for boundary-tolerant same-domain merge ([#772](https://github.com/andymai/brepkit/issues/772)) ([31de678](https://github.com/andymai/brepkit/commit/31de6785562201675cfaa52947939734b5270e8c))

## [2.102.4](https://github.com/andymai/brepkit/compare/v2.102.3...v2.102.4) (2026-06-10)


### Bug Fixes

* **algo:** drop hole-nested section edges; fix(operations): genus-aware boolean acceptance ([#768](https://github.com/andymai/brepkit/issues/768)) ([3abebe1](https://github.com/andymai/brepkit/commit/3abebe16f12644d768ffb50a68d5530c5caa7cc1))
* **algo:** trim coincident closed-circle sections per face ([#767](https://github.com/andymai/brepkit/issues/767)) ([213330b](https://github.com/andymai/brepkit/commit/213330bfc789ec2541afcbf5356b417f249bbf49))

## [2.102.3](https://github.com/andymai/brepkit/compare/v2.102.2...v2.102.3) (2026-06-10)


### Bug Fixes

* **algo:** filter section curves to mutual face footprints; fix(operations): loft cap winding ([#766](https://github.com/andymai/brepkit/issues/766)) ([90d48be](https://github.com/andymai/brepkit/commit/90d48bef877cef2397ba6a8077c13a4121d21aca))

## [2.102.2](https://github.com/andymai/brepkit/compare/v2.102.1...v2.102.2) (2026-06-10)


### Bug Fixes

* **algo:** contain edge-face crossings to face boundaries; orient inner wires by face reversal ([#761](https://github.com/andymai/brepkit/issues/761)) ([63b914d](https://github.com/andymai/brepkit/commit/63b914d5b1a5fe85ff220ab16b2ce1302c20ea57))

## [2.102.1](https://github.com/andymai/brepkit/compare/v2.102.0...v2.102.1) (2026-06-10)


### Bug Fixes

* **algo:** assemble disjoint result pieces into outer shell; fix(operations): hole-aware strict boolean acceptance gate ([#762](https://github.com/andymai/brepkit/issues/762)) ([213f355](https://github.com/andymai/brepkit/commit/213f355adfe16abbd937c9bfb47dab966969401c))
* **algo:** propagate split-edge images to unsplit neighbor faces ([#760](https://github.com/andymai/brepkit/issues/760)) ([822213e](https://github.com/andymai/brepkit/commit/822213e141886cb4a458d3d417ae33b52784f69b))
* **operations:** deterministic hashing in mesh tessellation path ([#764](https://github.com/andymai/brepkit/issues/764)) ([410d491](https://github.com/andymai/brepkit/commit/410d491d5337aa7e79b26e9cfe305bdfa1b92409))
* **tessellate:** deterministic vertex welding; fix(algo): honor face reversal in same-domain orientation ([#759](https://github.com/andymai/brepkit/issues/759)) ([2ff70e6](https://github.com/andymai/brepkit/commit/2ff70e6a0e69148ace2ec7dcd2e20c61f76eebe6))

## [2.102.0](https://github.com/andymai/brepkit/compare/v2.101.3...v2.102.0) (2026-06-09)


### Features

* **algo:** split u-periodic faces into bands at internal section circles ([#756](https://github.com/andymai/brepkit/issues/756)) ([39e9425](https://github.com/andymai/brepkit/commit/39e9425fd9e21a95c5aa9db48440389f28481d4e))


### Bug Fixes

* **algo:** adopt existing boundary vertices as seams for closed section curves ([#755](https://github.com/andymai/brepkit/issues/755)) ([3342271](https://github.com/andymai/brepkit/commit/3342271cdc0ec9f63e3b752c9dd699fe0aecad1c))
* **algo:** trim plane-plane section curves to mutual face overlap ([#754](https://github.com/andymai/brepkit/issues/754)) ([e692c9c](https://github.com/andymai/brepkit/commit/e692c9cb3fd50960a44c6876a345d1d2424cdc5b))

## [2.101.3](https://github.com/andymai/brepkit/compare/v2.101.2...v2.101.3) (2026-06-03)


### Bug Fixes

* **heal:** deterministic same-domain merge ordering ([#748](https://github.com/andymai/brepkit/issues/748)) ([d51ca74](https://github.com/andymai/brepkit/commit/d51ca74a441a74c52f9081b4ea4b648763c7192a))

## [2.101.2](https://github.com/andymai/brepkit/compare/v2.101.1...v2.101.2) (2026-05-29)


### Bug Fixes

* **offset:** make planar wire/polygon offset sign winding-robust ([#741](https://github.com/andymai/brepkit/issues/741)) ([fcabaeb](https://github.com/andymai/brepkit/commit/fcabaeb20034ac5b9501a1aaa78c39a462b8612d))

## [2.101.1](https://github.com/andymai/brepkit/compare/v2.101.0...v2.101.1) (2026-05-29)


### Bug Fixes

* **fillet:** variable fillet removes material instead of inflating volume ([#739](https://github.com/andymai/brepkit/issues/739)) ([7398d23](https://github.com/andymai/brepkit/commit/7398d23c19516aade199f64fecf9de8ae163e977))

## [2.101.0](https://github.com/andymai/brepkit/compare/v2.100.0...v2.101.0) (2026-05-29)


### Features

* **wasm:** route wire offsets through join-aware builder (offsetWire2DWithJoin) ([#737](https://github.com/andymai/brepkit/issues/737)) ([cd41676](https://github.com/andymai/brepkit/commit/cd416764fd52a1388568eb819ed325e817937ee6))

## [2.100.0](https://github.com/andymai/brepkit/compare/v2.99.0...v2.100.0) (2026-05-29)


### Features

* **wasm:** add copyFace binding for face deep-copy ([#736](https://github.com/andymai/brepkit/issues/736)) ([c766b9c](https://github.com/andymai/brepkit/commit/c766b9c27ff2bd4d86b43055d027664344f94419))


### Bug Fixes

* **fillet:** correct corner over-removal in all-edges rolling-ball fillet ([#734](https://github.com/andymai/brepkit/issues/734)) ([d0ce22c](https://github.com/andymai/brepkit/commit/d0ce22cd7e69022e8f976c676b3dcf48f8e88812))

## [2.99.0](https://github.com/andymai/brepkit/compare/v2.98.0...v2.99.0) (2026-05-29)


### Features

* **heal:** merge co-surface face groups with holes in unify_same_domain ([#731](https://github.com/andymai/brepkit/issues/731)) ([c4c03ca](https://github.com/andymai/brepkit/commit/c4c03ca8aec4aafcd9f488ef54d71dc14d867e5d))

## [2.98.0](https://github.com/andymai/brepkit/compare/v2.97.2...v2.98.0) (2026-05-29)


### Features

* **wasm:** expose type-gated free-form surface data extraction ([#729](https://github.com/andymai/brepkit/issues/729)) ([b9c01f7](https://github.com/andymai/brepkit/commit/b9c01f71eda5cbcbdd3d8f404a7185a86d8c73a0))

## [2.97.2](https://github.com/andymai/brepkit/compare/v2.97.1...v2.97.2) (2026-05-29)


### Bug Fixes

* **topology:** orient planar face normal by wire winding ([#726](https://github.com/andymai/brepkit/issues/726)) ([fe59a48](https://github.com/andymai/brepkit/commit/fe59a488d519292464fb4cc7dccd55d8b866cbe2))

## [2.97.1](https://github.com/andymai/brepkit/compare/v2.97.0...v2.97.1) (2026-05-29)


### Bug Fixes

* **tessellate:** use max curvature radius for ellipse facet density ([#724](https://github.com/andymai/brepkit/issues/724)) ([b4faef5](https://github.com/andymai/brepkit/commit/b4faef5d8fbf276fce92af714843d5f7330db9be))

## [2.97.0](https://github.com/andymai/brepkit/compare/v2.96.0...v2.97.0) (2026-05-29)


### Features

* **topology:** validate wire planarity before planar face construction ([#722](https://github.com/andymai/brepkit/issues/722)) ([8e8ca24](https://github.com/andymai/brepkit/commit/8e8ca246fcc8812093c97ab9e60ea50bd3f828d5))

## [2.96.0](https://github.com/andymai/brepkit/compare/v2.95.0...v2.96.0) (2026-05-29)


### Features

* **loft:** exact analytic skinning across coaxial circle stacks ([#720](https://github.com/andymai/brepkit/issues/720)) ([0794754](https://github.com/andymai/brepkit/commit/07947544ca6ff31205bbb48c218febef02017799))

## [2.95.0](https://github.com/andymai/brepkit/compare/v2.94.0...v2.95.0) (2026-05-29)


### Features

* **boolean:** empty result for disjoint intersect and section miss ([#718](https://github.com/andymai/brepkit/issues/718)) ([7ec776c](https://github.com/andymai/brepkit/commit/7ec776cc91db4d2a10847cb8880b7f4dfc504287))

## [2.94.0](https://github.com/andymai/brepkit/compare/v2.93.0...v2.94.0) (2026-05-29)


### Features

* **tessellate:** add angular tolerance for curvature-driven arc density ([#717](https://github.com/andymai/brepkit/issues/717)) ([a9403e5](https://github.com/andymai/brepkit/commit/a9403e52a1801ef306d009d967b9001cdd64c05d))
* **wasm:** expose read-only NURBS curve/surface data extraction ([#715](https://github.com/andymai/brepkit/issues/715)) ([64266b4](https://github.com/andymai/brepkit/commit/64266b4a0193f75b0903f6af9477d0cda6b7fdc6))

## [2.93.0](https://github.com/andymai/brepkit/compare/v2.92.0...v2.93.0) (2026-05-20)


### Features

* **heal:** split self-intersecting inner wires ([#696](https://github.com/andymai/brepkit/issues/696) follow-up) ([#710](https://github.com/andymai/brepkit/issues/710)) ([3758a16](https://github.com/andymai/brepkit/commit/3758a167fb0b5e746a40630c01f72b57b71b6c31))

## [2.92.0](https://github.com/andymai/brepkit/compare/v2.91.2...v2.92.0) (2026-05-20)


### Features

* **heal:** cross-face collinear-vertex collapse pass ([#696](https://github.com/andymai/brepkit/issues/696) follow-up) ([#708](https://github.com/andymai/brepkit/issues/708)) ([948ffc6](https://github.com/andymai/brepkit/commit/948ffc6d2b80bc846c985a78dc65e49788404211))

## [2.91.2](https://github.com/andymai/brepkit/compare/v2.91.1...v2.91.2) (2026-05-20)


### Bug Fixes

* **operations:** planarity-aware tessellation-artifact dedup in mesh_boolean ([#696](https://github.com/andymai/brepkit/issues/696)) ([#706](https://github.com/andymai/brepkit/issues/706)) ([42e6a3a](https://github.com/andymai/brepkit/commit/42e6a3a30ff6468471163f6bb695bbb002f20edf))

## [2.91.1](https://github.com/andymai/brepkit/compare/v2.91.0...v2.91.1) (2026-05-20)


### Bug Fixes

* **algo:** preserve dropped holes in face splitter ([#696](https://github.com/andymai/brepkit/issues/696) diagnostic) ([#703](https://github.com/andymai/brepkit/issues/703)) ([9fca2e2](https://github.com/andymai/brepkit/commit/9fca2e2141d4935c900b04cc66c5abbfc2d20585))

## [2.91.0](https://github.com/andymai/brepkit/compare/v2.90.2...v2.91.0) (2026-05-20)


### Features

* **wasm:** bridge Rust log calls to JS console ([#696](https://github.com/andymai/brepkit/issues/696) diagnostics) ([#701](https://github.com/andymai/brepkit/issues/701)) ([a2e7733](https://github.com/andymai/brepkit/commit/a2e773303473d0b72838c439190c6986a1a609c7))

## [2.90.2](https://github.com/andymai/brepkit/compare/v2.90.1...v2.90.2) (2026-05-20)


### Bug Fixes

* **algo:** within-rank same-domain detection with point-in-face containment ([#696](https://github.com/andymai/brepkit/issues/696)) ([#699](https://github.com/andymai/brepkit/issues/699)) ([dd4b53a](https://github.com/andymai/brepkit/commit/dd4b53a3fba2989ba716d45b3a9edaaeeb490e5a))

## [2.90.1](https://github.com/andymai/brepkit/compare/v2.90.0...v2.90.1) (2026-05-20)


### Bug Fixes

* **tessellate:** partial fix for [#696](https://github.com/andymai/brepkit/issues/696) — dedupe coincident triangles + NM diagnostics ([#697](https://github.com/andymai/brepkit/issues/697)) ([923d04d](https://github.com/andymai/brepkit/commit/923d04d7daaa4516edb08e5ea359e2285751b264))

## [2.90.0](https://github.com/andymai/brepkit/compare/v2.89.2...v2.90.0) (2026-05-20)


### Features

* **boolean:** box-sphere intersect analytic shortcut (closes box-sphere perf gap) ([#694](https://github.com/andymai/brepkit/issues/694)) ([113df1b](https://github.com/andymai/brepkit/commit/113df1b8eec027b2c36c3d4140563fa00786dec8))

## [2.89.2](https://github.com/andymai/brepkit/compare/v2.89.1...v2.89.2) (2026-05-20)


### Bug Fixes

* **algo:** close compound boolean variance + lay foundation for box-sphere intersect ([#692](https://github.com/andymai/brepkit/issues/692)) ([b8cf167](https://github.com/andymai/brepkit/commit/b8cf167da4f4dd06babfb33c6ce142cd6121754f))

## [2.89.1](https://github.com/andymai/brepkit/compare/v2.89.0...v2.89.1) (2026-05-20)


### Bug Fixes

* **algo:** two HashMap iteration sites driving 64-cut bench variance ([#689](https://github.com/andymai/brepkit/issues/689)) ([fa2fdb7](https://github.com/andymai/brepkit/commit/fa2fdb7c5106f6d9eec21ee92b214fe074b48e83))

## [2.89.0](https://github.com/andymai/brepkit/compare/v2.88.1...v2.89.0) (2026-05-19)


### Features

* **topology+wasm:** add makeCircleEdgeWithRef / makeEllipseEdgeWithRef bindings ([#684](https://github.com/andymai/brepkit/issues/684)) ([72ab8ab](https://github.com/andymai/brepkit/commit/72ab8abece4dda4d98f347f2cc99e150efd7fbf1))

## [2.88.1](https://github.com/andymai/brepkit/compare/v2.88.0...v2.88.1) (2026-05-19)


### Bug Fixes

* **boolean:** correct intersect/cut for containment + classify empty results clearly ([#681](https://github.com/andymai/brepkit/issues/681)) ([ef7a777](https://github.com/andymai/brepkit/commit/ef7a777ded3ae4022b1ec26f051c93beb75f2e7c))
* **boolean:** deterministic face order in face_components ([#683](https://github.com/andymai/brepkit/issues/683)) ([5a200f6](https://github.com/andymai/brepkit/commit/5a200f640569bc448625b9c779b2314615921bc4))

## [2.88.0](https://github.com/andymai/brepkit/compare/v2.87.1...v2.88.0) (2026-05-19)


### Features

* **topology+wasm:** add makeCircleEdge / makeEllipseEdge bindings ([#679](https://github.com/andymai/brepkit/issues/679)) ([40f8de8](https://github.com/andymai/brepkit/commit/40f8de803c90675f1dc5081018b4b5558153b0b6))

## [2.87.1](https://github.com/andymai/brepkit/compare/v2.87.0...v2.87.1) (2026-05-18)


### Bug Fixes

* **boolean:** restore all-3-dims aabb_strictly_contains ([#675](https://github.com/andymai/brepkit/issues/675)) ([fe792a0](https://github.com/andymai/brepkit/commit/fe792a0666f6ba91c42fa4e14175024d29348edc))

## [2.87.0](https://github.com/andymai/brepkit/compare/v2.86.1...v2.87.0) (2026-05-18)


### Features

* **parity:** land 7 cleanroom-target fixes against brepjs spec ([#673](https://github.com/andymai/brepkit/issues/673)) ([cf15d9b](https://github.com/andymai/brepkit/commit/cf15d9bf77a9643d535170bc147406a1c5cc5ee8))

## [2.86.1](https://github.com/andymai/brepkit/compare/v2.86.0...v2.86.1) (2026-05-09)


### Bug Fixes

* **io:** mesh writers (OBJ/PLY/glTF) walk inner (cavity) shells ([#666](https://github.com/andymai/brepkit/issues/666)) ([3735254](https://github.com/andymai/brepkit/commit/3735254fb280e525c05c9ed173232c63bdbb5430))

## [2.86.0](https://github.com/andymai/brepkit/compare/v2.85.5...v2.86.0) (2026-05-09)


### Features

* **wasm:** register convertToElementary in batch dispatch ([#654](https://github.com/andymai/brepkit/issues/654)) ([d4b8b10](https://github.com/andymai/brepkit/commit/d4b8b1022055c60c2a0577ef6c478def1e2018e6))

## [2.85.5](https://github.com/andymai/brepkit/compare/v2.85.4...v2.85.5) (2026-05-09)


### Bug Fixes

* **heal:** fix_split_common_vertex walks inner (cavity) shells ([#663](https://github.com/andymai/brepkit/issues/663)) ([64ef366](https://github.com/andymai/brepkit/commit/64ef3661ff6b75062361b4619338c918f2310309))

## [2.85.4](https://github.com/andymai/brepkit/compare/v2.85.3...v2.85.4) (2026-05-09)


### Bug Fixes

* **heal:** remove_internal_wires walks inner (cavity) shells ([#661](https://github.com/andymai/brepkit/issues/661)) ([712a988](https://github.com/andymai/brepkit/commit/712a9887c89ab25367ef701bbf38cd7d3de49955))

## [2.85.3](https://github.com/andymai/brepkit/compare/v2.85.2...v2.85.3) (2026-05-08)


### Bug Fixes

* **heal:** analyze_contents counts inner (cavity) shell entities ([#659](https://github.com/andymai/brepkit/issues/659)) ([e0a8ac0](https://github.com/andymai/brepkit/commit/e0a8ac0ed4fc321d015469ebb7094aab6bca0840))
* **heal:** check_bspline_restrictions walks inner (cavity) shells ([#658](https://github.com/andymai/brepkit/issues/658)) ([5910daa](https://github.com/andymai/brepkit/commit/5910daa967f7389fbaccf785426f03e8c4fb0dc8))

## [2.85.2](https://github.com/andymai/brepkit/compare/v2.85.1...v2.85.2) (2026-05-08)


### Bug Fixes

* **heal:** fix_small_faces walks inner (cavity) shells ([#656](https://github.com/andymai/brepkit/issues/656)) ([84407b5](https://github.com/andymai/brepkit/commit/84407b571cf75645fb6855efeafbc9d18b4fc390))

## [2.85.1](https://github.com/andymai/brepkit/compare/v2.85.0...v2.85.1) (2026-05-08)


### Bug Fixes

* **heal:** convert_to_elementary now walks inner (cavity) shells ([#652](https://github.com/andymai/brepkit/issues/652)) ([0b8247b](https://github.com/andymai/brepkit/commit/0b8247bc2f8fa5ba4edcdab9e3b31065c2f3f85f))

## [2.85.0](https://github.com/andymai/brepkit/compare/v2.84.0...v2.85.0) (2026-05-08)


### Features

* **wasm:** expose convertToElementary binding ([#648](https://github.com/andymai/brepkit/issues/648)) ([ef6bca2](https://github.com/andymai/brepkit/commit/ef6bca2b32807766f84e00bdd9f990a55b117f91))

## [2.84.0](https://github.com/andymai/brepkit/compare/v2.83.0...v2.84.0) (2026-05-08)


### Features

* **heal:** convert_to_elementary pipeline op now also converts edges ([#645](https://github.com/andymai/brepkit/issues/645)) ([2edb879](https://github.com/andymai/brepkit/commit/2edb879d4dc862cfc59a616061d0faffa5382cd8))

## [2.83.0](https://github.com/andymai/brepkit/compare/v2.82.0...v2.83.0) (2026-05-08)


### Features

* **heal:** convert NURBS edges to analytic curves via recognize_curve ([#636](https://github.com/andymai/brepkit/issues/636)) ([1934f74](https://github.com/andymai/brepkit/commit/1934f7470ac299267e8cba91afa3cc8178e2a565))

## [2.82.0](https://github.com/andymai/brepkit/compare/v2.81.0...v2.82.0) (2026-05-08)


### Features

* **geometry:** recognize NURBS surfaces as cones ([#640](https://github.com/andymai/brepkit/issues/640)) ([b37d547](https://github.com/andymai/brepkit/commit/b37d547f390fedcd4af8a6ac1b04332ce5992db0))
* **geometry:** recognize NURBS surfaces as toruses ([#635](https://github.com/andymai/brepkit/issues/635)) ([e438d2a](https://github.com/andymai/brepkit/commit/e438d2acb3a9074fca911a6d536a90de56169f21))


### Bug Fixes

* **geometry:** clean up parabola recognition (PR [#638](https://github.com/andymai/brepkit/issues/638) review) ([#642](https://github.com/andymai/brepkit/issues/642)) ([628141e](https://github.com/andymai/brepkit/commit/628141ea62bd1634cef3f904f5e890e7dc162abc))

## [2.81.0](https://github.com/andymai/brepkit/compare/v2.80.0...v2.81.0) (2026-05-08)


### Features

* **geometry:** recognize NURBS curves as parabolas ([#638](https://github.com/andymai/brepkit/issues/638)) ([d8c71d3](https://github.com/andymai/brepkit/commit/d8c71d39742b6049ee3cc2e6740964be56c29697))

## [2.80.0](https://github.com/andymai/brepkit/compare/v2.79.0...v2.80.0) (2026-05-08)


### Features

* **geometry:** recognize NURBS curves as hyperbolas ([#632](https://github.com/andymai/brepkit/issues/632)) ([67fc81a](https://github.com/andymai/brepkit/commit/67fc81a94da17f0fb98935c7fe604dc249d688f6))

## [2.79.0](https://github.com/andymai/brepkit/compare/v2.78.0...v2.79.0) (2026-05-08)


### Features

* **geometry:** recognize NURBS curves as ellipses ([#630](https://github.com/andymai/brepkit/issues/630)) ([2dc7529](https://github.com/andymai/brepkit/commit/2dc7529fbf735f9e4906516529c87bed7264fdc5))

## [2.78.0](https://github.com/andymai/brepkit/compare/v2.77.0...v2.78.0) (2026-05-08)


### Features

* **heal:** exact rational ellipse_to_nurbs ([#623](https://github.com/andymai/brepkit/issues/623)) ([b326527](https://github.com/andymai/brepkit/commit/b3265275254cee8f6e07574f03550097485869c5))

## [2.77.0](https://github.com/andymai/brepkit/compare/v2.76.0...v2.77.0) (2026-05-08)


### Features

* **heal:** exact rational hyperbola_to_nurbs ([#627](https://github.com/andymai/brepkit/issues/627)) ([5c2bd7f](https://github.com/andymai/brepkit/commit/5c2bd7fe0949f36dcb182a231475f6ba699003ca))

## [2.76.0](https://github.com/andymai/brepkit/compare/v2.75.0...v2.76.0) (2026-05-08)


### Features

* **heal:** exact parabola_to_nurbs (degree-2 Bézier) ([#625](https://github.com/andymai/brepkit/issues/625)) ([09aa16c](https://github.com/andymai/brepkit/commit/09aa16cc4754614e806b730adcd9491a2a893499))

## [2.75.0](https://github.com/andymai/brepkit/compare/v2.74.0...v2.75.0) (2026-05-08)


### Features

* **heal:** exact rational NURBS for sphere ([#620](https://github.com/andymai/brepkit/issues/620)) ([40bae59](https://github.com/andymai/brepkit/commit/40bae5942dca848048dd3a29db96a99d9149d6ef))
* **heal:** exact rational NURBS for torus — surface→NURBS matrix complete ([#622](https://github.com/andymai/brepkit/issues/622)) ([83c0fb4](https://github.com/andymai/brepkit/commit/83c0fb45b1c6afb8f86f662b9d61500180b6e953))

## [2.74.0](https://github.com/andymai/brepkit/compare/v2.73.0...v2.74.0) (2026-05-08)


### Features

* **heal:** widened-tolerance 3D gap closing in fix_gaps_3d ([#616](https://github.com/andymai/brepkit/issues/616)) ([4f602bd](https://github.com/andymai/brepkit/commit/4f602bd6e1a7d85872f7e4a0cfc3347c9fd86cfa))

## [2.73.0](https://github.com/andymai/brepkit/compare/v2.72.0...v2.73.0) (2026-05-08)


### Features

* **heal:** wire SameParameter into per-face fix pipeline ([#614](https://github.com/andymai/brepkit/issues/614)) ([9dd97d9](https://github.com/andymai/brepkit/commit/9dd97d9af0e7d73d370d4ca3919cb769c1df6733))

## [2.72.0](https://github.com/andymai/brepkit/compare/v2.71.0...v2.72.0) (2026-05-08)


### Features

* **heal:** implement split_surface_at_u/v for NURBS sub-patch extraction ([#612](https://github.com/andymai/brepkit/issues/612)) ([1f797f3](https://github.com/andymai/brepkit/commit/1f797f33febe284d1b904cf736211022e661e2d4))

## [2.71.0](https://github.com/andymai/brepkit/compare/v2.70.0...v2.71.0) (2026-05-08)


### Features

* **heal:** exact rational NURBS for cone, thin-wrap cylinder/sphere/torus ([#610](https://github.com/andymai/brepkit/issues/610)) ([0410935](https://github.com/andymai/brepkit/commit/0410935be86e9dd6caf00eee276c8a9ce9a1b462))

## [2.70.0](https://github.com/andymai/brepkit/compare/v2.69.0...v2.70.0) (2026-05-08)


### Features

* **blend:** cone-cone coaxial analytic chamfer (shared axis → cone) ([#598](https://github.com/andymai/brepkit/issues/598)) ([cc5054b](https://github.com/andymai/brepkit/commit/cc5054b8afe9d7907b640ac9f439f5546c43d245))

## [2.69.0](https://github.com/andymai/brepkit/compare/v2.68.0...v2.69.0) (2026-05-08)


### Features

* **blend:** cylinder-cylinder analytic chamfer (parallel axes → plane) ([#596](https://github.com/andymai/brepkit/issues/596)) ([2938f65](https://github.com/andymai/brepkit/commit/2938f65d3f90d1fa242f861ee003eba1feb43b26))

## [2.68.0](https://github.com/andymai/brepkit/compare/v2.67.0...v2.68.0) (2026-05-08)


### Features

* **blend:** cone-cone coaxial analytic fillet (shared axis → torus) ([#594](https://github.com/andymai/brepkit/issues/594)) ([9516a69](https://github.com/andymai/brepkit/commit/9516a694becb6419cd4cd823763fbbe33e6b0637))

## [2.67.0](https://github.com/andymai/brepkit/compare/v2.66.0...v2.67.0) (2026-05-08)


### Features

* **blend:** concave + mixed sphere-cone analytic chamfer (4-way matrix) ([#590](https://github.com/andymai/brepkit/issues/590)) ([eb423fa](https://github.com/andymai/brepkit/commit/eb423fad4dfa12275bdca70a054e8a5707a590d9))
* **blend:** cylinder-cylinder analytic fillet (parallel axes → cylinder) ([#592](https://github.com/andymai/brepkit/issues/592)) ([d85a88b](https://github.com/andymai/brepkit/commit/d85a88b06c16b2b36fed6025017b3d97fc93d2c1))

## [2.66.0](https://github.com/andymai/brepkit/compare/v2.65.0...v2.66.0) (2026-05-08)


### Features

* **blend:** concave + mixed sphere-cone analytic fillet (4-way matrix) ([#588](https://github.com/andymai/brepkit/issues/588)) ([fe66857](https://github.com/andymai/brepkit/commit/fe66857783a98805b0f8082948e39c5ff2820cca))

## [2.65.0](https://github.com/andymai/brepkit/compare/v2.64.0...v2.65.0) (2026-05-08)


### Features

* **blend:** concave + mixed sphere-cylinder analytic chamfer (4-way matrix) ([#585](https://github.com/andymai/brepkit/issues/585)) ([29f433a](https://github.com/andymai/brepkit/commit/29f433a2742f0da69c9655d8e585ffdd0f12565a))

## [2.64.0](https://github.com/andymai/brepkit/compare/v2.63.0...v2.64.0) (2026-05-08)


### Features

* **blend:** convex sphere-cone analytic chamfer (axisymmetric corner → cone) ([#583](https://github.com/andymai/brepkit/issues/583)) ([d665913](https://github.com/andymai/brepkit/commit/d66591389430c7a5819f05e6ff973ef366087e7e))

## [2.63.0](https://github.com/andymai/brepkit/compare/v2.62.0...v2.63.0) (2026-05-08)


### Features

* **blend:** convex sphere-cone analytic fillet (axisymmetric corner → torus) ([#581](https://github.com/andymai/brepkit/issues/581)) ([3543697](https://github.com/andymai/brepkit/commit/35436978211cdb2f6849f2e919c7842f51e0c223))

## [2.62.0](https://github.com/andymai/brepkit/compare/v2.61.0...v2.62.0) (2026-05-08)


### Features

* **blend:** convex sphere-cylinder analytic chamfer (axisymmetric corner → cone) ([#580](https://github.com/andymai/brepkit/issues/580)) ([44d4304](https://github.com/andymai/brepkit/commit/44d4304902dba9dc2a14ad41e2c42b07518cbd29))
* **blend:** sphere-cylinder analytic fillet (axisymmetric corner → torus) ([#578](https://github.com/andymai/brepkit/issues/578)) ([adf6d12](https://github.com/andymai/brepkit/commit/adf6d1282124ce046f1d8af5653c2498b4b4161b))

## [2.61.0](https://github.com/andymai/brepkit/compare/v2.60.0...v2.61.0) (2026-05-08)


### Features

* **blend:** convex sphere-sphere analytic chamfer (two intersecting spheres → cone) ([#576](https://github.com/andymai/brepkit/issues/576)) ([9437765](https://github.com/andymai/brepkit/commit/94377659a12ec33a6270083b1957e44408fbdb47))

## [2.60.0](https://github.com/andymai/brepkit/compare/v2.59.0...v2.60.0) (2026-05-08)


### Features

* **blend:** concave + mixed sphere-sphere analytic fillet (4-way matrix) ([#574](https://github.com/andymai/brepkit/issues/574)) ([b683dd4](https://github.com/andymai/brepkit/commit/b683dd40dd11a29f6a1cd34250bcfac3c95b2f64))

## [2.59.0](https://github.com/andymai/brepkit/compare/v2.58.0...v2.59.0) (2026-05-08)


### Features

* **blend:** concave plane-sphere analytic chamfer (pocket / hole rim → cone) ([#572](https://github.com/andymai/brepkit/issues/572)) ([f2da56c](https://github.com/andymai/brepkit/commit/f2da56cb4bd5def574eb97eda4c79ef1f10cd35a))
* **blend:** convex plane-sphere analytic chamfer (sphere on plate → cone) ([#570](https://github.com/andymai/brepkit/issues/570)) ([deb0b07](https://github.com/andymai/brepkit/commit/deb0b075168738179744fc87bf23dc87ac1106c8))
* **blend:** convex sphere-sphere analytic fillet (two intersecting spheres → torus) ([#573](https://github.com/andymai/brepkit/issues/573)) ([c9e1a6c](https://github.com/andymai/brepkit/commit/c9e1a6c64b75df27263fd90836020dd7a285e238))

## [2.58.0](https://github.com/andymai/brepkit/compare/v2.57.0...v2.58.0) (2026-05-08)


### Features

* **blend:** concave plane-sphere analytic fillet (pocket / hole rim → torus) ([#568](https://github.com/andymai/brepkit/issues/568)) ([2494d21](https://github.com/andymai/brepkit/commit/2494d217d2ee9934d3d2b55c814793b675c837b0))

## [2.57.0](https://github.com/andymai/brepkit/compare/v2.56.0...v2.57.0) (2026-05-08)


### Features

* **blend:** convex plane-sphere analytic fillet (sphere on plate → torus) ([#566](https://github.com/andymai/brepkit/issues/566)) ([d8637e7](https://github.com/andymai/brepkit/commit/d8637e7e6d9531d971d0cf96e24ad8bd0ed6b806))

## [2.56.0](https://github.com/andymai/brepkit/compare/v2.55.0...v2.56.0) (2026-05-08)


### Features

* **blend:** concave plane-cone chamfer (top rim of tapered hole) ([#564](https://github.com/andymai/brepkit/issues/564)) ([d50958f](https://github.com/andymai/brepkit/commit/d50958f2cd670c769b33fe91b154738732314073))

## [2.55.0](https://github.com/andymai/brepkit/compare/v2.54.0...v2.55.0) (2026-05-08)


### Features

* **blend:** concave plane-cylinder chamfer (chamfer top rim of hole) ([#562](https://github.com/andymai/brepkit/issues/562)) ([89eeea9](https://github.com/andymai/brepkit/commit/89eeea9225d038d4539c7d763548702ce67cfc12))

## [2.54.0](https://github.com/andymai/brepkit/compare/v2.53.0...v2.54.0) (2026-05-08)


### Features

* **blend:** concave plane-cone fillet (tapered hole through plate) ([#560](https://github.com/andymai/brepkit/issues/560)) ([a5ded91](https://github.com/andymai/brepkit/commit/a5ded91018e04461631a87716da54b3db3b98244))

## [2.53.0](https://github.com/andymai/brepkit/compare/v2.52.0...v2.53.0) (2026-05-08)


### Features

* **blend:** concave plane-cylinder fillet (hole through plate) ([#558](https://github.com/andymai/brepkit/issues/558)) ([7b721c4](https://github.com/andymai/brepkit/commit/7b721c4292f7375d52b27700ed6989fe6829e448))

## [2.52.0](https://github.com/andymai/brepkit/compare/v2.51.0...v2.52.0) (2026-05-08)


### Features

* **operations:** coaxial-torus boolean shortcut ([#556](https://github.com/andymai/brepkit/issues/556)) ([4818907](https://github.com/andymai/brepkit/commit/4818907c1b70304ed9b9435fcce444dcdc5f46db))

## [2.51.0](https://github.com/andymai/brepkit/compare/v2.50.0...v2.51.0) (2026-05-08)


### Features

* **blend:** analytic plane-cone chamfer → exact cone surface ([#554](https://github.com/andymai/brepkit/issues/554)) ([6e5ddd1](https://github.com/andymai/brepkit/commit/6e5ddd139a7e49f1df4b722d13f949100b023723))

## [2.50.0](https://github.com/andymai/brepkit/compare/v2.49.0...v2.50.0) (2026-05-08)


### Features

* **blend:** analytic plane-cylinder chamfer → exact cone surface ([#552](https://github.com/andymai/brepkit/issues/552)) ([5b65ab2](https://github.com/andymai/brepkit/commit/5b65ab253219d588781cbf842e9cda5bee17c85d))

## [2.49.0](https://github.com/andymai/brepkit/compare/v2.48.0...v2.49.0) (2026-05-08)


### Features

* **blend:** analytic plane-cone fillet → exact torus surface ([#550](https://github.com/andymai/brepkit/issues/550)) ([8197f23](https://github.com/andymai/brepkit/commit/8197f23ef9d5e70db469eb1571b52fd8fac99783))

## [2.48.0](https://github.com/andymai/brepkit/compare/v2.47.0...v2.48.0) (2026-05-08)


### Features

* **blend:** analytic plane-cylinder fillet → exact torus surface ([#547](https://github.com/andymai/brepkit/issues/547)) ([8c71b84](https://github.com/andymai/brepkit/commit/8c71b8461b3d4ae7b9a59a9205a298b1e45b24ce))
* **operations:** concentric-sphere boolean shortcut ([#549](https://github.com/andymai/brepkit/issues/549)) ([fd4e7fe](https://github.com/andymai/brepkit/commit/fd4e7fe2275815a476a75f88e2b30074888a051e))

## [2.47.0](https://github.com/andymai/brepkit/compare/v2.46.0...v2.47.0) (2026-05-08)


### Features

* **heal:** merge co-circular and co-elliptical arcs in unify_same_domain ([#545](https://github.com/andymai/brepkit/issues/545)) ([d18ffbb](https://github.com/andymai/brepkit/commit/d18ffbbd6beb04361eae713e521597a48a74d2ff))

## [2.46.0](https://github.com/andymai/brepkit/compare/v2.45.0...v2.46.0) (2026-05-07)


### Features

* **heal:** wire up convert_to_bspline analytic→NURBS conversion ([#543](https://github.com/andymai/brepkit/issues/543)) ([420cb46](https://github.com/andymai/brepkit/commit/420cb468569292c52a878288e7574d0d93160bc3))

## [2.45.0](https://github.com/andymai/brepkit/compare/v2.44.1...v2.45.0) (2026-05-06)


### Features

* **operations:** analytic boolean prologue shortcuts for boxes / coaxial cylinders & cones ([#541](https://github.com/andymai/brepkit/issues/541)) ([2d8e08c](https://github.com/andymai/brepkit/commit/2d8e08ccb099a1566110bfef5c179e25ab68bd10))

## [2.44.1](https://github.com/andymai/brepkit/compare/v2.44.0...v2.44.1) (2026-04-30)


### Bug Fixes

* **algo:** preserve pave_block_id through disc-loop path; refine pinning test diagnosis ([#535](https://github.com/andymai/brepkit/issues/535)) ([2f81629](https://github.com/andymai/brepkit/commit/2f816298cb9fa067885b57e5ae777b1affb30881))

## [2.44.0](https://github.com/andymai/brepkit/compare/v2.43.10...v2.44.0) (2026-04-30)


### Features

* **algo:** coincident-face boolean corpus + Torus same-domain detection ([#531](https://github.com/andymai/brepkit/issues/531)) ([eeb275f](https://github.com/andymai/brepkit/commit/eeb275f4e92701afa3e6da52e0375b85396a9ef5))

## [2.43.10](https://github.com/andymai/brepkit/compare/v2.43.9...v2.43.10) (2026-04-13)


### Bug Fixes

* **ci:** add timeout to Test job to prevent 6-hour hangs ([#524](https://github.com/andymai/brepkit/issues/524)) ([ab1d64b](https://github.com/andymai/brepkit/commit/ab1d64b16ed1b6be873fc437cdacab0ee8ce23fa))

## [2.43.9](https://github.com/andymai/brepkit/compare/v2.43.8...v2.43.9) (2026-04-07)


### Bug Fixes

* **algo:** deterministic face rebuild order in merge_duplicate_edges ([#522](https://github.com/andymai/brepkit/issues/522)) ([7c46072](https://github.com/andymai/brepkit/commit/7c46072df546d62ad77de38e74ee7aa38b745d18))
* **blend:** respect face reversal for analytic fillet normals ([#490](https://github.com/andymai/brepkit/issues/490)) ([#515](https://github.com/andymai/brepkit/issues/515)) ([454a361](https://github.com/andymai/brepkit/commit/454a361356fdedd84481f20edeed99f5a7a34b43))

## [2.43.8](https://github.com/andymai/brepkit/compare/v2.43.7...v2.43.8) (2026-04-07)


### Bug Fixes

* **algo:** deterministic vertex creation in cross-rank shared pool ([#520](https://github.com/andymai/brepkit/issues/520)) ([ea22217](https://github.com/andymai/brepkit/commit/ea222175829f71f18be83adbd82088bfcfcc06d2))

## [2.43.7](https://github.com/andymai/brepkit/compare/v2.43.6...v2.43.7) (2026-04-07)


### Bug Fixes

* **measure:** use face vertices for cylinder AABB expansion ([#490](https://github.com/andymai/brepkit/issues/490)) ([#512](https://github.com/andymai/brepkit/issues/512)) ([e16ec33](https://github.com/andymai/brepkit/commit/e16ec3304080d8757ab8b492319a51352bd3bc16))

## [2.43.6](https://github.com/andymai/brepkit/compare/v2.43.5...v2.43.6) (2026-03-30)


### Bug Fixes

* **blend:** use contact NURBS curves for blend face edges ([#509](https://github.com/andymai/brepkit/issues/509)) ([8d5238d](https://github.com/andymai/brepkit/commit/8d5238d02b75387eb99f427a47fca70d76e24e68))

## [2.43.5](https://github.com/andymai/brepkit/compare/v2.43.4...v2.43.5) (2026-03-30)


### Bug Fixes

* **blend:** rework vertex blend corner patches for correct multi-edge fillet volume ([#490](https://github.com/andymai/brepkit/issues/490)) ([#507](https://github.com/andymai/brepkit/issues/507)) ([e5979e6](https://github.com/andymai/brepkit/commit/e5979e67c2e5ffcf3afa6f10bb9b28559773a8a6))

## [2.43.4](https://github.com/andymai/brepkit/compare/v2.43.3...v2.43.4) (2026-03-29)


### Bug Fixes

* **algo:** correctness and robustness improvements from architecture review ([#503](https://github.com/andymai/brepkit/issues/503)) ([3017358](https://github.com/andymai/brepkit/commit/3017358b12db7789a51fecf55e9b749d85da1935))

## [2.43.3](https://github.com/andymai/brepkit/compare/v2.43.2...v2.43.3) (2026-03-29)


### Bug Fixes

* **wasm:** toBREP returns STEP format ([#497](https://github.com/andymai/brepkit/issues/497)) ([#501](https://github.com/andymai/brepkit/issues/501)) ([2f2f63d](https://github.com/andymai/brepkit/commit/2f2f63dee23b4fe2939ab27a090c5469953c17cf))

## [2.43.2](https://github.com/andymai/brepkit/compare/v2.43.1...v2.43.2) (2026-03-28)


### Bug Fixes

* address 7 open issues ([#491](https://github.com/andymai/brepkit/issues/491)-[#498](https://github.com/andymai/brepkit/issues/498)) ([#499](https://github.com/andymai/brepkit/issues/499)) ([e446ad7](https://github.com/andymai/brepkit/commit/e446ad787f29102ca61760f38aef4bdc928a5874))

## [2.43.1](https://github.com/andymai/brepkit/compare/v2.43.0...v2.43.1) (2026-03-28)


### Bug Fixes

* **algo:** closed-curve handling and disc classification ([#488](https://github.com/andymai/brepkit/issues/488)) ([3b3c1fd](https://github.com/andymai/brepkit/commit/3b3c1fdb857b75f5945d3ab4712d10358e44a982))

## [2.43.0](https://github.com/andymai/brepkit/compare/v2.42.0...v2.43.0) (2026-03-27)


### Features

* **algo:** curve-level section edges for non-Line FF intersections ([#487](https://github.com/andymai/brepkit/issues/487)) ([4476ccc](https://github.com/andymai/brepkit/commit/4476cccb9e35b3d5c0874c12b40ed8fd989dc53e))


### Bug Fixes

* **algo:** address PR [#484](https://github.com/andymai/brepkit/issues/484) review + add IN edge collection ([#485](https://github.com/andymai/brepkit/issues/485)) ([2cb0a9a](https://github.com/andymai/brepkit/commit/2cb0a9a58a7295a4a78c50993d7eec6e52c2a9fd))

## [2.42.0](https://github.com/andymai/brepkit/compare/v2.41.10...v2.42.0) (2026-03-27)


### Features

* **algo:** add GfaShapeStore — isolated topology for GFA pipeline ([#482](https://github.com/andymai/brepkit/issues/482)) ([2cca40e](https://github.com/andymai/brepkit/commit/2cca40ef62e9440de28b17bb04ba57c1272228af))
* **algo:** create CommonBlocks for coplanar touching boundary edges ([#484](https://github.com/andymai/brepkit/issues/484)) ([a289a11](https://github.com/andymai/brepkit/commit/a289a11f10c3f1fe08c1a052e52c76039a7a378e))

## [2.41.10](https://github.com/andymai/brepkit/compare/v2.41.9...v2.41.10) (2026-03-27)


### Bug Fixes

* **ops:** merge duplicate vertices in GFA result + relax face counts ([#480](https://github.com/andymai/brepkit/issues/480)) ([8e05e39](https://github.com/andymai/brepkit/commit/8e05e3981c5536911a53fe373f0ade0b25c55ebd))

## [2.41.9](https://github.com/andymai/brepkit/compare/v2.41.8...v2.41.9) (2026-03-27)


### Bug Fixes

* **algo:** add FF curve boundary filter via Cyrus-Beck clipping ([#477](https://github.com/andymai/brepkit/issues/477)) ([ffcdba4](https://github.com/andymai/brepkit/commit/ffcdba42cf890303e25b0ae28fc87203acac0fb6))

## [2.41.8](https://github.com/andymai/brepkit/compare/v2.41.7...v2.41.8) (2026-03-27)


### Bug Fixes

* **algo:** Line-only forward=true + un-ignore 9 tests (47→38) ([#475](https://github.com/andymai/brepkit/issues/475)) ([1baaccb](https://github.com/andymai/brepkit/commit/1baaccb79cf07467afaf49197195788e0afbcb48))

## [2.41.7](https://github.com/andymai/brepkit/compare/v2.41.6...v2.41.7) (2026-03-27)


### Bug Fixes

* **algo:** fix forward flag for new edges — un-ignore 5 tests (47→42) ([#473](https://github.com/andymai/brepkit/issues/473)) ([35e7aa0](https://github.com/andymai/brepkit/commit/35e7aa0db52f69a6db27aabcabf4e23a0ac9d979))

## [2.41.6](https://github.com/andymai/brepkit/compare/v2.41.5...v2.41.6) (2026-03-27)


### Bug Fixes

* **algo:** remove section edge sharing between sub-faces ([#471](https://github.com/andymai/brepkit/issues/471)) ([63e8b8c](https://github.com/andymai/brepkit/commit/63e8b8c5d0d5979e2b9a36ba46e8681305e9686d))

## [2.41.5](https://github.com/andymai/brepkit/compare/v2.41.4...v2.41.5) (2026-03-27)


### Bug Fixes

* **algo:** remove boundary edge cache to prevent VertexId mismatches ([#469](https://github.com/andymai/brepkit/issues/469)) ([ae44244](https://github.com/andymai/brepkit/commit/ae4424492ca8ed325302c499729715398a48cf50))

## [2.41.4](https://github.com/andymai/brepkit/compare/v2.41.3...v2.41.4) (2026-03-27)


### Bug Fixes

* **algo:** cross-rank shared vertex pool for Euler correctness ([#466](https://github.com/andymai/brepkit/issues/466)) ([243e98e](https://github.com/andymai/brepkit/commit/243e98e3a4364760c795b36dfda8459c14a54025))

## [2.41.3](https://github.com/andymai/brepkit/compare/v2.41.2...v2.41.3) (2026-03-26)


### Bug Fixes

* **algo:** SD selection for Cut + boundary edge sharing ([#464](https://github.com/andymai/brepkit/issues/464)) ([e713885](https://github.com/andymai/brepkit/commit/e713885769368627791670acef6168cc2518300d))

## [2.41.2](https://github.com/andymai/brepkit/compare/v2.41.1...v2.41.2) (2026-03-26)


### Bug Fixes

* **algo:** SD selection for Cut + 7 tests un-ignored (62→55) ([#462](https://github.com/andymai/brepkit/issues/462)) ([e66a8f2](https://github.com/andymai/brepkit/commit/e66a8f21d6f0bbae0a5213b41b0ba95cbb446ecc))

## [2.41.1](https://github.com/andymai/brepkit/compare/v2.41.0...v2.41.1) (2026-03-26)


### Bug Fixes

* **ops:** correct volume for GFA boolean results — un-ignores fuse_overlapping_cubes ([#459](https://github.com/andymai/brepkit/issues/459)) ([d1544a5](https://github.com/andymai/brepkit/commit/d1544a561de8262bb000af2e4e34f95291c288b6))

## [2.41.0](https://github.com/andymai/brepkit/compare/v2.40.0...v2.41.0) (2026-03-26)


### Features

* **algo:** per-rank SubFace vertex merge — manifold topology achieved ([#456](https://github.com/andymai/brepkit/issues/456)) ([06ea83e](https://github.com/andymai/brepkit/commit/06ea83effe89a31f8e006671dc04b097bc1e1eac))

## [2.40.0](https://github.com/andymai/brepkit/compare/v2.39.1...v2.40.0) (2026-03-26)


### Features

* **algo:** rebuild_face_with_fresh_vertices (disabled, V=16 infrastructure) ([#453](https://github.com/andymai/brepkit/issues/453)) ([963e22d](https://github.com/andymai/brepkit/commit/963e22dd907a7927afa537a55ea8db3aff108518))

## [2.39.1](https://github.com/andymai/brepkit/compare/v2.39.0...v2.39.1) (2026-03-26)


### Bug Fixes

* **algo,ops:** restore PB cache fix + Euler gate (missed in [#450](https://github.com/andymai/brepkit/issues/450) squash) ([#451](https://github.com/andymai/brepkit/issues/451)) ([9af6524](https://github.com/andymai/brepkit/commit/9af6524c72ea27960db4bd56cf967861949aba85))

## [2.39.0](https://github.com/andymai/brepkit/compare/v2.38.0...v2.39.0) (2026-03-26)


### Features

* **algo:** fresh-vertex CB pre-pass for cross-face sharing ([#448](https://github.com/andymai/brepkit/issues/448)) ([c006c64](https://github.com/andymai/brepkit/commit/c006c64cc71a3529dd9931b77114f6082f546f93))
* **algo:** per-rank fresh-vertex pools + CB pre-pass for vertex sharing ([#450](https://github.com/andymai/brepkit/issues/450)) ([f112638](https://github.com/andymai/brepkit/commit/f112638756e92ee71d86e18375f7ed6642642541))

## [2.38.0](https://github.com/andymai/brepkit/compare/v2.37.7...v2.38.0) (2026-03-25)


### Features

* **algo:** PB vertex registry + per-face vertex seeding ([#446](https://github.com/andymai/brepkit/issues/446)) ([e35fdb7](https://github.com/andymai/brepkit/commit/e35fdb7396932d64743487a780d3dffe29b5cca9))

## [2.37.7](https://github.com/andymai/brepkit/compare/v2.37.6...v2.37.7) (2026-03-25)


### Bug Fixes

* **ops:** miter sweep edge sharing + test paths + quantization scale ([#444](https://github.com/andymai/brepkit/issues/444)) ([2b0d9a2](https://github.com/andymai/brepkit/commit/2b0d9a25b471cd52e7f06c26593d6b3142a6f4b2))

## [2.37.6](https://github.com/andymai/brepkit/compare/v2.37.5...v2.37.6) (2026-03-25)


### Bug Fixes

* **algo:** reduce VERTEX_DEDUP_SCALE from 1e12 to 1e10 ([#441](https://github.com/andymai/brepkit/issues/441)) ([cd57af8](https://github.com/andymai/brepkit/commit/cd57af846282f83bc815a7e787bd5a960e529212))

## [2.37.5](https://github.com/andymai/brepkit/compare/v2.37.4...v2.37.5) (2026-03-25)


### Bug Fixes

* **ops:** position-based vertex matching in find_shared_vertex ([#439](https://github.com/andymai/brepkit/issues/439)) ([c52bc7e](https://github.com/andymai/brepkit/commit/c52bc7e497d5ff4485f5f58f457fc2aa5d00efd7))

## [2.37.4](https://github.com/andymai/brepkit/compare/v2.37.3...v2.37.4) (2026-03-25)


### Bug Fixes

* **ops:** position-based edge adjacency in unify_faces ([#437](https://github.com/andymai/brepkit/issues/437)) ([abc4e4c](https://github.com/andymai/brepkit/commit/abc4e4c6f4c669e2e9f2cccb160ed809faa3b3de))

## [2.37.3](https://github.com/andymai/brepkit/compare/v2.37.2...v2.37.3) (2026-03-25)


### Bug Fixes

* **algo:** deduplicate coplanar FF section edges — 0 non-manifold ([#435](https://github.com/andymai/brepkit/issues/435)) ([cd5fc0a](https://github.com/andymai/brepkit/commit/cd5fc0a86e63db6d045397b7381789f603a4bb50))

## [2.37.2](https://github.com/andymai/brepkit/compare/v2.37.1...v2.37.2) (2026-03-25)


### Bug Fixes

* **algo:** BTreeMap in GFA arena — deterministic boolean pipeline ([#433](https://github.com/andymai/brepkit/issues/433)) ([5c41f8a](https://github.com/andymai/brepkit/commit/5c41f8ae98e13353b59459570a96f354e25eae4d))

## [2.37.1](https://github.com/andymai/brepkit/compare/v2.37.0...v2.37.1) (2026-03-25)


### Bug Fixes

* **algo:** deterministic face processing + GFA manifold verification ([#432](https://github.com/andymai/brepkit/issues/432)) ([de35405](https://github.com/andymai/brepkit/commit/de35405ceb7d40d4093bfd8b6e461501997fad50))
* **algo:** revert SD replacement + verify GFA manifoldness ([#431](https://github.com/andymai/brepkit/issues/431)) ([92e862b](https://github.com/andymai/brepkit/commit/92e862b9f2bb3fb0bd8525afde74c2bed10c1230))
* **algo:** SD face replacement + interior point PlaneFrame fix ([#429](https://github.com/andymai/brepkit/issues/429)) ([99d1080](https://github.com/andymai/brepkit/commit/99d10808783f742230fefe361a9f041e233d05cc))

## [2.37.0](https://github.com/andymai/brepkit/compare/v2.36.3...v2.37.0) (2026-03-25)


### Features

* **algo:** GFA parity foundations — link_existing + CB edge fixes ([#426](https://github.com/andymai/brepkit/issues/426)) ([17a2d28](https://github.com/andymai/brepkit/commit/17a2d28707a2140e68f9300a46a0a4cfc67b5a05))

## [2.36.3](https://github.com/andymai/brepkit/compare/v2.36.2...v2.36.3) (2026-03-24)


### Bug Fixes

* **ops:** address PR [#421](https://github.com/andymai/brepkit/issues/421) review — fix swapped AABB guards, deduplicate logic ([#423](https://github.com/andymai/brepkit/issues/423)) ([ef42dc0](https://github.com/andymai/brepkit/commit/ef42dc06ec77c4224d12451a5b278755fb7edf65))

## [2.36.2](https://github.com/andymai/brepkit/compare/v2.36.1...v2.36.2) (2026-03-24)


### Bug Fixes

* **ops:** AABB containment fallback for tessellated solid booleans ([#421](https://github.com/andymai/brepkit/issues/421)) ([1cbca93](https://github.com/andymai/brepkit/commit/1cbca93785ee718a0269c2910df951786a55090d))

## [2.36.1](https://github.com/andymai/brepkit/compare/v2.36.0...v2.36.1) (2026-03-24)


### Bug Fixes

* **algo:** tighten vertex dedup scale to 1e12 in face splitter ([#419](https://github.com/andymai/brepkit/issues/419)) ([e134d77](https://github.com/andymai/brepkit/commit/e134d77f893d0d286f17850e8d59469479073639))

## [2.36.0](https://github.com/andymai/brepkit/compare/v2.35.0...v2.36.0) (2026-03-24)


### Features

* **algo:** use split-edge vertices for CB section edges in face splitter ([#418](https://github.com/andymai/brepkit/issues/418)) ([0eb57ec](https://github.com/andymai/brepkit/commit/0eb57ec8929040a80cd0f90fcfa1e35499d9b0f1))
* **algo:** VV vertex canonicalization in unsplit face rebuild ([#415](https://github.com/andymai/brepkit/issues/415)) ([cacd715](https://github.com/andymai/brepkit/commit/cacd715cac85cef2edac18605a62ee71654163d7))

## [2.35.0](https://github.com/andymai/brepkit/compare/v2.34.0...v2.35.0) (2026-03-24)


### Features

* **algo:** edge-set hashing for same-domain face detection ([#414](https://github.com/andymai/brepkit/issues/414)) ([548f366](https://github.com/andymai/brepkit/commit/548f366b3ee0c3b01484a0de6fc5c58ec1dc5e7b))
* **algo:** rebuild unsplit faces with CommonBlock shared edges ([#412](https://github.com/andymai/brepkit/issues/412)) ([3afe48a](https://github.com/andymai/brepkit/commit/3afe48a89b960b20b7971547b38548d5e1562b81))

## [2.34.0](https://github.com/andymai/brepkit/compare/v2.33.0...v2.34.0) (2026-03-24)


### Features

* **algo:** fix cylinder-box boolean — single-edge internal loops ([#409](https://github.com/andymai/brepkit/issues/409)) ([dec13a1](https://github.com/andymai/brepkit/commit/dec13a17b26114f71a8f131ccb10ed2509137047))
* **algo:** SD face handling refactor — identity+orientation model ([#407](https://github.com/andymai/brepkit/issues/407)) ([dcf8d1f](https://github.com/andymai/brepkit/commit/dcf8d1fc4140ba5037c1220eefac12431e68eaa6))

## [2.33.0](https://github.com/andymai/brepkit/compare/v2.32.0...v2.33.0) (2026-03-23)


### Features

* **algo:** add Phase FF-coplanar for coplanar face section edges ([#405](https://github.com/andymai/brepkit/issues/405)) ([4e2826b](https://github.com/andymai/brepkit/commit/4e2826bf3ccaf43ce4a14351ff10e1e63bc93d48))

## [2.32.0](https://github.com/andymai/brepkit/compare/v2.31.0...v2.32.0) (2026-03-23)


### Features

* **sketch:** add arc entity, 9 constraints, tangent support, WASM bindings ([#403](https://github.com/andymai/brepkit/issues/403)) ([4bc2909](https://github.com/andymai/brepkit/commit/4bc2909e39506e1b7c5088dfbb93965607de428a))

## [2.31.0](https://github.com/andymai/brepkit/compare/v2.30.0...v2.31.0) (2026-03-23)


### Features

* **algo:** position-based VPair connectivity + orientation-aware edge merge ([#400](https://github.com/andymai/brepkit/issues/400)) ([ff6f1b6](https://github.com/andymai/brepkit/commit/ff6f1b611d927bff81ece8af29f43c89b646cd01))
* **algo:** seed face vertex cache from VV-merged vertices ([#397](https://github.com/andymai/brepkit/issues/397)) ([714bc3b](https://github.com/andymai/brepkit/commit/714bc3b338eef22408f1bab4b564c6b63437cdf4))
* **operations:** fix unify_faces vertex identity mismatch + un-ignore 10 tests ([#401](https://github.com/andymai/brepkit/issues/401)) ([52c8b77](https://github.com/andymai/brepkit/commit/52c8b7708ae88ee66e5c38c0f12baa2e0a693fd7))

## [2.30.0](https://github.com/andymai/brepkit/compare/v2.29.1...v2.30.0) (2026-03-23)


### Features

* **algo:** CB position-based edge sharing in face splitter ([#394](https://github.com/andymai/brepkit/issues/394)) ([107d891](https://github.com/andymai/brepkit/commit/107d8917afbaf06d52989c9d62c1ffe82e6c6dcd))

## [2.29.1](https://github.com/andymai/brepkit/compare/v2.29.0...v2.29.1) (2026-03-22)


### Bug Fixes

* **algo:** discard boundary-coincident section edges in face splitter ([#392](https://github.com/andymai/brepkit/issues/392)) ([a86ec22](https://github.com/andymai/brepkit/commit/a86ec2228ff2c2781fddc174082a8bfc2e305821))

## [2.29.0](https://github.com/andymai/brepkit/compare/v2.28.0...v2.29.0) (2026-03-22)


### Features

* **algo:** post-BOP edge merge + un-ignore 7 passing tests ([#389](https://github.com/andymai/brepkit/issues/389)) ([0716fac](https://github.com/andymai/brepkit/commit/0716facc843036a4ba9abfaebb845139237a814d))

## [2.28.0](https://github.com/andymai/brepkit/compare/v2.27.0...v2.28.0) (2026-03-22)


### Features

* **algo:** BuilderSolid + CommonBlock — OCCT-style shell assembly ([#387](https://github.com/andymai/brepkit/issues/387)) ([ef5c985](https://github.com/andymai/brepkit/commit/ef5c985ec526049175fd7ed1c757cdcea4050d59))

## [2.27.0](https://github.com/andymai/brepkit/compare/v2.26.0...v2.27.0) (2026-03-22)


### Features

* **algo:** GFA hardening phase 2 — edge sharing + shell sewing ([#385](https://github.com/andymai/brepkit/issues/385)) ([a614c01](https://github.com/andymai/brepkit/commit/a614c016d2d20d33cbb858a23e3871a72772ef11))


### Bug Fixes

* **boolean:** handle identical-solid cut in containment shortcut ([40ce3a6](https://github.com/andymai/brepkit/commit/40ce3a6469771f68df36344037780b915d166636))

## [2.26.0](https://github.com/andymai/brepkit/compare/v2.25.0...v2.26.0) (2026-03-22)


### Features

* **algo:** GFA pipeline hardening — FaceClass::On, BOP fixes, fast paths ([#383](https://github.com/andymai/brepkit/issues/383)) ([eae4969](https://github.com/andymai/brepkit/commit/eae496936cd4e21bb741159f28a6779c4179e432))

## [2.25.0](https://github.com/andymai/brepkit/compare/v2.24.0...v2.25.0) (2026-03-21)


### Features

* **offset:** cylinder and sphere offset support ([#379](https://github.com/andymai/brepkit/issues/379)) ([488eb80](https://github.com/andymai/brepkit/commit/488eb804bf58d29179b3188dfa8187d62952341f))

## [2.24.0](https://github.com/andymai/brepkit/compare/v2.23.0...v2.24.0) (2026-03-20)


### Features

* **offset:** add brepkit-offset crate — solid offset engine ([#333](https://github.com/andymai/brepkit/issues/333)) ([780435c](https://github.com/andymai/brepkit/commit/780435c2b84825909c4c16152855f5bde85d6bb9))

## [2.23.0](https://github.com/andymai/brepkit/compare/v2.22.0...v2.23.0) (2026-03-20)


### Features

* **geometry:** add brepkit-geometry crate — sampling, extrema, conversion ([#329](https://github.com/andymai/brepkit/issues/329)) ([056ab0c](https://github.com/andymai/brepkit/commit/056ab0c44a2866807b8430390d2ab04860bafa58))

## [2.22.0](https://github.com/andymai/brepkit/compare/v2.21.0...v2.22.0) (2026-03-20)


### Features

* **check:** add brepkit-check crate — topology algorithms for classification, validation, properties, distance ([#327](https://github.com/andymai/brepkit/issues/327)) ([#327](https://github.com/andymai/brepkit/issues/327)) ([405c41b](https://github.com/andymai/brepkit/commit/405c41b93703b8c520304fcb51fc9447e62f2221))
* **heal:** add brepkit-heal crate for comprehensive shape healing ([#326](https://github.com/andymai/brepkit/issues/326)) ([ab91cc7](https://github.com/andymai/brepkit/commit/ab91cc7e42c98211552dbbf08c17cdd0f2746a26))

## [2.21.0](https://github.com/andymai/brepkit/compare/v2.20.0...v2.21.0) (2026-03-20)


### Features

* **blend:** OCCT-style walking-based fillet/chamfer engine ([#324](https://github.com/andymai/brepkit/issues/324)) ([d0e3491](https://github.com/andymai/brepkit/commit/d0e3491e06207cc8d1c0fbe0353098b61370b4c0))

## [2.20.0](https://github.com/andymai/brepkit/compare/v2.19.0...v2.20.0) (2026-03-19)


### Features

* **ops:** add BooleanState for deterministic face provenance ([#322](https://github.com/andymai/brepkit/issues/322)) ([3523312](https://github.com/andymai/brepkit/commit/35233125eec8f6ef15f7ae12975126e29d79c26b))


### Bug Fixes

* **ops:** outer-wire-only edges in BuilderSolid ([#320](https://github.com/andymai/brepkit/issues/320)) ([93e6188](https://github.com/andymai/brepkit/commit/93e618829886e88ab3f74d17128c221a3adce9d5))

## [2.19.0](https://github.com/andymai/brepkit/compare/v2.18.3...v2.19.0) (2026-03-19)


### Features

* **ops:** pcurve registration + pcurve_binormal for BuilderSolid ([#318](https://github.com/andymai/brepkit/issues/318)) ([6a6ca15](https://github.com/andymai/brepkit/commit/6a6ca150bcc9ba636c097491e5390dc15512d891))


### Bug Fixes

* **ops:** add BuilderSolid scaffold + surface normal fix ([#317](https://github.com/andymai/brepkit/issues/317)) ([b862d9b](https://github.com/andymai/brepkit/commit/b862d9b897051d9f7fb69f563511e0df38134286))

## [2.18.3](https://github.com/andymai/brepkit/compare/v2.18.2...v2.18.3) (2026-03-19)


### Bug Fixes

* **ops:** add normal pre-check to unify_faces ([#314](https://github.com/andymai/brepkit/issues/314)) ([0cc477c](https://github.com/andymai/brepkit/commit/0cc477c2dcecf402cc4e5ee21a135cc93594f87d))
* **ops:** remove both_complex guard from boolean dispatch ([#315](https://github.com/andymai/brepkit/issues/315)) ([a9d821f](https://github.com/andymai/brepkit/commit/a9d821fc2e97897399c11e1eb372a79509b8dbb7))

## [2.18.2](https://github.com/andymai/brepkit/compare/v2.18.1...v2.18.2) (2026-03-19)


### Bug Fixes

* **algo:** GFA same-domain + crossing section edge bugs ([#311](https://github.com/andymai/brepkit/issues/311)) ([d62a310](https://github.com/andymai/brepkit/commit/d62a310e30761f5eac20f49ee1eff9863fca2e09))
* **ops:** D4 fuse — relax both_complex, skip nm_count/enforce_manifold ([#312](https://github.com/andymai/brepkit/issues/312)) ([50fda22](https://github.com/andymai/brepkit/commit/50fda22d9dc0a05bea8fe784da8ee361e1b5fdd2))

## [2.18.1](https://github.com/andymai/brepkit/compare/v2.18.0...v2.18.1) (2026-03-19)


### Bug Fixes

* **algo:** address PR review — Line-only clipping, scaled tolerance, test fixes ([df23983](https://github.com/andymai/brepkit/commit/df23983e9d9febbd9e2fb70bba23fb411b707933))
* **algo:** clip section edges to face boundary in GFA builder ([671d0ab](https://github.com/andymai/brepkit/commit/671d0ab6ee58a161fc9cb752890fc0d3add0aa34))
* **algo:** clip section edges to face boundary in GFA builder ([e2adcb1](https://github.com/andymai/brepkit/commit/e2adcb1e876ad759dc9ae8ae0d7d36ec9d4d1ec7))
* **algo:** validate GFA results before accepting — check manifold/Euler ([91e6cf4](https://github.com/andymai/brepkit/commit/91e6cf413d17656a2bf7ca85fbbed67dc6b61fb7))
* **algo:** validate GFA results with Euler check before accepting ([676d2c2](https://github.com/andymai/brepkit/commit/676d2c2578817302e06bc81cd42356317188d4fd))

## [2.18.0](https://github.com/andymai/brepkit/compare/v2.17.0...v2.18.0) (2026-03-19)


### Features

* **algo:** add post-processing to GFA results ([084a2d9](https://github.com/andymai/brepkit/commit/084a2d92d74e81c80583bbe794cc49de386265f6))
* **algo:** fix classification bugs, same-domain detection, enable GFA ([ebb8676](https://github.com/andymai/brepkit/commit/ebb8676e3db4b3addbe7ca3c3c5a158de2f17361))
* **algo:** handle ExactIntersectionCurve::Points via NURBS interpolation ([e20ce74](https://github.com/andymai/brepkit/commit/e20ce748530444169b6e03a162226471aafc5453))


### Bug Fixes

* **algo:** address PR review — AABB mid-samples, test strictness, early error ([2b2f0cf](https://github.com/andymai/brepkit/commit/2b2f0cf8fcc9ce45817c775f5cffb250f2a8b7cb))
* **algo:** address PR review — v-range sampling, tol threading, unify loop ([96b4322](https://github.com/andymai/brepkit/commit/96b432289c26b1d133c2fbf8638123d7f27e7024))
* **algo:** detect tangent edge-face contacts via golden section search ([290cdbc](https://github.com/andymai/brepkit/commit/290cdbc46351fa64654dfc5587e935dc7ab3c1d6))
* **algo:** pass face v-range hints to analytic-analytic intersection ([933f4be](https://github.com/andymai/brepkit/commit/933f4be1d594bdbacd83d51dc3b6139ede61418e))
* **algo:** trim FF plane-plane t_range to face AABB extents ([f8520e8](https://github.com/andymai/brepkit/commit/f8520e839500f58cb57c0ec99366174947ecd218))

## [2.17.0](https://github.com/andymai/brepkit/compare/v2.16.0...v2.17.0) (2026-03-19)


### Features

* **algo:** topology reconstruction + face count guard ([209df12](https://github.com/andymai/brepkit/commit/209df1260a4964c271a1fac76958a3efaf82d188))
* **algo:** topology reconstruction from SplitSubFace ([0db515d](https://github.com/andymai/brepkit/commit/0db515d2bbf1ef36d8b48f3bb6109ff22d9bb1be))
* **algo:** topology reconstruction, face count guard, performance timing ([24d5270](https://github.com/andymai/brepkit/commit/24d527009b0fbf81c97f310ac9f55ddb57843649))

## [2.16.0](https://github.com/andymai/brepkit/compare/v2.15.0...v2.16.0) (2026-03-19)


### Features

* **algo:** port full face splitting pipeline — wire builder, pcurve compute, face splitter ([df12aae](https://github.com/andymai/brepkit/commit/df12aae38d94ee87b99d2af12a851504d370ea54))
* **algo:** wire face splitter into GFA pipeline — per-sub-face interior points ([76fe30d](https://github.com/andymai/brepkit/commit/76fe30dfbb818a861f49f2755c10492833999cff))

## [2.15.0](https://github.com/andymai/brepkit/compare/v2.14.0...v2.15.0) (2026-03-19)


### Features

* **algo:** GFA boolean engine skeleton — brepkit-algo crate ([#301](https://github.com/andymai/brepkit/issues/301)) ([ca54aeb](https://github.com/andymai/brepkit/commit/ca54aebc5d68ccf54f5f0ce8d4db954302b8fec3))
* **algo:** phase 6+7 — classifiers, operations integration, cleanup ([#302](https://github.com/andymai/brepkit/issues/302)) ([38b8485](https://github.com/andymai/brepkit/commit/38b8485b826d28b8acb46b21f561814c6b2942c7))

## [2.14.0](https://github.com/andymai/brepkit/compare/v2.13.0...v2.14.0) (2026-03-18)


### Features

* **boolean_v2:** coplanar face handling — overlapping box support ([#298](https://github.com/andymai/brepkit/issues/298)) ([6c9f313](https://github.com/andymai/brepkit/commit/6c9f3135010958b2ab183444bba8b2f8bc1f7520))
* **boolean:** OCCT-style shell builder + analytic classification ([#299](https://github.com/andymai/brepkit/issues/299)) ([4680446](https://github.com/andymai/brepkit/commit/46804468f135e35e70e3024a0774c65c75828502))

## [2.13.0](https://github.com/andymai/brepkit/compare/v2.12.0...v2.13.0) (2026-03-17)


### Features

* **boolean_v2:** spec compliance — analytic-to-NURBS, preserve edges, generalize bypasses ([#296](https://github.com/andymai/brepkit/issues/296)) ([7f7e3ed](https://github.com/andymai/brepkit/commit/7f7e3ede486408a08bfa45403dc83c397f504525))
* **wasm:** add booleanV2 binding — switchover step 5 ([#295](https://github.com/andymai/brepkit/issues/295)) ([d964495](https://github.com/andymai/brepkit/commit/d964495d13eb4835406cd86f2d97f5be3f800c91))

## [2.12.0](https://github.com/andymai/brepkit/compare/v2.11.0...v2.12.0) (2026-03-17)


### Features

* **boolean_v2:** fix Steinmetz volume — step 3e complete ([#292](https://github.com/andymai/brepkit/issues/292)) ([c2df151](https://github.com/andymai/brepkit/commit/c2df1510fb3f063e7d8dae8a7e5f17275d08f143))
* **boolean_v2:** NURBS surface support — step 4 ([#293](https://github.com/andymai/brepkit/issues/293)) ([8e61b9b](https://github.com/andymai/brepkit/commit/8e61b9bf6f18dc91ff0715bcc6d4f23769b6a0a9))

## [2.11.0](https://github.com/andymai/brepkit/compare/v2.10.0...v2.11.0) (2026-03-17)


### Features

* **boolean_v2:** algebraic cylinder-cylinder intersection — step 3e ([#290](https://github.com/andymai/brepkit/issues/290)) ([c1a98a9](https://github.com/andymai/brepkit/commit/c1a98a94e3827d37a8789c9a9cf51e577af578ca))
* **boolean_v2:** fix sphere-cap and cone face-crossing tests — step 3d ([#289](https://github.com/andymai/brepkit/issues/289)) ([b8eac95](https://github.com/andymai/brepkit/commit/b8eac959375c03dc58c6fa856487e6c463b3eb2b))

## [2.10.0](https://github.com/andymai/brepkit/compare/v2.9.0...v2.10.0) (2026-03-17)


### Features

* **boolean_v2:** wire builder band formation — step 3c ([#287](https://github.com/andymai/brepkit/issues/287)) ([15777e1](https://github.com/andymai/brepkit/commit/15777e15fb1e90fb217e435cc20880ff402e20b3))

## [2.9.0](https://github.com/andymai/brepkit/compare/v2.8.0...v2.9.0) (2026-03-17)


### Features

* **boolean_v2:** face-crossing intersection infrastructure — step 3 ([#284](https://github.com/andymai/brepkit/issues/284)) ([cfbf788](https://github.com/andymai/brepkit/commit/cfbf7883555e481cb29666a59b51737343b37aa9))
* **boolean_v2:** seam-splitting for periodic surfaces — step 3b ([#285](https://github.com/andymai/brepkit/issues/285)) ([420f5da](https://github.com/andymai/brepkit/commit/420f5dafeaf22dd6047744ad3e203c5809f94ddd))

## [2.8.0](https://github.com/andymai/brepkit/compare/v2.7.0...v2.8.0) (2026-03-17)


### Features

* **boolean_v2:** all analytic surfaces — step 2 ([#282](https://github.com/andymai/brepkit/issues/282)) ([7e8edc7](https://github.com/andymai/brepkit/commit/7e8edc78f23aa46f6e116cd742c184bb10ebd75e))


### Bug Fixes

* **boolean_v2:** complete plane-only pipeline — 5 bugs, 8 new tests ([#281](https://github.com/andymai/brepkit/issues/281)) ([2a1a1d5](https://github.com/andymai/brepkit/commit/2a1a1d5f4a09d005fad6a20cf9ed6de9611f862e))

## [2.7.0](https://github.com/andymai/brepkit/compare/v2.6.3...v2.7.0) (2026-03-16)


### Features

* add Gauss quadrature, chord deviation to math; remove tessellation from classify + precompute ([38256d8](https://github.com/andymai/brepkit/commit/38256d810cd1fcdc87759cccd81c0c049f1c92be))
* **boolean_v2:** parameter-space boolean pipeline — step 1 (plane-only) ([#279](https://github.com/andymai/brepkit/issues/279)) ([ee63b09](https://github.com/andymai/brepkit/commit/ee63b094f8413269ef49d9cec3ea1970810fd5d6))


### Bug Fixes

* correct fillet contact direction and NURBS AABB computation ([9166cf4](https://github.com/andymai/brepkit/commit/9166cf480ec6b632e3dc51070316e996703621b9))
* force mesh boolean when torus faces present below threshold ([15ddff7](https://github.com/andymai/brepkit/commit/15ddff79bfe2575a6a19a4309166cd630ef791ae))
* inject coplanar polygon edges as chords for lofted boolean cuts ([17bff8a](https://github.com/andymai/brepkit/commit/17bff8af68599fadb5d8062797dd5eb3ca98fd0b))
* preserve inner wires through fillet + boolean surface preservation ([7080567](https://github.com/andymai/brepkit/commit/7080567b579da8736878c030a1b5dd2fb6a8dbcb))
* relax unify_faces plane tolerance and reduce torus tessellation ([95efb82](https://github.com/andymai/brepkit/commit/95efb8273443fe3e113afad1b72c500a610e2593))
* run unify_faces after fillet to minimize face count ([4bc8ee6](https://github.com/andymai/brepkit/commit/4bc8ee66a307228cbe1b1913f8c17371fe98aa46))
* stitch boundary edges from spatial-hash cell-boundary straddling ([70ff533](https://github.com/andymai/brepkit/commit/70ff533bf2ed55ee1a16a9f71fc92d0db7c00a0b))

## [2.6.3](https://github.com/andymai/brepkit/compare/v2.6.2...v2.6.3) (2026-03-16)


### Bug Fixes

* prevent boolean hang on complex solids from unify_faces ([#275](https://github.com/andymai/brepkit/issues/275)) ([4d7a372](https://github.com/andymai/brepkit/commit/4d7a3728045a94a5d5d8ec5517bfede53f6a2670))

## [2.6.2](https://github.com/andymai/brepkit/compare/v2.6.1...v2.6.2) (2026-03-15)


### Bug Fixes

* restore mesh boolean guard for high face-data entry counts ([#273](https://github.com/andymai/brepkit/issues/273)) ([6ee11f6](https://github.com/andymai/brepkit/commit/6ee11f65258a59c71cb4a9d7c765048dd1d8a9d0)), closes [#270](https://github.com/andymai/brepkit/issues/270)

## [2.6.1](https://github.com/andymai/brepkit/compare/v2.6.0...v2.6.1) (2026-03-15)


### Bug Fixes

* boolean face explosion regression ([#270](https://github.com/andymai/brepkit/issues/270)) ([#271](https://github.com/andymai/brepkit/issues/271)) ([270bf28](https://github.com/andymai/brepkit/commit/270bf280d43080520cd97005c992402422d0259c))
* cfg-gate rayon par_iter for wasm32 targets ([#261](https://github.com/andymai/brepkit/issues/261)) ([620b8d0](https://github.com/andymai/brepkit/commit/620b8d0198b13f31248800f8b2ab0b38d5fde3be)), closes [#258](https://github.com/andymai/brepkit/issues/258)

## [2.6.0](https://github.com/andymai/brepkit/compare/v2.5.3...v2.6.0) (2026-03-15)


### Features

* add solidEdges batch op, fix vacuous fillet tests ([#268](https://github.com/andymai/brepkit/issues/268)) ([53b46be](https://github.com/andymai/brepkit/commit/53b46be0cce1cae6dd14b7530e53cb50f141bedb))


### Bug Fixes

* address PR [#263](https://github.com/andymai/brepkit/issues/263) review comments ([#266](https://github.com/andymai/brepkit/issues/266)) ([24e1773](https://github.com/andymai/brepkit/commit/24e17731c5f4bb44feb98623ab6cce8add680349))

## [2.5.3](https://github.com/andymai/brepkit/compare/v2.5.2...v2.5.3) (2026-03-15)


### Bug Fixes

* skip unify_faces post-pass when all tools are disjoint ([447b21f](https://github.com/andymai/brepkit/commit/447b21fb2d04975f7c4f9dedef30257a7304966b))

## [2.5.2](https://github.com/andymai/brepkit/compare/v2.5.1...v2.5.2) (2026-03-15)


### Bug Fixes

* enable unify_faces for intermediate compound booleans ([#263](https://github.com/andymai/brepkit/issues/263)) ([5e2d175](https://github.com/andymai/brepkit/commit/5e2d1752a7dfd0ca02745398ac6ac3b919a831cd)), closes [#260](https://github.com/andymai/brepkit/issues/260)
* scale normal deviation to world-space sag in tessellation ([#262](https://github.com/andymai/brepkit/issues/262)) ([21a5e27](https://github.com/andymai/brepkit/commit/21a5e277eb63cc674bba17ee5e0ed75ef21116b0)), closes [#259](https://github.com/andymai/brepkit/issues/259)

## [2.5.1](https://github.com/andymai/brepkit/compare/v2.5.0...v2.5.1) (2026-03-15)


### Performance

* **boolean:** reuse BVH query buffers in classification ([#255](https://github.com/andymai/brepkit/issues/255)) ([1c93ecc](https://github.com/andymai/brepkit/commit/1c93eccf9d083b51506dad5b2b9528fd9663a2f3))
* **math:** OBB secondary filter for boolean intersection ([#254](https://github.com/andymai/brepkit/issues/254)) ([83f1372](https://github.com/andymai/brepkit/commit/83f13728388050fc5dd64f533c548bb567b4621b))
* **topology:** arena pre-allocation for boolean assembly ([#253](https://github.com/andymai/brepkit/issues/253)) ([94fac29](https://github.com/andymai/brepkit/commit/94fac296c3a98a5b0712b11ca9a11357ea0a28d4))
* **wasm:** copy-on-write checkpoints via Rc&lt;Topology&gt; ([#256](https://github.com/andymai/brepkit/issues/256)) ([9e9051c](https://github.com/andymai/brepkit/commit/9e9051c4d2617628e87d9c2960d33cbb38f7e1a2))

## [2.5.0](https://github.com/andymai/brepkit/compare/v2.4.1...v2.5.0) (2026-03-15)


### Features

* brepjs parity — 11 upstream fixes ([#250](https://github.com/andymai/brepkit/issues/250)) ([b72866c](https://github.com/andymai/brepkit/commit/b72866ceb7440b8477602fc7ca2a9b0a39ad7e28))


### Performance

* **nurbs:** buffer-reuse + power-basis Horner evaluation ([#8](https://github.com/andymai/brepkit/issues/8)) ([#251](https://github.com/andymai/brepkit/issues/251)) ([62e7013](https://github.com/andymai/brepkit/commit/62e70134adafbf6a15fbba5e1b05ce57f56dec76))

## [2.4.1](https://github.com/andymai/brepkit/compare/v2.4.0...v2.4.1) (2026-03-15)


### Performance

* **tessellate:** use Hilbert-ordered CDT point insertion ([#247](https://github.com/andymai/brepkit/issues/247)) ([172afdb](https://github.com/andymai/brepkit/commit/172afdb3b25594e2cf2002723924d93c76065c78))
* **topology:** use SmallVec for adjacency lists ([#248](https://github.com/andymai/brepkit/issues/248)) ([915cfc5](https://github.com/andymai/brepkit/commit/915cfc5be710466f8bf6308d5c65fee2e9592e87))

## [2.4.0](https://github.com/andymai/brepkit/compare/v2.3.2...v2.4.0) (2026-03-15)


### Features

* **fillet:** curved face overlap detection + fillet-on-fillet ([#38](https://github.com/andymai/brepkit/issues/38), [#39](https://github.com/andymai/brepkit/issues/39)) ([#230](https://github.com/andymai/brepkit/issues/230)) ([02e752b](https://github.com/andymai/brepkit/commit/02e752b8e8c114cbea8f9842ee3dd5580118fe60))


### Bug Fixes

* **tessellate:** tighter capacity bound for planar CDT output ([#241](https://github.com/andymai/brepkit/issues/241)) ([775a6d2](https://github.com/andymai/brepkit/commit/775a6d2cd2915503d6886448d841a9c3f71a6add))

## [2.3.2](https://github.com/andymai/brepkit/compare/v2.3.1...v2.3.2) (2026-03-15)


### Performance

* **math:** stack-allocate basis temporaries, add uniform find_span (perf [#7](https://github.com/andymai/brepkit/issues/7)) ([#239](https://github.com/andymai/brepkit/issues/239)) ([44963e2](https://github.com/andymai/brepkit/commit/44963e22df8724fcefdabdee1c1a54f163f4a094))
* **tessellate:** pre-allocate output vectors (perf [#5](https://github.com/andymai/brepkit/issues/5)) ([#238](https://github.com/andymai/brepkit/issues/238)) ([b81b373](https://github.com/andymai/brepkit/commit/b81b37370fb57565e5bfef15577e9729f86fe3bd))
* **wasm:** enable simd128 by default (perf [#2](https://github.com/andymai/brepkit/issues/2)) ([#235](https://github.com/andymai/brepkit/issues/235)) ([1b22d97](https://github.com/andymai/brepkit/commit/1b22d972d36c5c3497d9d4ffb56fb0670ba01c8c))

## [2.3.1](https://github.com/andymai/brepkit/compare/v2.3.0...v2.3.1) (2026-03-15)


### Performance

* fast benchmark suite under 2 minutes ([#236](https://github.com/andymai/brepkit/issues/236)) ([18d6f6c](https://github.com/andymai/brepkit/commit/18d6f6c13e9f8a4a0c4f066c9b2fe961906616ea))
* switch release opt-level from "z" to 3 (perf [#1](https://github.com/andymai/brepkit/issues/1)) ([#234](https://github.com/andymai/brepkit/issues/234)) ([7691423](https://github.com/andymai/brepkit/commit/769142358b1bbca35177a2e55a2105a10f04c1aa))

## [2.3.0](https://github.com/andymai/brepkit/compare/v2.2.0...v2.3.0) (2026-03-15)


### Features

* **boolean:** improve surface preservation in mesh boolean ([#30](https://github.com/andymai/brepkit/issues/30)) ([#231](https://github.com/andymai/brepkit/issues/231)) ([d3dd4d8](https://github.com/andymai/brepkit/commit/d3dd4d86fabb9fe7c06ea8f0e358cf38b774cefa))
* SSI turning point continuation + smooth surface normals ([#32](https://github.com/andymai/brepkit/issues/32), [#36](https://github.com/andymai/brepkit/issues/36)) ([#229](https://github.com/andymai/brepkit/issues/229)) ([e34e2e5](https://github.com/andymai/brepkit/commit/e34e2e5dc08421cb6234ecbd27b1f4a84c74ec0f))
* validate SSI curves + G1 fillet chain propagation ([#34](https://github.com/andymai/brepkit/issues/34), [#37](https://github.com/andymai/brepkit/issues/37)) ([#228](https://github.com/andymai/brepkit/issues/228)) ([17c09cd](https://github.com/andymai/brepkit/commit/17c09cd2c0d686fcd1045b6e3e01398d717ddf77))


### Bug Fixes

* **fillet:** correct vertex blend spherical cap geometry ([#25](https://github.com/andymai/brepkit/issues/25), closes [#26](https://github.com/andymai/brepkit/issues/26)) ([#227](https://github.com/andymai/brepkit/issues/227)) ([f361e60](https://github.com/andymai/brepkit/commit/f361e6006b29a02d6ae88766e2b9454a0e38ec14))

## [2.2.0](https://github.com/andymai/brepkit/compare/v2.1.0...v2.2.0) (2026-03-14)


### Features

* **tessellate:** watertight cylinder tessellation ([#23](https://github.com/andymai/brepkit/issues/23)) ([#224](https://github.com/andymai/brepkit/issues/224)) ([dc09220](https://github.com/andymai/brepkit/commit/dc092207e425e5ec9603c8f2415d6f058197fb62))


### Bug Fixes

* **boolean+tessellate:** watertight cone tessellation ([#23](https://github.com/andymai/brepkit/issues/23)) ([#225](https://github.com/andymai/brepkit/issues/225)) ([daad8c1](https://github.com/andymai/brepkit/commit/daad8c1913253edd8454714573436f7b7efaa432))

## [2.1.0](https://github.com/andymai/brepkit/compare/v2.0.0...v2.1.0) (2026-03-14)


### Features

* **wasm:** add wasm-macros proc macro crate for panic safety ([50f35c9](https://github.com/andymai/brepkit/commit/50f35c95cd1ee58274ae475313d4d6e4f67ce3ea))


### Bug Fixes

* **deps:** migrate tsify-next to tsify (RUSTSEC-2025-0048) ([#223](https://github.com/andymai/brepkit/issues/223)) ([dac1a82](https://github.com/andymai/brepkit/commit/dac1a82e99bab6c30725d948f217756c247e769c))
* **wasm:** address PR review comments ([8fdc7ea](https://github.com/andymai/brepkit/commit/8fdc7ea3a3b76aea1327a8c2b3de1ca12f458ca4))
* **wasm:** address second round of PR review comments ([88ab36a](https://github.com/andymai/brepkit/commit/88ab36a9c7aaf2715dba2bdb3060cce9df5f08e3))

## [2.0.0](https://github.com/andymai/brepkit/compare/v1.3.3...v2.0.0) (2026-03-14)


### ⚠ BREAKING CHANGES

* **operations:** makeBox now extends from (0,0,0) to (dx,dy,dz) instead of being centered at origin (-dx/2 to +dx/2).

### Features

* add checkpoint/restore for topology snapshots ([#153](https://github.com/andymai/brepkit/issues/153)) ([3fab83d](https://github.com/andymai/brepkit/commit/3fab83d607a5330cbbca6d69bcdd807cca6ed550))
* add Phase 1 foundation for OCCT feature parity ([41aca1d](https://github.com/andymai/brepkit/commit/41aca1df884e4940ab1b64cbfc20dc7142a1f69f))
* add production GCS (Geometric Constraint Solver) ([#154](https://github.com/andymai/brepkit/issues/154)) ([9a48cb9](https://github.com/andymai/brepkit/commit/9a48cb943c460e8a6c65debc7cfc4dd9c483a8d4))
* add relative tolerance for scale-aware comparisons ([#122](https://github.com/andymai/brepkit/issues/122)) ([6c748cc](https://github.com/andymai/brepkit/commit/6c748cc48cab5a3542793c24c97afb7a59b31e38))
* analytic ray-surface classify (Phase 4A) ([#200](https://github.com/andymai/brepkit/issues/200)) ([2f82ada](https://github.com/andymai/brepkit/commit/2f82ada334a0600380db5f87c080afbee1a523d8))
* analytic sphere boolean with O(1) classification ([#89](https://github.com/andymai/brepkit/issues/89)) ([327d0f2](https://github.com/andymai/brepkit/commit/327d0f25227e6464ff086be236d1e253feb71d8a))
* **bench:** add unified brepkit vs OCCT benchmark comparison ([fc436ac](https://github.com/andymai/brepkit/commit/fc436acf85578059db61ffdbeec30efc89313fa6))
* **boolean:** enable analytic-analytic surface intersection in booleans ([#28](https://github.com/andymai/brepkit/issues/28)) ([c320111](https://github.com/andymai/brepkit/commit/c3201112d486e7c5d2d9b3567c05fe3fa4cbb27f))
* **boolean:** mixed-surface solid assembly (FaceSpec + assemble_solid_mixed) ([#19](https://github.com/andymai/brepkit/issues/19)) ([405236f](https://github.com/andymai/brepkit/commit/405236f2e119437c7ad1eef235d8259eb462ea48))
* **boolean:** P2.1 boolean reliability campaign ([#42](https://github.com/andymai/brepkit/issues/42)) ([6f6afb8](https://github.com/andymai/brepkit/commit/6f6afb81c75f0c565666c7aa0401e4d7fc3cda31))
* **chamfer,draft:** support solids with non-planar faces ([#24](https://github.com/andymai/brepkit/issues/24)) ([24e5bf1](https://github.com/andymai/brepkit/commit/24e5bf1f42f47168f372aba0b4b463756dcc94a2))
* cylinder-cylinder SSI + STEP reader for analytic surfaces ([#29](https://github.com/andymai/brepkit/issues/29)) ([f9e72d8](https://github.com/andymai/brepkit/commit/f9e72d81700edfdc52d79132411f750956097126))
* **cylinder:** STEP export, face-bounded tessellation, point projection ([#25](https://github.com/andymai/brepkit/issues/25)) ([7e55274](https://github.com/andymai/brepkit/commit/7e55274e1df95e0ff9b6ad5c77a4155ba1e61202))
* **extrude:** propagate inner wires (holes) through extrusion ([16e9fa5](https://github.com/andymai/brepkit/commit/16e9fa5ca49385787f5c199241c81796a1e60575))
* **extrude:** propagate inner wires through extrusion ([f456f55](https://github.com/andymai/brepkit/commit/f456f550da8cdc901e9f6f774067c9c6ca46e6b1))
* **extrude:** support NURBS profile faces with exact surface translation ([#18](https://github.com/andymai/brepkit/issues/18)) ([6f9afe0](https://github.com/andymai/brepkit/commit/6f9afe0d0ba8981d73b5dcdf8eed72f45b76f011))
* **fillet:** add vertex blend patches at 3-edge corners ([#43](https://github.com/andymai/brepkit/issues/43)) ([02abf23](https://github.com/andymai/brepkit/commit/02abf23240f41c253c94826c194e330171911bb1))
* **fillet:** rolling-ball fillet with G1-continuous NURBS blend surfaces ([#11](https://github.com/andymai/brepkit/issues/11)) ([098966c](https://github.com/andymai/brepkit/commit/098966cd868d203b1131ea33897da9c198339e70))
* **fillet:** true variable-radius canal surface generation ([#30](https://github.com/andymai/brepkit/issues/30)) ([77ed278](https://github.com/andymai/brepkit/commit/77ed278daa6783c540a121e3e632d5849befec9a))
* **heal,validate:** P2.4 healing & validation hardening ([#44](https://github.com/andymai/brepkit/issues/44)) ([72a9dbd](https://github.com/andymai/brepkit/commit/72a9dbd1078fe3b205fc234edf8c3299e543248b))
* **heal:** comprehensive shape healing with wire gap closure and face cleanup ([#12](https://github.com/andymai/brepkit/issues/12)) ([a1b8e01](https://github.com/andymai/brepkit/commit/a1b8e01a63de1104be7c9980fce326828051e9ba))
* implement Phase 1 roadmap items (P1.1, P1.3, P1.4, P1.6) ([#40](https://github.com/andymai/brepkit/issues/40)) ([4d14169](https://github.com/andymai/brepkit/commit/4d14169a05db7e70d886d0d05ea8e3195906d0a5))
* initialize brepkit workspace ([e516477](https://github.com/andymai/brepkit/commit/e516477b9823748262e681c4679cbc72a9b2ff73))
* **io,wasm:** add STL mesh import and WASM bindings for IO ([347fb69](https://github.com/andymai/brepkit/commit/347fb6901aa49dbfcef7de2b77552367eacc6ca5))
* **io,wasm:** implement 3MF export with tessellation pipeline ([0557961](https://github.com/andymai/brepkit/commit/0557961288ee4451e813c7b5a139e612311ed826))
* **io:** add glTF 2.0 binary (.glb) writer ([e292970](https://github.com/andymai/brepkit/commit/e292970411a5c095f21138065121d4870aa4e501))
* **io:** add glTF binary (.glb) reader ([e1c029e](https://github.com/andymai/brepkit/commit/e1c029ec717b430bbbaf0d757dfa51e3740c87ed))
* **io:** add IGES reader for B-Rep geometry import ([d6de44e](https://github.com/andymai/brepkit/commit/d6de44e9f49a222600abd45ceaafbee922589540))
* **io:** add IGES writer for B-Rep geometry export ([34d86c2](https://github.com/andymai/brepkit/commit/34d86c2594cdc8a40e36a36d897c087a5282e862))
* **io:** add OBJ (Wavefront) reader and writer ([f944629](https://github.com/andymai/brepkit/commit/f944629745d5a47ba81b8d773163374c22ebca9c))
* **io:** add PLY reader and writer (ASCII + binary) ([4c96f6a](https://github.com/andymai/brepkit/commit/4c96f6aa85a92e97a608badc1291bc4b858e9bfa))
* **io:** add STL export support (binary and ASCII) ([194324e](https://github.com/andymai/brepkit/commit/194324e859511408d543750ccf4423f7e43b2145))
* **io:** implement STEP reader (AP203 basic) ([1ffbe31](https://github.com/andymai/brepkit/commit/1ffbe31fccfc96e4993062f394a49201f55a4247))
* **io:** implement STL reader, 3MF reader, and STEP writer ([d4e3834](https://github.com/andymai/brepkit/commit/d4e3834449eb96c10671675c9995fd7777e176f0))
* **io:** STEP NURBS import + edge curve dispatch + adaptive analytic SSI ([c7c4fd5](https://github.com/andymai/brepkit/commit/c7c4fd5aa017c249d4a2c62713f868ba80c94e2e))
* **io:** STEP reader for NURBS surfaces, curves + edge geometry dispatch ([b3f90b8](https://github.com/andymai/brepkit/commit/b3f90b8c1803ebe9def7784f121e7a4b9074e825))
* **loft:** smooth NURBS surface loft through multiple profiles ([#14](https://github.com/andymai/brepkit/issues/14)) ([c698b82](https://github.com/andymai/brepkit/commit/c698b82d127e9a70c6777a65e872cdc91fc5e2c5))
* **math:** add analytic curve types (Line3D, Circle3D, Ellipse3D) ([804ecdf](https://github.com/andymai/brepkit/commit/804ecdf2efcb88fae528d714b9e11526a2261951))
* **math:** add NURBS curve arc length, curvature, and domain queries ([d687085](https://github.com/andymai/brepkit/commit/d687085e930d206f4d34c5f5842e4c1d1538df95))
* **math:** add NURBS curve fitting (interpolation and approximation) ([9ea6eb7](https://github.com/andymai/brepkit/commit/9ea6eb7ed69b2c00519652fdeaaebd904a115b29))
* **math:** add NURBS surface fitting from point grid ([2013f37](https://github.com/andymai/brepkit/commit/2013f37adcaef0e7e2accf538cf4bcb11a17d014))
* **math:** add NURBS-NURBS surface intersection ([dc9129a](https://github.com/andymai/brepkit/commit/dc9129aebe2632e7d940bd68b75d22b2f4b551f1))
* **math:** add point projection onto NURBS curves and surfaces ([5d32edb](https://github.com/andymai/brepkit/commit/5d32edbb495cfdd61560c303e68689a295ab7255))
* **math:** add surface-surface and line-surface intersection ([4abc4ff](https://github.com/andymai/brepkit/commit/4abc4ff7e1142465ca30226ca25dfe1944427c69))
* **math:** analytical cone/torus point projection + remove grid search fallback ([f520654](https://github.com/andymai/brepkit/commit/f5206549101a3aae42bc7b5c7b51994c35845d3b))
* **math:** analytical cone/torus projection, ~1000x faster SSI marching ([4686b52](https://github.com/andymai/brepkit/commit/4686b5266bc48e350a93a8602ab0c8930f4206ce))
* **math:** implement full brepkit-math foundation ([7accbc4](https://github.com/andymai/brepkit/commit/7accbc477c71cce0f75a77f8a94cf136e60cbe4e))
* **math:** second-order curvature analysis for SSI tangential intersections ([#21](https://github.com/andymai/brepkit/issues/21)) ([b7b7a7a](https://github.com/andymai/brepkit/commit/b7b7a7a655097493d2bd3e9bb94fcc501f519465))
* **nurbs_boolean:** CDT-based face splitting replaces polygon clipping ([#31](https://github.com/andymai/brepkit/issues/31)) ([5f8c937](https://github.com/andymai/brepkit/commit/5f8c937b01c9fa7bd4623ec772692ae394f19dda))
* **nurbs_boolean:** correct CDT region extraction + adaptive SSI marching ([a9517d2](https://github.com/andymai/brepkit/commit/a9517d251895a12f5999328ddfd41ed12aa6fa3d))
* **nurbs_boolean:** correct CDT region extraction + adaptive SSI marching ([d8cbc89](https://github.com/andymai/brepkit/commit/d8cbc891bc1f0568781798e5fe52e0c6c4a7481e))
* **offset_face:** exact analytic surface offset for Cylinder/Cone/Sphere/Torus ([#17](https://github.com/andymai/brepkit/issues/17)) ([28c9044](https://github.com/andymai/brepkit/commit/28c9044c436b8346eb0d9fe8f938d47ff59649f3))
* **offset:** proper 3-plane intersection offset with volume validation ([#16](https://github.com/andymai/brepkit/issues/16)) ([aa77d3a](https://github.com/andymai/brepkit/commit/aa77d3a3bb25251d2426f95aba828e4b15013b64))
* **operations,wasm:** add edge/wire/face length measurement ([f858e83](https://github.com/andymai/brepkit/commit/f858e8336a13a8a25984cde9200eda3c0f540c84))
* **operations,wasm:** implement chamfer and expose boolean bindings ([469e437](https://github.com/andymai/brepkit/commit/469e4371e4793359c7cfffc082cc7d3e21c64b3b))
* **operations,wasm:** implement revolve operation with NURBS tessellation ([a34bb1c](https://github.com/andymai/brepkit/commit/a34bb1c5ffc1776207390a505132f03b03c87d67))
* **operations,wasm:** implement sweep operation along NURBS paths ([f5c9417](https://github.com/andymai/brepkit/commit/f5c9417fec5a94006cdd340b25ebe8b2659d4642))
* **operations:** add 2D constraint solver for sketch mode ([2212d55](https://github.com/andymai/brepkit/commit/2212d554522a65731584280d63b36e9875fcb76f))
* **operations:** add advanced pipe sweep with scaling and contact modes ([0bef92e](https://github.com/andymai/brepkit/commit/0bef92ea037a97ec1def9a65f19cb338f44587e5))
* **operations:** add assembly management with positioned components ([969fc83](https://github.com/andymai/brepkit/commit/969fc832f10600554433a4c2acaa0c695197096a))
* **operations:** add compound operations (explode, fuse_all, bbox) ([04558ec](https://github.com/andymai/brepkit/commit/04558ec0a7e4c25b7466760f8565ebd2d5d901b7))
* **operations:** add defeaturing (feature removal for simulation) ([7120d34](https://github.com/andymai/brepkit/commit/7120d342c5dcd19f7a86c082f91aa5ae33458f74))
* **operations:** add distance measurement (point-to-solid, solid-to-solid) ([ac8af03](https://github.com/andymai/brepkit/commit/ac8af033d302ad0e8cc93c91bcf4dec17874d619))
* **operations:** add draft angle operation for mold taper ([f35759a](https://github.com/andymai/brepkit/commit/f35759a19b66e920241d9bbea40e2de33dd9bdb7))
* **operations:** add evolution tracking for boolean operations ([#4](https://github.com/andymai/brepkit/issues/4)) ([3c2ced9](https://github.com/andymai/brepkit/commit/3c2ced9e59ebc80bff4e275b28e159041a66d7e3))
* **operations:** add exact NURBS boolean foundation with SSI + pcurves ([719a966](https://github.com/andymai/brepkit/commit/719a9669fcae9949dbd280e1051b5c24459f401b))
* **operations:** add face offset operation; update IO module exports ([8e4c26c](https://github.com/andymai/brepkit/commit/8e4c26cd85f0cc1e404fc3176583fdd25475d9c7))
* **operations:** add face thicken; fix review issues ([1fc7f52](https://github.com/andymai/brepkit/commit/1fc7f5295bc539587c9385d52f5fee04fe7dc115))
* **operations:** add feature recognition for B-Rep solids ([4a7dc2f](https://github.com/andymai/brepkit/commit/4a7dc2fb70c126e3a7a9223e9f7758d470b38320))
* **operations:** add helical sweep for thread/spring geometry ([258e5dd](https://github.com/andymai/brepkit/commit/258e5dd23bb71b031706053fa017f06e565e55a1))
* **operations:** add linear and circular pattern operations ([c8c5e0c](https://github.com/andymai/brepkit/commit/c8c5e0c96a4f9eca74b8308f15e3b5730d70a95a))
* **operations:** add pipe sweep with optional scaling guide ([273efed](https://github.com/andymai/brepkit/commit/273efed9109dae555f287e8c012522dcd1f12bf7))
* **operations:** add point-in-solid classification ([ef08826](https://github.com/andymai/brepkit/commit/ef08826ff83f9e69d026894cdf8d4cfe0a470a4b))
* **operations:** add primitives, section, and loft operations ([28a5918](https://github.com/andymai/brepkit/commit/28a591873dd69267b2e1dcf0472326411d1cb7f1))
* **operations:** add solid copy and mirror operations ([5164c1b](https://github.com/andymai/brepkit/commit/5164c1b862bfbc7c3a80e0dcf9d0838355e3c452))
* **operations:** add solid offset and Coons patch face filling ([5180f7e](https://github.com/andymai/brepkit/commit/5180f7e0b1e31a399e903d040bd04120cdee137c))
* **operations:** add solid split operation (cut by plane) ([31ece14](https://github.com/andymai/brepkit/commit/31ece1491122ca186a2149ca05c2b93844b3de7b))
* **operations:** add solid validation and vertex healing ([ab0c5ca](https://github.com/andymai/brepkit/commit/ab0c5cab192affddb9bab444fd12c89598bb8e9e))
* **operations:** add topology sewing (merge loose faces into shells) ([ae2e178](https://github.com/andymai/brepkit/commit/ae2e178dc06758dc1e908159a5f3c547316ce36c))
* **operations:** add variable-radius fillet with radius laws ([3a723ce](https://github.com/andymai/brepkit/commit/3a723ce4676c01f21bf777c0c1e7423c5c559c1d))
* **operations:** add wire offset (2D parallel curves) ([1875c1b](https://github.com/andymai/brepkit/commit/1875c1b79de4db6c6c926861c66b5e6d56c312cb))
* **operations:** enable boolean operations on NURBS solids ([fff5e09](https://github.com/andymai/brepkit/commit/fff5e09e477678e075a812f46e17cfc95481f21f))
* **operations:** exact analytic booleans preserving surface types ([e9e4a40](https://github.com/andymai/brepkit/commit/e9e4a40eeabb5f997455079212b186d61fe42705))
* **operations:** exact analytic booleans preserving surface types ([b110646](https://github.com/andymai/brepkit/commit/b11064666fcdf2fbc81aecdb2e563d27de1acafe))
* **operations:** expand shape healing pipeline ([443b7c9](https://github.com/andymai/brepkit/commit/443b7c93960f4b75ae9f44311c5ab806c7c0b133))
* **operations:** extend section operation to support NURBS faces ([091154f](https://github.com/andymai/brepkit/commit/091154f31aae1595702d431578279c96f1bc9f7f))
* **operations:** fillet radius validation against analytic face curvature ([#24](https://github.com/andymai/brepkit/issues/24)) ([#203](https://github.com/andymai/brepkit/issues/203)) ([ce0bf5a](https://github.com/andymai/brepkit/commit/ce0bf5ad27605aab79955cc1a7f6786249e46d66))
* **operations:** implement boolean operations for planar faces ([12371bc](https://github.com/andymai/brepkit/commit/12371bc2a5189ed5129e1842cf022620aaf87a94))
* **operations:** implement NURBS face splitting along trim curves ([d5ac8cd](https://github.com/andymai/brepkit/commit/d5ac8cd4e6b934c8f45f2cbebdc023ee00afaa89))
* **operations:** implement shell/offset and real fillet operations ([68e41fc](https://github.com/andymai/brepkit/commit/68e41fc6cc6f36c646ded2aa16e2afe9705c4163))
* **operations:** place makeBox corner at origin for OCCT compat ([#2](https://github.com/andymai/brepkit/issues/2)) ([da6e5c1](https://github.com/andymai/brepkit/commit/da6e5c1850fb7c516f741722aa0cc6f45a0b4b72))
* **operations:** replace fan triangulation with ear-clipping ([d122657](https://github.com/andymai/brepkit/commit/d122657f7af9972b4c7fe909aac8d2659d9fd9f3))
* **operations:** support closed-path sweep ([#68](https://github.com/andymai/brepkit/issues/68)) ([b965c60](https://github.com/andymai/brepkit/commit/b965c60f72135df4ff0ce6e76b270e83f52a8549))
* performance optimizations — packed mesh transfer, fused copy+transform, analytic boolean fast path ([fd1ff7b](https://github.com/andymai/brepkit/commit/fd1ff7b554e1f48da0d97ea486630bbdb7fafe4f))
* **primitives:** share topological edges between lateral and cap faces ([#10](https://github.com/andymai/brepkit/issues/10)) ([0028667](https://github.com/andymai/brepkit/commit/002866752a621e957215ba4ea8cfd6041ec50e58))
* **revolve,tessellate:** inner wire propagation + curvature-adaptive analytic tessellation ([13de843](https://github.com/andymai/brepkit/commit/13de8434098edc2609cc99b92abc9f1068392b99))
* **revolve,tessellate:** inner wire propagation + curvature-adaptive tessellation ([806c4ad](https://github.com/andymai/brepkit/commit/806c4addeb407625e27d0271c6a9d0e94db826f7))
* **shell_op:** support non-planar faces via offset_face + FaceSpec ([#22](https://github.com/andymai/brepkit/issues/22)) ([bf5eb6f](https://github.com/andymai/brepkit/commit/bf5eb6f2dab6f686d7924799ecff0ab9d832aa5e))
* **split:** preserve non-planar faces when splitting solids ([#23](https://github.com/andymai/brepkit/issues/23)) ([4a30fc0](https://github.com/andymai/brepkit/commit/4a30fc09fc3d1ff2fd476db65b31266e9d424610))
* **sweep,pipe:** propagate inner wires through all sweep variants ([2bffed0](https://github.com/andymai/brepkit/commit/2bffed0eeef26ad2a4eb04eb947ff5dd68f5c99c))
* **sweep,pipe:** propagate inner wires through all sweep variants ([2df9cea](https://github.com/andymai/brepkit/commit/2df9cea82c67e3696fc036fb64c36b6babaec039))
* **sweep,wasm:** smooth NURBS sweep + WASM bindings for loftSmooth/sweepSmooth ([#15](https://github.com/andymai/brepkit/issues/15)) ([9741de3](https://github.com/andymai/brepkit/commit/9741de3023b12c1a5075fc373aa0672e4f50d8a6))
* **tessellate:** curvature-adaptive NURBS subdivision with sag + edge metrics ([#13](https://github.com/andymai/brepkit/issues/13)) ([b6fe516](https://github.com/andymai/brepkit/commit/b6fe516136d5d2e435bb8ffe954bdaf02579199f))
* **tessellate:** watertight solid tessellation with shared edge vertices ([#9](https://github.com/andymai/brepkit/issues/9)) ([25e2a17](https://github.com/andymai/brepkit/commit/25e2a176978b0f3fc8c50c6713b39a18ad244859))
* **thicken:** support NURBS and analytic surface faces ([#20](https://github.com/andymai/brepkit/issues/20)) ([56a4c07](https://github.com/andymai/brepkit/commit/56a4c0743d171e684695850f31547119efc6a639))
* **topology,operations:** add Topology context and implement first operations ([b60818d](https://github.com/andymai/brepkit/commit/b60818df95e77d3ea67d6f7a0a16fe2b9059c7df))
* **topology:** add builder utilities for edges, wires, and faces ([d7fc297](https://github.com/andymai/brepkit/commit/d7fc297123cb067a8ef467fc1ed68367291bb353))
* **topology:** add CompSolid entity type ([f8c8847](https://github.com/andymai/brepkit/commit/f8c88476e7f9d19a9def0326ce3845bdd26ce16d))
* **topology:** add explorer/query API; fix section threshold bug ([e0d145d](https://github.com/andymai/brepkit/commit/e0d145daabfe9fc290a5da0180e2542da198e226))
* **wasm:** add BrepKernel WASM bindings for JS API ([b399c02](https://github.com/andymai/brepkit/commit/b399c027662b02c05751abb870b4d95df917e3c1))
* **wasm:** add distance, sewing WASM bindings ([4f6ba5f](https://github.com/andymai/brepkit/commit/4f6ba5f471977fa113edfed3a393541d756e9a41))
* **wasm:** add liftCurve2dToPlane binding ([#197](https://github.com/andymai/brepkit/issues/197)) ([7f2320c](https://github.com/andymai/brepkit/commit/7f2320c4ae3ad20aa83a616e2bf675060f9bc493))
* **wasm:** add makeTangentArc3d binding ([#198](https://github.com/andymai/brepkit/issues/198)) ([766f54e](https://github.com/andymai/brepkit/commit/766f54e86e8ba3a23e97f96edb33e686c58c6c0a))
* **wasm:** add semantic APIs for shape orientation and reversal ([#5](https://github.com/andymai/brepkit/issues/5)) ([d6561da](https://github.com/andymai/brepkit/commit/d6561dad4c6c95fc2db136f2815fba0379a30895))
* **wasm:** add split, draft, and pipe WASM bindings ([7a36e1b](https://github.com/andymai/brepkit/commit/7a36e1b986c5675ca3d3666d07c66b311fb40341))
* **wasm:** add STL export, copy, mirror, and pattern bindings ([7c1e43d](https://github.com/andymai/brepkit/commit/7c1e43df4bdaeb38d997f7ab9ef6dbe6fdb88442))
* **wasm:** add topology query bindings; fix review issues ([d05f03e](https://github.com/andymai/brepkit/commit/d05f03e3bb66bc7397784b01391a1b76eaa0fcdd))
* **wasm:** expose primitives, section, loft, shell, chamfer, fillet bindings ([51101f5](https://github.com/andymai/brepkit/commit/51101f5b2330055e314ac76dee4a940562659b2f))
* **wasm:** feature-gate IO for core-only bundle under 400KB ([#46](https://github.com/andymai/brepkit/issues/46)) ([b3d72eb](https://github.com/andymai/brepkit/commit/b3d72ebda3fb0ab7cd47e45fbefa394b57f6f76e))
* **wasm:** topology traversal exports for compounds, shells, wires ([#1](https://github.com/andymai/brepkit/issues/1)) ([ed38d5d](https://github.com/andymai/brepkit/commit/ed38d5d1955fd936c9cded9f03cc7596461fa4b5))
* xtask WASM build pipeline with validation and smoke test ([#81](https://github.com/andymai/brepkit/issues/81)) ([9595615](https://github.com/andymai/brepkit/commit/95956155fd14f3200c9b230a9fa2ef7bbe970ba6))


### Bug Fixes

* add Cone classifier and fix false coplanar detection ([#140](https://github.com/andymai/brepkit/issues/140)) ([4755334](https://github.com/andymai/brepkit/commit/4755334c2c1d77295fc70a24ded545130e5e1de0))
* add Newton correction to SSI marching method ([#143](https://github.com/andymai/brepkit/issues/143)) ([4cd18bf](https://github.com/andymai/brepkit/commit/4cd18bf71cf642a8aacb6a5c812c8555630bde56))
* address 110 brepjs-wasm test failures across 12 categories ([#74](https://github.com/andymai/brepkit/issues/74)) ([df31ae4](https://github.com/andymai/brepkit/commit/df31ae4f6c1ef4e3346a24804836bc463345ce9d))
* address code review issues; add WASM bindings for IGES/helix ([2be8ba0](https://github.com/andymai/brepkit/commit/2be8ba0932123b841946f034ebb74fa879eff5a5))
* address outstanding PR review comments ([#94](https://github.com/andymai/brepkit/issues/94)) ([483d990](https://github.com/andymai/brepkit/commit/483d990537c5be9ec0c0138976538c5731f1ba47))
* architecture improvements — curved fillets, NURBS boolean, SoS predicates ([#114](https://github.com/andymai/brepkit/issues/114)) ([5fdcd58](https://github.com/andymai/brepkit/commit/5fdcd58be0f1809fcb2d54430fc3aae7bb073927))
* boolean robustness — multi-ray classification, coplanar handling, exact predicates ([#108](https://github.com/andymai/brepkit/issues/108)) ([82d45c8](https://github.com/andymai/brepkit/commit/82d45c81773cd0a0b232713a83c4fc111a595f31))
* brepjs compatibility fixes across geometry and operations ([#76](https://github.com/andymai/brepkit/issues/76)) ([f17f392](https://github.com/andymai/brepkit/commit/f17f3929b7182ad2a4d689c6b815d9e6225aecf2))
* **ci:** update deny.toml for cargo-deny v0.19 ([682b89f](https://github.com/andymai/brepkit/commit/682b89f50685db04090576eda00745f4219c3080))
* **ci:** use GitHub App token for release-please ([#58](https://github.com/andymai/brepkit/issues/58)) ([462d6c4](https://github.com/andymai/brepkit/commit/462d6c434721f5e4fe8150112a1d00f2e6e53d5f))
* compound extrude winding + relaxed validation for brepjs compat ([#160](https://github.com/andymai/brepkit/issues/160)) ([bfe8f91](https://github.com/andymai/brepkit/commit/bfe8f9170500d7bae84755ff88e30c73279551c4))
* compute cylinder band normal from surface point, not centroid ([#92](https://github.com/andymai/brepkit/issues/92)) ([24f52ee](https://github.com/andymai/brepkit/commit/24f52ee6703582fda742c00825d7f4ec621b48a1))
* cone classifier uses vertex radii instead of wrong apex ([c010dc3](https://github.com/andymai/brepkit/commit/c010dc3b59a42e23c1ded90ae825a5bf981664dc))
* cone nappe direction and cylinder-box test geometry ([#137](https://github.com/andymai/brepkit/issues/137)) ([7fbf774](https://github.com/andymai/brepkit/commit/7fbf774f03139dfc6fb9bb7834953f4b820234f6))
* cone parameterization, STEP face orientation, angular range ([#148](https://github.com/andymai/brepkit/issues/148)) ([1ddfed3](https://github.com/andymai/brepkit/commit/1ddfed331aad8ba5cd8e7ec9970df20275133c81))
* consolidate boolean edges and prevent fillet panic corruption ([#106](https://github.com/andymai/brepkit/issues/106)) ([7c5588a](https://github.com/andymai/brepkit/commit/7c5588a2660d938ca4a347c3114f6d146faa3f0b))
* deduplicate edges in analytic boolean for proper adjacency ([9a09ff7](https://github.com/andymai/brepkit/commit/9a09ff70bf7f94fe63c4bbb1846197c6f389b2f9))
* deep robustness — polygon clipping, Newton singularity, fat line signs, CSI ([#113](https://github.com/andymai/brepkit/issues/113)) ([2337aab](https://github.com/andymai/brepkit/commit/2337aab2e2c87e782dae02dc58f1c5632d6d8b6e))
* exclude non-code paths from release-please version bumps ([#54](https://github.com/andymai/brepkit/issues/54)) ([bac08ce](https://github.com/andymai/brepkit/commit/bac08ce3a9076ccf98a7a3ec2a0f97c2036a8970))
* fillet robustness — edge curves, rational arcs, validation, spherical blends ([#112](https://github.com/andymai/brepkit/issues/112)) ([d69391e](https://github.com/andymai/brepkit/commit/d69391efa5804c0a1fbfec7c8f344b9fc790facb))
* fillet tolerates non-manifold edges from boolean results ([#96](https://github.com/andymai/brepkit/issues/96)) ([b64caa8](https://github.com/andymai/brepkit/commit/b64caa81b93e023a3121f59a10682c6fef73ca78))
* fillet/chamfer side-face corner trimming produces closed shells ([#132](https://github.com/andymai/brepkit/issues/132)) ([14f060d](https://github.com/andymai/brepkit/commit/14f060dd4a3e1fd42a0c04c54da4d8817fa5742b))
* handle CW-wound profiles in extrude, sweep, pipe, revolve ([#184](https://github.com/andymai/brepkit/issues/184)) ([ee1f5d6](https://github.com/andymai/brepkit/commit/ee1f5d6f9ad44f07164a2fb2807cd620f3df6dd3))
* harden operation tests with volume/area assertions and fix extrude inner-wall normals ([#150](https://github.com/andymai/brepkit/issues/150)) ([c6b54b5](https://github.com/andymai/brepkit/commit/c6b54b553c257c595d651d175a407f316934b078))
* loft winding detection + wireframe edge filtering ([#182](https://github.com/andymai/brepkit/issues/182)) ([5507f55](https://github.com/andymai/brepkit/commit/5507f55012ce833d404af0b327491cbebdefd298))
* **math:** harden GCS entity snapshot and QR norm downdate ([#214](https://github.com/andymai/brepkit/issues/214)) ([afba6aa](https://github.com/andymai/brepkit/commit/afba6aa23cefcdec40271afb46ba478c8067b5dc))
* **math:** harden Newton solvers near surface singularities (poles, apex) ([#206](https://github.com/andymai/brepkit/issues/206)) ([cd6d1bb](https://github.com/andymai/brepkit/commit/cd6d1bb2a1f49e1cfdfb7c9721048f07b66045a7))
* **math:** harden Newton solvers with unified tolerance and convergence ([#215](https://github.com/andymai/brepkit/issues/215)) ([c8f6343](https://github.com/andymai/brepkit/commit/c8f634375fd57b46f098bbb6467f9aed9bfdb44a))
* **math:** scale-relative Mat4 inverse singularity threshold ([#210](https://github.com/andymai/brepkit/issues/210)) ([ae66729](https://github.com/andymai/brepkit/commit/ae66729eb09e81e5c6ccd8dca0a03939fec58a65))
* **measure:** analytic volume for sphere, cylinder, cone, torus ([#62](https://github.com/andymai/brepkit/issues/62)) ([368ec48](https://github.com/andymai/brepkit/commit/368ec4873c09285e6973d0070482781275533127))
* NURBS intersection foundation — periodic surfaces, 4D Newton, overlap detection ([#109](https://github.com/andymai/brepkit/issues/109)) ([82c3b95](https://github.com/andymai/brepkit/commit/82c3b95d3e57a7193875334dd895989e1d07ccad))
* **operations:** analytic boolean for contained curves ([#65](https://github.com/andymai/brepkit/issues/65)) ([49a7568](https://github.com/andymai/brepkit/commit/49a7568236ef8e621e2aa495e29250478eaa0e8c))
* **operations:** fix intersect(box, sphere) 3400× perf regression ([#55](https://github.com/andymai/brepkit/issues/55)) ([5fd0fcc](https://github.com/andymai/brepkit/commit/5fd0fcc119be1c6f38d1e8196503799e51428bbd))
* **operations:** robustness sprint — concave booleans, analytic area, vertex merge, healing ([#202](https://github.com/andymai/brepkit/issues/202)) ([ac5976b](https://github.com/andymai/brepkit/commit/ac5976b5b417a3d500c933988852f9e58b04fac1))
* release-please and npm publish configuration ([#52](https://github.com/andymai/brepkit/issues/52)) ([f6726f1](https://github.com/andymai/brepkit/commit/f6726f1beedbef3ab417912535aff09788146742))
* resolve boolean open-shell bugs via boundary edge refinement ([#130](https://github.com/andymai/brepkit/issues/130)) ([f7caef9](https://github.com/andymai/brepkit/commit/f7caef9bd535c4434a87e23973ed1bc279d8e913))
* shell bbox expansion + analytic volume for boolean parity ([#196](https://github.com/andymai/brepkit/issues/196)) ([65a358a](https://github.com/andymai/brepkit/commit/65a358a2f1642107fdc71ed71daf83fcb412b1e1))
* shell operation improvements, cylinder AABB, tessellation, and volume accuracy ([#188](https://github.com/andymai/brepkit/issues/188)) ([d19d224](https://github.com/andymai/brepkit/commit/d19d2248dbdc83af2967d40ea2e0cf2dbcd4f811))
* sphere topology + CDT-constrained NURBS tessellation ([#50](https://github.com/andymai/brepkit/issues/50)) ([6c9b953](https://github.com/andymai/brepkit/commit/6c9b953011d73963f244403094753d3ab19c27f4))
* sphere-cylinder intersection and tangent-touch classification ([#145](https://github.com/andymai/brepkit/issues/145)) ([b00f3b7](https://github.com/andymai/brepkit/commit/b00f3b761d08edbaee918669123096b23d7fb8e2))
* split non-manifold edges after boolean assembly ([#139](https://github.com/andymai/brepkit/issues/139)) ([5e06ef2](https://github.com/andymai/brepkit/commit/5e06ef283f1b28f3cf4f6c65cc85d1dd0b1e7779))
* Sprint 8 — SSI perf, adaptive offsets, G1 fillets, algebraic SSI ([#115](https://github.com/andymai/brepkit/issues/115)) ([20b9943](https://github.com/andymai/brepkit/commit/20b99435f5735426291dbc8145af5ececd1e40f5))
* SSI branch detection and offset self-intersection trimming ([#120](https://github.com/andymai/brepkit/issues/120)) ([e287fd0](https://github.com/andymai/brepkit/commit/e287fd08eafad9da23ebf4b8e1bf47f2a0458e88))
* tessellation correctness — concave holes, analytic u_range, CDT, PCurves ([#110](https://github.com/andymai/brepkit/issues/110)) ([5ecd91e](https://github.com/andymai/brepkit/commit/5ecd91e2a22a33635abf40d1a64dc2c912866806))
* tessellation double-flip, validation false positives, torus topology ([#127](https://github.com/andymai/brepkit/issues/127)) ([4be7cff](https://github.com/andymai/brepkit/commit/4be7cff3f930044d9a444ff2a39594cb5f926fc4))
* Tier 1 critical fixes — SSI domains, STEP I/O, extrude surfaces ([#104](https://github.com/andymai/brepkit/issues/104)) ([14069fd](https://github.com/andymai/brepkit/commit/14069fdd69cff3d272c8fb68abc24dd0ffe6f911))
* use simple release type for cargo workspace compatibility ([#56](https://github.com/andymai/brepkit/issues/56)) ([3672800](https://github.com/andymai/brepkit/commit/3672800f5e9b61ee28acbc2566e241d9af31fd42))
* **validate:** support genus-1+ solids in Euler characteristic check ([ae7b51b](https://github.com/andymai/brepkit/commit/ae7b51b26820f6352427c6432b80dfd64c851d21))
* **validate:** support genus-1+ solids in Euler characteristic check ([897c312](https://github.com/andymai/brepkit/commit/897c312024b3f2fde0fd0d4cd24b61b5936b9361))
* **wasm:** align edge curve types, fix section, add wire ops ([#71](https://github.com/andymai/brepkit/issues/71)) ([3186285](https://github.com/andymai/brepkit/commit/3186285c8ec880387350894d35f248554e545371))
* **wasm:** face domain queries use actual wire bounds for cylinder/cone ([#26](https://github.com/andymai/brepkit/issues/26)) ([a9e696c](https://github.com/andymai/brepkit/commit/a9e696c137ad4589bd8866c8c8b8ea9649fbd0d4))
* **wasm:** use npm-expected repository URL format in Cargo.toml ([#51](https://github.com/andymai/brepkit/issues/51)) ([97ea812](https://github.com/andymai/brepkit/commit/97ea812893b0a0fadd6d388a04f3d6a48203eeb3))


### Performance

* 10x faster tessellation for cylinder/cone faces ([#180](https://github.com/andymai/brepkit/issues/180)) ([3e9b792](https://github.com/andymai/brepkit/commit/3e9b79252cdc15aa7fb2c8c906ba1844c6bf5d63))
* AABB pre-filter + analytic classifier early exit (2.3x fuse) ([#181](https://github.com/andymai/brepkit/issues/181)) ([67b0105](https://github.com/andymai/brepkit/commit/67b010560d50c27a57be7edba9d357ef9183ff97))
* AABB spatial filtering + compound_cut for batch boolean operations ([#168](https://github.com/andymai/brepkit/issues/168)) ([f4fe924](https://github.com/andymai/brepkit/commit/f4fe924f0c0628b6f5dad9db7977fe0df3b2afd7))
* AABB spatial filtering + compound_cut for batch boolean operations ([#170](https://github.com/andymai/brepkit/issues/170)) ([88bbdd6](https://github.com/andymai/brepkit/commit/88bbdd605d97da405e6dbba1dbbe88379ac615b0))
* algorithmic optimizations for booleans, CDT, and tessellation ([#102](https://github.com/andymai/brepkit/issues/102)) ([a7383e8](https://github.com/andymai/brepkit/commit/a7383e82b3553c989e0c4c1fef118b10d36a031c))
* boolean engine optimizations - inline AABB, pre-allocate, reduce curve samples ([#167](https://github.com/andymai/brepkit/issues/167)) ([526ccb7](https://github.com/andymai/brepkit/commit/526ccb7bc2aa0ec8a94fc1ee8c8ddc64cceb8e69))
* BVH buffer reuse, HashMap pre-sizing, shared-boundary fuse ([#176](https://github.com/andymai/brepkit/issues/176)) ([648d3da](https://github.com/andymai/brepkit/commit/648d3da6d6726742237bd02e8ea4597568061fa8))
* CDT batch split_face for compound_cut (10-50x honeycomb) ([#177](https://github.com/andymai/brepkit/issues/177)) ([cd24361](https://github.com/andymai/brepkit/commit/cd2436124fddafac45233a43e7a876ad1194fade))
* compound_cut raycast + ConvexPolyhedron classifier (8.4x honeycomb) ([#174](https://github.com/andymai/brepkit/issues/174)) ([bab38dd](https://github.com/andymai/brepkit/commit/bab38dd560cef5e889c0f469abcb25f0d181fe30))
* fix algorithmic bottlenecks — test suite 370s → 9s ([#125](https://github.com/andymai/brepkit/issues/125)) ([27ae79f](https://github.com/andymai/brepkit/commit/27ae79f2eb9ac5bec2d36f36bdce85ecd04bc774))
* fix intersect(box,sphere) benchmark panic ([#45](https://github.com/andymai/brepkit/issues/45)) ([787e016](https://github.com/andymai/brepkit/commit/787e01627f54078134e34b7b64c70fa6a3b46da7))
* hash grid + precomputed positions in refine_boundary_edges ([#178](https://github.com/andymai/brepkit/issues/178)) ([56da834](https://github.com/andymai/brepkit/commit/56da834bd0cf6f3c9cf7ed6dc93cc80cdb152440))
* preserve analytic surfaces through sequential booleans ([#98](https://github.com/andymai/brepkit/issues/98)) ([7923932](https://github.com/andymai/brepkit/commit/7923932149a29acd58536cdd82000d35dd0c8d08))
* reduce cylinder/cone tessellation by 10-160x ([#172](https://github.com/andymai/brepkit/issues/172)) ([0278b02](https://github.com/andymai/brepkit/commit/0278b028471045c02974bbdc297b36efceacb799))

## [1.3.3](https://github.com/andymai/brepkit/compare/v1.3.2...v1.3.3) (2026-03-14)


### Bug Fixes

* **math:** harden GCS entity snapshot and QR norm downdate ([#214](https://github.com/andymai/brepkit/issues/214)) ([afba6aa](https://github.com/andymai/brepkit/commit/afba6aa23cefcdec40271afb46ba478c8067b5dc))
* **math:** harden Newton solvers with unified tolerance and convergence ([#215](https://github.com/andymai/brepkit/issues/215)) ([c8f6343](https://github.com/andymai/brepkit/commit/c8f634375fd57b46f098bbb6467f9aed9bfdb44a))

## [1.3.2](https://github.com/andymai/brepkit/compare/v1.3.1...v1.3.2) (2026-03-14)


### Bug Fixes

* **math:** scale-relative Mat4 inverse singularity threshold ([#210](https://github.com/andymai/brepkit/issues/210)) ([ae66729](https://github.com/andymai/brepkit/commit/ae66729eb09e81e5c6ccd8dca0a03939fec58a65))

## [1.3.1](https://github.com/andymai/brepkit/compare/v1.3.0...v1.3.1) (2026-03-14)


### Bug Fixes

* **math:** harden Newton solvers near surface singularities (poles, apex) ([#206](https://github.com/andymai/brepkit/issues/206)) ([cd6d1bb](https://github.com/andymai/brepkit/commit/cd6d1bb2a1f49e1cfdfb7c9721048f07b66045a7))

## [1.3.0](https://github.com/andymai/brepkit/compare/v1.2.0...v1.3.0) (2026-03-13)


### Features

* **operations:** fillet radius validation against analytic face curvature ([#24](https://github.com/andymai/brepkit/issues/24)) ([#203](https://github.com/andymai/brepkit/issues/203)) ([ce0bf5a](https://github.com/andymai/brepkit/commit/ce0bf5ad27605aab79955cc1a7f6786249e46d66))


### Bug Fixes

* **operations:** robustness sprint — concave booleans, analytic area, vertex merge, healing ([#202](https://github.com/andymai/brepkit/issues/202)) ([ac5976b](https://github.com/andymai/brepkit/commit/ac5976b5b417a3d500c933988852f9e58b04fac1))

## [1.2.0](https://github.com/andymai/brepkit/compare/v1.1.0...v1.2.0) (2026-03-13)


### Features

* analytic ray-surface classify (Phase 4A) ([#200](https://github.com/andymai/brepkit/issues/200)) ([2f82ada](https://github.com/andymai/brepkit/commit/2f82ada334a0600380db5f87c080afbee1a523d8))
* **wasm:** add liftCurve2dToPlane binding ([#197](https://github.com/andymai/brepkit/issues/197)) ([7f2320c](https://github.com/andymai/brepkit/commit/7f2320c4ae3ad20aa83a616e2bf675060f9bc493))

## [1.1.0](https://github.com/andymai/brepkit/compare/v1.0.9...v1.1.0) (2026-03-13)


### Features

* **wasm:** add makeTangentArc3d binding ([#198](https://github.com/andymai/brepkit/issues/198)) ([766f54e](https://github.com/andymai/brepkit/commit/766f54e86e8ba3a23e97f96edb33e686c58c6c0a))


### Bug Fixes

* shell bbox expansion + analytic volume for boolean parity ([#196](https://github.com/andymai/brepkit/issues/196)) ([65a358a](https://github.com/andymai/brepkit/commit/65a358a2f1642107fdc71ed71daf83fcb412b1e1))

## [1.0.9](https://github.com/andymai/brepkit/compare/v1.0.8...v1.0.9) (2026-03-13)


### Performance

* AABB pre-filter + analytic classifier early exit (2.3x fuse) ([#181](https://github.com/andymai/brepkit/issues/181)) ([67b0105](https://github.com/andymai/brepkit/commit/67b010560d50c27a57be7edba9d357ef9183ff97))

## [1.0.8](https://github.com/andymai/brepkit/compare/v1.0.7...v1.0.8) (2026-03-12)


### Bug Fixes

* shell operation improvements, cylinder AABB, tessellation, and volume accuracy ([#188](https://github.com/andymai/brepkit/issues/188)) ([d19d224](https://github.com/andymai/brepkit/commit/d19d2248dbdc83af2967d40ea2e0cf2dbcd4f811))

## [1.0.7](https://github.com/andymai/brepkit/compare/v1.0.6...v1.0.7) (2026-03-11)


### Bug Fixes

* handle CW-wound profiles in extrude, sweep, pipe, revolve ([#184](https://github.com/andymai/brepkit/issues/184)) ([ee1f5d6](https://github.com/andymai/brepkit/commit/ee1f5d6f9ad44f07164a2fb2807cd620f3df6dd3))

## [1.0.6](https://github.com/andymai/brepkit/compare/v1.0.5...v1.0.6) (2026-03-11)


### Bug Fixes

* loft winding detection + wireframe edge filtering ([#182](https://github.com/andymai/brepkit/issues/182)) ([5507f55](https://github.com/andymai/brepkit/commit/5507f55012ce833d404af0b327491cbebdefd298))


### Performance

* 10x faster tessellation for cylinder/cone faces ([#180](https://github.com/andymai/brepkit/issues/180)) ([3e9b792](https://github.com/andymai/brepkit/commit/3e9b79252cdc15aa7fb2c8c906ba1844c6bf5d63))

## [1.0.5](https://github.com/andymai/brepkit/compare/v1.0.4...v1.0.5) (2026-03-11)


### Performance

* BVH buffer reuse, HashMap pre-sizing, shared-boundary fuse ([#176](https://github.com/andymai/brepkit/issues/176)) ([648d3da](https://github.com/andymai/brepkit/commit/648d3da6d6726742237bd02e8ea4597568061fa8))
* CDT batch split_face for compound_cut (10-50x honeycomb) ([#177](https://github.com/andymai/brepkit/issues/177)) ([cd24361](https://github.com/andymai/brepkit/commit/cd2436124fddafac45233a43e7a876ad1194fade))
* hash grid + precomputed positions in refine_boundary_edges ([#178](https://github.com/andymai/brepkit/issues/178)) ([56da834](https://github.com/andymai/brepkit/commit/56da834bd0cf6f3c9cf7ed6dc93cc80cdb152440))

## [1.0.4](https://github.com/andymai/brepkit/compare/v1.0.3...v1.0.4) (2026-03-11)


### Performance

* compound_cut raycast + ConvexPolyhedron classifier (8.4x honeycomb) ([#174](https://github.com/andymai/brepkit/issues/174)) ([bab38dd](https://github.com/andymai/brepkit/commit/bab38dd560cef5e889c0f469abcb25f0d181fe30))

## [1.0.3](https://github.com/andymai/brepkit/compare/v1.0.2...v1.0.3) (2026-03-11)


### Performance

* reduce cylinder/cone tessellation by 10-160x ([#172](https://github.com/andymai/brepkit/issues/172)) ([0278b02](https://github.com/andymai/brepkit/commit/0278b028471045c02974bbdc297b36efceacb799))

## [1.0.2](https://github.com/andymai/brepkit/compare/v1.0.1...v1.0.2) (2026-03-11)


### Performance

* AABB spatial filtering + compound_cut for batch boolean operations ([#170](https://github.com/andymai/brepkit/issues/170)) ([88bbdd6](https://github.com/andymai/brepkit/commit/88bbdd605d97da405e6dbba1dbbe88379ac615b0))

## [1.0.1](https://github.com/andymai/brepkit/compare/v1.0.0...v1.0.1) (2026-03-11)


### Performance

* AABB spatial filtering + compound_cut for batch boolean operations ([#168](https://github.com/andymai/brepkit/issues/168)) ([f4fe924](https://github.com/andymai/brepkit/commit/f4fe924f0c0628b6f5dad9db7977fe0df3b2afd7))
* boolean engine optimizations - inline AABB, pre-allocate, reduce curve samples ([#167](https://github.com/andymai/brepkit/issues/167)) ([526ccb7](https://github.com/andymai/brepkit/commit/526ccb7bc2aa0ec8a94fc1ee8c8ddc64cceb8e69))

## [1.0.0](https://github.com/andymai/brepkit/compare/v0.11.0...v1.0.0) (2026-03-10)


### ⚠ BREAKING CHANGES

* **operations:** makeBox now extends from (0,0,0) to (dx,dy,dz) instead of being centered at origin (-dx/2 to +dx/2).

### Features

* add checkpoint/restore for topology snapshots ([#153](https://github.com/andymai/brepkit/issues/153)) ([3fab83d](https://github.com/andymai/brepkit/commit/3fab83d607a5330cbbca6d69bcdd807cca6ed550))
* add Phase 1 foundation for OCCT feature parity ([41aca1d](https://github.com/andymai/brepkit/commit/41aca1df884e4940ab1b64cbfc20dc7142a1f69f))
* add production GCS (Geometric Constraint Solver) ([#154](https://github.com/andymai/brepkit/issues/154)) ([9a48cb9](https://github.com/andymai/brepkit/commit/9a48cb943c460e8a6c65debc7cfc4dd9c483a8d4))
* add relative tolerance for scale-aware comparisons ([#122](https://github.com/andymai/brepkit/issues/122)) ([6c748cc](https://github.com/andymai/brepkit/commit/6c748cc48cab5a3542793c24c97afb7a59b31e38))
* analytic sphere boolean with O(1) classification ([#89](https://github.com/andymai/brepkit/issues/89)) ([327d0f2](https://github.com/andymai/brepkit/commit/327d0f25227e6464ff086be236d1e253feb71d8a))
* **bench:** add unified brepkit vs OCCT benchmark comparison ([fc436ac](https://github.com/andymai/brepkit/commit/fc436acf85578059db61ffdbeec30efc89313fa6))
* **boolean:** enable analytic-analytic surface intersection in booleans ([#28](https://github.com/andymai/brepkit/issues/28)) ([c320111](https://github.com/andymai/brepkit/commit/c3201112d486e7c5d2d9b3567c05fe3fa4cbb27f))
* **boolean:** mixed-surface solid assembly (FaceSpec + assemble_solid_mixed) ([#19](https://github.com/andymai/brepkit/issues/19)) ([405236f](https://github.com/andymai/brepkit/commit/405236f2e119437c7ad1eef235d8259eb462ea48))
* **boolean:** P2.1 boolean reliability campaign ([#42](https://github.com/andymai/brepkit/issues/42)) ([6f6afb8](https://github.com/andymai/brepkit/commit/6f6afb81c75f0c565666c7aa0401e4d7fc3cda31))
* **chamfer,draft:** support solids with non-planar faces ([#24](https://github.com/andymai/brepkit/issues/24)) ([24e5bf1](https://github.com/andymai/brepkit/commit/24e5bf1f42f47168f372aba0b4b463756dcc94a2))
* cylinder-cylinder SSI + STEP reader for analytic surfaces ([#29](https://github.com/andymai/brepkit/issues/29)) ([f9e72d8](https://github.com/andymai/brepkit/commit/f9e72d81700edfdc52d79132411f750956097126))
* **cylinder:** STEP export, face-bounded tessellation, point projection ([#25](https://github.com/andymai/brepkit/issues/25)) ([7e55274](https://github.com/andymai/brepkit/commit/7e55274e1df95e0ff9b6ad5c77a4155ba1e61202))
* **extrude:** propagate inner wires (holes) through extrusion ([16e9fa5](https://github.com/andymai/brepkit/commit/16e9fa5ca49385787f5c199241c81796a1e60575))
* **extrude:** propagate inner wires through extrusion ([f456f55](https://github.com/andymai/brepkit/commit/f456f550da8cdc901e9f6f774067c9c6ca46e6b1))
* **extrude:** support NURBS profile faces with exact surface translation ([#18](https://github.com/andymai/brepkit/issues/18)) ([6f9afe0](https://github.com/andymai/brepkit/commit/6f9afe0d0ba8981d73b5dcdf8eed72f45b76f011))
* **fillet:** add vertex blend patches at 3-edge corners ([#43](https://github.com/andymai/brepkit/issues/43)) ([02abf23](https://github.com/andymai/brepkit/commit/02abf23240f41c253c94826c194e330171911bb1))
* **fillet:** rolling-ball fillet with G1-continuous NURBS blend surfaces ([#11](https://github.com/andymai/brepkit/issues/11)) ([098966c](https://github.com/andymai/brepkit/commit/098966cd868d203b1131ea33897da9c198339e70))
* **fillet:** true variable-radius canal surface generation ([#30](https://github.com/andymai/brepkit/issues/30)) ([77ed278](https://github.com/andymai/brepkit/commit/77ed278daa6783c540a121e3e632d5849befec9a))
* **heal,validate:** P2.4 healing & validation hardening ([#44](https://github.com/andymai/brepkit/issues/44)) ([72a9dbd](https://github.com/andymai/brepkit/commit/72a9dbd1078fe3b205fc234edf8c3299e543248b))
* **heal:** comprehensive shape healing with wire gap closure and face cleanup ([#12](https://github.com/andymai/brepkit/issues/12)) ([a1b8e01](https://github.com/andymai/brepkit/commit/a1b8e01a63de1104be7c9980fce326828051e9ba))
* implement Phase 1 roadmap items (P1.1, P1.3, P1.4, P1.6) ([#40](https://github.com/andymai/brepkit/issues/40)) ([4d14169](https://github.com/andymai/brepkit/commit/4d14169a05db7e70d886d0d05ea8e3195906d0a5))
* initialize brepkit workspace ([e516477](https://github.com/andymai/brepkit/commit/e516477b9823748262e681c4679cbc72a9b2ff73))
* **io,wasm:** add STL mesh import and WASM bindings for IO ([347fb69](https://github.com/andymai/brepkit/commit/347fb6901aa49dbfcef7de2b77552367eacc6ca5))
* **io,wasm:** implement 3MF export with tessellation pipeline ([0557961](https://github.com/andymai/brepkit/commit/0557961288ee4451e813c7b5a139e612311ed826))
* **io:** add glTF 2.0 binary (.glb) writer ([e292970](https://github.com/andymai/brepkit/commit/e292970411a5c095f21138065121d4870aa4e501))
* **io:** add glTF binary (.glb) reader ([e1c029e](https://github.com/andymai/brepkit/commit/e1c029ec717b430bbbaf0d757dfa51e3740c87ed))
* **io:** add IGES reader for B-Rep geometry import ([d6de44e](https://github.com/andymai/brepkit/commit/d6de44e9f49a222600abd45ceaafbee922589540))
* **io:** add IGES writer for B-Rep geometry export ([34d86c2](https://github.com/andymai/brepkit/commit/34d86c2594cdc8a40e36a36d897c087a5282e862))
* **io:** add OBJ (Wavefront) reader and writer ([f944629](https://github.com/andymai/brepkit/commit/f944629745d5a47ba81b8d773163374c22ebca9c))
* **io:** add PLY reader and writer (ASCII + binary) ([4c96f6a](https://github.com/andymai/brepkit/commit/4c96f6aa85a92e97a608badc1291bc4b858e9bfa))
* **io:** add STL export support (binary and ASCII) ([194324e](https://github.com/andymai/brepkit/commit/194324e859511408d543750ccf4423f7e43b2145))
* **io:** implement STEP reader (AP203 basic) ([1ffbe31](https://github.com/andymai/brepkit/commit/1ffbe31fccfc96e4993062f394a49201f55a4247))
* **io:** implement STL reader, 3MF reader, and STEP writer ([d4e3834](https://github.com/andymai/brepkit/commit/d4e3834449eb96c10671675c9995fd7777e176f0))
* **io:** STEP NURBS import + edge curve dispatch + adaptive analytic SSI ([c7c4fd5](https://github.com/andymai/brepkit/commit/c7c4fd5aa017c249d4a2c62713f868ba80c94e2e))
* **io:** STEP reader for NURBS surfaces, curves + edge geometry dispatch ([b3f90b8](https://github.com/andymai/brepkit/commit/b3f90b8c1803ebe9def7784f121e7a4b9074e825))
* **loft:** smooth NURBS surface loft through multiple profiles ([#14](https://github.com/andymai/brepkit/issues/14)) ([c698b82](https://github.com/andymai/brepkit/commit/c698b82d127e9a70c6777a65e872cdc91fc5e2c5))
* **math:** add analytic curve types (Line3D, Circle3D, Ellipse3D) ([804ecdf](https://github.com/andymai/brepkit/commit/804ecdf2efcb88fae528d714b9e11526a2261951))
* **math:** add NURBS curve arc length, curvature, and domain queries ([d687085](https://github.com/andymai/brepkit/commit/d687085e930d206f4d34c5f5842e4c1d1538df95))
* **math:** add NURBS curve fitting (interpolation and approximation) ([9ea6eb7](https://github.com/andymai/brepkit/commit/9ea6eb7ed69b2c00519652fdeaaebd904a115b29))
* **math:** add NURBS surface fitting from point grid ([2013f37](https://github.com/andymai/brepkit/commit/2013f37adcaef0e7e2accf538cf4bcb11a17d014))
* **math:** add NURBS-NURBS surface intersection ([dc9129a](https://github.com/andymai/brepkit/commit/dc9129aebe2632e7d940bd68b75d22b2f4b551f1))
* **math:** add point projection onto NURBS curves and surfaces ([5d32edb](https://github.com/andymai/brepkit/commit/5d32edbb495cfdd61560c303e68689a295ab7255))
* **math:** add surface-surface and line-surface intersection ([4abc4ff](https://github.com/andymai/brepkit/commit/4abc4ff7e1142465ca30226ca25dfe1944427c69))
* **math:** analytical cone/torus point projection + remove grid search fallback ([f520654](https://github.com/andymai/brepkit/commit/f5206549101a3aae42bc7b5c7b51994c35845d3b))
* **math:** analytical cone/torus projection, ~1000x faster SSI marching ([4686b52](https://github.com/andymai/brepkit/commit/4686b5266bc48e350a93a8602ab0c8930f4206ce))
* **math:** implement full brepkit-math foundation ([7accbc4](https://github.com/andymai/brepkit/commit/7accbc477c71cce0f75a77f8a94cf136e60cbe4e))
* **math:** second-order curvature analysis for SSI tangential intersections ([#21](https://github.com/andymai/brepkit/issues/21)) ([b7b7a7a](https://github.com/andymai/brepkit/commit/b7b7a7a655097493d2bd3e9bb94fcc501f519465))
* **nurbs_boolean:** CDT-based face splitting replaces polygon clipping ([#31](https://github.com/andymai/brepkit/issues/31)) ([5f8c937](https://github.com/andymai/brepkit/commit/5f8c937b01c9fa7bd4623ec772692ae394f19dda))
* **nurbs_boolean:** correct CDT region extraction + adaptive SSI marching ([a9517d2](https://github.com/andymai/brepkit/commit/a9517d251895a12f5999328ddfd41ed12aa6fa3d))
* **nurbs_boolean:** correct CDT region extraction + adaptive SSI marching ([d8cbc89](https://github.com/andymai/brepkit/commit/d8cbc891bc1f0568781798e5fe52e0c6c4a7481e))
* **offset_face:** exact analytic surface offset for Cylinder/Cone/Sphere/Torus ([#17](https://github.com/andymai/brepkit/issues/17)) ([28c9044](https://github.com/andymai/brepkit/commit/28c9044c436b8346eb0d9fe8f938d47ff59649f3))
* **offset:** proper 3-plane intersection offset with volume validation ([#16](https://github.com/andymai/brepkit/issues/16)) ([aa77d3a](https://github.com/andymai/brepkit/commit/aa77d3a3bb25251d2426f95aba828e4b15013b64))
* **operations,wasm:** add edge/wire/face length measurement ([f858e83](https://github.com/andymai/brepkit/commit/f858e8336a13a8a25984cde9200eda3c0f540c84))
* **operations,wasm:** implement chamfer and expose boolean bindings ([469e437](https://github.com/andymai/brepkit/commit/469e4371e4793359c7cfffc082cc7d3e21c64b3b))
* **operations,wasm:** implement revolve operation with NURBS tessellation ([a34bb1c](https://github.com/andymai/brepkit/commit/a34bb1c5ffc1776207390a505132f03b03c87d67))
* **operations,wasm:** implement sweep operation along NURBS paths ([f5c9417](https://github.com/andymai/brepkit/commit/f5c9417fec5a94006cdd340b25ebe8b2659d4642))
* **operations:** add 2D constraint solver for sketch mode ([2212d55](https://github.com/andymai/brepkit/commit/2212d554522a65731584280d63b36e9875fcb76f))
* **operations:** add advanced pipe sweep with scaling and contact modes ([0bef92e](https://github.com/andymai/brepkit/commit/0bef92ea037a97ec1def9a65f19cb338f44587e5))
* **operations:** add assembly management with positioned components ([969fc83](https://github.com/andymai/brepkit/commit/969fc832f10600554433a4c2acaa0c695197096a))
* **operations:** add compound operations (explode, fuse_all, bbox) ([04558ec](https://github.com/andymai/brepkit/commit/04558ec0a7e4c25b7466760f8565ebd2d5d901b7))
* **operations:** add defeaturing (feature removal for simulation) ([7120d34](https://github.com/andymai/brepkit/commit/7120d342c5dcd19f7a86c082f91aa5ae33458f74))
* **operations:** add distance measurement (point-to-solid, solid-to-solid) ([ac8af03](https://github.com/andymai/brepkit/commit/ac8af033d302ad0e8cc93c91bcf4dec17874d619))
* **operations:** add draft angle operation for mold taper ([f35759a](https://github.com/andymai/brepkit/commit/f35759a19b66e920241d9bbea40e2de33dd9bdb7))
* **operations:** add evolution tracking for boolean operations ([#4](https://github.com/andymai/brepkit/issues/4)) ([3c2ced9](https://github.com/andymai/brepkit/commit/3c2ced9e59ebc80bff4e275b28e159041a66d7e3))
* **operations:** add exact NURBS boolean foundation with SSI + pcurves ([719a966](https://github.com/andymai/brepkit/commit/719a9669fcae9949dbd280e1051b5c24459f401b))
* **operations:** add face offset operation; update IO module exports ([8e4c26c](https://github.com/andymai/brepkit/commit/8e4c26cd85f0cc1e404fc3176583fdd25475d9c7))
* **operations:** add face thicken; fix review issues ([1fc7f52](https://github.com/andymai/brepkit/commit/1fc7f5295bc539587c9385d52f5fee04fe7dc115))
* **operations:** add feature recognition for B-Rep solids ([4a7dc2f](https://github.com/andymai/brepkit/commit/4a7dc2fb70c126e3a7a9223e9f7758d470b38320))
* **operations:** add helical sweep for thread/spring geometry ([258e5dd](https://github.com/andymai/brepkit/commit/258e5dd23bb71b031706053fa017f06e565e55a1))
* **operations:** add linear and circular pattern operations ([c8c5e0c](https://github.com/andymai/brepkit/commit/c8c5e0c96a4f9eca74b8308f15e3b5730d70a95a))
* **operations:** add pipe sweep with optional scaling guide ([273efed](https://github.com/andymai/brepkit/commit/273efed9109dae555f287e8c012522dcd1f12bf7))
* **operations:** add point-in-solid classification ([ef08826](https://github.com/andymai/brepkit/commit/ef08826ff83f9e69d026894cdf8d4cfe0a470a4b))
* **operations:** add primitives, section, and loft operations ([28a5918](https://github.com/andymai/brepkit/commit/28a591873dd69267b2e1dcf0472326411d1cb7f1))
* **operations:** add solid copy and mirror operations ([5164c1b](https://github.com/andymai/brepkit/commit/5164c1b862bfbc7c3a80e0dcf9d0838355e3c452))
* **operations:** add solid offset and Coons patch face filling ([5180f7e](https://github.com/andymai/brepkit/commit/5180f7e0b1e31a399e903d040bd04120cdee137c))
* **operations:** add solid split operation (cut by plane) ([31ece14](https://github.com/andymai/brepkit/commit/31ece1491122ca186a2149ca05c2b93844b3de7b))
* **operations:** add solid validation and vertex healing ([ab0c5ca](https://github.com/andymai/brepkit/commit/ab0c5cab192affddb9bab444fd12c89598bb8e9e))
* **operations:** add topology sewing (merge loose faces into shells) ([ae2e178](https://github.com/andymai/brepkit/commit/ae2e178dc06758dc1e908159a5f3c547316ce36c))
* **operations:** add variable-radius fillet with radius laws ([3a723ce](https://github.com/andymai/brepkit/commit/3a723ce4676c01f21bf777c0c1e7423c5c559c1d))
* **operations:** add wire offset (2D parallel curves) ([1875c1b](https://github.com/andymai/brepkit/commit/1875c1b79de4db6c6c926861c66b5e6d56c312cb))
* **operations:** enable boolean operations on NURBS solids ([fff5e09](https://github.com/andymai/brepkit/commit/fff5e09e477678e075a812f46e17cfc95481f21f))
* **operations:** exact analytic booleans preserving surface types ([e9e4a40](https://github.com/andymai/brepkit/commit/e9e4a40eeabb5f997455079212b186d61fe42705))
* **operations:** exact analytic booleans preserving surface types ([b110646](https://github.com/andymai/brepkit/commit/b11064666fcdf2fbc81aecdb2e563d27de1acafe))
* **operations:** expand shape healing pipeline ([443b7c9](https://github.com/andymai/brepkit/commit/443b7c93960f4b75ae9f44311c5ab806c7c0b133))
* **operations:** extend section operation to support NURBS faces ([091154f](https://github.com/andymai/brepkit/commit/091154f31aae1595702d431578279c96f1bc9f7f))
* **operations:** implement boolean operations for planar faces ([12371bc](https://github.com/andymai/brepkit/commit/12371bc2a5189ed5129e1842cf022620aaf87a94))
* **operations:** implement NURBS face splitting along trim curves ([d5ac8cd](https://github.com/andymai/brepkit/commit/d5ac8cd4e6b934c8f45f2cbebdc023ee00afaa89))
* **operations:** implement shell/offset and real fillet operations ([68e41fc](https://github.com/andymai/brepkit/commit/68e41fc6cc6f36c646ded2aa16e2afe9705c4163))
* **operations:** place makeBox corner at origin for OCCT compat ([#2](https://github.com/andymai/brepkit/issues/2)) ([da6e5c1](https://github.com/andymai/brepkit/commit/da6e5c1850fb7c516f741722aa0cc6f45a0b4b72))
* **operations:** replace fan triangulation with ear-clipping ([d122657](https://github.com/andymai/brepkit/commit/d122657f7af9972b4c7fe909aac8d2659d9fd9f3))
* **operations:** support closed-path sweep ([#68](https://github.com/andymai/brepkit/issues/68)) ([b965c60](https://github.com/andymai/brepkit/commit/b965c60f72135df4ff0ce6e76b270e83f52a8549))
* performance optimizations — packed mesh transfer, fused copy+transform, analytic boolean fast path ([fd1ff7b](https://github.com/andymai/brepkit/commit/fd1ff7b554e1f48da0d97ea486630bbdb7fafe4f))
* **primitives:** share topological edges between lateral and cap faces ([#10](https://github.com/andymai/brepkit/issues/10)) ([0028667](https://github.com/andymai/brepkit/commit/002866752a621e957215ba4ea8cfd6041ec50e58))
* **revolve,tessellate:** inner wire propagation + curvature-adaptive analytic tessellation ([13de843](https://github.com/andymai/brepkit/commit/13de8434098edc2609cc99b92abc9f1068392b99))
* **revolve,tessellate:** inner wire propagation + curvature-adaptive tessellation ([806c4ad](https://github.com/andymai/brepkit/commit/806c4addeb407625e27d0271c6a9d0e94db826f7))
* **shell_op:** support non-planar faces via offset_face + FaceSpec ([#22](https://github.com/andymai/brepkit/issues/22)) ([bf5eb6f](https://github.com/andymai/brepkit/commit/bf5eb6f2dab6f686d7924799ecff0ab9d832aa5e))
* **split:** preserve non-planar faces when splitting solids ([#23](https://github.com/andymai/brepkit/issues/23)) ([4a30fc0](https://github.com/andymai/brepkit/commit/4a30fc09fc3d1ff2fd476db65b31266e9d424610))
* **sweep,pipe:** propagate inner wires through all sweep variants ([2bffed0](https://github.com/andymai/brepkit/commit/2bffed0eeef26ad2a4eb04eb947ff5dd68f5c99c))
* **sweep,pipe:** propagate inner wires through all sweep variants ([2df9cea](https://github.com/andymai/brepkit/commit/2df9cea82c67e3696fc036fb64c36b6babaec039))
* **sweep,wasm:** smooth NURBS sweep + WASM bindings for loftSmooth/sweepSmooth ([#15](https://github.com/andymai/brepkit/issues/15)) ([9741de3](https://github.com/andymai/brepkit/commit/9741de3023b12c1a5075fc373aa0672e4f50d8a6))
* **tessellate:** curvature-adaptive NURBS subdivision with sag + edge metrics ([#13](https://github.com/andymai/brepkit/issues/13)) ([b6fe516](https://github.com/andymai/brepkit/commit/b6fe516136d5d2e435bb8ffe954bdaf02579199f))
* **tessellate:** watertight solid tessellation with shared edge vertices ([#9](https://github.com/andymai/brepkit/issues/9)) ([25e2a17](https://github.com/andymai/brepkit/commit/25e2a176978b0f3fc8c50c6713b39a18ad244859))
* **thicken:** support NURBS and analytic surface faces ([#20](https://github.com/andymai/brepkit/issues/20)) ([56a4c07](https://github.com/andymai/brepkit/commit/56a4c0743d171e684695850f31547119efc6a639))
* **topology,operations:** add Topology context and implement first operations ([b60818d](https://github.com/andymai/brepkit/commit/b60818df95e77d3ea67d6f7a0a16fe2b9059c7df))
* **topology:** add builder utilities for edges, wires, and faces ([d7fc297](https://github.com/andymai/brepkit/commit/d7fc297123cb067a8ef467fc1ed68367291bb353))
* **topology:** add CompSolid entity type ([f8c8847](https://github.com/andymai/brepkit/commit/f8c88476e7f9d19a9def0326ce3845bdd26ce16d))
* **topology:** add explorer/query API; fix section threshold bug ([e0d145d](https://github.com/andymai/brepkit/commit/e0d145daabfe9fc290a5da0180e2542da198e226))
* **wasm:** add BrepKernel WASM bindings for JS API ([b399c02](https://github.com/andymai/brepkit/commit/b399c027662b02c05751abb870b4d95df917e3c1))
* **wasm:** add distance, sewing WASM bindings ([4f6ba5f](https://github.com/andymai/brepkit/commit/4f6ba5f471977fa113edfed3a393541d756e9a41))
* **wasm:** add semantic APIs for shape orientation and reversal ([#5](https://github.com/andymai/brepkit/issues/5)) ([d6561da](https://github.com/andymai/brepkit/commit/d6561dad4c6c95fc2db136f2815fba0379a30895))
* **wasm:** add split, draft, and pipe WASM bindings ([7a36e1b](https://github.com/andymai/brepkit/commit/7a36e1b986c5675ca3d3666d07c66b311fb40341))
* **wasm:** add STL export, copy, mirror, and pattern bindings ([7c1e43d](https://github.com/andymai/brepkit/commit/7c1e43df4bdaeb38d997f7ab9ef6dbe6fdb88442))
* **wasm:** add topology query bindings; fix review issues ([d05f03e](https://github.com/andymai/brepkit/commit/d05f03e3bb66bc7397784b01391a1b76eaa0fcdd))
* **wasm:** expose primitives, section, loft, shell, chamfer, fillet bindings ([51101f5](https://github.com/andymai/brepkit/commit/51101f5b2330055e314ac76dee4a940562659b2f))
* **wasm:** feature-gate IO for core-only bundle under 400KB ([#46](https://github.com/andymai/brepkit/issues/46)) ([b3d72eb](https://github.com/andymai/brepkit/commit/b3d72ebda3fb0ab7cd47e45fbefa394b57f6f76e))
* **wasm:** topology traversal exports for compounds, shells, wires ([#1](https://github.com/andymai/brepkit/issues/1)) ([ed38d5d](https://github.com/andymai/brepkit/commit/ed38d5d1955fd936c9cded9f03cc7596461fa4b5))
* xtask WASM build pipeline with validation and smoke test ([#81](https://github.com/andymai/brepkit/issues/81)) ([9595615](https://github.com/andymai/brepkit/commit/95956155fd14f3200c9b230a9fa2ef7bbe970ba6))


### Bug Fixes

* add Cone classifier and fix false coplanar detection ([#140](https://github.com/andymai/brepkit/issues/140)) ([4755334](https://github.com/andymai/brepkit/commit/4755334c2c1d77295fc70a24ded545130e5e1de0))
* add Newton correction to SSI marching method ([#143](https://github.com/andymai/brepkit/issues/143)) ([4cd18bf](https://github.com/andymai/brepkit/commit/4cd18bf71cf642a8aacb6a5c812c8555630bde56))
* address 110 brepjs-wasm test failures across 12 categories ([#74](https://github.com/andymai/brepkit/issues/74)) ([df31ae4](https://github.com/andymai/brepkit/commit/df31ae4f6c1ef4e3346a24804836bc463345ce9d))
* address code review issues; add WASM bindings for IGES/helix ([2be8ba0](https://github.com/andymai/brepkit/commit/2be8ba0932123b841946f034ebb74fa879eff5a5))
* address outstanding PR review comments ([#94](https://github.com/andymai/brepkit/issues/94)) ([483d990](https://github.com/andymai/brepkit/commit/483d990537c5be9ec0c0138976538c5731f1ba47))
* architecture improvements — curved fillets, NURBS boolean, SoS predicates ([#114](https://github.com/andymai/brepkit/issues/114)) ([5fdcd58](https://github.com/andymai/brepkit/commit/5fdcd58be0f1809fcb2d54430fc3aae7bb073927))
* boolean robustness — multi-ray classification, coplanar handling, exact predicates ([#108](https://github.com/andymai/brepkit/issues/108)) ([82d45c8](https://github.com/andymai/brepkit/commit/82d45c81773cd0a0b232713a83c4fc111a595f31))
* brepjs compatibility fixes across geometry and operations ([#76](https://github.com/andymai/brepkit/issues/76)) ([f17f392](https://github.com/andymai/brepkit/commit/f17f3929b7182ad2a4d689c6b815d9e6225aecf2))
* **ci:** update deny.toml for cargo-deny v0.19 ([682b89f](https://github.com/andymai/brepkit/commit/682b89f50685db04090576eda00745f4219c3080))
* **ci:** use GitHub App token for release-please ([#58](https://github.com/andymai/brepkit/issues/58)) ([462d6c4](https://github.com/andymai/brepkit/commit/462d6c434721f5e4fe8150112a1d00f2e6e53d5f))
* compound extrude winding + relaxed validation for brepjs compat ([#160](https://github.com/andymai/brepkit/issues/160)) ([bfe8f91](https://github.com/andymai/brepkit/commit/bfe8f9170500d7bae84755ff88e30c73279551c4))
* compute cylinder band normal from surface point, not centroid ([#92](https://github.com/andymai/brepkit/issues/92)) ([24f52ee](https://github.com/andymai/brepkit/commit/24f52ee6703582fda742c00825d7f4ec621b48a1))
* cone classifier uses vertex radii instead of wrong apex ([c010dc3](https://github.com/andymai/brepkit/commit/c010dc3b59a42e23c1ded90ae825a5bf981664dc))
* cone nappe direction and cylinder-box test geometry ([#137](https://github.com/andymai/brepkit/issues/137)) ([7fbf774](https://github.com/andymai/brepkit/commit/7fbf774f03139dfc6fb9bb7834953f4b820234f6))
* cone parameterization, STEP face orientation, angular range ([#148](https://github.com/andymai/brepkit/issues/148)) ([1ddfed3](https://github.com/andymai/brepkit/commit/1ddfed331aad8ba5cd8e7ec9970df20275133c81))
* consolidate boolean edges and prevent fillet panic corruption ([#106](https://github.com/andymai/brepkit/issues/106)) ([7c5588a](https://github.com/andymai/brepkit/commit/7c5588a2660d938ca4a347c3114f6d146faa3f0b))
* deduplicate edges in analytic boolean for proper adjacency ([9a09ff7](https://github.com/andymai/brepkit/commit/9a09ff70bf7f94fe63c4bbb1846197c6f389b2f9))
* deep robustness — polygon clipping, Newton singularity, fat line signs, CSI ([#113](https://github.com/andymai/brepkit/issues/113)) ([2337aab](https://github.com/andymai/brepkit/commit/2337aab2e2c87e782dae02dc58f1c5632d6d8b6e))
* exclude non-code paths from release-please version bumps ([#54](https://github.com/andymai/brepkit/issues/54)) ([bac08ce](https://github.com/andymai/brepkit/commit/bac08ce3a9076ccf98a7a3ec2a0f97c2036a8970))
* fillet robustness — edge curves, rational arcs, validation, spherical blends ([#112](https://github.com/andymai/brepkit/issues/112)) ([d69391e](https://github.com/andymai/brepkit/commit/d69391efa5804c0a1fbfec7c8f344b9fc790facb))
* fillet tolerates non-manifold edges from boolean results ([#96](https://github.com/andymai/brepkit/issues/96)) ([b64caa8](https://github.com/andymai/brepkit/commit/b64caa81b93e023a3121f59a10682c6fef73ca78))
* fillet/chamfer side-face corner trimming produces closed shells ([#132](https://github.com/andymai/brepkit/issues/132)) ([14f060d](https://github.com/andymai/brepkit/commit/14f060dd4a3e1fd42a0c04c54da4d8817fa5742b))
* harden operation tests with volume/area assertions and fix extrude inner-wall normals ([#150](https://github.com/andymai/brepkit/issues/150)) ([c6b54b5](https://github.com/andymai/brepkit/commit/c6b54b553c257c595d651d175a407f316934b078))
* **measure:** analytic volume for sphere, cylinder, cone, torus ([#62](https://github.com/andymai/brepkit/issues/62)) ([368ec48](https://github.com/andymai/brepkit/commit/368ec4873c09285e6973d0070482781275533127))
* NURBS intersection foundation — periodic surfaces, 4D Newton, overlap detection ([#109](https://github.com/andymai/brepkit/issues/109)) ([82c3b95](https://github.com/andymai/brepkit/commit/82c3b95d3e57a7193875334dd895989e1d07ccad))
* **operations:** analytic boolean for contained curves ([#65](https://github.com/andymai/brepkit/issues/65)) ([49a7568](https://github.com/andymai/brepkit/commit/49a7568236ef8e621e2aa495e29250478eaa0e8c))
* **operations:** fix intersect(box, sphere) 3400× perf regression ([#55](https://github.com/andymai/brepkit/issues/55)) ([5fd0fcc](https://github.com/andymai/brepkit/commit/5fd0fcc119be1c6f38d1e8196503799e51428bbd))
* release-please and npm publish configuration ([#52](https://github.com/andymai/brepkit/issues/52)) ([f6726f1](https://github.com/andymai/brepkit/commit/f6726f1beedbef3ab417912535aff09788146742))
* resolve boolean open-shell bugs via boundary edge refinement ([#130](https://github.com/andymai/brepkit/issues/130)) ([f7caef9](https://github.com/andymai/brepkit/commit/f7caef9bd535c4434a87e23973ed1bc279d8e913))
* sphere topology + CDT-constrained NURBS tessellation ([#50](https://github.com/andymai/brepkit/issues/50)) ([6c9b953](https://github.com/andymai/brepkit/commit/6c9b953011d73963f244403094753d3ab19c27f4))
* sphere-cylinder intersection and tangent-touch classification ([#145](https://github.com/andymai/brepkit/issues/145)) ([b00f3b7](https://github.com/andymai/brepkit/commit/b00f3b761d08edbaee918669123096b23d7fb8e2))
* split non-manifold edges after boolean assembly ([#139](https://github.com/andymai/brepkit/issues/139)) ([5e06ef2](https://github.com/andymai/brepkit/commit/5e06ef283f1b28f3cf4f6c65cc85d1dd0b1e7779))
* Sprint 8 — SSI perf, adaptive offsets, G1 fillets, algebraic SSI ([#115](https://github.com/andymai/brepkit/issues/115)) ([20b9943](https://github.com/andymai/brepkit/commit/20b99435f5735426291dbc8145af5ececd1e40f5))
* SSI branch detection and offset self-intersection trimming ([#120](https://github.com/andymai/brepkit/issues/120)) ([e287fd0](https://github.com/andymai/brepkit/commit/e287fd08eafad9da23ebf4b8e1bf47f2a0458e88))
* tessellation correctness — concave holes, analytic u_range, CDT, PCurves ([#110](https://github.com/andymai/brepkit/issues/110)) ([5ecd91e](https://github.com/andymai/brepkit/commit/5ecd91e2a22a33635abf40d1a64dc2c912866806))
* tessellation double-flip, validation false positives, torus topology ([#127](https://github.com/andymai/brepkit/issues/127)) ([4be7cff](https://github.com/andymai/brepkit/commit/4be7cff3f930044d9a444ff2a39594cb5f926fc4))
* Tier 1 critical fixes — SSI domains, STEP I/O, extrude surfaces ([#104](https://github.com/andymai/brepkit/issues/104)) ([14069fd](https://github.com/andymai/brepkit/commit/14069fdd69cff3d272c8fb68abc24dd0ffe6f911))
* use simple release type for cargo workspace compatibility ([#56](https://github.com/andymai/brepkit/issues/56)) ([3672800](https://github.com/andymai/brepkit/commit/3672800f5e9b61ee28acbc2566e241d9af31fd42))
* **validate:** support genus-1+ solids in Euler characteristic check ([ae7b51b](https://github.com/andymai/brepkit/commit/ae7b51b26820f6352427c6432b80dfd64c851d21))
* **validate:** support genus-1+ solids in Euler characteristic check ([897c312](https://github.com/andymai/brepkit/commit/897c312024b3f2fde0fd0d4cd24b61b5936b9361))
* **wasm:** align edge curve types, fix section, add wire ops ([#71](https://github.com/andymai/brepkit/issues/71)) ([3186285](https://github.com/andymai/brepkit/commit/3186285c8ec880387350894d35f248554e545371))
* **wasm:** face domain queries use actual wire bounds for cylinder/cone ([#26](https://github.com/andymai/brepkit/issues/26)) ([a9e696c](https://github.com/andymai/brepkit/commit/a9e696c137ad4589bd8866c8c8b8ea9649fbd0d4))
* **wasm:** use npm-expected repository URL format in Cargo.toml ([#51](https://github.com/andymai/brepkit/issues/51)) ([97ea812](https://github.com/andymai/brepkit/commit/97ea812893b0a0fadd6d388a04f3d6a48203eeb3))


### Performance

* algorithmic optimizations for booleans, CDT, and tessellation ([#102](https://github.com/andymai/brepkit/issues/102)) ([a7383e8](https://github.com/andymai/brepkit/commit/a7383e82b3553c989e0c4c1fef118b10d36a031c))
* fix algorithmic bottlenecks — test suite 370s → 9s ([#125](https://github.com/andymai/brepkit/issues/125)) ([27ae79f](https://github.com/andymai/brepkit/commit/27ae79f2eb9ac5bec2d36f36bdce85ecd04bc774))
* fix intersect(box,sphere) benchmark panic ([#45](https://github.com/andymai/brepkit/issues/45)) ([787e016](https://github.com/andymai/brepkit/commit/787e01627f54078134e34b7b64c70fa6a3b46da7))
* preserve analytic surfaces through sequential booleans ([#98](https://github.com/andymai/brepkit/issues/98)) ([7923932](https://github.com/andymai/brepkit/commit/7923932149a29acd58536cdd82000d35dd0c8d08))

## [0.10.1](https://github.com/andymai/brepkit/compare/v0.10.0...v0.10.1) (2026-03-10)


### Bug Fixes

* compound extrude winding + relaxed validation for brepjs compat ([#160](https://github.com/andymai/brepkit/issues/160)) ([bfe8f91](https://github.com/andymai/brepkit/commit/bfe8f9170500d7bae84755ff88e30c73279551c4))

## [0.10.0](https://github.com/andymai/brepkit/compare/v0.9.0...v0.10.0) (2026-03-10)


### Features

* add production GCS (Geometric Constraint Solver) ([#154](https://github.com/andymai/brepkit/issues/154)) ([9a48cb9](https://github.com/andymai/brepkit/commit/9a48cb943c460e8a6c65debc7cfc4dd9c483a8d4))

## [0.9.0](https://github.com/andymai/brepkit/compare/v0.8.10...v0.9.0) (2026-03-10)


### Features

* add checkpoint/restore for topology snapshots ([#153](https://github.com/andymai/brepkit/issues/153)) ([3fab83d](https://github.com/andymai/brepkit/commit/3fab83d607a5330cbbca6d69bcdd807cca6ed550))

## [0.8.10](https://github.com/andymai/brepkit/compare/v0.8.9...v0.8.10) (2026-03-10)


### Bug Fixes

* harden operation tests with volume/area assertions and fix extrude inner-wall normals ([#150](https://github.com/andymai/brepkit/issues/150)) ([c6b54b5](https://github.com/andymai/brepkit/commit/c6b54b553c257c595d651d175a407f316934b078))

## [0.8.9](https://github.com/andymai/brepkit/compare/v0.8.8...v0.8.9) (2026-03-10)


### Bug Fixes

* cone classifier uses vertex radii instead of wrong apex ([c010dc3](https://github.com/andymai/brepkit/commit/c010dc3b59a42e23c1ded90ae825a5bf981664dc))
* cone parameterization, STEP face orientation, angular range ([#148](https://github.com/andymai/brepkit/issues/148)) ([1ddfed3](https://github.com/andymai/brepkit/commit/1ddfed331aad8ba5cd8e7ec9970df20275133c81))

## [0.8.8](https://github.com/andymai/brepkit/compare/v0.8.7...v0.8.8) (2026-03-10)


### Bug Fixes

* sphere-cylinder intersection and tangent-touch classification ([#145](https://github.com/andymai/brepkit/issues/145)) ([b00f3b7](https://github.com/andymai/brepkit/commit/b00f3b761d08edbaee918669123096b23d7fb8e2))

## [0.8.7](https://github.com/andymai/brepkit/compare/v0.8.6...v0.8.7) (2026-03-10)


### Bug Fixes

* add Newton correction to SSI marching method ([#143](https://github.com/andymai/brepkit/issues/143)) ([4cd18bf](https://github.com/andymai/brepkit/commit/4cd18bf71cf642a8aacb6a5c812c8555630bde56))

## [0.8.6](https://github.com/andymai/brepkit/compare/v0.8.5...v0.8.6) (2026-03-10)


### Bug Fixes

* add Cone classifier and fix false coplanar detection ([#140](https://github.com/andymai/brepkit/issues/140)) ([4755334](https://github.com/andymai/brepkit/commit/4755334c2c1d77295fc70a24ded545130e5e1de0))
* split non-manifold edges after boolean assembly ([#139](https://github.com/andymai/brepkit/issues/139)) ([5e06ef2](https://github.com/andymai/brepkit/commit/5e06ef283f1b28f3cf4f6c65cc85d1dd0b1e7779))

## [0.8.5](https://github.com/andymai/brepkit/compare/v0.8.4...v0.8.5) (2026-03-10)


### Bug Fixes

* cone nappe direction and cylinder-box test geometry ([#137](https://github.com/andymai/brepkit/issues/137)) ([7fbf774](https://github.com/andymai/brepkit/commit/7fbf774f03139dfc6fb9bb7834953f4b820234f6))

## [0.8.4](https://github.com/andymai/brepkit/compare/v0.8.3...v0.8.4) (2026-03-10)


### Bug Fixes

* fillet/chamfer side-face corner trimming produces closed shells ([#132](https://github.com/andymai/brepkit/issues/132)) ([14f060d](https://github.com/andymai/brepkit/commit/14f060dd4a3e1fd42a0c04c54da4d8817fa5742b))

## [0.8.3](https://github.com/andymai/brepkit/compare/v0.8.2...v0.8.3) (2026-03-10)


### Bug Fixes

* resolve boolean open-shell bugs via boundary edge refinement ([#130](https://github.com/andymai/brepkit/issues/130)) ([f7caef9](https://github.com/andymai/brepkit/commit/f7caef9bd535c4434a87e23973ed1bc279d8e913))

## [0.8.2](https://github.com/andymai/brepkit/compare/v0.8.1...v0.8.2) (2026-03-10)


### Bug Fixes

* tessellation double-flip, validation false positives, torus topology ([#127](https://github.com/andymai/brepkit/issues/127)) ([4be7cff](https://github.com/andymai/brepkit/commit/4be7cff3f930044d9a444ff2a39594cb5f926fc4))

## [0.8.1](https://github.com/andymai/brepkit/compare/v0.8.0...v0.8.1) (2026-03-09)


### Performance Improvements

* fix algorithmic bottlenecks — test suite 370s → 9s ([#125](https://github.com/andymai/brepkit/issues/125)) ([27ae79f](https://github.com/andymai/brepkit/commit/27ae79f2eb9ac5bec2d36f36bdce85ecd04bc774))

## [0.8.0](https://github.com/andymai/brepkit/compare/v0.7.13...v0.8.0) (2026-03-09)


### Features

* add relative tolerance for scale-aware comparisons ([#122](https://github.com/andymai/brepkit/issues/122)) ([6c748cc](https://github.com/andymai/brepkit/commit/6c748cc48cab5a3542793c24c97afb7a59b31e38))

## [0.7.13](https://github.com/andymai/brepkit/compare/v0.7.12...v0.7.13) (2026-03-09)


### Bug Fixes

* SSI branch detection and offset self-intersection trimming ([#120](https://github.com/andymai/brepkit/issues/120)) ([e287fd0](https://github.com/andymai/brepkit/commit/e287fd08eafad9da23ebf4b8e1bf47f2a0458e88))

## [0.7.12](https://github.com/andymai/brepkit/compare/v0.7.11...v0.7.12) (2026-03-09)


### Bug Fixes

* architecture improvements — curved fillets, NURBS boolean, SoS predicates ([#114](https://github.com/andymai/brepkit/issues/114)) ([5fdcd58](https://github.com/andymai/brepkit/commit/5fdcd58be0f1809fcb2d54430fc3aae7bb073927))

## [0.7.11](https://github.com/andymai/brepkit/compare/v0.7.10...v0.7.11) (2026-03-09)


### Bug Fixes

* Sprint 8 — SSI perf, adaptive offsets, G1 fillets, algebraic SSI ([#115](https://github.com/andymai/brepkit/issues/115)) ([20b9943](https://github.com/andymai/brepkit/commit/20b99435f5735426291dbc8145af5ececd1e40f5))

## [0.7.10](https://github.com/andymai/brepkit/compare/v0.7.9...v0.7.10) (2026-03-09)


### Bug Fixes

* deep robustness — polygon clipping, Newton singularity, fat line signs, CSI ([#113](https://github.com/andymai/brepkit/issues/113)) ([2337aab](https://github.com/andymai/brepkit/commit/2337aab2e2c87e782dae02dc58f1c5632d6d8b6e))

## [0.7.9](https://github.com/andymai/brepkit/compare/v0.7.8...v0.7.9) (2026-03-09)


### Bug Fixes

* boolean robustness — multi-ray classification, coplanar handling, exact predicates ([#108](https://github.com/andymai/brepkit/issues/108)) ([82d45c8](https://github.com/andymai/brepkit/commit/82d45c81773cd0a0b232713a83c4fc111a595f31))
* fillet robustness — edge curves, rational arcs, validation, spherical blends ([#112](https://github.com/andymai/brepkit/issues/112)) ([d69391e](https://github.com/andymai/brepkit/commit/d69391efa5804c0a1fbfec7c8f344b9fc790facb))
* NURBS intersection foundation — periodic surfaces, 4D Newton, overlap detection ([#109](https://github.com/andymai/brepkit/issues/109)) ([82c3b95](https://github.com/andymai/brepkit/commit/82c3b95d3e57a7193875334dd895989e1d07ccad))
* tessellation correctness — concave holes, analytic u_range, CDT, PCurves ([#110](https://github.com/andymai/brepkit/issues/110)) ([5ecd91e](https://github.com/andymai/brepkit/commit/5ecd91e2a22a33635abf40d1a64dc2c912866806))

## [0.7.8](https://github.com/andymai/brepkit/compare/v0.7.7...v0.7.8) (2026-03-09)


### Bug Fixes

* consolidate boolean edges and prevent fillet panic corruption ([#106](https://github.com/andymai/brepkit/issues/106)) ([7c5588a](https://github.com/andymai/brepkit/commit/7c5588a2660d938ca4a347c3114f6d146faa3f0b))

## [0.7.7](https://github.com/andymai/brepkit/compare/v0.7.6...v0.7.7) (2026-03-09)


### Bug Fixes

* Tier 1 critical fixes — SSI domains, STEP I/O, extrude surfaces ([#104](https://github.com/andymai/brepkit/issues/104)) ([14069fd](https://github.com/andymai/brepkit/commit/14069fdd69cff3d272c8fb68abc24dd0ffe6f911))

## [0.7.6](https://github.com/andymai/brepkit/compare/v0.7.5...v0.7.6) (2026-03-09)


### Performance Improvements

* algorithmic optimizations for booleans, CDT, and tessellation ([#102](https://github.com/andymai/brepkit/issues/102)) ([a7383e8](https://github.com/andymai/brepkit/commit/a7383e82b3553c989e0c4c1fef118b10d36a031c))

## [0.7.5](https://github.com/andymai/brepkit/compare/v0.7.4...v0.7.5) (2026-03-09)


### Performance Improvements

* preserve analytic surfaces through sequential booleans ([#98](https://github.com/andymai/brepkit/issues/98)) ([7923932](https://github.com/andymai/brepkit/commit/7923932149a29acd58536cdd82000d35dd0c8d08))

## [0.7.4](https://github.com/andymai/brepkit/compare/v0.7.3...v0.7.4) (2026-03-08)


### Bug Fixes

* fillet tolerates non-manifold edges from boolean results ([#96](https://github.com/andymai/brepkit/issues/96)) ([b64caa8](https://github.com/andymai/brepkit/commit/b64caa81b93e023a3121f59a10682c6fef73ca78))

## [0.7.3](https://github.com/andymai/brepkit/compare/v0.7.2...v0.7.3) (2026-03-08)


### Bug Fixes

* address outstanding PR review comments ([#94](https://github.com/andymai/brepkit/issues/94)) ([483d990](https://github.com/andymai/brepkit/commit/483d990537c5be9ec0c0138976538c5731f1ba47))

## [0.7.2](https://github.com/andymai/brepkit/compare/v0.7.1...v0.7.2) (2026-03-08)


### Bug Fixes

* compute cylinder band normal from surface point, not centroid ([#92](https://github.com/andymai/brepkit/issues/92)) ([24f52ee](https://github.com/andymai/brepkit/commit/24f52ee6703582fda742c00825d7f4ec621b48a1))

## [0.7.1](https://github.com/andymai/brepkit/compare/v0.7.0...v0.7.1) (2026-03-08)


### Bug Fixes

* deduplicate edges in analytic boolean for proper adjacency ([9a09ff7](https://github.com/andymai/brepkit/commit/9a09ff70bf7f94fe63c4bbb1846197c6f389b2f9))

## [0.7.0](https://github.com/andymai/brepkit/compare/v0.6.0...v0.7.0) (2026-03-08)


### Features

* analytic sphere boolean with O(1) classification ([#89](https://github.com/andymai/brepkit/issues/89)) ([327d0f2](https://github.com/andymai/brepkit/commit/327d0f25227e6464ff086be236d1e253feb71d8a))

## [0.6.0](https://github.com/andymai/brepkit/compare/v0.5.3...v0.6.0) (2026-03-08)


### Features

* xtask WASM build pipeline with validation and smoke test ([#81](https://github.com/andymai/brepkit/issues/81)) ([9595615](https://github.com/andymai/brepkit/commit/95956155fd14f3200c9b230a9fa2ef7bbe970ba6))

## [0.5.3](https://github.com/andymai/brepkit/compare/v0.5.2...v0.5.3) (2026-03-08)


### Bug Fixes

* brepjs compatibility fixes across geometry and operations ([#76](https://github.com/andymai/brepkit/issues/76)) ([f17f392](https://github.com/andymai/brepkit/commit/f17f3929b7182ad2a4d689c6b815d9e6225aecf2))

## [0.5.2](https://github.com/andymai/brepkit/compare/v0.5.1...v0.5.2) (2026-03-06)


### Bug Fixes

* address 110 brepjs-wasm test failures across 12 categories ([#74](https://github.com/andymai/brepkit/issues/74)) ([df31ae4](https://github.com/andymai/brepkit/commit/df31ae4f6c1ef4e3346a24804836bc463345ce9d))

## [0.5.1](https://github.com/andymai/brepkit/compare/v0.5.0...v0.5.1) (2026-03-06)


### Bug Fixes

* **wasm:** align edge curve types, fix section, add wire ops ([#71](https://github.com/andymai/brepkit/issues/71)) ([3186285](https://github.com/andymai/brepkit/commit/3186285c8ec880387350894d35f248554e545371))

## [0.5.0](https://github.com/andymai/brepkit/compare/v0.4.3...v0.5.0) (2026-03-05)


### Features

* **operations:** support closed-path sweep ([#68](https://github.com/andymai/brepkit/issues/68)) ([b965c60](https://github.com/andymai/brepkit/commit/b965c60f72135df4ff0ce6e76b270e83f52a8549))

## [0.4.3](https://github.com/andymai/brepkit/compare/v0.4.2...v0.4.3) (2026-03-05)


### Bug Fixes

* **operations:** analytic boolean for contained curves ([#65](https://github.com/andymai/brepkit/issues/65)) ([49a7568](https://github.com/andymai/brepkit/commit/49a7568236ef8e621e2aa495e29250478eaa0e8c))

## [0.4.2](https://github.com/andymai/brepkit/compare/v0.4.1...v0.4.2) (2026-03-05)


### Bug Fixes

* **measure:** analytic volume for sphere, cylinder, cone, torus ([#62](https://github.com/andymai/brepkit/issues/62)) ([368ec48](https://github.com/andymai/brepkit/commit/368ec4873c09285e6973d0070482781275533127))

## [0.4.1](https://github.com/andymai/brepkit/compare/v0.4.0...v0.4.1) (2026-03-04)


### Bug Fixes

* **ci:** use GitHub App token for release-please ([#58](https://github.com/andymai/brepkit/issues/58)) ([462d6c4](https://github.com/andymai/brepkit/commit/462d6c434721f5e4fe8150112a1d00f2e6e53d5f))
* exclude non-code paths from release-please version bumps ([#54](https://github.com/andymai/brepkit/issues/54)) ([bac08ce](https://github.com/andymai/brepkit/commit/bac08ce3a9076ccf98a7a3ec2a0f97c2036a8970))
* **operations:** fix intersect(box, sphere) 3400× perf regression ([#55](https://github.com/andymai/brepkit/issues/55)) ([5fd0fcc](https://github.com/andymai/brepkit/commit/5fd0fcc119be1c6f38d1e8196503799e51428bbd))
* release-please and npm publish configuration ([#52](https://github.com/andymai/brepkit/issues/52)) ([f6726f1](https://github.com/andymai/brepkit/commit/f6726f1beedbef3ab417912535aff09788146742))
* sphere topology + CDT-constrained NURBS tessellation ([#50](https://github.com/andymai/brepkit/issues/50)) ([6c9b953](https://github.com/andymai/brepkit/commit/6c9b953011d73963f244403094753d3ab19c27f4))
* use simple release type for cargo workspace compatibility ([#56](https://github.com/andymai/brepkit/issues/56)) ([3672800](https://github.com/andymai/brepkit/commit/3672800f5e9b61ee28acbc2566e241d9af31fd42))
* **wasm:** use npm-expected repository URL format in Cargo.toml ([#51](https://github.com/andymai/brepkit/issues/51)) ([97ea812](https://github.com/andymai/brepkit/commit/97ea812893b0a0fadd6d388a04f3d6a48203eeb3))
