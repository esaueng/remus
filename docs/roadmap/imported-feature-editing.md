# Editing features of imported solids

Status: approved 2026-12-18. Phases 0 and 1 landed (#2503, #2512).
Phase 2's native slices landed (#2523, #2534, #2537). Phase 3 is in progress.
Phase 4's first slice (per-face recognition with a whole-face bound, and
the run-out fit fix) landed (#2723). Phase 4b (certified contacts, arc
coverage and convexity; bounded members in blend groups) landed (#2790).
Phase 5a (chamfer resize, and bounded-band resize by delete plus rebuild)
landed (#2795): every edit row of the feature matrix passes. Phase 5b (the
feature model `feature_at` and the `edit_feature` entry point, with feature
move, copy and pattern) landed (#2804): every matrix case reads with its
dimensions, and every edit, move, copy and pattern matches its fresh twin.
Phase 6 (the journaled entry points and the core WASM bindings `featureAt`,
`deleteFaces` and `editFeature`, with contract tests through the direct
route and both batch envelopes) landed (#2817), after the kernel's gzip
hard limit was raised to 10 MiB (#2815). OpenZCAD's feature panel is next.

Goal: a user imports a STEP file into OpenZCAD, selects any face, and gets
the feature it belongs to with its dimensions. They can then delete that
feature or change its dimensions. "Any" is the target: fillets, chamfers,
holes, bosses, pockets, slots, pads and faces that belong to no named
feature, whichever CAD system wrote the file. Whatever cannot be edited
says why.

This plan builds on
[direct-blend-editing-research.md](../design/direct-blend-editing-research.md)
(recognition, resize and unfillet of blends on dumb solids) and the
[edit-capability program](edit-capability-program.md) (verify-after ladder,
independent oracle, nightly qualification). It changes their scope in three
ways:

- **Delete works on any set of faces, not only on recognized blends.**
  Removing a set of faces and closing the gap is the primitive. Recognition
  only proposes which faces form a feature and what its dimensions are.
- **Every blend and chamfer edit is delete plus rebuild.** A fillet radius or
  chamfer distance edit removes the feature to its sharp edge and blends
  again. Holes, bosses and pockets keep their exact direct edits.
- **Imported geometry is often approximate.** Other CAD systems store
  fillets as B-spline fits, and Remus's own walked fillets are fits. The plan
  adopts a measured-tolerance policy for those, reported to the user,
  instead of refusing them (see [Exactness policy](#exactness-policy)).

## Where it stands

Measured on main at `deb8cc1d8` with two throwaway probes (phase 0 turns
them into a committed ledger). Each part was built natively, written to
STEP and read back, so no history survives.

### Feature matrix

Every result that built was checked against the volume of the same part
built fresh at the edited dimension (relative error under `1e-6`).

| Feature | Delete | Dimension edit |
| --- | --- | --- |
| Through hole | `defeature` | radius: `resize_cylindrical_face` |
| Blind hole | `defeature` | depth: `move_faces` on the floor |
| Counterbore | `defeature` | bore radius: `resize_cylindrical_face` |
| Round boss | `defeature` | height: `move_faces`; radius: `resize_cylindrical_face` |
| Rectangular pocket | `defeature` | depth: `move_faces` |
| Rectangular pad | `defeature` | height: `move_faces` |
| Through slot | **refused**: the split top faces would have to be merged (`delete_faces` since Phase 2a) | width: `move_faces` |
| Spherical dimple | `defeature` | no resize route |
| Fillet, straight edge | all three routes | radius: `resize_blend` |
| Fillet, three edges at a corner (sphere corner) | blend group only | radius: `resize_blend` |
| Fillet, hole rim (torus) | all three routes | radius: `resize_blend` |
| Fillet, boss foot (concave torus) | all three routes | radius: `resize_blend` |
| Chamfer, straight edge | `defeature`, blend group | distance: `resize_blend` through the blend group (since Phase 5a) |
| Chamfer, hole rim | `defeature`, blend group (built by `chamfer_v2`) | distance: `resize_blend` through the blend group (since Phase 5a) |
| Pipe-tee seam fillet (runs out at both ends) | `delete_faces` (since Phase 2b) | radius: `resize_blend` by delete plus rebuild (since Phase 5a) |

The three delete routes are `defeature`, `remove_blends`, and
`recognize_blend_cluster` followed by `remove_blend_cluster`.

### Pipe-tee fillet

The pipe tee comes from an OpenZCAD session (`pipe-tee-10-mm-fillet.step`,
R10 on the outer seam of an equal Ø30 tee). It fails on four independent
counts, each of which recurs elsewhere:

1. **Recognition.** The band narrows to a point where the two pipes are
   tangent. Within about 1.8 mm of each tip no section centre can be
   measured, so its rails fail the rolling-ball contact test. The recognizer
   then reads the band as a walked transition, which it accepts only beside
   an exact band.
2. **Sharp form.** `SharpCarrier` is a line or a circle. This sharp seam is
   two half ellipses (`exact_cylinder_cylinder`). Unequal radii give a
   quartic with no closed form.
3. **Delete.** `defeature` extends only planar neighbours, and these
   neighbours are cylinders.
4. **Fit accuracy.** The R10 band is up to 0.053 mm off a true R10 rolling
   ball, measured as distance from the ball-centre curve, worst in the
   middle of a section. A fresh Remus fillet of the sharp tee shows the same
   error: 5.7e-4 mm at R2, 4.2e-3 mm at R4 and 5.3e-2 mm at R10. The
   recognizer accepts at most `1e-3 · R`, which is 0.01 mm at R10.
   Measured section centres sit about 0.1 mm off the closed form near the
   seam's quarter points. The cause (Phase 4): the walk put the ball's
   centre one radius along each support's normal projected into the section
   plane, which is the rolling ball only while those normals lie in that
   plane. On two crossing cylinders they tilt out of it, the two projected
   centres disagree, and the band stands off the ball by about `R³`. Bands
   that run out at both ends now walk the true rolling ball
   (`RollingBallBlend`): a fresh R10 band lies within about 1.2e-3 mm.

### Fixture corpus

All 46 STEP fixtures in `crates/io/tests/data` were read, and
`recognize_blend_cluster` was run seeded from every face. The table lists
the files where editing stops. `mambo_b1_untrimmed_nurbs.step` does not
import.

| File | Faces | What blocks editing |
| --- | ---: | --- |
| `shapr3d_hammer_holder.step` | 160 | 115 seeds refused. 77 meet a freeform face outside the circular-section family; 38 meet a tangent edge that is neither a rolling contact nor a continuation. None of its 42 NURBS faces is an elementary surface at `1e-6` (21 of degree (2, 1), 13 of degree (3, 1), 8 of degree (3, 3)). |
| `multicavity_cavity_{0,1}`, `scoop_cavity_{0,1}` | 9 each | 14 NURBS faces that are exact planes, degree (1, 3), refused as freeform. |
| `openzcad_e_nurbs_fillet_plate.step` | 10 | 4 NURBS fillets, degree (2, 1), unproven. |
| `openzcad_e_analytic_fillet_plate.step` | 10 | 4 cylinder fillets recognized in 4 groups. None was removable while the arcs on the plate's faces were read as splines; each now resizes and unfillets exactly (`resize_blend_step.rs`). |
| `oring_nested_holes.step` | 47 | 8 fillets recognized, none removable: "the band rolls on 4 non-blend supports". |
| `lipfuse_*_lip.step` | 49 each | 37 seeds without a sharp form: 21 corners where no band ends, 16 supports with no closed-form carrier (cones). |
| `complex_rational_half_cylinder.step` | 4 | An exact rational half cylinder that `recognize_surface` does not read as a cylinder at `1e-6`. |

Files that edit well: the lip-fuse and wall-cut bodies, the bin boxes (all
groups recognized and removable) and `Gentle-Gecko-W-Fillet.step` (one group
of 7 members, including two walked transitions).

### What the evidence says

The gap is not the list of feature types: most kinds edit today. It is:

1. Faces stored as splines, by the exporting CAD system or by Remus's own
   walked blends.
2. Fail-closed recognition that refuses a whole group when it reaches one
   face it cannot prove.
3. A delete that closes the gap only with planar neighbours.
4. A few missing operations: chamfer resize, merging split faces after a
   delete, chamfers on inner wires, and sharp edges that are neither lines
   nor circles.

## Exactness policy

The kernel's rule is exact or refuse. That rule cannot reach "everything":
the hammer holder's fillets are B-spline fits, and so are Remus's walked
and run-out bands. The policy, approved by the owner on 2026-12-18:

- **Recognize against a bounded tolerance, in two tiers.** A face is read
  as a blend or chamfer when a whole-face bound on its deviation from that
  form (see [layer 3](#3-blend-recognition-from-any-source); sampled
  residuals alone never qualify) is within:
  - **recognized:** up to `t₁ = max(0.01 mm, 1e-3 · R)` (the model's
    length unit, with `R` the blend radius). Every edit is allowed.
  - **approximate:** above `t₁`, up to `t₂ = max(t₁, 1e-2 · R)`. Below
    R1 mm, `t₂ = t₁` and the tier is empty, so the tiers never overlap.
    The face is offered for edits that replace it whole: delete, and blend
    resize as delete plus rebuild. The measured radius and the bound are
    shown to the user before the edit runs. No edit keeps the old surface
    and builds on it.

  These edit permissions apply once the feature and its contacts have
  been verified. The Phase 4 per-face tier alone describes distance to
  the candidate surface and cannot authorize an edit.

  A bound above `t₂` leaves the candidate unproven. It can still be deleted as a face
  set (layer 2), which needs no recognition. Elementary normalization uses
  `max(1e-6, 1e-5 · size)` and the conditions in
  [layer 1](#1-elementary-normalization).
- **Report quality.** Every edit result carries a quality value,
  `exact` or `approximate { max_deviation, sources }`, the way face moves
  already carry `face_move_quality`. OpenZCAD shows it, as it already shows
  the "approximate fillet" warning.
- **Exact stays exact.** An edit whose inputs and intersections are exact
  produces an exact result. Approximation enters only from approximate
  inputs or a sampled intersection, and the reported deviation is bounded,
  not estimated.
- **No silent mesh fallback.** Every edit uses `FallbackPolicy::Refuse`. An
  approximate result is still a B-rep that passes strict validation.

## Architecture

Six layers. Each is useful on its own and can ship alone.

### 1. Elementary normalization

Rewrite NURBS faces and edges that are planes, cylinders, cones, spheres or
tori, within the normalization tolerance, as exact carriers. It exists as
`heal::custom::convert_to_elementary` and as the `convertToElementary`
binding, but no import or edit path runs it.

- **Rebuild the trims, not only the carrier.** Today the converter calls
  `set_surface` and leaves every pcurve as it was
  (`crates/heal/src/custom/convert_to_elementary.rs`). A NURBS face's pcurves
  are in its `[0, 1]`-style parameter space; after the carrier becomes a
  cylinder or sphere the same numbers mean other points. A conversion
  therefore re-derives every pcurve of the face on the new carrier (or drops
  it where the edge's 3D curve is authoritative), keeps the face's
  orientation against the new carrier's natural normal, and runs the strict
  SameParameter check on every edge use. Any failure rolls the whole
  conversion back; zero carrier deviation alone never certifies it.
- Run it in the STEP reader behind an option that is on by default for
  editable imports and off for plain viewing imports (translator,
  `lazy:io`). Also offer it as a journaled
  core edit for bodies already in the session. That kernel command is
  deferred: Layer 1 shipped native and in the import path first, while the
  kernel sat at its 6 MiB gzip limit. The limit is now 10 MiB (ceiling
  step 3, #2815), so size no longer blocks the command; it is not yet
  scheduled. Until it lands the kernel's existing `convertToElementary`
  keeps its two-pass conversion.
- Fix what it misses: the rational half cylinder; NURBS planes of degree
  (1, 3).
- Record the measured deviation per converted face, which feeds the quality
  report.

### 2. Face-set delete (general defeature)

`delete_faces(solid, faces)` removes any connected set of faces and closes
the gap from the faces kept around it. It generalizes `defeature`, which
handles planar neighbours, three-plane corners and analytic bands. Following
SM'02 (predict, then heal, as in §4 of the research design):

1. **Wound.** Find the loops between deleted and kept faces.
2. **Extend.** Extend every kept face that borders the wound over its own
   carrier. This is exact for analytic carriers, which are whole surfaces. A
   NURBS carrier is extended only inside its untrimmed domain. Beyond that
   domain the delete refuses, or, under the policy, extends by a measured
   construction marked approximate.
3. **Predict edges.** Each pair of kept faces that become neighbours meets
   along the intersection of their carriers. Use the exact pairs in
   `analytic_intersection` (`exact_cylinder_cylinder` for the tee). Otherwise
   use the boolean's section curve, marked approximate. Pick the branch that
   lies in the wound's region.
4. **Predict vertices.** Triple intersections of kept carriers. A vertex
   where two neighbours are tangent (a run-out tip) stays as it is.
5. **Rewrite topology.** Replace each wound chain in a kept face's wire with
   the predicted edges. Merge kept faces that end up on one carrier and
   share an edge; this covers the slot, whose top faces are split. Remove
   inner wires the deleted faces closed (a hole's rim on a plane).
6. **Check.** Run strict validation and a closed manifold mesh. A global
   intrusion test makes sure no new edge or extended face passes through a
   face outside the wound. The volume change must have the sign the
   feature's material sense demands.
7. **Branches are decided once, unambiguously, or refused.** For every
   predicted edge, enumerate all branches of the carriers' intersection
   that reach the wound's region (exact pairs list them all; a sampled
   section is used only when its branch count is certified). Exactly one
   branch may connect the predicted vertices inside the region bounded by
   the deleted faces; zero or several is a typed refusal
   (`ambiguous_closure`), never a choice.
8. **Independent witness.** The verify-after rung's witness may not reuse
   the predicted edges or patches (`verify_after.rs` requires a second,
   independent construction). It is built from the source and the kept
   carriers alone, inside a region `B` around the deleted faces. `B` is a
   union of small convex cells covering the deleted faces, each grown by its
   own extent so it holds the closure of its piece of the gap, and split
   until each cell meets only the deleted faces and their kept neighbours. A
   single box would not do: around the tee's outer band it reaches the bore.
   When the split budget runs out, the rung declines. Each kept neighbour's
   carrier, extended across `B`, bounds a material side. Inside `B` the
   material `M` is the intersection of those sides where the sharp edges the delete restores
   are convex, and their union where they are concave, read from the
   neighbours' convexity at the wound; a wound that needs both declines. The
   witness is `(S ∖ B) ∪ (M ∩ B)`, built with the exact boolean from the
   solids each side bounds within `B`, so the boolean engine, not the
   prediction, decides which branch closes the gap. Beyond `bodies_agree`,
   points sampled in `B` on both sides of each predicted edge must classify
   as the kept carriers' material sides say. A wrong branch closes a
   different region, which fails the comparison or the probes.

Faces a blend consumed whole cannot be recreated (Parasolid documents the
same limit), so such a delete refuses with a typed reason.

Tier: core (edits live handles and the journal).

Phase 2 lands in slices:

- **2a (done):** `remus_operations::delete_faces` with steps 1, 2, 4, 5, 6
  and 7 for planar kept faces. A wound vertex on two kept planes slides
  along their line to the one kept carrier of its gap it meets, or stays
  where another wound vertex meets it head on (the two sides of a slot);
  zero or several corners refuse `ambiguous_closure`. Kept faces of one
  plane merge across the gap. A curved kept face, or a curved kept edge the
  closure would re-trim, refuses `unsupported_neighbour`, after the blend
  group, `remove_blends` and `defeature` routes have been tried as
  fallbacks. The intrusion check of step 6 reads every result edge against
  every planar result face's interior; curved faces are not read yet. The
  feature matrix gains a `delete/delete_faces` row per case: every case but
  the two pipe-tee fillets passes, the through slot included.
- **2b (done):** analytic kept faces (planes, cylinders, cones, spheres and
  tori). New edges are arcs of the exact curves two kept carriers meet
  along (step 3's pairs: plane × plane, plane × cylinder in lines, a circle
  or an ellipse, plane × sphere, plane × cone and plane × torus square to
  the axis, and the quadric and coaxial pairs `analytic_intersection`
  solves in closed form); any other pair, or a NURBS kept face, refuses
  `unsupported_neighbour` naming it. Step 7's criterion is topological: an
  arc is admissible when it and the wound run it replaces bound a patch of
  the face's carrier, so they wind zero times round its axis (and a torus's
  tube), and likewise on the other face when the rest of the loop lies on
  it alone. Exactly one admissible arc is used; zero or several refuse
  `ambiguous_closure` (a sphere or plane, which winds round nothing, cannot
  tell the two arcs of a circle apart). Run-out vertices on their kept
  carriers stay; others slide along a kept edge's line, circle or ellipse
  to the next kept carrier in closed form. Kept conics whose ends moved are
  re-cut on their own curve. The intrusion check reads curved faces too,
  by the sign of the carrier's implicit along each edge and the face's
  exact trim. Both pipe-tee fillet rows of the feature matrix pass, and the
  corpus job deletes each recognized feature and blend group with
  `delete_faces` on a normalized copy. The corpus's pipe-tee bore deletes
  still refuse: the imported run bore is split into patches whose shared
  edges end on the deleted seam, which the closure would have to merge
  across the hole.
- **2c (done):** the independent witness rung (step 8),
  `delete_faces/witness/`. After the closure's checks pass, in the same
  transaction, a scratch arena builds `W = (S ∖ B) ∪ (M ∩ B)` from the
  source and the kept faces' carriers alone: `B` is a union of kd cells
  over the deleted faces, split until each meets only deleted faces and
  neighbours; `M` is the intersection of the neighbours' sides where the
  restored edges are convex and their union where they are concave. `R` is
  compared with `W` as `bodies_agree` compares bodies, or piece by piece
  (`R ∖ B` against `S ∖ B`, `R ∩ B` against `M ∩ B`) when the witness's own
  fuse or face unify is not trusted, then points beside every new edge are
  classified in `R`. A difference as solids refuses
  `delete_faces:witness_disagrees`, once the witness's own pieces pass an
  audit; anything the witness cannot build or decide (more than 48 cells, a
  NURBS neighbour, mixed convexity, a boolean refusal) declines and the
  result stands with `WitnessVerdict::Declined(reason)`. The witness agrees
  on every planar case, the post's foot, the hole's rim and the cylinder's
  chamfer at the origin, 1e5 out turned and at a second scale. It declines
  on the pipe tee, whose material through the equal walls' tangent
  crossing is past the exact booleans. In the corpus it agrees on 12
  closure deletes (now `pass`) and declines on 41 (28 with mixed convexity,
  13 past the cell depth), disagreeing on none.
- WASM bindings follow with Phase 6.

#### Phase 3a. Removing complete inner trims

A blind pocket or through cut can hide part of a spline that is already
in the file. If every rim is a complete inner wire, `delete_faces` can
expose that part by dropping the wire on a copy, preserving the surface
and every remaining trim. A through cut may have a plane on the other
side. No new intersection or extrapolation is needed.

The exact case in `delete_faces/closure/untrim.rs` requires a continuous,
clamped spline with equal positive weights. Two world coordinates must be
strictly monotone functions of separate parameters, proved from the
control net. This makes the surface a graph even inside the hole. The
projected rim must lie strictly inside its domain. The rim bounds the
footprint of the recovered patch, and the control hull bounds its height.
The patch box must clear all other surviving outer faces. The usual cavity,
validation, mesh and volume checks still apply. The independent boolean
witness declines on a spline neighbour. A fallback cannot override refusal
of a whole NURBS rim.

#### Phase 3b. Restoring an open notch at a spline boundary

Tier: core (rewrites the two face boundaries and records their shared edge).

When a pocket breaks through a planar side, a run of each outer wire
can disappear. Restore one common straight edge between the two surviving
endpoints if the graph proof above shows the plane cuts exactly one
clamped boundary of the surface and the entire boundary lies on that
line. Check the exposed patches against other kept faces. Keep the
original spline, unaffected edge uses and inner wires. Refuse a fold,
a curved section, an ambiguous rim or a possible collision.

#### Phase 3c. Restoring a curved notch boundary

Tier: core (records a shared spline edge and both boundary uses).

The same graph and plane can meet along a curved section. Recover a
single Bézier span when both shoulders are interpolated knots, the
remaining boundary stays straight and the span bows away from the
planar cut. Copy its controls and parameter interval directly from the
clamped surface. No fitting or extension is involved.

#### Phase 3d. Recovering a smooth multi-span boundary

Tier: core (rewrites both face boundaries and records one shared edge).

Between two interpolating shoulder knots, keep every internal knot,
its multiplicity and the corresponding control points. Clamp only the
two ends. Require at least C¹ continuity at internal knots so an unseen
corner cannot disappear inside one edge. Apply the same hull test to
all spans, including those away from the shoulders.

#### Phase 3e. Separable rational supports

Tier: core (restores trimmed faces and their shared boundary history).

Allow positive rational weights that factor into row and column weights.
Require each weight divided by the maximum to exceed binary64 epsilon
so normalization keeps active weights on hidden spans.
Test the cross products exactly on the stored binary values. The rational
basis then separates, and the same monotone footprint and control hull
proofs apply. Copy the actual boundary weights into a recovered spline
edge. This applies to complete inner rims and open notches.

Other partial rims, general rational or rotated supports outside this graph
test, and sampled sections with certified branch counts and error bounds
remain open.

### 3. Blend recognition from any source

The first Phase 4 slice (4a) reads individual faces. It bounds the
distance from the untrimmed surface to the full characteristic circles of
a candidate rolling ball. The support candidates come from samples.

Phase 4b certifies the rest of the face's reading over the whole
untrimmed domain, on the Bézier patches the bound was proven on:

- **Contacts.** Each side of the band next to a support: every point lies
  within `reach` of the contact rail `c − R gᵢ(c)`, its offset from the
  support's carrier is bounded, and so is the angle between the face's
  normal and the support's. An offset past `t₂` is refused (`OffSupport`),
  an angle past 0.03 rad is refused (`NotTangent`), a stop short of the
  contact is reported on the rail.
- **Arc coverage.** A second bound, to the blend's own arc between the
  contacts rather than the full circle: a far arc, or sections running past
  a contact by more than the tangency allowance `R sin 0.03`, are refused
  (`OffArc`); a smaller overshoot is reported (`arc_bound`).
- **Convexity.** The side of the centre is certified across the face; a
  face that meets its supports from opposite sides or folds over its arc is
  refused (`NotABlend`).

Two pieces are left out and stated: run-out tips no wider than `t₁`, where
the face has no normal, and rail pieces whose rows move along the spine by
less than the linear tolerance (a stationary column), whose angle is not
read. A side seen turning off its support at a sample is refused before
anything is proven. Not certified: that the face covers the canal surface
(the bound is one-way), or anything about its trim.

`blend_cluster` takes such a face as a bounded member
(`BlendMemberForm::BoundedRollingBall`, with its bound and tier) where no
exact or measured read proves it. It rolls on its certified supports and
continues only into another bounded face of the same supports and radius.
Removing a group refuses a bounded member, typed (`NoSharpForm`,
`Unsupported`), so every edit through a group (resize, move, draft,
prepared edits, delete by group) fails closed on it; Phase 5a resizes such
a band by delete plus rebuild instead (see [Edits](#5-edits)). Faces are
read one at a time, so a face that is neither proven nor bounded refuses
only the groups that reach it. Each face's bounded read is kept per thread
while the topology is unchanged, so recognizing from every face of a part
reads each face once.

Tier: core for the bounded read and resize in `featureAt` and `editFeature`.
The edit must recheck the selected band against live face handles, rebuild
it in the same topology transaction and record the result in the journal.
Keep the general browser blend-group scan unchanged. Only the explicit
feature query and resize need the whole-face certificate. Reuse Bernstein
product weights to reduce the cost of that proof without changing its
bounds or subdivision policy. On a private copy or replay, reuse a successful
two-cylinder proof only after matching the entire spline net, knots, weights,
degrees, orientation, supports and measured radius bit for bit. Rediscover
the face handles, adjacency and band membership for each edit. Keep at most
four such proofs per thread. A first read of a large band can take seconds.

Crossing cylinders (the tee) still refuse with `NoSharpForm`: their sharp
edge has no carrier in `SharpCarrier`. For equal radii it is two exact half
ellipses, so `SharpCarrier::Ellipse` belongs with Phase 5, where removal
(resize as delete plus rebuild) first reads it; unequal radii give a quartic
with no closed form and stay refused.

Corpus findings from 4b: the hammer holder's four R8 rounds lie within `t₁`
of their rolling balls but turn off their cylinders by up to 0.073 rad on
their rail sides at section widths 0.042–0.045 mm (strictly outside the
0.010 mm `t₁` tip exemption), and are refused as not tangent (4a's sampled
check passed them). The R10 tee's bands run about 0.1 mm past their contacts
(arc bound 0.167, inside the allowance) and read approximate. The
Gentle-Gecko fillet and the OpenZCAD NURBS plate recognize as before.

Extend `blend_cluster` recognition beyond exact bands and Remus's stored
sampled carriers:

- **Measure any NURBS face as a rolling-ball candidate.** Fit circles to
  sections across the face, both parameter directions, with the residual
  measured. Find the supports by tangency, and check every section centre
  against both supports' closed forms.
- **Bound the whole face, not samples.** Section residuals find the
  candidate form; they do not qualify it. A face qualifies only with a
  conservative bound over its whole parameter domain: the face's NURBS split
  into Bézier patches and each patch's control hull bounded against the
  candidate's closed form (a canal surface's distance from its centre curve,
  a plane, a cone), using the rounding-inclusive Bernstein bounds the kernel
  already has (`crates/geometry/src/bounds/`). Patches the bound cannot
  decide are split, within a work budget; what is left undecided makes the
  face unproven.
- **Run-out bands.** Sections that collapse at a vertex where the supports
  are tangent are accepted, but only through that whole-face bound. In
  particular the stretch between the last section that resolves and the tip
  is bounded like any other patch, so a bulge there disqualifies the face.
- **Variable radius, setbacks and vertex blends** are accepted as corner
  patches only when every boundary edge is a cross edge of a recognized band
  and the patch's interior is bounded against a corner form (a sphere for an
  equal-radius three-way corner, otherwise the patch stays unproven for
  edits that keep it; it can still be deleted with its group).
- **Fail closed per face, not per neighbourhood.** A face that cannot be
  proven is reported as an unrecognized face. Groups that do not need it are
  still recognized.
- **Fix the run-out fillet fit.** Find out why the R10 band is 0.053 mm off,
  and bring it within the recognized tier, so Remus can read back what it
  builds. This changes newly built fillets only. Files already written, such
  as the R10 tee in this plan, keep their 0.053 mm (`5.3e-3 · R`) band and
  land in the approximate tier.

Tier: core (reads live handles; `blend_cluster` declares core).

### 4. Feature model

One read-only entry point, `feature_at(solid, face)`, returns the feature
the face belongs to:

- `Blend`: fillet (constant or variable) or chamfer, with radius or
  distances, supports, convexity and sharp edges.
- `Axial`: hole, counterbore, countersink, round boss, with stages, radii,
  depths and through or blind.
- `Prismatic`: pocket, slot, pad, rib, with profile, extent and floor.
- `Pattern`: repeated instances of one of the above.
- `Faces`: anything else. The face or its smooth-connected region has no
  parameters but can still be deleted, moved, offset or replaced.

Each feature lists its editable parameters and whether it can be deleted.
Recognition follows §5 of the research design, the certificate model:
recognized parameters are re-derived immediately before an edit, and a
stale certificate refuses. It replaces the heuristic `Feature` list in
`feature_recognition.rs` as the edit input, which stays as a UI hint.

Tier: core.

Phase 5b landed the first slice (`feature_model.rs`): `Blend`, `Axial`,
`Prismatic` and `Faces`. `Pattern` recognition and ribs follow later.

- **Blend.** A face of a recognized blend group reads as the reblend stage
  holding it (its members, radius or distance, root supports, convexity).
  A NURBS face the group route refuses but `blend_face` bounds reads as a
  bounded band with `Approximate` quality: its bound, tier
  and faces.
- **Axial.** Coaxial cylinder and cone faces, bounded only by straight
  rulings and coaxial circles, with planes square to the axis between and
  around them: stages ordered from the opening, each with its form and
  depths, the end face of a blind feature and the steps between stages.
  The sense comes from a classified point on the axis inside the first
  stage, cross-checked with the wall's outward normal, never from a
  heuristic. Through hole, blind hole, counterbore, countersink and boss;
  a cone stage's radii and a stage split into several faces are read but
  not editable, each with its typed reason.
- **Prismatic.** A planar floor or cap with only straight edges, square
  planar walls across them, each edge's convexity read from a classified
  point beside it, and the walls meeting only the base, each other, the
  slot's ends and host faces at one level parallel to the base. Pocket
  (all concave), pad (all convex, its walls meeting the host concavely)
  and through slot (a rectangle with concave walls on two opposite sides).
  A rectangle reports length and width; other polygons only depth or
  height.
- **Faces.** Anything else, with each recognizer's reason.

Every reading carries its editable parameters, whether a face-set delete
takes it (not when it has a cavity face), its quality, and for axial and
prismatic features the closed-form volume and a point inside it.

### 5. Edits

| Edit | Route |
| --- | --- |
| Delete any feature or face set | layer 2 |
| Blend radius, chamfer distance | delete to sharp (layer 2), blend again (`fillet_cascade` or `chamfer`), through the blend-group route so dependent blends are rebuilt |
| Hole or boss radius | `resize_cylindrical_face` (exists) |
| Depth, height, width, offset | `move_faces` / multi-face moves (exist) |
| Countersink angle, cone radii | new: rebuild the stage's cone (research design §5.3) |
| Move a feature | delete (layer 2), then apply the moved feature volume `V` with the exact boolean |
| Copy or pattern a feature | keep the original; apply each new instance of `V` with the exact boolean (never through the delete) |
| Draft angle | `draft` through blend groups (exists for planar walls) |

Phase 5a, landed for two rows of this table:

- **Chamfer distance.** `resize_blend` on an equal-distance chamfer stripe
  (a plane along a straight edge, a cone along a circular one) goes through
  the blend group, as a band radius does: the group is removed to sharp
  and re-blended with the stripe at its new distance. The re-blend plan
  splits a chamfer step by distance (dropping tangent-chain expansion on
  split stages), so one stripe of a chamfered loop with sharp corners
  resizes alone. Recognition, the witness check and every postcondition
  are the group route's.
- **Bounded rolling-ball bands.** After the exact band and group routes
  refuse, a NURBS seed that `blend_face` certifies in either tier (Phase 4b's
  whole-face form, contact-rail, arc-coverage and convexity certificates;
  the tee's run-out bands: the R10 fixture approximate, fresh tees
  recognized) is resized by delete plus rebuild
  (`resize_blend/bounded_band.rs`). Every face touching the band, along an
  edge or at a vertex (run-out bands meet only at their tips), is read
  again now; each NURBS one must read as the same band (supports on the
  same two carriers, the same convexity, radii within both bounds) and no
  non-support analytic face may meet it tangentially along an edge, or the
  edit refuses. The witness must lie within the reading's bound of the
  measured radius (the R10 fixture reads 9.988, bound 0.072, so 10 is
  accepted and 9 refused). On a private clone of the arena, `delete_faces`
  deletes the whole band and restores the sharp edge from the supports'
  exact carriers, and `fillet_cascade` fillets that edge at the new radius
  (zero keeps it sharp). The result passes strict validation, has a closed
  mesh and moves the volume to the side the band's convexity calls for;
  only then is it copied back, so a refusal allocates nothing in the
  caller's arena. `resize_blend_with_quality` reports the edit as
  `ResizeBlendQuality::Approximate` with the measured radius, the largest
  bound, the tier and the replaced faces. In the browser, use `editFeature`
  for this route so the journaled edit reports its quality. The legacy
  `resizeBlend` binding has no quality field and still refuses fitted bands.

Phase 5b adds one entry point for every row above but the countersink
angle and drafts: `edit_feature(topo, solid, &FeatureEditSpec)`, in
`feature_model/edit.rs`. It reads the feature again from the live solid,
refuses a kind or parameter that no longer matches the caller's
expectation (`FeatureEditError::Stale`), and runs on a private clone of the
arena; only an accepted result is copied back, so a refusal leaves the
arena as it was, high-water marks included.

- **Delete** goes through `delete_faces` with the feature's faces.
- **Blend radius, chamfer distance** go through
  `resize_blend_with_quality`, with its quality reported.
- **Axial radius** goes through `resize_cylindrical_face` (a removed
  feature's stages must keep narrowing from the opening); **depth, height
  and stage depth** through `move_faces` on the end face or step;
  **prismatic depth, height, width and length** through `move_faces` on
  the floor, cap or far wall.
- **Move** (axial and prismatic features, square to the axis or extrusion
  direction) deletes the feature, checks the gap closed by the feature's
  closed-form volume and the target lies in material (removed feature) or
  air (added feature), then applies the moved volume with the exact boolean
  (cut or fuse, never a mesh fallback). The volume is the stages (or the
  profile over the extent) carried a little past every face that opens
  onto air or the host, so the boolean meets no coplanar contact. The
  result must validate strictly, mesh closed and manifold, keep the source
  volume, and read the feature's side at the new place and material (or
  air) back at the old one.
- **Copy and pattern** never delete: each instance's target is checked
  first, then the volume is applied and the solid's volume must change by
  exactly one more feature volume (else `Collision` naming the instance),
  and at the end the original and every instance must read on the
  feature's side.

Moves, copies and patterns of blends and face sets are typed
`UnsupportedEdit`. In the STEP matrix every delete, size edit, move, copy
and pattern matches its fresh twin to `1e-6` (most to rounding); the R10
fixture resizes to R8 through `edit_feature` in about 30 s of the test's
55 s (`ci-test`).

The blend-group route needs sharp edges of any kind, not only lines and
circles. Layer 2's predicted edges supply them, so `SharpCarrier` gains
ellipses and general section curves.

Every edit runs the verify-after ladder of the edit-capability program when
its certificate refuses `unproven`.

Tier: core.

### 6. API and OpenZCAD

Core bindings (`crates/wasm/src/bindings/feature_model.rs`), direct and in
`executeBatch` and `executeBatchV2` under the same op names:

- `featureAt(solid, face)` (batch `{solid, face}`; read-only): a JSON
  reading `{kind, seed, faces, parameters, editableParameters, deletable,
  notDeletableReason?, quality, volume, detail, expect}`. Each parameter is
  `{name, stage?, value, editable, reason?}`; `editableParameters` lists
  `{name, stage?}`. `quality` is `{kind: "exact"}` or `{kind:
  "approximate", maxDeviation, tier, sources}`. `detail` carries the
  recognizer's reading (a blend's supports and convexity, an axial
  feature's stages, a prismatic feature's profile, or each recognizer's
  reason for declining a face set). `expect` is the reading's kind and
  parameter values, ready to pass back to `editFeature`.
- `deleteFaces(solid, faces, optionsJson?)` (batch `{solid, faces,
  options?}`): `delete_faces_journaled`, returning `{solid, op, route,
  witness: {kind, reason?}}`. Options must be absent, `null` or `{}`; any
  key is refused as `invalid_argument`. The journal entry (`delete_faces`,
  construction origin) claims every source face, edge and vertex.
- `editFeature(solid, specJson)` (batch `{solid, face, expect, edit}`): the
  spec is `{face, expect: {kind, parameters?: [{name, stage?, value}]},
  edit}` with `edit` one of `{kind: "delete"}`, `{kind: "set_parameter",
  parameter, stage?, value}`, `{kind: "move" | "copy", translation: [x, y,
  z]}` or `{kind: "pattern", translations: [[x, y, z], ...]}`. Unknown keys
  and non-finite numbers are refused before anything runs. It runs
  `edit_feature_journaled` and returns `{solid, op, route, deleteRoute?,
  quality}`. The journal entry (`edit_feature`) carries construction history
  on a delete, the group route's induced boundary claims on a blend resize,
  and a geometry-inferred face map elsewhere.

Refusals roll back the arena and the journal. Under `executeBatchV2` and
the direct route they are structured: `details.kernelCode` is the native
code (`delete_faces:*`, `feature:*`), `details.refusalKind` one of
`invalid_input`, `unsupported`, `limit` or `unproven`, with the refusal's
locators (`face`, `surface`, `faces`, `closures`, `route`, `solid`,
`expected`, `found`, `kind`, `parameter`, `stage`, `reason`, `edit`,
`what`, `instance`). The direct route throws `"<code>: <message>"`.

OpenZCAD, which lives in its own repository, shows a feature panel for any
selected face of an imported body. It records each edit as a history
feature against persistent face references, shows the quality value, and
shows a refusal's reason on the face it names (`locate_blend_refusal`
already locates blend refusals).

## Phases

Each phase ends with its measures green in CI.

| Phase | Work | Exit |
| --- | --- | --- |
| 0. Baseline | Commit the probes as a corpus ledger tool: per file and face, the recognition outcome, delete outcome and edit outcome, with volume against a fresh build where one exists. Add a STEP round-trip family to `edit-qualify` and `blend-qualify`. Diagnose the unread refusals: the analytic fillet plate, the O-ring bands, chamfer resize, chamfer on an inner wire. | Ledger and baselines committed and gated in CI. |
| 1. Normalization | Layer 1, with the exactness policy's tolerance and deviation report. | The 14 NURBS planes and the rational half cylinder read as elementary. No exact fixture changes. |
| 2. Delete, analytic neighbours | Layer 2 for analytic kept faces, exact intersections, branch disambiguation, face merging, run-out vertices, the independent witness rung. | Through slot and both pipe-tee fillets (the existing fixture and a fresh one) delete to the sharp tee. Every feature in the matrix deletes by face set. A wound whose neighbours meet along two branches near it (two crossing cylinders) refuses `ambiguous_closure`. |
| 3. Delete, NURBS neighbours | Layer 2 with NURBS kept faces and sampled intersections under the policy. | A delete on each corpus file's recognized groups. |
| 4. Recognition | Layer 3, and the run-out fit fix. | A tee filleted fresh after the fix and round-tripped through STEP is recognized at R2, R4 and R10. The existing R10 fixture (0.053 mm) is recognized in the approximate tier with its bound reported. Hammer holder fillets that meet the bound are recognized; the rest stay unproven, each with a typed reason. |
| 5. Edits | Layers 4 and 5: chamfer resize, blend resize on any recognized blend, feature move, copy and pattern. | Every row of the matrix edits. The existing R10 tee fixture resizes to R8 and R12 by delete plus rebuild, against a tee filleted fresh at that radius. Copy and pattern leave the original in place (material checked at the original and at every instance). |
| 6. API | Layer 6 bindings and contract tests; hand-off to OpenZCAD. | Bindings in the WASM package with contract tests through both batch envelopes. |

Phases 1 and 2 are independent and can run in parallel. Phase 5 needs
phases 2 and 4.

## Measures

- Zero `wrong` results in the qualifiers and the corpus ledger: a result
  that builds and differs from its twin is P0.
- The corpus ledger's editable-face rate, per file and overall, cannot fall
  in CI.
- Every refusal is typed with a reason that names the face or edge.
- Interactive budget: a delete or edit on a part of up to 200 faces
  previews in under 200 ms at the median (to be measured in phase 0, not
  assumed).

## WASM size

Layers 2 to 5 are core and add code to the kernel. Each PR states its growth
in a `WASM-Size:` line, as the size gate requires. Normalization at import
runs in the translator (`lazy:io`); a recognizer that only reads documents
could move to a lazy module later.

## Risks

- **Tangent and near-tangent re-intersection.** A run-out tip is tangent
  contact, where intersection branches are ill-conditioned. The tip vertex
  is kept as it is, never recomputed.
- **Branch selection.** A pair of carriers can meet along several curves.
  An ambiguous closure refuses instead of choosing, and the witness is built
  without the prediction, so a wrong branch cannot confirm itself.
- **Normalization corrupting trims.** A carrier swap that keeps stale
  pcurves builds faces that look right and evaluate wrong. Conversion
  rebuilds and checks trims, all or nothing.
- **Extending NURBS faces** is never exact. Phase 3 is gated on the policy.
- **Destroyed supports.** A blend that consumed a whole face cannot be
  undone. This is a typed refusal, as in Parasolid.
- **Blend-on-blend ordering** without history can be cyclic. Refuse such
  groups rather than guess an order.
- **Tolerance creep.** The policy bounds and reports deviation. The
  qualifiers' oracle keeps its own tight bands, so a looser recognizer
  cannot hide a wrong result.

## Decisions

Approved by the owner on 2026-12-18:

1. The [exactness policy](#exactness-policy): recognize features bounded
   within `t₁ = max(0.01 mm, 1e-3 · R)`, and offer delete-and-rebuild edits
   on ones bounded within `t₂ = max(t₁, 1e-2 · R)`, with the bound reported.
2. Normalization at import is on by default for editable imports and off
   for plain viewing imports.
