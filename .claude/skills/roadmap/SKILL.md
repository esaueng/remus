---
name: roadmap
description: Use at the start of an autonomous or unsupervised session to pick what to work on, when deciding whether a geometry case is worth chasing, when a task looks like something a past session already tried, or before claiming a case is closed. The sanctioned work-selection doctrine: what is open and ready, what is terminal, the chase filters, and the acceptance bar.
---

# Roadmap: choosing what to work on

This is the sanctioned work-selection doctrine for autonomous sessions: which
work to chase and which to skip, what is TERMINAL (do not re-attempt without
new tooling), the bar a case must clear to be called closed, and the lessons
past campaigns paid for. It is deliberately short. The narrative behind every
closed row — the digs, the refuted theories, the tool-era scores — lives in
`docs/kernel-maturity/campaign-history.md`, which nothing loads by default.

## This is a LIVING document: maintenance is mandatory

When a session **closes, defers, or discovers** a work item, it MUST update the
master queue (`docs/kernel-maturity/roadmap.md`) in the
same PR, and this file whenever a filter, a TERMINAL entry, a trap, or a
lesson changes. A stale doctrine is worse than none: past sessions burned large
budgets rediscovering dead ends this file was supposed to name. Keep every
entry here to ONE line with a pointer (a test path, a PR number, a source
file) that carries the detail; put the story in `campaign-history.md`, never
here.

The `#[ignore]` inventory is the load-bearing artifact behind any "deferred"
claim. Regenerate and reconcile it before quoting one:

```bash
rg -n -A2 '#\[ignore' crates/    # filter the doc-comment false hits by hand
```

## When to use

- Starting a session with no assigned task and needing to pick high-value work.
- A task resembles something that may already be tried, closed, or proven impossible.
- Deciding whether an analytic-recovery or parity case is worth the budget.
- Before writing "this case is closed" anywhere.

## The north star

**Serve OpenZCAD.** Remus's consumer is the OpenZCAD web/desktop CAD application
(`esaueng/OpenZCAD`, `packages/kernel-adapter` pins `remus-wasm` from this repo's
committed package). The bar is the one OpenZCAD's users feel: exact analytic results,
watertight manifold output, correct volumes, and interactive-speed booleans on real
modeling chains. Verification is IN-REPO: the full workspace suites (including the
wasm contract tests), the `crates/io/tests` fixture corpus, `approx_census`, the
corpus gauntlet scoreboard (`tools/gauntlet`, results branch), and the criterion
benches.

The gridfinity layout tool, its scenario matrices, and the brepjs head-to-head
bench were the upstream project's harness and were retired on 2026-08-20; any
"tool-side re-probe pending" note in the history is closed-as-not-applicable,
and the engine-side fixture named beside it is the bar. The gridfinity-derived
`*_inmem` fixtures and the wasm `gridfinity_tests` module stay: they are generic
hard-geometry regression coverage with no external dependency.

## The queue lives in the master roadmap

Work selection starts from `docs/kernel-maturity/roadmap.md` — the single priority, dependency and implementation-status authority for P-Class,
Open Kernel, bridge and performance work. The old status files are redirects;
specifications and audits are supporting references. Pick by the session workflow there, then apply THIS file's filters, TERMINAL list, and
acceptance bar to whatever you picked: the roadmap doc governs *what* is open, this
file governs *how* to chase. Before claiming anything: `gh pr list --state open`,
and read the last scheduled runs (Corpus Gauntlet, Fuzz Smoke, Mutation Testing)
— a red proof job nobody looked at is not proof.

`docs/kernel-maturity/industrial-parity.md` is the non-owning competitive
overlay: it says where a row stands against the reference kernel and which
master row owns the gap, never what is open — never claim work from it
directly; claim the owner row it points at.

## The priority filters (rules with reasons)

1. **Chase operations that RE-CREATE an existing analytic surface type. Do NOT chase
   ops that INVENT a blend or approximation surface.** A boolean or revolve result face
   is a trimmed patch of an *input* surface, so it is always closable with the right
   split. Fillet and chamfer walls, general sweep and loft side faces, and offsets of
   NURBS input introduce a NEW surface with no closed form; they are fundamentally
   approximate. See `analytic-preservation`.
2. **Solve the NARROW case (coaxial, perpendicular, equal-radius), not the general
   problem.** Every primitive-boolean win was gated to one specific configuration and
   defers to the generic marcher otherwise. Sessions that reached for a general solver
   burned budget and shipped nothing.
3. **Prefer work with a stable primitive repro over work that needs tooling first.**
   The four primitive-boolean cases (stable repros in
   `crates/operations/examples/approx_census.rs`) were picked over the tooling-blocked
   scoop case for exactly this reason.
4. **After ANY GFA or boolean change, run the FULL workspace suite (including the
   wasm gridfinity contract tests) plus `approx_census` before claiming anything.**
   Scorecards rot silently; a stale one once hid a regression through a whole
   release. (Historically this filter demanded a tool-side scenario re-probe; the
   tool is retired — the in-repo fixture corpus is the scoreboard now.)

## TERMINAL cases: do not re-attempt without the named missing primitive

Several past sessions burned large budgets rediscovering these. Each needs a component
that does not exist yet; without it, stop.

- **Equal-radius perpendicular cylinder-union RENDER.** The exact seam is a
  self-touching figure-eight (a genuine non-manifold singularity, odd Euler). The
  shipped artifact (#1008: analytic B-Rep whose marched-NURBS seam dodges the touch,
  plus exact closed-form volume) STANDS. Needs a face-split-at-pinch primitive on a
  periodic wall, or a periodic-aware crossing-holes mesher. There is no
  `exact_cylinder_cylinder` symbol; do not go looking for one.
- **Sphere equators must remain exact circles (F6).** Primitive equator arcs now
  have explicit native trims, and the no-seam splitter accepts qualified complete
  equator partitions. General spherical arrangements remain open; the earlier
  box-sphere seam-plane fit (#1006) remains a separate bounded path.
- **Gridfinity scoop fuse (3x3 scoop+label+lip).** Root: a lip-foot cone must be split
  with a coordinated staircase cone-split plus bracket-cap re-trim sharing the new edge;
  every one-sided attempt regresses. Many sequential autonomous passes exhausted.
  Parity is already MET via a correct-but-slow mesh fallback (this is perf-only). Note:
  STEP-faithful in-memory repros now EXIST (`crates/io/tests/scoop*_inmem.rs`); the old
  "needs serialization tooling first" framing is stale. The real blocker is the
  coordinated split.
- **Snap-clip deepened-notch case — formerly terminal, CLOSED on both faces**
  (fixture `crates/io/tests/deepened_wall_opening_inmem.rs`; the plane-face union
  handles all-Line openings only — arc-bounded openings still bail, extend only
  when a repro demands it). Kept here so the name is not re-chased.
- **A universal smarter merge-key for duplicate edges. PROVEN UNBUILDABLE.** The
  gridfinity lip corner (chord + arc, same endpoints) MUST merge; the torus-box in-tube
  lens (line + co-endpoint arc) MUST stay distinct. No merge-key discriminant separates
  them; the distinction is global. Sanctioned pattern: splitter-side midpoint splits,
  per case, so no two edges share both endpoints, and leave
  `merge_duplicate_edges` (in `crates/algo/src/builder/builder_solid.rs`) alone. Control
  the geometry you emit; do not make the shared merge smarter.
- **A periodic seam through a removed patch can fold an otherwise correct
  boundary into overlapping UV sheets (F3).** A signed boundary integral can
  still read correctly while classification, Gauss integration and meshing
  disagree. For qualified full cylinder charts, move the artificial seam only
  after whole-carrier bounds prove the new meridian clear; preserve the rim
  carriers and their source ownership. Pin both sides with independent material
  probes and raw mesh closure (`regress_opseq_rotated_cylinder_cut.rs`).
- **A major-arc cap can wind opposite its endpoint polygon (F5/F12).** At the
  synthesized-cap writer, use the signed native conic span with bounded curve
  area and exact endpoint-chain authority. A vertex-only Newell test can
  reverse a valid curved cap. Pin opposing coedges independently: both volume
  routes can agree while the cap remains topologically misoriented.
- **A spherical trim needs its retained region, not the first meridian's chart
  (F6).** Qualify whole native arcs before hemisphere meshing; use oriented
  great-circle containment for qualified concave trims and boundary queries.
  Agreeing volume routes do not prove material or raw mesh closure.
- **Offset conic rim uses must follow their signed stored spans, and pointed
  walls need the apex seam (F9/F14/F15).** Cap and lateral consumers must agree
  on native traversal (`offset/src/loops.rs`, `check/src/util.rs`,
  `regress_opseq_offset_wall.rs`).

- **An equatorial boundary does not locate a hemisphere interior (F10).** Qualify the complete signed native circle partition before sampling its represented side; shared cylinder-rim synchronization may scale with each native arc span only on qualified complete circular two-rim bands, preserving the edge sampler and grid budget; stepped/CDT boundaries keep their established density (`regress_opseq_sphere_cylinder_fuse.rs`).

- **A holed hemisphere must qualify every hole, and a convex-hull radial bound cannot certify a long spline arc on a large sphere.** One unqualified extra hole sends the face to a path that skins it. A hull never beats the chord sagitta `R·θ²/8`, so certify the rational residual's Bernstein coefficients instead of loosening the edge tolerance (`regress_opseq_torus_sphere_fuse.rs`).

## Open items with a repro

The `#[ignore]` inventory (recounted 2026-12-09 on `40dc0dee` plus B288's
un-ignore: 52 actual attributes in 29 files, all in `algo`, `operations`, `io`, `heal`, `math`,
`wasm` and `remus`; the 25 doc-comment mentions of `#[ignore]` filtered out by
hand) splits by the ignore reason as written. Listed, not re-run.
Since the 2026-12-04 count at `7ba39088` (50 in 29), B366 added four ready
repros in `regress_sphere_box_pole_collar.rs`, and B371's `solid_volume`
witness and B288's raised parallel cut run un-ignored.
Since the 2026-11-23 count at `bccdad52` (53 in 31), B267's two witnesses
(the G1 chain round the corner arcs and bracket F6, #1968) and B289's
thread-cone witness (#1973) run un-ignored; since 2026-11-14 the witnesses of
B264, B265, B266, B269, B270, B274, B275 and B276 to B278 run un-ignored.
**21 open engine witnesses**, each with an owner row:
- `regress_sphere_box_pole_collar.rs` ×3: polar-pocket and tilted collars
  meshing under the sphere (B370 ×2), a rim near the axis meshing open (B374);
- four B26 property ready-repros in `operations/tests/prop_boolean_invariants.rs`:
  finding 13 sphere–torus ×3 (B38) and finding 20 sphere–cone (B33);
- `qualify_boolean_anisotropic.rs` (P-Class 2.6);
- `regress_opseq_sphere_box_cut.rs` ×2 (F13 equator coedge sense, P-Class 8.1);
- `regress_opseq_sphere_torus_orientation.rs` seed 1146 at 1e-3 (B38);
- `remus/tests/bracket_campaign.rs` every-edge r2 (B268);
- `regress_shelled_wall_rim_notch.rs` seam beside the sections' vertex (`solid_volume` route) and
  `algo/src/builder/face_splitter/left_out_tests.rs` long-edge slack (B265
  residuals, named in its evidence);
- `video_parity_full_order.rs` A4 chamfer 5 (B272) and
  `io/tests/video_workflow_baseline.rs` (B273);
- STEP audit repros `io/tests/step_roundtrip_mambo_b1_repro.rs` (O1.1d) and
  `step_roundtrip_hammer_holder_repro.rs` (O1.4a);
- `qualify_offset_interference.rs` ×3 (5.7b): slotted and finned prisms have
  no plain-offset construction at a legal distance and refuse their folds
  untyped; a hollow frustum refuses a legal inward offset
  (`separation_unproven`). The #1545 cylinder pass-through (O4.4) is closed
  there.

**31 manual runs:**
- slow, exhaustive or differential (11): `boolean/tests.rs::staircase_fuse_with_cylinders`,
  the B53 17,150-input sweep, the B51 60-draw torus–cone sweep, `math/src/fma.rs::long_random_differential`,
  `io/tests/classify_engine_oracle.rs`, `math/tests/differential_line_torus.rs`
  soak, the two `gear/hindley_wheel/hob_oracle_tests.rs` verbatim searches,
  and `sweep_shelled_wall_rim_notch.rs` ×3 (two-revision sweeps);
- measurements and timing (7): `regress_unify_scaling.rs` ×2 (#284), the
  PERF-H03 table in `heal/src/fix/duplicate_faces.rs`, `axial_replay_perf.rs`,
  `prepared_group_edit.rs`, `wasm/src/bindings/snapshot_tests.rs` and the
  O2.3d section-grid work probe
  (`algo/src/builder/face_splitter/shadow/tests.rs::work_of_a_section_grid`);
- print-only diagnostics (10): `profile_intersect.rs` ×3, the two #696 dovetail
  probes, the four `diag_*tangency*` probes, and the O2.3d budget-equality
  probe (`operations/tests/research_o23d_budget_equality.rs`; the defect it
  measured is fixed by #1719 and pinned by `regress_arrangement_routing_budgets`);
- external fixtures (3): `io/tests/gecko_bottom_chamfer.rs` ×2
  (`REMUS_VIDEO_FIXTURES`) and the cumulative Gecko document writer in
  `wasm/src/bindings/prepared_group_edit/tests.rs` (`REMUS_CUMULATIVE_GECKO_DOC`).

The B10, B51, B55, B61, B62, B64–B67, B69–B71 and B79 witnesses that earlier
snapshots listed as failing are no longer ignored, and their rows record Done
(B79 in source). Re-run landscape diagnostics with `--ignored --nocapture` before
re-opening a case, and re-run a witness 3× before quoting it as still failing.
Current work lives in the master roadmap; closed narratives live in
`campaign-history.md`.

The `modifier_ops` fuzz red that stood from 2026-08-16 to 2026-09-02 was the
harness's own option-honoured floor misreading a correct 0.05 fillet on an
800 u³ body, not a kernel defect (fixed in #223; seed committed at
`fuzz/corpus/modifier_ops/fillet-small-radius-on-large-disjoint-body`).

## Durable lessons (one line each; the story is in `campaign-history.md`)

- **Fewer evaluations or faster special-case arithmetic do not establish workflow speed;** planar carriers need not repeat derivative bits, and shuffled first-N operand mixes are diagnostic only; require native controls and matched packaged evidence before retaining an optimization (`docs/performance/store-local-holder-rebuild-2026-10-28.md`).
- **A NURBS carrier with a coplanar control net is the plane it is; recognise it before FF/EF/face-info, and gate that recognition on exact planarity:** applying the trimmed-extent and chart-crossing machinery to a genuinely curved import paved 12,408 noise crossings and broke its splitter (`helpers::planar_nurbs_as_plane`, PR #396). Also: never feed a NURBS knot span to the arc-chord formula as radians (`tessellate/nonplanar.rs` grid sizer).
- **Prune NURBS pairs with conservative boxes that are result-identical by construction:** control-net box (convex hull) on the face side, endpoint-padded edge box on the edge side, gate at a multiple of every threshold the scan uses, and count survivors with a `perf-counters` scaling guard (`phase_ef.rs`, `distance.rs`, PRs #394/#395).
- **Blend resize identity requires construction support lineage plus a complete unique boundary incidence map:** a rebuilt band is not automatically a preserved face (`crates/operations/tests/journal_resize_blend.rs`); removal additionally requires complete boundary merge/deletion coverage, and broader regions refuse the journaled path.

- **A total exact face map induces edge/vertex history by incidence, but only where incidence is unique;** shared incidence (torus seams, a sphere's equator ring) must stay typed unresolved, and seams are parametrisation artifacts the offset engine rebuilds elsewhere, so a nearest-geometry oracle misjudges them (`crates/operations/src/boundary_evolution.rs`, `qualify_offset_entity_evolution.rs`, B18).

- **Journal setup belongs inside the operation transaction:** `journal_begin` can publish an outstanding global barrier before geometry runs; refusal must restore it (`crates/operations/tests/journal.rs`, shell/split and boolean/pattern unpublished-history regressions).

- **`main` CI runs are cancelled by the next merge in a burst** (`ci.yml`
  `cancel-in-progress` keyed on ref, B22): a `main` merge with `conclusion:
  cancelled` has no verdict; re-run it before quoting "green on main".
  B22 repaired the cancellation policy; this remains a historical evidence lesson.
- **A `log::warn!` is not disclosure:** the pre-B21 plain entry points handed back
  a mesh-fallback solid with only a log line; B21 now makes those paths exact-only. Read `BooleanOutcome` or use
  `ExactOnly` in any verification, never the bare handle.
- **Call CI workflows from the same commit (`uses: ./.github/workflows/<file>.yml`), never pin a reusable workflow to a SHA:** the retired fleet callers were SHA-pinned, and a pin to a pre-squash branch commit dangled once squash-merge plus branch deletion removed it, failing Classify Changes on every later PR with `fatal: path ... exists on disk, but not in ...` (PR #499). A CI change now takes effect in its own PR (`docs/ci-cadence.md`).
- **The mutation oracle is per package, so a kernel helper pinned only by `operations` or `io` regressions is unmeasured:** the B32/B33/B39 phase-FF helpers surfaced 172 weekly survivors until algo-level tests with closed-form oracles pinned them (`crates/algo/src/pave_filler/phase_ff/helper_oracle_tests.rs`, `docs/kernel-maturity/mutants-algo-ff-2026-09-25.md`).
- **cargo-mutants 27 discovers `.cargo/mutants.toml`, not a root-level config;** verify real default selection and stale-path refusals with `scripts/test-mutants-scope.py` before claiming mutation scope (B19).
- **Deterministic STEP emission sorts unordered face, void-shell, and hole-loop aggregates by arena ID but never sorts coedges;** coedge sequence carries boundary traversal semantics (`crates/io/src/step/writer.rs`).
- **Public profile construction must use the strict wire-to-face path;** the low-level plane-from-points builder is not a collinearity validity gate (`crates/remus/src/model.rs`, PR #225).
- **Performance baselines start from measured stack families, not a guessed loop list;** O3.1's 3% census and native-only Criterion map live in `docs/kernel-maturity/o31-inner-loop-baseline.md`.
- **Exact rational conic twins do not preserve angle-linear parameter speed;** compare positions after projection plus tangent direction and curvature, and use a deterministic one-sided radial derivative at revolution poles (`crates/math/src/surfaces/swept/tests.rs`, PR #189).
- **A quadratic discriminant within 1e-12·b² of zero is a tangency: return the double root directly** — splitting the fp dust straddles the contact by its square root (~1e-9 relative), far above a 1e-9·scale vertex band; and a post-check whose samples land exactly on face boundaries must use the boundary-included membership test (`crates/operations/src/project_curve.rs`, P-Class 7.4).
- **Bezier clipping must rebuild the fat line from the CURRENT sub-segments at every depth (fixed 2026-09-25, B10):** re-using the parent control polygon made every clip a fixed centred shrink that dropped off-centre roots silently; judge termination, Newton, merge and overlap-vs-tangency in model space, and separate a tangent contact from an overlap by second-order (tangent + curvature) agreement, never Hausdorff alone (`crates/math/src/nurbs/bezier_clip.rs`, `crates/geometry/tests/b10_curve_curve.rs`).
- **A sampled Hausdorff overlap test must measure each sample to the other window's CURVE, not to its samples (fixed 2026-10-02, B19 F3a):** coincident arcs with different parameter speeds were charged half a sample spacing and came back as 49 overlap fragments plus 55 point hits (`crates/math/src/nurbs/bezier_clip.rs::check_overlap`).
- **Search-strategy mutants change work, not answers; pin them with a test-only call counter and hand-derived counts (B19 F3a):** `RecurseFrame` in `bezier_clip.rs` counts `bezier_clip_recurse` calls and asserts `depth` is the recursion level, which killed the clip-threshold and depth-bookkeeping survivors no closed-form answer could (`crates/math/src/nurbs/bezier_clip/mutation_oracle_tests.rs`).
- **An overflow shortcut must reproduce the comparison it replaces (fixed 2026-10-02, B19 F3a):** the infinite-threshold chaining clique joined finite points whose squared distance overflows, and the walk's scan then dropped them from the output (`crates/math/src/nurbs/intersection/chaining.rs::chain_with_clique`).
- **A curve lying IN a surface resolves every seed as a hit (no overlap model in `intersect_curve_surface`);** a constant-coordinate "transversal" test config can be coincident — check the direction against the surface normal before believing a spray (`crates/geometry/tests/b10_curve_surface.rs`, B10).
- **Extrema Newton must keep the residual-times-curvature term (fixed 2026-09-25, B10):** Gauss-Newton overshot 2x at an ellipse minor vertex (orbit), 3x at a hyperbola vertex (diverged) and went singular for parallel closest tangents; assert stationarity (a right-distance/wrong-point answer passes otherwise), backtrack on a halved residual as well as on distance (distance alone resolves the foot to sqrt(eps)), and derive a closed-form query's minima before trusting "the vertex is closest" (`crates/geometry/src/extrema/`, `crates/geometry/tests/b10_conic_distance.rs`).

- **Tightening a section to its opposing face's true extent exposes arrangement gaps the overlong section masked;** a curved face must pre-split sections at its own wire vertices, and a section arc's endpoint-T test must use the true curve, not its chord (deepened-notch foil, PR #363).
- **Exact circular trims on bilinear/Coons caps are vacuous — a planar section of one is a hyperbola or ruling line, never a circle;** curved cap holes stay typed-refused (with rollback), chase the certified iso-rect class or converged-approximate paths instead (`crates/operations/tests/qualify_b12_annular_coons.rs`, B12).
- **An arc's Green's-theorem span cannot be read off its endpoint angles alone:** a bite into a planar face runs clockwise in the face frame, so a counter-clockwise endpoint span integrates the complement; measure the span in the recognized curve's own parameter and let the traced midpoint pick the way round (B81, `check/tests/regress_planar_recognized_arc_direction.rs`).
- **A closed-rim fillet that passes validity can be the mirror-image blend;** check that the ball centre sits inside the material and that the removed volume matches Pappus — the plane–cone arm shipped a flared-foot torus behind validity-only tests (B67, `blend/src/fillet_builder.rs::closed_rim_oracles`).
- **A test that accepts `None` or "any direction" kills no mutant;** the existing SSI tangency tests did, so the B19 marcher survivors ran free — build the exact case (a cylinder resting on a plane, a saddle cut by its tangent plane) whose answer is a closed form (`math/src/nurbs/intersection/tests.rs::marching_oracles`).
- **A surviving branch-flip mutant can be the fix (B19 F3b, 2026-10-02):** `null_directions` divided by the smaller diagonal and returned a non-null for `[[1, 1], [1, 1e-20]]`; solve quadratics with the cancellation-free root pair, and assert nullity `|Q(t,t)| <= 1e-12·‖Q‖` rather than "some direction" (`math/src/nurbs/intersection/surface_marching/oracle_tests.rs`).
- **A harness that queries a positional handle after a boolean can measure the discarded exact-pass intermediate:** a rejected GFA body stays at handle 2 while the disclosed fallback lands at 3 or 4, and the intermediate is the one target-dependent piece; follow the returned handle (B57, `parity-matrix.mjs::resolveSolidPick`).
- **Replay a fuzz artifact natively and print BOTH measurements before believing its message;** an assertion that formats one reading twice reads exactly like a no-op that never happened (`modifier_ops`, 2026-09-02).
- **Not every scenario failure is a boolean fallback.** Tessellation density,
  shared-rim meshing, and face orientation produced whole failure families with
  zero mesh fallbacks; capture the actual boolean traffic and replay operands
  natively before assuming GFA.
- **Print operand free/over-edge counts before diagnosing any replayed
  capture.** Ray-cast parity against a non-closed operand is undefined; one
  whole goma iteration was spent "debugging" the classifier on malformed input.
- **The by-edge-id manifold gate and `validate_solid` are blind to
  position-duplicate free edges and nested same-orientation faces.** Any
  watertightness claim needs the position-quantized check; `solid_volume` being
  translation-variant is the cheap detector for a doubled boundary.
- **Marched/fitted section geometry is good to ~1e-6; every exact-tolerance
  (1e-7) gate it meets needs a weld-scale (100·tol) band.** Four separate gaps
  in one family (weld anchors, T-splits, on-plane checks, junction discs).
- **A marched trace along a TANGENCY is a co-endpoint duplicate of the exact
  rim the pair already carries; no weld band closes a duplicate, drop it at
  emission** (`phase_ff::is_marched_trace_of_tangent_rim`; the hammer shifted
  intersect closed natively as a spur and leaked 4 free edges on wasm32,
  O1.5 cell `contract/hammer-shifted-intersect`, PR after #627).
- **The face splitter is a web of mutual calibrations.** On any
  `face_splitter` or section/clip change run ALL foils: d4, honeycomb pcut3,
  divider-lip, the nub fixtures, cylinder-slot, groove-mouth, junction-disc.
  Each has caught a discriminant that the target case alone blessed.
- **A curved face an earlier cut trimmed is not its height band:** a hole or a bay in a cylinder wall broke the FF extent, the ray-cast wall model and the splitter dispatch at once, so classify a grid of the OPERAND against its primitives before debugging the cut that consumes it (B7, `operations/tests/regress_b7_section_pave_attachment.rs`).
- **A section loop strictly inside a plane face's OUTER wire can still cross one of its holes;** a shortcut that admits closed loops against the outer polygon alone carves overlapping holes, and an all-planar mesh fallback is nearly as compact as the exact result, so only the disclosed quality shows it (B79, `operations/tests/regress_b79_holed_plane_internal_section.rs`).
- **A notch thinner than the separation distance (`100 · band`) is welded away into a valid unchanged solid, not refused:** a section entering a face for less than a sample pitch needs exact witnesses (its boundary crossings) to survive phase FF's prefilter, and the lens it bounds with the boundary edge must then be read against `section_tolerance` and refused by name below `separate` (B266, `phase_ff.rs::trim_torus_oval_to_box_face`, `operations/tests/regress_torus_contact_windows.rs`).
- **A partition check that skips a surface type hides its splitter's failures from the rescue that already exists:** a cone lateral closed its seam-straddling notch the long way round the rim and nothing measured it, while the same failure on a cylinder went to the certified chart re-partition; giving the chart a cone carrier and measuring cones closed every seam placement (B270, `periodic_chart.rs`, `chart_certificate.rs::ChartMap::Cone`, `regress_b52_box_cylinder_rim_notch.rs`).
- **A section is carried only if a chain of edges follows it at many samples, not because one point of it, or each sample, is near some edge:** a steep cylinder's seam, a line as long as the face beside every closed section, stood in for its dropped sections at their midpoints, so the certified re-partition never ran; a seam now counts only where it follows every sample. Holding every line to the band instead refused the verified hammer opening replay (B265, `face_splitter/mod.rs::sections_left_out`, `left_out_tests.rs`).
- **Splitter interior points of notched or symmetric pieces land on
  feature-plane intersections by construction;** classification must survive
  on-plane samples (`classifier/ray_cast.rs` per-ray degeneracy re-cast).
- **Any coverage or containment test that decides a section's fate by interior
  sampling is blind to overhang at the ends;** use exact interval math where
  the salvageable fraction can be arbitrarily small. The same aliasing class
  killed straight sections in the phase-FF AABB pre-filter (goma, #1224).
- **Stored `start_uv` and hole-wire pcurves can be fitted in a foreign frame,
  and a wire can mix pcurve orientation conventions;** any new polygon consumer
  samples 3D through the `PlaneFrame` instead. Do not widen fixes into
  `sample_wire_loop_uv`.
- **A centroid is not an interior point for concentric or non-convex wires;**
  hole removal in tessellation needs per-wire interior seeds and even-odd
  depth by geometric containment (stored winding cannot classify them).
- **A wire with no angular gap is a wrapped face;** any consumer that
  polygon-approximates it inherits the parity flip.
- **Two tube-wrapping torus rims bound an oriented band, not ordinary holes;** preserve opposite traversal through Fuse and integrate the retained side (`pclass_torus_notch_orientation.rs`). Closed pierce sections are band rims too: trace them as one-edge band loops, the φ-winding check still deferring non-wrapping disc holes (B45, `crates/operations/tests/regress_torus_pierce_band.rs`).
- **Full mesh area + zero boundary/non-manifold edges + volume deficit + zero
  inverted normals = sparse-interior deep chords, not winding.**
- **When a range and a mask disagree, instrument both before blaming either**
  (the torus band split: `face_uv_bounds` was right, the second consumer
  unwrapped only `u`).
- **Fix at the layer that owns the artifact.** Do NOT "restore" out-of-domain
  NURBS extrapolation to fix a caller, and do NOT silence a predicate with a
  kernel-wide numerical change; bisect the fork-local commits to locate, then
  fix the caller (`sweep_miter::compute_frames`, the bezier-clip degenerate
  AABB exit).
- **The greedy wire walker is chaotic in junction-level geometry;** fix
  junction identity everywhere first, then partition health follows. A
  "graze" heuristic keyed to face extent is blind to corner-window exits.
- **Test a boolean result's VERTICES, never its bounding box:**
  `solid_bounding_box` bounds a trimmed curved patch by its untrimmed surface.
- **`classify_point` answers `Outside` for three of a plain `make_box`'s eight corners, so a containment gate must decide the boundary by certified distance and only the interior by classification** (`operations/src/boolean/nary.rs::closed_solid_holds`, P-Class 4.8).
- **A geometrically closed splitter loop can still carry the wrong stored winding;**
  normalize selected cylinder outer/inner loops against the carrier normal before
  duplicate-edge merge (`builder_solid.rs`, B15).
- **A volume band wide enough to hide an operand is not an oracle;** pin
  closed forms, inclusion–exclusion sums, and ray-cast classification.
- **`log::debug!` inside `fill_images_faces.rs` does not emit** (cause
  undiagnosed): log-based probes there read as a false zero; use an env-gated
  `eprintln!` and do not commit it.
- **Re-extracting an older commit over a tree with newer build artifacts makes cargo silently skip rebuilding dependencies** (commit-time mtimes read older than the artifacts, so a whole bisection round re-ran the wrong code) — verify attribution runs with cold builds in fresh dirs, never overwrite-extracts (M6 gauntlet census, 2026-10-02).
- **Check capture-directory mtimes before replaying mixed capture dirs;** a
  stale pre-fix operand cost one full iteration.
- **The reference kernel's snapshot pins are kernel-specific.** Triangle
  counts below a pin are benign density difference; 10× above is a defect;
  a volume that disagrees with a pin can be Remus being MORE exact (the
  snapClip clip volume, the K0.1 parabolic fillet file).
- **Rigid-motion paths must carry a placed carrier's frame, not rebuild it default-aligned:** re-creating a moved sphere from center + radius silently un-rotated it, tilting the equator against its hemispheres and breaking pole choice and CDT bounds three ways (B41, `crates/operations/tests/regress_sphere_transform_frame.rs`, PR #495).
- **Adaptive quadrature over sampled trims needs a face-level error budget and knot-aligned cells:** a per-interval relative test starves on sub-ulp slivers next to seams, and NURBS cells straddling knots converge algebraically (one hammer face, 161 s → 10 s once aligned); uniform full-revolution tilings can also be exact by symmetric cancellation, so assert the error envelope, not raw monotonicity (B20, `check/src/properties/face_integrator/adaptive.rs`).
- **A fixed composite rule capped at N uniform patches straddles the knots of any carrier with more spans, and then no order converges:** align its cells to the knots too, breaking `u` where a trim segment crosses a `v` knot as well, or real faces stall near 1e-7 (B166, `face_integrator.rs::integrate_knot_aligned`).
- **A ring's vertices cannot certify it a latitude:** a closed circle edge has one vertex, and a tilted ring's vertices can share a `v`; read the curve's own samples before clipping a band at it, or the band is cut at the vertex and the rim subtracted twice (B371, `face_integrator.rs::full_revolution_hole_vs`).
- **A watertight coarse mesh can be two wrong sides erased:** a pole-holding sphere patch meshed as its complement at every scale, and the boundary weld plus coincident-triangle removal cancelled it against the neighbour; per-face attribution with weld/dedupe off shows the real mismatch (B40, `tessellate/sphere_pole_patch.rs`).
- **A mesh that closes at preview deflections can be a T-junction the sub-deflection gap filler papered over:** judge closure at the scale-derived deflection too, and give every wall the developed-chart mesher cuts at its seam (cone as well as cylinder) the pool pre-split of seam-crossing hole loops (B51, `tessellate/solid.rs` stage A4, `regress_b51_toruscone_seam_pierce.rs`).
- **A measurement route chosen because another is known wrong must never fall back to it:** `solid_volume`'s closed-mesh gates fell through to the rectangle on an open mesh, and a width sweep mixing routes carried the whole route error into its differences; the open case now takes the exact Gauss integral or refuses typed (B54, `crates/operations/tests/regress_volume_open_mesh_route.rs`).
- **Holed planes are all CDT-triangulated before any Steiner splice runs:** a boundary Steiner point one holed plane inserts must be split into an already-meshed holed-plane neighbour, not only spliced into the edge chain for later faces (B54, `tessellate/solid.rs::split_triangles_spanning_boundary_splits`).
- **A position-only `FaceSpec` mints `Line` edges, so a curved wall bounded by one carries chords that still validate:** the variable fillet's exact wall measured 824.4 against 826.2 because its end edges were chords, not because the fit was loose — sample the wall's boundary edges against the wall before calling a volume gap fit tolerance (B61, `crates/operations/tests/regress_variable_fillet_chord_end_trim.rs`).
- **A seam that stops a blend chain walk is either a genuine surface transition (cross it) or a same-surface split (stop):** check outward normals pairwise plus an actual surface change before refusing; the equal-radius corner degenerates to a sphere with a singular Jacobian and needs the closed form (sequential fillet, `crates/blend/src/g1_chain.rs`, PR #496).
- **A loose mesh oracle hides load-bearing densification:** at twice the deflection the curved-trim rows, NURBS-rail rows and torus rim densify all looked optional, and a 2 % volume band hid a bore wall sagging 397 × the deflection; hold each wall to the deflection its mesher promises and a closed mesh's volume to a closed form within the chord slab (B19 tessellate tranche, B69/B71, `tessellate/tests/mutation_oracles.rs`).
- **A closed-form volume is exact to round-off, never to a particular double:** the B78 body-local reference moved the bored-box direct closed form one ulp (`…f4` → `…f3`) and broke a consumer `toBe(8000 − π·16·20)`; neither reference is bit-stable under translation (+2 ulp at (37, −91, 13)), so a consumer pins a ulp bound, and a kernel change is never justified by one double (F4, OpenZCAD#522).
- **Since PERF-D03 (#922) a tessellation stream identifies geometry, not a kernel call:** the same body built from different arena handles meshes byte-identically, so a consumer spy that matches streams to count tessellations double-counts the evolution probe's copy — count per solid handle and deflection (F4, OpenZCAD#522).
- **cargo-mutants `--file` is ignored under the committed `.cargo/mutants.toml`;** scope a file with `-F` (regex on the mutant name) or drop to `--no-config` for the listing, and verify with `scripts/test-mutants-scope.py` before quoting a count (M2 proof tranche, 2026-10-01).
- **An unexamined tail is a plan problem, not a verdict:** a sharded mutation run that times out reports its remainder as unexamined — carry that tail into the next in-diff set or a catch-up shard matrix instead of quoting the reachable prefix (M2 proof tranche, 84 unexamined in one shard, 2026-10-01).
- **A gate inside a chain of interval checks shows only when every later check stays decided:** the curved clip's event-order mutants survived because the midpoint, material-sample and native-range checks refused the same near-coincident input; model the chain in a few lines to find a chart (subnormal or 2^60-wide) where only the targeted gate decides, and reach constructor-pre-empted gates through deserialized NURBS (B19 F3c, `crates/algo/src/pave_filler/curved_section_clip/tests.rs`).

- **Periodic seam adjacency needs DCEL twin owners, never close endpoints:** distinct close rulings retain two physical sectors and exact source spans; a single real ruling stays a boundary (`arrangement/oracle_tests.rs::close_distinct_rulings_preserve_topology_area_and_source_spans`).

- **A crossing the engine certifies and then leaves out must reach the result's gate as points to classify, and a chord polygon must never judge a feature thinner than its sagitta:** two parallel cylinders came back from an exact cut as the blank, closed and valid, because the dropped cap circles left nothing a structural gate could see, and the retry that kept them lost the lens again against a 96-chord rim wherever it missed a polygon vertex (B288, `boolean/material_witness.rs::certified_crossings_agree`, `fill_images_faces.rs::MaterialLoop::exact_side`).

## Subsystem trap notes

- **heal `fix_duplicate_faces` IS implemented** (solid-scoped, `crates/heal/src/fix/solid.rs`,
  returns `Status::DONE2`), not a no-op stub. It compares only centroid, normal, and
  edge count, so it can miss true-but-differently-wound duplicates; do not rely on it
  for subtle cases. Verify current state before quoting either way.
- **heal traps now live in the `heal` skill** (unify revert guard PR #1131, sew wire-use rewrite PR #94, closed-curve sampling commit `8b52ea7f`).
- **offset traps now live in the `offset` skill** (thick-solid inversion PR #89, collapse refusal PR #86, torus analytic cell `a6200976`).
- **sketch traps now live in the `sketch` skill** (NaN-fold convergence PR #453, scale-relative `check_jacobian_central`, solve vs `solve_detailed` publishing).
- **The v1 fillet default was flipped to v2-first (2026-07, product decision):**
  `try_fillet` now tries `blend_ops::fillet_v2` first, rolling-ball second,
  bevel last. The v1 engines remain as fallbacks and behind `filletVariable`.
- **The v1 fillet deprecations are entangled with the public wasm API.**
  `operations/src/fillet/mod.rs::fillet` and `fillet/rolling_ball.rs::fillet_rolling_ball`
  are `#[deprecated]` yet still reached through the wasm `fillet` binding, via
  `wasm/src/helpers.rs::try_fillet` (it tries `fillet_rolling_ball` and `fillet` in its
  engine-preference chain). Migrating them changes public behavior; that is a product
  decision, not safe cleanup. The offset v1 path was already dropped in #850.
  `offsetSolid` now routes through the non-deprecated `offset_v2::offset_solid_v2`. See
  `fillet-blend` and `wasm-bindings`.

## Acceptance bar for a geometry campaign case

Every box before "closed":

- [ ] **Exact analytic result** where the inputs are analytic (typed faces, single to
      low-tens face count, not hundreds).
- [ ] **Watertight** tessellation (zero boundary edges).
- [ ] **Manifold** B-Rep (every edge used by exactly two faces, Euler balanced).
- [ ] **Full workspace suites green, INCLUDING** `cargo test -p remus-wasm --lib gridfinity`
      (running only algo/io/operations has shipped a gridfinity regression before).
- [ ] **Regression fixture shipped** with the fix (STEP or arena `.bin`; see `testing`).
- [ ] **Census clean or improved:** the row flips FALLBACK to analytic
      (`cargo run --release --example approx_census -p remus-operations`).
- [ ] **No perf regression** on the criterion benches touching the changed path
      (`cargo bench -p remus-operations` — compare against the prior run's saved
      baselines; the retired tool-side head-to-head is no longer part of the bar).
- [ ] **Release published** when user-facing (see `release-flow`).

## Anti-patterns

- Do NOT re-attempt a TERMINAL case hoping this time is different; it needs the named
  missing primitive, not another pass.
- Do NOT reach for the general solver when the narrow case is what parity needs.
- Do NOT call a case closed on an "exact analytic" census row alone; the census does not
  check correctness (see `analytic-preservation`).
- Do NOT quote a "deferred" or face-count claim without regenerating the inventory;
  it rots silently.
- Do NOT close, defer, or discover an item and leave the queue unchanged.
- Do NOT write a dig narrative into this file; one line and a pointer here, the
  story in `campaign-history.md`.

## Related skills

`analytic-preservation` (the chase filters in depth), `debugging-doctrine`
(before any multi-pass dig), `solid-verification` (the acceptance oracles),
`testing` (fixtures and ready-repros), `fillet-blend` (the blend traps),
`release-flow` (shipping a user-facing close), `parity-benchmarking`
(RETIRED-HISTORICAL — capture recipes only). History:
`docs/kernel-maturity/campaign-history.md`.

- **A fresh document owner must not call the public constructor's global cache enablement again;** preserve module cache configuration and leave old checkpoint/sketch/prepared state with its owner (`wasm/src/bindings/arena.rs::document_copy_preserves_disabled_module_reuse_configuration`).
