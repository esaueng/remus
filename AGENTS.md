# Working agreements

Complete the requested work. Infer scope from context, make reasonable
implementation choices, and continue until finished or genuinely blocked.
Keep investigation-only requests read-only.

An explicit request or prior approval authorizes that action. Do not ask
again. Ask only when consequential ambiguity remains or an additional action
falls outside the authorized scope. Complete independent work while waiting.

Follow repository conventions. Keep changes focused. Preserve units,
tolerances, defaults, formats, and public contracts unless changes are
required. Label approximations and flag breaking changes or new dependencies.

Run required checks and tests proportional to the change. Add regression
coverage for bug fixes. Do not weaken assertions or bypass protections.
Attempt routine recovery from missing tools or Git refs before reporting a
blocker. Distinguish local validation from production verification.

Keep secrets, private instructions, and identifying information out of shared
artifacts. Inspect staged content and metadata before committing. Use the
approved repository Git identity.

## Delivery

- Use a branch and a ready-for-review pull request for repository changes.
- A merge request authorizes the identified pull request’s merge and its
  existing automatic deployment. Mention that consequence and proceed
  without another confirmation.
- The owner standing-authorizes an agent session to arm auto-merge on a pull
  request it opened once that PR is done (green on its exact head, no
  conflict, every review thread answered and resolved), unless the PR carries
  the `hold` label. See the merge gate in `.claude/skills/pr-workflow/SKILL.md`.
- Before merging, verify the current head, mergeability, reviews, and required
  checks. Wait for pending checks. Existing approval remains valid for the
  authorized change.
- Bypassing CI requires explicit authorization for the specific pull request.
  Disclose affected checks and risks; preserve review requirements.
- Standalone production deployments and manual migrations require
  authorization. An explicit request to perform them is sufficient.
- Resolve the target repository, environment, and account from configuration
  and context. Ask only if the target remains ambiguous.

Report the outcome briefly, followed by verification, actual blockers, and
relevant links. Never claim an unverified result passed.

---

# Remus — Project Guidelines

Remus is an exact B-Rep solid modeling kernel: geometry, booleans, blends,
tessellation, and I/O, with a Rust API and a WASM/JavaScript API over the same
engine.

## Architecture

Strict layered Cargo workspace. Each layer depends only on layers below it.

```
L4: remus-wasm        → JS bindings (wasm-bindgen): the kernel module
L4: remus-wasm-io     → JS bindings for the file-format translators (own module)
L4: remus-render      → Offscreen GPU rendering (wgpu) to image + face-id buffer
L3: remus-io          → STEP, 3MF, STL, IGES, OBJ, PLY, glTF import/export
L3: remus-operations  → Booleans, fillets, extrusions, tessellation
L2: remus-algo        → GFA boolean engine, classification, intersection
L2: remus-blend       → Walking-based fillet and chamfer engine
L2: remus-check       → Classification, validation, properties, distance
L2: remus-heal        → Shape healing (analysis, fixing, upgrading)
L2: remus-offset      → Solid offset engine (global face-face intersection)
L2: remus-sketch      → 2D parametric constraint solver (GCS)
L1: remus-topology    → B-Rep data structures (arena-based)
L1: remus-geometry    → Curve sampling, extrema, geometry conversion
L0: remus-math        → Vectors, matrices, NURBS, predicates
```

### Layer dependency rules

Enforced by `scripts/check-boundaries.sh` — run before pushing:

| Crate | Allowed deps |
|-------|-------------|
| `math` | *(none — no workspace deps)* |
| `geometry` | `math` |
| `topology` | `math` |
| `algo` | `math`, `topology` |
| `blend` | `math`, `topology`, `geometry` |
| `heal` | `math`, `topology`, `geometry` |
| `check` | `math`, `topology`, `geometry` |
| `offset` | `math`, `topology`, `geometry` |
| `sketch` | *(none — no workspace deps)* |
| `operations` | `math`, `topology`, `algo`, `blend`, `heal`, `check`, `geometry`, `offset`, `sketch` |
| `io` | `math`, `topology`, `operations` |
| `render` | `math`, `topology`, `operations` (L4 leaf — the script also rejects any crate that depends on `render`) |
| `wasm` | all crates (`blend` only transitively, via `operations`) |
| `wasm-io` | `math`, `topology`, `operations`, `io` |

The script checks `[dependencies]` in each `Cargo.toml`. A violation fails the Repository Policy job (`Layer boundaries` check) in CI.

**Allowed `use` paths per crate:**
- `math/src/**` → only `std`, external crates
- `geometry/src/**` → `remus_math::*`
- `topology/src/**` → `remus_math::*`
- `algo/src/**` → `remus_math::*`, `remus_topology::*`
- `blend/src/**` → `remus_math::*`, `remus_topology::*`, `remus_geometry::*`
- `heal/src/**` → `remus_math::*`, `remus_topology::*`, `remus_geometry::*`
- `check/src/**` → `remus_math::*`, `remus_topology::*`, `remus_geometry::*`
- `offset/src/**` → `remus_math::*`, `remus_topology::*`, `remus_geometry::*`
- `sketch/src/**` → only `std`, external crates
- `operations/src/**` → `remus_math::*`, `remus_topology::*`, `remus_geometry::*`, `remus_algo::*`, `remus_blend::*`, `remus_heal::*`, `remus_check::*`, `remus_offset::*`, `remus_sketch::*`
- `io/src/**` → `remus_math::*`, `remus_topology::*`, `remus_operations::*`
- `render/src/**` → `remus_math::*`, `remus_topology::*`, `remus_operations::*`
- `wasm/src/**` → all `remus_*`
- `wasm-io/src/**` → `remus_math::*`, `remus_topology::*`, `remus_operations::*`, `remus_io::*`

### WASM module tiers

Every new roadmap capability declares its browser module tier in its roadmap
row or design doc **before implementation**:
`Tier: core | lazy:<module> | native`.

| Tier | Ships in | Use for |
|------|----------|---------|
| `core` | `remus-wasm`, loaded eagerly | Anything that edits the live session: handles, journal/evolution, persistent naming, checkpoints, transactions |
| `lazy:<module>` | its own package `remus-wasm-<module>`, reached through exact arena documents (like `remus-wasm-io`) | Document-in/document-out or session-independent work: translators (`lazy:io`), later the GCS solver, import repair, read-only analysis, drawings, PMI |
| `native` | not shipped to the browser | Server batch work, `remus-render`, corpus and qualification tooling |

- `core` is the exception and needs a reason: name the session state the
  capability edits. A lazy module never needs kernel handles, the journal or
  checkpoints; anything that does stays in core. GCS sketch *state* stays in
  core; only the solver is a lazy candidate.
- Only `remus-wasm-io` exists today. The planned `remus-wasm-sketch` and
  `remus-wasm-repair` modules come from the browser kernel size plan
  ([#1026](https://github.com/esaueng/remus/pull/1026)); read it before
  targeting one.
- No speed regression from size work. Consumers preload lazy modules at idle,
  so first use is no slower than a core call.
- Size review: read the CI "WASM Binary Size" comment on every wasm-touching
  PR. A kernel growth above 64 KiB raw requires a `WASM-Size:` line in the PR
  description naming the capability and its tier, for example
  `WASM-Size: +120 KiB raw, curve projection (P-Class 7.4), Tier: core (writes the journal)`.
  The `WASM Size Gate` job in `CI Pass` enforces it.

## Module Map

Quick reference — find the right file for any task:

### L0: math (`crates/math/src/`)
| Task | File(s) |
|------|---------|
| Points, vectors, matrices | `vec.rs`, `mat.rs` |
| Planes | `plane.rs` |
| NURBS curve evaluation/manipulation | `nurbs/curve.rs` |
| Bit-identity oracle for `NurbsCurve::evaluate`'s basis buffer against the verbatim pre-widening evaluate, degrees 1–12 (tests) | `nurbs/curve/eval_stack_oracle_tests.rs` |
| Compact band storage for NURBS interpolation | `nurbs/banded.rs` |
| NURBS surface evaluation; `ExactForm`, the closed form a rational surface exactly is, as recorded by the engine that built it; the optional generating record of a fitted surface (kept by clones, dropped by any new net, ignored by equality and the derived serialization) | `nurbs/surface.rs` |
| Generating records of fitted surfaces (`SurfaceGenerator`; the equal-radius boss corner's rolling ball): the flat number form the arena, snapshot and STEP formats store, validated on read (finite, the frame orthonormal to 1e-10 either handedness, positive radii and target, strictly increasing stations); bitwise comparison; placement by a similarity | `nurbs/generator.rs` |
| Bit-identity oracle for `NurbsSurface::evaluate`'s u/v basis buffers against the verbatim pre-widening evaluate, degrees 1–12 (tests) | `nurbs/surface/eval_stack_oracle_tests.rs` |
| Bit-identity oracle for the loop-based `evaluate` contraction, the lane first-order solve, the allocation-free `normal`, the fused `evaluate_and_partials_from`/`point_and_normal(_with)` and the per-axis `first_order_at` tables against the verbatim pre-change code, degrees 1–5, 9 and 11 (tests) | `nurbs/surface/contraction_oracle_tests.rs` |
| The cached periodicity flags against the control-net comparisons kept verbatim, `with_control_points` against `NurbsSurface::new` on copied knots and weights bit for bit, and their work counts: one net comparison per surface, no knot-vector comparison per sample (tests) | `nurbs/surface/shared_storage_tests.rs` |
| NURBS knot insertion/removal | `nurbs/knot_ops.rs` |
| Certified NURBS reduction contracts and interval Bernstein bounds | `nurbs/reuse.rs`, `nurbs/reuse_bounds.rs` |
| Bounded parallel curves for monotone planar spline profiles | `nurbs/planar_offset.rs` |
| Opt-in curve/surface knot simplification and U/V removal | `nurbs/reduction.rs`, `nurbs/reduction/tests.rs` |
| Certified adaptive Hermite cubic approximation | `nurbs/cubic_fit.rs`, `nurbs/cubic_fit/tests.rs` |
| Certified piecewise cubic Hermite fit of a parametric curve with a closed-form fourth-derivative bound (C¹ double-knot B-spline, proven remainder) | `nurbs/hermite_fit.rs`, `nurbs/hermite_fit/tests.rs` |
| Certified NURBS fits of screw-motion sweeps: helices and swept surfaces sharing one span plan, so neighbouring fits match bit for bit (twisted extrusions, helical gears) | `nurbs/screw.rs`, `nurbs/screw/tests.rs` |
| Certified NURBS fits of conical screw sweeps (a screw motion whose radius changes linearly with the advance): each point carried with its radial direction, a closed-form fourth-derivative bound, surfaces as the sweep of a curve and its radial net on one span plan (tapered threads) | `nurbs/conical_screw.rs`, `nurbs/conical_screw/tests.rs` |
| Bezier decomposition | `nurbs/decompose.rs` |
| Bezier clipping intersection | `nurbs/bezier_clip.rs` |
| Closed-form oracles for the Bezier-clip helpers and recursion work counts (tests) | `nurbs/bezier_clip/mutation_oracle_tests.rs` |
| Curve/surface fitting (LSPIA) | `nurbs/fitting.rs`, `nurbs/surface_fitting.rs` |
| Bit-identity oracle for the cached-basis LSPIA loop against the verbatim old loop (tests) | `nurbs/fitting/lspia_oracle_tests.rs` |
| Bit-identity oracle for surface LSPIA's best-iterate result against every iterate of the verbatim old loop (tests) | `nurbs/surface_fitting/lspia_oracle_tests.rs` |
| Point projection onto curves | `nurbs/projection.rs` |
| Surface projection on a band whose parameter speed jumps between knot spans (a walked blend band): rail points where undamped Newton cycles reached by the descent retry, which answers only on reaching the point (off-band points and the review witnesses, a stall on a clamped edge and a step across a 2⁻²⁴ span, stay failures for the caller's reseed), trials whose weights underflow rejected unread, feet measured on the public `evaluate`; converged projections unchanged bit for bit (tests) | `nurbs/projection/descent_tests.rs` |
| Self-intersection detection | `nurbs/self_intersection.rs` |
| 3D curves (Line, Circle, Ellipse, Parabola, Hyperbola) | `curves.rs` |
| 2D curves (Line2D, Circle2D, Ellipse2D) | `curves2d.rs` |
| Analytic surfaces (Cylinder, Cone, Sphere, Torus) | `surfaces.rs` |
| Bit-identity oracle for the analytic surfaces' trig-taking `point_and_normal_trig` against their verbatim pre-change `evaluate`/`normal` (tests) | `surfaces/trig_oracle_tests.rs` |
| Exact swept-surface carriers (revolution, linear extrusion) | `surfaces/swept.rs` |
| Surface-surface intersection | `nurbs/intersection/` (mod, surface_marching, surface_seeding, curve_surface, plane, line, chaining, tests) |
| Hand-placed oracles for intersection-point chaining: grid walk, adjacency (tests) | `nurbs/intersection/chaining/mutation_oracle_tests.rs` |
| Intersection-point chaining against the previous byte-hashed grid and neighborhood deduplication, including saturated cells and exact ordering ties, and the grid path against the all-pairs scan path bit for bit from the grid threshold up (random clouds, clusters, duplicates, lattices at three scales) (tests) | `nurbs/intersection/chaining/grid_lookup_oracle_tests.rs` |
| Line/NURBS root completion: span-block hull tree, Bézier extraction, de Casteljau root isolation for crossings the seed grid misses | `nurbs/intersection/line/subdivision.rs` |
| Narrow-bump line crossings against an independent graph-bisection oracle (tests) | `nurbs/intersection/line/bump_oracle_tests.rs` |
| Line/NURBS reach certificate (a line no knot span's control hull comes within the solver's hit reach of returns no hits without the seed scan or Newton) against the grid and completion passes it skips, bit for bit: random, near-miss and far-origin lines on flat, many-span bicubic and rational surfaces at three scales and far placements; declined, hits kept, on the review's reproducers: coordinates near `f64::MAX`, knots a few ulps decreasing, negative weights through serde, out-of-range lines (tests) | `nurbs/intersection/line/certificate_tests.rs` |
| Closed-form oracles for the SSI marcher's private branch geometry (tests) | `nurbs/intersection/surface_marching/oracle_tests.rs` |
| Analytic-analytic intersection | `analytic_intersection.rs` |
| Bit-exact oracle for the ray-torus quartic solver's Durand–Kerner cycle jump (tests) | `analytic_intersection/quartic_cycle_tests.rs` |
| General analytic marcher scale invariance: an off-axis sphere–torus pair finds both section loops, its fitted splines on both carriers relative to their size, at scales 1 to 1e-3 in both operand orders; a narrow band of a unit cylinder, a pair finer than the corrector's precision and a small pair 1e5 out each march one closed loop, as on main; two loops closer than ten march steps (a cylinder through a thin torus tube) both survive in both orders, a seed in a loop's closing gap is not marched again, and a sphere through a torus tube (0.001 to 0.3 on a unit torus, 1e-4 on a 0.01 torus) marches each loop once round the tube, by a winding oracle over the fitted curves, while a gentle loop along a 1e-4 to 0.1 tube still closes once round the axis, and twin loops along the top and bottom of tubes 1.25e-3 to 1.25e-5, closer than a step, both come back, while a thin-tube band seeded at grids 32 and 128 marches its loop within 1.25 times the corrections of `51e96110`, as do coincident cylinder bands, and a 0.18 sphere through a 1.9e-4 tube marches each of its two loops once (tests) | `analytic_intersection/marcher_scale_tests.rs` |
| General analytic marcher loop closure: a tilted r 7 cylinder band through an r 73.5 sphere, whose closing step stopped `9.3e-5` short of its seed (#2374), marches one closed loop whose fitted spline stays within the `1e-9` fit residual of both carriers, with no span under a twentieth of the median (tests) | `analytic_intersection/marcher_closure_tests.rs` |
| Bounded cylinder pairs: where the stored origins' rounding reaches the sampler's clamp, a call with both bands reads the pair about the axes' closest points and keeps that reading only once the marched sections' qualification proves both its directions within the bands (every sample and evaluation on the section, every section point in the bands traced, an empty reading included), each band read within the section's conservative extent along its axis (`(r₁ + r₂ + |d|) / sin θ` about the closest points, widened by a bound on their rounding, so origins `2⁵²` out never turn a band holding the section into a proof it is empty), else refuses it to the marcher, and a bounded call with one band left out is qualified over that extent, never the marcher's default range (#2370 recheck: a 2⁵² pair read empty, a sliver with the round's band left out proved empty over `[−1, 1]`; both refused or exact, both orders; #2370 second recheck: the 2⁵² pair moved to `y = 0.75`, whose coverage cells rounded to a half-unit grid about the far stored origin, read about the band's middle with each cell's rounding charged (exact both orders), and the sliver with the round's origin at `2⁵²⁰`, whose extent is not finite, refused; #2370 review: a hole dipping `0.0045` into a round's crest, its oval narrower than a grid step, read empty; a trim `1.2e-4` wide holding no probe let readings `6.8e-4` off through; both refused or exact for every axis sense, both orders; the hammer pair with both origins `30 000` along their axes read its crest node as a gap, `2.9e-6` off: now read as at its section, in every placement, either axis reversed, both orders; no far bounded reading of the raised or lowered hole, `1e-10` to `1e-3`, at scales `1e-2` to `1e2`, off the section, where the stored-origin reading was up to `1.2e-3` off); readings about the stored origins (every ordinary placement, every unbounded call) unchanged bit for bit, the hammer touch, the drill touching a fillet and the bar × drill tangency family included; pairs both algebraic readings refuse (axes not parallel to rounding), marched and then qualified against the transverse field `D = F₁ − F₂` along the first wall (not wall residuals, which near tangency miss a point `8e-6` off the section): samples and evaluations within the `1e-6` fit target, each evaluation step (adaptively halved) within the local single-arc radius, no branch traced twice, open traces ending at a band edge, every section point in both bands (a zero-width band included) covered by a bounded cell subdivision proving cells off the section on the wall, else `ConvergenceFailure`; a trace's stretch before a band edge counts only as walked along its own branch from its end, and only the fog of a tangency (where no foot resolves in `f64`) beside such a walk is let through unproved; the field measured from the axis points at the band's middle (their exact offsets from the axes charged to its rounding), so a stored origin far along an axis widens no fog; held to an independent double-double reading of the stored surfaces in both operand orders (radius-5 axes at sine `1e-4`, radii one ulp apart: exact or refused; a sine `9e-7` pair whose march is empty: refused, never empty; accurate branches kept by their own steps; trimmed and narrower-than-two-steps bands keep every branch, a dropped one refused; a hole touching a round's crest on its trim kept, its samples on the closed-form section; branches beside a near-tangency in sliver bands, an arm a trace end does not vouch for, a zero-width band, and an arm beside the tangency with the round's origin at `x = 41` and 30 000 along its axis (and nearby trims): refused or traced through closed-form witnesses; the replay pair 30 000 along the axis refused or exact through witnesses on both branches and across the section's turning point; parallel, coincident, empty, algebraic and unbounded results unchanged bit for bit) (tests) | `analytic_intersection/bounded_cylinder_tests.rs` |
| Cylinder-pair sampler's hidden gaps (#2375 follow-up): a discriminant dip between two windows the samples read firmly (`disc > tol` either side) splits them wherever the gap it opens between `c1`'s ruling and `c2` passes the tangency band `1e-9 · (r₁ + r₂)` (the tangent-contact gate's) and the discriminant's rounding, not only below the absolute `-tol` clamp in squared lengths; the K10 bridge and slot read as two loops and one at scales 1 to `1e-3`, every seam, both orders, the full-scale readings and refusals, the tangency band and exact tangency, and the nearly parallel pairs (whose discriminants lie inside the clamp) the clamp's own bit for bit; firmness read as root resolution, a length (`rounding / (4a √disc) ≤ tol / 16`), not an absolute `1e-7`, and a dip the stored origins' rounding hides re-read about the axes' closest points (decisions only: samples and fits stay about the stored origins); a dip neither reading resolves, window tips within the fit target across a gap, or a neck whose branches pass within the fit target refused (`ConvergenceFailure`, which stops the marcher too) (#2375 review: the bridge 2000 and 5000 out at a hundredth of the scale and at `7e-4` where it lies read two loops; scales `1e-2` to `1e-5` at six placements, every seam, both orders, bounded and not, read the true count or refuse; nearly parallel pairs far out the clamp's own; round 4: a neck whose sampled branches lie past a band (bounded calls only, every point beyond the same edge by twice the window's spread, the fit target and the weld band) is read by the clamp alone, as before #2375, so trimmed pairs clear of their contact are not refused, scales `1e-2` to `1e-4`, along the bar or not, each trim, both orders; a neck inside or near the bands still refused; each refusal counted by the thread's `UnresolvedSectionScope`, which the boolean's region, compound and evolution routes read to report it as `ExactOnlyUnattainable`; round 5: a scope, bound to its thread (neither `Send` nor `Sync`, refused at compile time by its doc examples), counts only its own thread's refusals) (tests) | `analytic_intersection/tangency_gap_tests.rs` |
| Certified line–torus contacts: the exact centre-relative chart (power-of-two scaling, error-free `origin − centre`), plain and double-double ball arithmetic, Bernstein/Descartes root isolation of the unexpanded quartic `G² − 4R²N`, and the one map to the caller's parameter (`Finisher::settle`): windows with `f64` ends whose exact chart images carry certified signs, pairwise disjoint, resolved only when they hold one root; roots the parameter cannot separate fused into one contact of known parity | `analytic_intersection/line_torus.rs` |
| Ball arithmetic against exact integer arithmetic and cancelling identities, the three round-3 review lines, exact tangencies as unresolved windows, the caller-parameter map against integer arithmetic (and at subnormal and overflowing parameters), every window end's sign read back in the wide quartic (tests) | `analytic_intersection/line_torus/tests.rs` |
| Line–torus roots from origins up to 10 000 tube sizes away and raw directions 1e-5 to 1e4 long, against a bisection reference; an exact tangent's window holding the contact, set by the torus not the origin's distance (tests) | `math/tests/regress_line_torus_far_origin.rs` |
| Line–torus contacts against the double-double reference: the reviewed near-triple ray, seeded asymptotic, exterior, interior and quadruple tangents and lines either side of them, exact tangencies as the only unresolved contacts, every window of every harness family holding exactly its roots, shallow chords as resolved pairs (tests) | `math/tests/regress_line_torus_contacts.rs` |
| Independent double-double line–torus reference (quartic from its quadratics, critical points by bisection, roots bisected on the tube implicit), the seeded line families (and those at the limit of the caller's parameter), the judge that compares `ray_torus` hits with it, and the window judge for the contract of the caller's parameter (test support) | `math/tests/line_torus_reference/mod.rs` |
| Exact sign of the line–torus quartic at an `f64` parameter, in dyadic big-number arithmetic (test support) | `math/tests/line_torus_reference/exact.rs` |
| The line–torus contract in the caller's parameter (review round 4): four crossings eight spacings of `t` apart on a torus `1e15` out, two crossings in the cells either side of one `f64` as one even contact, a far torus shrinking through the spacing of `t` with closed-form windows, an overflowing parameter (tests) | `math/tests/regress_line_torus_caller_windows.rs` |
| Differential harness: `ray_torus` against the reference over chords, near-tangent families either side of exterior, interior, asymptotic and quadruple contacts, thin tori, far centres, far origins and unnormalised directions; every window of `intersect_line_torus_contacts` against the contract of the caller's parameter with exact end signs (opposite across a resolved window holding one root, the stated parity across an unresolved one, disjoint windows, no separable roots in one window), also over tori `1e9` to `1e15` out and grazing lines `1e3` to `1e12` away whose crossings straddle the spacing of `t`; `LINE_TORUS_REPORT=1` prints the per-family tables, `window_contract_soak` (ignored) repeats from further seeds (tests) | `math/tests/differential_line_torus.rs` |
| Bit-exact oracles for the plane × torus section: the pre-change grid scan, greedy chaining and pipeline, grid line sign certificates (tests) | `analytic_intersection/plane_torus_oracle_tests.rs` |
| AABB / bounding boxes | `aabb.rs` |
| BVH (bounding volume hierarchy) | `bvh.rs` |
| CDT (constrained Delaunay) | `cdt/` (mod, insert, locate, constraints, collinear, adjacency, tests, tests/collinear_index, tests/flood_batch, tests/hole_grid, tests/off_axis_cap, tests/u_bracket_floor) |
| Exact integer in-circle sign for the CDT's undecided (cocircular) tests | `cdt/incircle.rs` |
| Differential oracles for the integer in-circle sign and the scanned duplicate lookup against `robust::incircle` and the eager grid (tests) | `cdt/tests/predicate_oracle.rs` |
| Differential oracle for constraint recovery: every CDT built again with the directed walk taken after `edge_exists` and the queue's crossings scanned from every triangle (`LEGACY_RECOVERY`), compared vertex, triangle and constraint for constraint on a cylinder-wall chart with sparse seams, random CDTs and the captured caps; fan and walk work counts (tests) | `cdt/tests/recovery_oracle.rs` |
| Convex hull | `convex_hull.rs` |
| Filtered exact predicates | `filtered.rs` |
| Float tolerance | `tolerance.rs` |
| Geometric predicates (orient2d/3d) | `predicates.rs` |
| Qualified ray–cylinder/cone/sphere intersection (cancellation-free quadratic, relative tangency band) and ray–torus (merged double roots as tangential): transversal/tangential/unclassified hits (RFC 0008 §3.2); `TangentPolicy::DropRelative` carries the GFA classifier's tangent-dropping cylinder/cone roots bit for bit, and `plane_parameter` the shared ray–plane parameter | `ray.rs`, `ray/tests.rs` |
| Ray-triangle intersection | `ray_triangle.rs` |
| 2D polygon offset | `polygon_offset.rs` |
| 2D polygon ops (clip, fillet, chamfer) | `polygon2d.rs` |
| Parametric geometry traits | `traits.rs` |
| NURBS basis function evaluation | `nurbs/basis.rs` |
| NURBS curvature (fundamental forms) | `nurbs/curvature.rs` |
| Surface evaluator (power-basis cache) | `nurbs/evaluator.rs` |
| Polynomial power-basis (Horner evaluation) | `nurbs/power_basis.rs` |
| Orthonormal reference frame | `frame.rs` |
| Surface curvature primitives (sign convention) | `curvature.rs` |
| Oriented bounding box (PCA + SAT) | `obb.rs` |
| Chord deviation arc discretization | `chord.rs` |
| Gauss-Legendre quadrature | `quadrature.rs` |
| Gauss–Kronrod rules (`gauss_kronrod_points`): the `(2m + 1)`-point extension of every Gauss order 1–20, its Gauss nodes the Gauss tables' bit for bit, generated in exact and 90-digit arithmetic by `scripts/generate-kronrod-tables.py` (`--check` verifies the committed table) | `quadrature/kronrod_table.rs` |
| Operation tolerance and resource policy | `context.rs` |
| Owned cache scopes: type-indexed cache parts and the thread's ambient scope (RFC 0009) | `context/cache.rs` |
| Deterministic hashing (seed-stable maps/sets) | `det_hash.rs` |
| Stable and unstable sorts compiled once for all comparators (`CompactSort`, for cold sorts; keeps WASM code size down) | `compact_sort.rs` |
| Correctly rounded `fma` that stays fast on `wasm32` (bit-identical to `mul_add`) | `fma.rs` |
| Structured diagnostics (category, code, `ToDiagnostic`) | `diagnostic.rs` |
| Qualified intersection results (contact kind, quality) | `intersect.rs` |
| 2D polygon booleans (union, intersection, difference) | `polygon_boolean.rs` |

### L1: geometry (`crates/geometry/src/`)
| Task | File(s) |
|------|---------|
| Uniform curve sampling | `sampling/uniform.rs` |
| Deflection-adaptive sampling | `sampling/deflection.rs` |
| Arc-length-uniform sampling | `sampling/arc_length.rs` |
| Curvature-adaptive sampling (NURBS) | `sampling/curvature.rs` |
| Surface grid sampling | `sampling/surface.rs` |
| Point-to-curve projection | `extrema/point_curve.rs` |
| Curve-to-curve distance | `extrema/curve_curve.rs` |
| Point-to-surface distance (analytic) | `extrema/point_surface.rs` |
| Segment-segment distance | `extrema/segment.rs` |
| Lipschitz global optimizer | `extrema/lipschitz.rs` |
| Circle/Ellipse/Line → NURBS | `convert/curve_to_nurbs.rs` |
| Analytic surfaces → NURBS | `convert/surface_to_nurbs.rs` |
| NURBS → analytic curve recognition | `convert/recognize_curve.rs` |
| NURBS → analytic surface recognition | `convert/recognize_surface.rs` |
| Algebraic qualification of affine degree-one NURBS plane patches | `convert/certified_plane.rs` |
| Conservative finite-domain bounds with explicit confidence | `bounds/` (mod, curve, surface) |
| Error types | `error.rs` |

### L1: topology (`crates/topology/src/`)
| Task | File(s) |
|------|---------|
| Arena & typed `Id<T>` handles | `arena.rs` |
| `Topology` struct (the arena owner) | `topology.rs` |
| Accounted topology and shared NURBS allocation estimates | `memory.rs` |
| Vertex, Edge, Wire, Face, Shell, Solid | `vertex.rs`, `edge.rs`, `wire.rs`, `face.rs`, `shell.rs`, `solid.rs` |
| Compound, CompSolid | `compound.rs`, `compsolid.rs` |
| Adjacency index (edge-to-face, face neighbors) | `adjacency.rs` |
| Builder helpers | `builder.rs` |
| Shape explorer (iterate children) | `explorer.rs` |
| PCurve registry | `pcurve.rs` |
| Topology validation | `validation.rs` |
| Narrow whole-interval SameParameter certificates | `validation/same_parameter_proof.rs` |
| Test utilities (`test-utils` feature) | `test_utils.rs` |
| Coedge — one directed use of an edge by a face boundary | `coedge.rs` |
| Loop — ordered cycle of coedges bounding a face | `face_loop.rs` |
| Transactional mutation (`run_transacted`, `run_validated`) | `transaction.rs` |
| Mutation-local undo log, scope marks, append-only guard (`run_append_only`) | `undo_log.rs` |
| Chunk/page COW comparison prototype (test-only, never shipped) | `cow_prototype.rs` |
| Nested savepoint state, failure injection, and stale-handle contract tests | `transaction/savepoint_tests.rs` |
| Differential oracle: the handle-slot-preserving restore with the arena restores it had before they were rewritten in place, kept verbatim, plus restore fixed points (tests) | `topology/restore_oracle_tests.rs` |
| Attribute store (names, colors, app ids) | `attributes.rs` |
| Append-only evolution journal | `journal.rs` |
| Persistent references and their resolver | `naming.rs` |
| One boundary walk for a face whose wires touch its outer wire: a torus band's touching cycles (seam slits, period-winding boundaries) spliced at the first visit of the shared vertex; on a cylinder only a unified boss wall's seam slit (one ruling both ways) and full-turn ring (a monotone chain of coaxial arcs compared over the whole cycle, optionally reached along a ruling), recognised from structure alone, only on a wall whose stored outer wire winds once round the axis (a partial wall has no periodic seam) and only in the exact boss-wall layout (the cycles connected to the outer wire through shared vertices are at most one slit and at most one ring, and all of them join; read from the set of cycles, never their order), joined at a vertex the walk passes once and kept only if the joined walk turns zero times round the axis, turns counted exactly over rational Bézier spans (unproven: no splice); every other touching cycle stays a hole | `touching_cycles.rs`, `touching_cycles/tests.rs` |
| Exact whole-topology images for session snapshots: every arena slot verbatim (retired tombstones, liveness), pcurve index, attributes, the whole journal with its recorded ticks; borrowed `image_view`, owned `to_image`, structurally validating `from_image` with a fresh cache lineage | `image.rs` |
| Image round trip, next-handle and journal-continuity parity, structural refusals (tests) | `image/tests.rs` |

### L2: algo (`crates/algo/src/`)
| Task | File(s) |
|------|---------|
| GFA entry point | `gfa.rs` |
| Store-local patch GFA (`boolean_patch`/`cut_patch`: face-subset store, tool pieces classified against the whole blank, open-patch cleanup without shell assembly; full assembly for an intersect) | `gfa.rs`, `ds/shape_store.rs`, `builder/mod.rs`, `builder/builder_solid.rs` |
| What one operation's section handling left out, for its caller's gates (`SectionDropScope`: dropped chains, uncertified charts, thin cap lenses, and a `CrossingProbes` for each crossing phase FF certified: the crossing with one step across the wall and one off the plane, read as a ladder of four `MaterialProbe`s whose steps halve level by level and end on a least reach of 1.25 linear tolerances, each read with an on-boundary band of a quarter of its step and never under one tolerance, so material thinner than the first step, down to 2.25 tolerances, still holds a point in each combination of the two operands' material; a scope keeps 1024 crossings and reports one it has no ladder for as unprobed, which every exact gate refuses) | `gfa.rs` |
| Boolean operation selection | `bop.rs` |
| Error types | `error.rs` |
| GFA data structures (Pave, PaveBlock, GfaArena) | `ds/pave.rs`, `ds/arena.rs` |
| Intersection curve data | `ds/curve.rs` |
| Face classification state | `ds/face_info.rs` |
| PaveFiller orchestrator | `pave_filler/mod.rs` |
| Shared PaveFiller phase helpers | `pave_filler/helpers.rs` |
| Exact-rational cylinder walls carried as NURBS (`rational_cylinder_wall`): the converted-wall fingerprint plus a certificate that every pole of both rings lies within the linear tolerance of the recovered cylinder's ideal net (one circle's square of poles square to the axis, translated by one common column), the axis read from the columns or the rings' diameters, whichever is longer, and the weights' departure from the exact `1, 1/√2` pattern (each ring's common factor cancelled, the rounding of `1/√2` charged, so a wall of radius 1e12 stays NURBS) and the certificate's rounding charged to the same budget, independent of the wall's height; nonparallel or tapered columns, moved odd poles, oblique and elliptic walls stay NURBS (#2091) | `pave_filler/helpers.rs` |
| Cylinder-wall recognition against nets with the fingerprint that are not cylinders (leaning columns, odd poles moved on either ring, an oblique sweep, an anisotropic scale along the frame's bisector, an odd weight 5e-13 off at radius 1e7, a radius of 1e12) and true walls at radii 1e-3 to 1e7, placed up to 2e6 out, tilted, reversed in u or v, rigidly moved, 1000 wide and 0.03 tall, and with either ring's weights rescaled by 1 ± 2⁻⁴¹ on a wall a million long (tests) | `pave_filler/helpers/cylinder_wall_tests.rs` |
| Isolated curved NURBS section clipping and whole-span bounds | `pave_filler/curved_section_clip.rs`, `pave_filler/curved_section_clip/bernstein.rs`, `pave_filler/curved_section_clip/tests.rs` |
| Section-curve paves on trimmed analytic curved faces (B7): pave vertices on a holed or bayed face's trimming edges split the section block, and leaves certified off the face are dropped (uncertain leaves are kept) | `pave_filler/section_paves.rs` |
| One-sided exclusion at a resolved section endpoint: isolated native trim graphs, whole-interval chart velocity bounds and strict transverse flow; contact uncertainty bounded by arc length at linear tolerance | `pave_filler/section_paves/endpoint_certificate.rs` |
| Read-only shared ruled-section discovery with original native traces and certified physical trim windows | `pave_filler/curved_section_clip/discovery.rs` |
| Phases VV/VE/EE/VF/EF/FF | `pave_filler/phase_*.rs` |
| Bounded algebraic events for an actual Line/Sphere carrier pair | `pave_filler/phase_ef/line_sphere.rs` |
| Pave block splitting + edge creation | `pave_filler/make_blocks.rs`, `make_split_edges.rs` |
| FaceInfo population | `pave_filler/fill_face_info.rs` |
| Builder (face splitting + assembly) | `builder/mod.rs`, `builder/assemble.rs` |
| Face splitting (UV-space); exact line/arc planar loop containment (`point_in_planar_loop`) | `builder/face_splitter/` (mod, containment, conversion, edge_splitting, sampling, special_cases), `builder/classify_2d.rs` |
| Exact-curve chart arrangement: certified noding and leaving sectors, region tracing and holes, interior witnesses outside the curve enclosures; distinguishes unsupported inputs from failed certificates; two straight pieces that are one segment (found by sorting the straight pieces, `n log n`) declined before the certificate, which can never separate them | `builder/face_splitter/chart_arrangement.rs` |
| Curve enclosures in plane, cylinder, cone and torus charts: positive-weight Bezier and conic hulls, interval velocity cones, adaptive noding and node-sector proofs (adversarial tests) | `builder/face_splitter/chart_certificate.rs`, `builder/face_splitter/chart_certificate_tests.rs` |
| Torus, cylinder and cone faces opened along their seams, sections (and cylinder and cone rulings, placed only when both ends lie within the tolerance of the one ruling in model units, a failed certificate then leaving the face to the established split) and boundary pieces partitioned by the chart arrangement; primary torus path and cylinder and cone rescue, with separate failed-certificate diagnostics; a `scaling_` guard on 20 000 rulings welded onto one node pair | `builder/face_splitter/periodic_face_chart.rs` |
| Cylinder faces trimmed by holes or a bay in the outer wire, or plain partial-turn walls (a failed certificate leaves those to the established split), partitioned by the chart arrangement in their continuously lifted `(u, v)` cell (holes and sections cut at the cell's seam lines; rulings placed only when both ends lie within the tolerance of the one ruling in model units, measured in the carrier's own frame, the rounding taken from the tolerance) | `builder/face_splitter/trimmed_cylinder_chart.rs` |
| Positive-weight NURBS sections certified outside planar or cylindrical face material before the left-out rescue check; crossing, hole-domain and separating-direction controls | `builder/face_splitter/section_clearance_tests.rs` |
| Planar line/circle face re-partition when the established split contains spurs, omits sections or fails its area consistency estimate; straight sections admitted (declined when a weld would move an end past the tolerance, measured from the plane's own origin, the rounding taken from the tolerance), a failed certificate then leaving the face to the established split | `builder/face_splitter/plane_chart.rs` |
| A circular section (a drilled hole's rim) whose own vertex is its only contact with its planar face's boundary, written into the outline instead of left as a hole wire sharing a vertex with it; applied to every splitter result, with exact clearance from every other outer and inner edge | `builder/face_splitter/outline_touch.rs` |
| Lifted torus, cylinder and cone parameter rectangles recognized from iso-parameter boundary curves; exact periodic chart membership | `periodic_chart.rs` |
| Cylinder faces bounded only by rulings and by arcs of circles across the axis (a boss wall unified across a block's top, its bottom rim stepping round the block) read exactly by arc-crossing parity along a ruling: every breakpoint a vertex's own chart angle, a rim tilted off the axis's normal plane read as one level only when its rise fits the margin; trim membership for the ray-cast classifier and an interior point for the builder's face sample (refused when none is decided); undecided within a band plus a margin (stated tolerances, rounding at the face's coordinate magnitude) of the boundary, read round the axis as the angle of the chord it spans, and on any ruling crossed an odd number of times; a face whose margin is over a sixteenth of its radius or of its arcs' height range, or spans a chord whose angle is over a sixteenth of its widest arc, is not read | `ruling_trim.rs` |
| Boundary wires of an analytic curved face as outlines in its `(u, v)` chart, lifted continuously along the wire: chart-point containment and model-point distance, each chord with a whole-interval deviation bound (NURBS via rounding-inclusive Bernstein bounds; no bound, no exclusion); a cylinder wire's outline read from its stored p-curves (`pcurve_outline`, in the developed chart, each p-curve sampled over exactly its trim and through its knots, its chord bounded; none for a wire with an edge storing no p-curve); the builder keeps a cylinder face's interior sample the ruling trim does not read only where both the projected and the p-curve outlines (refined to the sample's clearance when the coarse ones cannot tell) decide it on the face, clear of every stated boundary tolerance, trying after the sample and the chart box's middle, along a few chart columns, first the outer outline's middle on each, then the middle of every stretch of the face (in its outer outline, out of its holes), longest first (a wall notched past its middle or holed across it; holes only add candidates), and refuses it otherwise, when that tolerance is over a sixteenth of the radius or chart extent, or when a wire mixes edges with and without stored p-curves | `chart_trim.rs` |
| Refined section-exclusion outlines: chords split until certified within the target, a chord whose parameter midpoint already lies past the target (evaluation and chord rounding charged, control nets within `2^100`) split without its certificate, the same chords examined and the same outline as certifying every chord | `chart_trim.rs` (`exclusion_loop`, `MidpointTest`) |
| Differential oracle: refined outlines against the verbatim pre-change `exclusion_loop` bit for bit on NURBS-bounded cylinder holes (exact rational rims, bowed cubic rulings with uneven weights) at scales 1e-3 to 1e3, at the origin and 1e6 out, over error sweeps and targets a hair below a chord's midpoint deviation, the same chords examined; the memo's hits, misses and key fields (tests) | `chart_trim/exclusion_oracle_tests.rs` |
| Opt-in memo of refined cylinder-wire outlines, a part of the owner's cache scope (RFC 0009) keyed on the exact bits of the cylinder, the error target and the wire's edges (bit-identical hits; the WASM kernel enables it) | `exclusion_memo.rs` |
| Native equator partition and whole-interval circular rim coverage oracles | `builder/face_splitter/special_cases/equator_partition_tests.rs` |
| Isolated exact-event UV arrangement and cylinder-strip quotient | `builder/face_splitter/arrangement.rs`, `builder/face_splitter/arrangement/` (geometry, regions, periodic) |
| Shadow differential of the legacy special-case emitters against the arrangement adapters (O2.3d step 0; test and `perf-counters` builds only, measures and never changes a result) | `builder/face_splitter/shadow.rs`, `builder/face_splitter/shadow/tests.rs` |
| Work probe for the arrangement adapters' budget policy: least march/queue/segments per face, per-phase steps, sizes and adapter-vs-legacy timings (O2.3d; test and `perf-counters` builds only, inert until `REMUS_SPLITTER_WORK_LOG` is set) | `builder/face_splitter/shadow/work.rs` |
| Production UV arrangement dispatch and guards | `builder/face_splitter/arrangement_prod.rs` |
| Closed-form oracles for the splitter's periodic-lateral and sphere-collar shortcuts (tests) | `builder/face_splitter/closed_form_split_tests.rs` |
| Closed-form oracles for the plane multi-loop gate: circles compared as discs against each other, inner-wire openings and the outer outline (tests) | `builder/face_splitter/closed_loops_separation_tests.rs` |
| Bounded cylinder arrangement adapter | `builder/face_splitter/arrangement_cyl.rs` |
| Closed-form oracles for the rim-chain splitter, the orphaned-rim detector and the cone-lateral dispatch (tests) | `builder/face_splitter/rim_chain_oracle_tests.rs` |
| Hand-placed oracles for splitting a plane-face hole where sections end inside its edges: split points, untouched holes left whole, one hole of a row, only points of an edge split it, and section ends closer than the arrangement's weld refused rather than merged (tests) | `builder/face_splitter/hole_split_tests.rs` |
| Hand-placed oracles for the splitter's left-out section guard (`sections_left_out`): a section counts as carried only when a chain of edges follows it from end to end; a steep cylinder's seam beside its sections' midpoints, samples near different holes, and controls (whole and split rings, the seam itself, a split rectangle) (tests) | `builder/face_splitter/left_out_tests.rs` |
| Closed-form oracles for the O2.3b arrangement engine: intersections, tangent order, ray crossing, distance, work budgets, periodic quotient (tests) | `builder/face_splitter/arrangement/oracle_tests.rs` |
| PCurve computation | `builder/pcurve_compute.rs` |
| Opt-in per-thread content-keyed memo of planar arc pcurves (bit-identical hits; the WASM kernel enables it) | `pcurve_memo.rs` |
| Opt-in per-thread content-keyed memo of revolved-face wire areas for shell-assembly orientation (bit-identical hits; the WASM kernel enables it) | `wire_area_memo.rs` |
| Bounded content-keyed FIFO store shared by the opt-in memos | `memo.rs` |
| Opt-in per-thread content-keyed memo of the ray classifier's sampled torus trims (bit-identical hits; the WASM kernel enables it) | `ray_geom_memo.rs` |
| Differential oracle for the hole-containment box gate (the ungated test kept verbatim, tests) | `builder/face_splitter/containment/gate_oracle_tests.rs` |
| Plane frame (3D↔UV projection) | `builder/plane_frame.rs` |
| Wire loop reconstruction | `builder/wire_builder.rs` |
| Shared DCEL clockwise-successor connectivity | `builder/rotation_system.rs` |
| Split types + face class | `builder/split_types.rs`, `builder/face_class.rs` |
| Face image population; a planar face's material for its curved sections read on the boundary's own lines and circular arcs where every edge is one (`MaterialLoop::exact_side`, B288: a 96-chord rim polygon hid a lens thinner than its sagitta; a whole circle in a wire of several edges, a round hole spliced into the outline, is read the way the wire runs it, from its whole-turn trim or, storing none, from the circle's own sense as the wire takes the edge, and declined when its stored trim is not a whole turn), on the chord polygon otherwise | `builder/fill_images.rs`, `builder/fill_images_faces.rs` |
| Same-domain face merging | `builder/same_domain.rs` |
| Interference indexing | `ds/interference.rs`, `ds/shape_index.rs` |
| Analytic classifier (7 variants); the convex model accepted only once the solid is proven inside every constraint, edge by edge (conic arcs bounded as trigonometric polynomials); edge-bound and oblique-cone oracles (tests) | `classifier/analytic.rs` |
| Ray-cast classifier | `classifier/ray_cast.rs` |
| Closed-form and differential oracles for the ray-cast polygon gate and shared plane hits (tests) | `classifier/ray_cast/gate_oracle_tests.rs` |
| Differential oracles for the ray-cast torus line cull: no quartic roots on a cleared line, ray triples against the unculled vote loop, near and far past the reach cap, near-miss roots only the margin keeps (tests) | `classifier/ray_cast/torus_cull_oracle_tests.rs` |
| Bit-identity oracle for the ray-cast plane, cylinder and cone hits routed through `remus_math::ray`: the pre-routing functions kept verbatim, on random, tangent, near-tangent, axis- and generator-parallel and in-plane rays at scales 1e-3 to 1e6 (tests) | `classifier/ray_cast/quadric_policy_oracle_tests.rs` |
| Trim membership of a ray hit on a sphere face bounded by circular arcs on its sphere | `classifier/sphere_patch.rs` |
| Recognition of bounded rectangular torus patches | `classifier/torus_patch.rs` |
| Shell assembly (4-phase `BuilderSolid`; among several shells, a closed shell whose corner-fan volume is blind or does not close is filed growth or hole by its surface flux, read only where that reading covers every face in closed form (planar faces less their holes, whole hemispheres, cylinder and cone faces bounded by rulings and parallels) and holds its sign about every point of the shell's box) | `builder/builder_solid.rs` |
| Boolean preflight diagnostics | `diagnostic.rs` |
| Isolated GFA shape store (deep-copied operands) | `ds/shape_store.rs` |
| Spatial hash of pave-block endpoints | `ds/pave_vertex_index.rs` |
| Post-split EE overlap → `CommonBlock` | `pave_filler/force_interf_ee.rs` |
| Link section blocks to existing boundary blocks | `pave_filler/link_existing.rs` |
| PCurves for split edges on their faces | `pave_filler/make_pcurves.rs` |
| Deterministic work counters (complexity guards) | `perf.rs` |
| Exact axis extremes of circle/ellipse arcs (broad-phase boxes) | `conic_bounds.rs` |
| The length tolerances a planar face's section vertices are held to, stated once for phase FF, the face splitter's welds and shell assembly (band, weld, separation distance), with every weld a later stage applies and the floor that keeps the separation over the fixed ones at any caller tolerance | `section_tolerance.rs` |
| Independent-oracle tests for phase-FF exact-vs-refuse helpers (disc clip, one-hit graze, torus oval trim, one-rim notch) | `pave_filler/phase_ff/helper_oracle_tests.rs` |
| Independent-oracle tests for the N-way region fuse (`fuse_n_regions_with_entity_evolution`): hand-counted unions, the store's caller maps, the store-agnostic lineage export, the per-source face tally, the pre-export gate and the typed refusals | `gfa/nary_oracle_tests.rs` |
| Closed-section window endpoints on the face boundary crossed by a fitted rim, with margin-band and partner-rim fit-wobble controls against independent chord crossings | `pave_filler/phase_ff/closed_window_end_tests.rs` |
| Closed-section clipping retains a tilted cylinder rim crossed near a planar edge, including crossings hidden within the partner margin | `pave_filler/phase_ff/closed_window_partner_tests.rs` |
| Trimmed-torus broad-phase boxes and minor-angle bands: complete positive-weight Bezier and circle hulls, continuous parameter lifts, winding and area-sign checks, conservative carrier fallback (including adversarial knot/weight and ridge tests) | `pave_filler/phase_ff/torus_extent.rs`, `pave_filler/phase_ff/torus_extent/lift.rs`, `pave_filler/phase_ff/torus_extent/certified_tests.rs`, `pave_filler/phase_ff/torus_extent/tests.rs` |
| Torus minor-band provenance: wrap-straddling and uncertain extents never imply whole-tube coverage; only an explicit proof enables strict shortcuts and exact marcher rim exits; a full-turn band bounded by its two rims and a doubled seam proves rim exits, a patch, half turn or unshared seam does not (tests) | `pave_filler/phase_ff/torus_extent/certified_tests/band_proof.rs` |
| Differential oracle for the phase-FF junction snap's box gate and per-face boundary cache (the ungated search kept verbatim), the box bound against sampled curve distances, and the untouched-face box gate (tests) | `pave_filler/phase_ff/junction_snap_oracle_tests.rs` |
| Differential oracle for the cylinder × NURBS carrier-clearance gate (a control net clear of the cylinder skips the surface marcher): every cleared pair through the unchanged marcher and against sampled closed-form distances, the clearance as the decision boundary, crossing, wrapping and unseparated nets kept, relative clearance far from the origin (tests) | `pave_filler/phase_ff/carrier_clearance_oracle_tests.rs` |
| Closed-form disc-cap side test for the split-circle writer: a plane face that is one whole circle and nothing else, against a section circle in its plane (squared distance to the disc centre a sinusoid of the parameter, least at a span end or at the section's nearest point when the span holds it), proves a span off the cap only when its least squared distance exceeds (R − band)² and its middle's, read from the sinusoid and from the evaluated point, exceeds (R + band)², each by a bound on the rounding; concentric or near-tangent (within the band) circles, circles whose rounding bound is not well under the band's margin (a section vastly larger than the disc), and every other outline are not read, and the writer keeps its box decision | `pave_filler/phase_ff/disc_cap.rs` |
| Certify-or-refuse gate for a closed section of a planar face against its holes and outline: closed-form zones where the section runs within the tolerance band of a loop EDGE over its own extent (never its carrier), the side of each gap between them, crossings placed at exact roots or corner vertices and carried at the parameter they were decided at, and the one decision for every span: one that ends on a hole kept only when certified on the face, one that ends on none kept only when certified to pass through no hole (read holes by their zones and gaps, unread ones by certified clearance), refused by name otherwise; the points where a closed section enters a face through its outline, each with a clearance proven by the same side test on a doubling ladder (`points_entered_through_outline`, the reach of phase FF's certified-crossing probes) | `pave_filler/phase_ff/plane_section_certificate.rs` |
| Closed-form oracles for a plane × cylinder section against the planar face's holes: line contact (miss, touch, cross), square and round hole crossings, corners, spans kept on a shelled rim, the extent-margin leak, the pinch refusal, the closed-circle collector on an annulus, and the review reproducers (an undecided probe, an odd crossing count, crossings the splitter would weld, length-not-angle at radius 5e6 and eccentricity 1000, a short arc on the section's own circle, arcs within 1e-9 to 1e-3 of it decided at the ends of the overlap), and the certified-crossing ladder of a raised parallel cylinder (B288): at every level one point in each material combination, each its reach clear of the wall, the cap plane and the rim, steps halving and ending on 1.25 linear tolerances, each band a quarter of its step and never under one tolerance, the tool's cap 1e-3 down to 3e-7 under the blank's top reaching the material both hold only once the step is under it, none for a tangent, missing or shallower-than-the-depth-gate circle (tests) | `pave_filler/phase_ff/plane_hole_tests.rs` |
| Seeded differential oracle for the section certificate: random polygonal, sliver, near-vertex, chamfered, tiny and circular holes, loops with a short arc on or beside the section's own circle, wedges with a corner 1e-9 to 1e-5 off an eccentric section and unread round holes, against circles and ellipses (eccentricity up to 1000) at scales 1e-3, 1 and 1e6, with crossings from a double-double reference and a dense ladder-sampled check of the kept spans against an even–odd reference; accepted and refused counts per family (tests) | `pave_filler/phase_ff/plane_section_oracle_tests.rs` |
| Phase-FF regressions on a face of many spans (a helical sweep side over three turns): the broad-phase box holds the bulge past its rails, and plane sections seed every span and come back whole (tests) | `pave_filler/phase_ff/multi_span_section_tests.rs` |
| Independent-oracle tests for builder-solid helpers (conic support, closed-pair traversal, revolved wire winding, cylinder faces with an odd number of rims refused, rims counted by their geometry whatever their parameter's speed, bounded walls of every make passed, unread loops left alone) | `builder/builder_solid/helper_oracle_tests.rs` |
| Differential oracle for the NURBS arc refinement's knot-span box prefilter: it rejects only vertices the unchanged search rejects (tests) | `builder/builder_solid/arc_refine_oracle_tests.rs` |
| Certified fitted-copy test for a NURBS edge against a circle or ellipse arc sharing its endpoints (the duplicate-edge merge's conic × NURBS gate): the trimmed NURBS cut into rational Bézier spans and halved until decided, the conic's implicit bounded by Bernstein coefficients, in-plane distance from it (gradient floor for ellipses), out-of-plane offset from the control hull, branch by unwrapped angular wedges; unproven spans keep the edges apart | `builder/builder_solid/conic_fit.rs` |
| Independent-oracle tests for fill-images section helpers (cap discs, closed-section containment, curved-face segment classifier, a cap's material on its rim's arcs: a lens thinner than the rim polygon's sagitta, a point between a chord and its arc, the wires read exactly, and a round hole spliced into a square's outline read as void for either face sense, wire direction and stored trim (ascending, descending or none: a section between the rim and a chord of its polygon misses the material; a trim short of a whole turn left to the polygon)) | `builder/fill_images_faces/helper_oracle_tests.rs` |

### L2: blend (`crates/blend/src/`)
| Task | File(s) |
|------|---------|
| Public API, `BlendError`, `BlendResult` | `lib.rs` |
| Radius law (constant, linear, S-curve, custom) | `radius_law.rs` |
| Spine (edge chain, arc-length parameterization) | `spine.rs` |
| Cross-section (contact points, center, radius) | `section.rs` |
| Stripe (fillet band, contact curves, PCurves) | `stripe.rs` |
| Blend constraint functions | `blend_func.rs` |
| Newton-Raphson walking engine | `walker.rs` |
| Closed walked rims resampled at uniform stations into C¹ cubic contacts, pcurves and band rows, measured on their supports within the recorded linear tolerance | `closed_walk.rs` |
| Constant-radius fillets on a transverse through-bore, with rolling-ball sections from the offset cylinders and a measured NURBS fit in bore angle | `closed_walk/cross_drill.rs` |
| Cooperative cancellation and the deterministic walker step budget a governed blend operation answers to (scoped, sticky trips; no-op when ungoverned) | `governor.rs` |
| Analytic fast paths (plane-plane, plane-cyl, etc.) | `analytic.rs` |
| Fillet builder (orchestration) | `fillet_builder.rs` |
| Chamfer builder (orchestration) | `chamfer_builder.rs` |
| Exact chamfers along tangent and mitred edge chains on one planar floor (plane strips, cones on arcs, elliptic cones over leaning rounds) | `chamfer_floor_chain.rs` |
| Exact straight-ridge chamfers on proven spline extrusion supports | `chamfer_extrusion.rs` |
| Ruled chamfers on monotone spline rims of linear extrusions | `chamfer_spline_rim.rs` |
| Whole-carrier hole clearance for spline chamfers | `chamfer_clearance.rs` |
| Vertex blend / corner solver | `corner.rs` |
| Face trimming along contact curves | `trimmer.rs` |
| Copy-on-write boundary rewrites, so a blend never edits faces its input still uses | `body_edit.rs` |
| Rebuild a rounded planar cap against joined supports with explicit sampled-corner permission; read back a sampled circular-section carrier's stations and centre field (`sampled_canal`, `sampled_section_centre`) | `cap_reblend.rs` |
| Measured reads of circular-section carriers for recognition: walked stations to the walk's radius tolerance with collapsed end sections left out, lofted arc carriers' sections read off the surface, and a nearest-station seeded projection (`sampled_canal_measured`, `sampled_section_centre_measured`, `sampled_project_measured`), refined in a frame at the carrier's first control point when the carrier lies far from the origin, so it converges at the carrier's own scale wherever the part lies; `MeasuredCarrier` keeps one read (and that frame) for repeated queries | `cap_reblend/measured.rs` |
| Strict reads of the equal-radius boss corner's smooth carrier from its generating record: the record trusted only when it regenerates the carrier (the builder's fold guard, then its whole net regenerated at the record's stations: degrees, knots and stations bit for bit, every pole within 64 units in the last place of the stored net's largest coordinate as a 3D distance, every weight within what moves the surface by 64 more, each widened for earlier placements' rounding by at most min(1e-6 of the corner's size, 1e-8), a tenth of the linear tolerance, on top of the 64 units (so near the origin a loaded record whose origin alone stands 5e-7 off its net refuses, while near x = 2^27, where 64 units are 9.5e-7, 34 units on every pole still read), the surface so bounded within 1e-5 of the corner's smallest arc chord or ball radius or the corner refuses as too far out to verify, either way round in `u`; nothing the record states sets a tolerance), then the ruled station family the cap reconstruction works on regenerated from the closed form (stations at the record's and evenly between them, at least 512, the arcs running the carrier's `u` way); a smooth carrier without a record (imported, or rebuilt since its fit) or one its record does not describe refuses typed (`UnrecordedCorner`), a degree-1 ruled carrier keeps its own read; `placed_carrier`, through which transforms and the cap move's translation carry a record, fails closed: it always keeps the transformed net (the face moves as its edges do) and keeps the record only while it verifies, against the source net to the source's own rounding, then against the placed net to the larger of the source's rounding scaled by the map's factor and the destination's, then by the reader; rounding can add up over a chain of placements, but a kept record bounds the stored surface within 1e-5 of the corner's size, and a long chain drops it; `verified_corner_record`, the same reader check alone, through which `resize_blend::blend_region` leaves a band's own recorded corner out of its supports | `cap_reblend/smooth.rs` |
| Restore retained sampled shoulder limits before reversing a joined-cap edit on an owned disposable candidate, including a walked corner (a smaller convex band run up the shoulder) and the seam round it stands on, whose ruling runs back to the spring | `cap_reblend/restore.rs` |
| Restore the full analytic rounded cap after a recovered shoulder separates from its rim (the periodic seam on an existing back-side foot vertex, else where the wall's own `u = 0` ruling first meets its boundary below the rim) | `cap_reblend/unjoin.rs` |
| Share the analytic shoulder spring with its fixed rim at zero-width contact onset | `cap_reblend/touch.rs` |
| Analytic topology at the instant a rounded cap becomes flush with the planar top its boss stands on: the boss wall, shoulder and corner mitres between them vanish, and the outline round runs round the merged top, with a torus about each seam round's own axis | `cap_reblend/flush.rs` |
| Stop a joined cap's ball where it wedges between a sampled seam canal and the shoulder torus (or loops back across its own canal contour), carrying the canal band on through same-radius sections pinched to that ball's cap point | `cap_reblend/wedged.rs` |
| Rolling sections for a boss seam crossing an equal-radius convex round | `equal_radius_boss_corner.rs` |
| The equal-radius boss corner's smooth carrier: the exact sections' rational quadratic arcs joined by cubic Hermite pieces across adaptive stations (G1, the exact section and its closed-form derivative at every station, contact edges the carrier's own boundary rows), held to half its target (the modeling tolerance, or the rounding of its end contacts' reach plus four ball radii, `carrier_target`) on its sample grid against the closed form, the sampled maximum logged under `remus_approx`; refused where the closed-form fold measure `r k (d . N)` reaches 1 on the section arc; the built carrier carries its generating record (`SurfaceGenerator::BossCornerBall`: frame, radii, target, stations) | `equal_radius_boss_corner/smooth_patch.rs` |
| Shared builder utilities; a full circular rim as one closed circle or the arcs a fuse split it into (`RimRun`; `rebuilds_on`: a run of arcs only from an inner wire of its wall), its closed contact circles at the rim's anchor (`add_contact_circle`), the band a rim setback removes checked against every wall boundary but the rim and its seams (`wall_band_obstruction`; a NURBS edge read over its trim alone, each knot span it meets cut at the trim's own ends by blossoming (no knot inserted or snapped, so a trim a few ulps short of a knot keeps its sliver and a carrier running on past the trim, over a span of any width, is never read), its Bézier pieces' hulls halved on their own charts until within a sixteenth of the band's rounding allowance, all within a work limit of 2²² blends (two de Boor triangles a piece; past the limit the edge is read by its whole control hull); edges counted by sorting), and the wall rebuild that puts the band's contact in the rim's place in whichever wall wire holds it | `builder_utils.rs` |
| A rim band read against a wall cutout on its NURBS trim (#2129 recheck): a quadratic cutout whose peak lies in a span 2e-15 to 0.25 wide, its trim ending 7.42e-16 (or in proportion) short of the span's knot at either end, met at the peak's depth, never deeper; a carrier running on 5e-13 to 1 past the trim and climbing over the rim not read, one whose trim reaches into that span reads its climb; a seeded differential of rational curves of degrees 1 to 4 with repeated knots and trims at or a few ulps from knots, every sample within the bound and the bound within 1e-3 of them; the recheck's depth (1.34075 under an R1.45 band, the trim 6.7e-16 before the knot, reconstructed) met and the trims from the knot clear; the two-triangle cut against point-by-point blossoms at degrees 1 to 7; a degree-1024 Bézier read within the work limit and five such spans refused before any blend, read through the wall by their hull (tests) | `builder_utils/trim_reach_tests.rs` |
| G1-continuous fillet edge-chain expansion | `g1_chain.rs` |
| One band along a concave tangent chain whose second face changes (a boss seam over an earlier round): supports switched at bisected stations, the rail trimmed across its seam edge and closed back to the chain end | `rail_chain.rs` |
| Fillet or chamfer along a boss's seam with a block whose face turns sharp corners (or runs round the boss): exact cylinder/torus (fillet) or plane/cone (chamfer) bands per run, mitred where runs meet, ends notched into or grown up to the face the chain runs into | `seam_chain.rs` |
| One walked band along a convex tangent chain whose faces change on both sides (a block's top edge run into an earlier seam band): each side handed over at the bisected station where its contact reaches the seam, run out to a point where the last two faces are tangent; chamfer as the ruled band between the ball's contacts. Also a chain (convex or concave) that keeps one face on each side and runs out at both ends (each half of an equal-diameter pipe tee's seam, its walls tangent where the half-ellipses cross): marched from the middle out to both vertices, the band a lune between its contacts, a face's own periodic seam standing on the chain split where the contact crosses it; the fillet builder takes such selections before its vertex-blend refusal, only when its caller opts in (`with_runout_bands`, which the operations fillet sets as it proves the band's clearance) | `ridge_chain.rs` |
| The closed-form runs of a ridge band, wherever they fall along the march: the planes' fillet cylinder along their common straight edge and the torus round a cylinder square to a plane along their circle, stored exact while only the rest is walked (a band that wraps a larger round's end keeps its straight run exact, #2298) | `ridge_chain/exact_runs.rs` |
| The certificates a walked ridge-band piece's tangent column beside an exact run must pass before it is kept (a simple contact trim that runs on along the run, carried contacts and new trims on the faces they actually trim, and the G1 query's own test at the shared circle, before assembly and again on the assembled circle edge); a column that fails keeps its join's chord | `ridge_chain/join_certificate.rs` |
| Exact sums and products of floats (nonoverlapping expansions) for the contact-row gap test's closest-point decisions that rounding cannot make | `ridge_chain/join_certificate/expansion.rs` |
| The face record of blends run one after another (`BlendFaceOrigins::then`): an input face follows its images through the later blend and is deleted when none is left, a face an earlier blend built follows its trims or drops out, a face the later blend built names the earlier blend's input (through the faces it carried and the bases of the faces it built), a face split and joined again is carried once, and records that do not chain (a face of the earlier result the later blend says nothing of, a face the later blend carries, deletes or builds on that the earlier one never put there, one result face with two origins) compose to nothing | `origin_chain.rs` |
| Verbatim per-call G1 chain expansion kept as an oracle for the shared `G1ChainIndex` (tests) | `g1_chain/tests.rs` |
| Read-only analytic blend queries | `query.rs` |
| Exact face-face blend bands for disjoint planar support patches | `face_face.rs` |
| Geometry-aware snap tolerance for assembly dedup | `adaptive_tolerance.rs` |
| Spherical triangle corner patches (3+ stripes) | `spherical_triangle.rs` |

### L2: heal (`crates/heal/src/`)
| Task | File(s) |
|------|---------|
| Public API, `HealError`, `Status` | `lib.rs`, `error.rs`, `status.rs` |
| Shell mutation ownership checks | `shared.rs` |
| Healing context (tolerance, reshape, messages) | `context.rs` |
| Entity replacement/removal tracking | `reshape.rs` |
| Edge analysis (3D/PCurve deviation, degeneracy) | `analysis/edge.rs` |
| Wire analysis (ordering, closure, gaps, small edges) | `analysis/wire.rs` |
| Surface analysis (singularity, closure, equivalence) | `analysis/surface.rs` |
| Face analysis (small face, degenerate face) | `analysis/face.rs` |
| Shell analysis (manifold, free edges, orientation) | `analysis/shell.rs` |
| Curve analysis (length, continuity) | `analysis/curve.rs` |
| Free boundary detection | `analysis/free_bounds.rs` |
| Wire edge ordering | `analysis/wire_order.rs` |
| Tolerance statistics | `analysis/tolerance.rs` |
| Entity counting | `analysis/contents.rs` |
| Fix config (tri-state FixMode per fix type) | `fix/config.rs` |
| Fix orchestrator (shape → solid → shell → face → wire → edge) | `fix/mod.rs` |
| Edge fixing (SameParameter, vertex tolerance) | `fix/edge.rs` |
| Wire fixing (reorder, gaps, small, degenerate) | `fix/wire.rs` |
| Face fixing (orientation, small area, seam insertion) | `fix/face.rs` |
| Duplicate-face recognition and removal | `fix/duplicate_faces.rs` |
| Shell fixing (orientation consistency) | `fix/shell.rs` |
| Solid fixing (top-level orchestrator) | `fix/solid.rs` |
| Small face removal | `fix/small_face.rs` |
| Wireframe repair | `fix/wireframe.rs` |
| Split over-connected vertices | `fix/split_vertex.rs` |
| Conservative spatial index for coincident-vertex candidate discovery | `fix/vertex_merge.rs` |
| Unify same-domain faces (merge coplanar/co-cylindrical) | `upgrade/unify_same_domain.rs` |
| Curve splitting at continuity breaks | `upgrade/split_curve.rs` |
| Surface splitting | `upgrade/split_surface.rs` |
| NURBS → Bezier conversion | `upgrade/convert_to_bezier.rs` |
| Remove internal wires | `upgrade/remove_internal_wires.rs` |
| Shell sewing (stitch free edges) | `upgrade/shell_sewing.rs` |
| 3D → 2D PCurve projection | `construct/project_curve.rs` |
| Curve type conversions | `construct/convert_curve.rs` |
| Surface type conversions | `construct/convert_surface.rs` |
| Convert all to B-Spline | `custom/convert_to_bspline.rs` |
| B-Spline degree/continuity restriction | `custom/bspline_restriction.rs` |
| Recognize NURBS as elementary surfaces | `custom/convert_to_elementary.rs` |
| HealOperator trait | `pipeline/operator.rs` |
| Operator registry | `pipeline/registry.rs` |
| Configurable pipeline executor | `pipeline/process.rs` |
| 13 built-in operators | `pipeline/builtin.rs` |
| Collapse orphan collinear interior wire vertices | `upgrade/collapse_collinear_vertices.rs` |
| Canonicalize a split-arc rim into one closed edge | `upgrade/merge_split_rim_arcs.rs` |
| Split figure-8 / pinched wires into simple cycles | `upgrade/split_self_intersecting_wires.rs` |
| Shared hollow-block and cavity-gap fixtures for the crate's unit tests (tests) | `test_fixtures.rs` |

### L2: check (`crates/check/src/`)
| Task | File(s) |
|------|---------|
| Public API, `CheckError` | `lib.rs`, `error.rs` |
| Shared utilities (face polygon, AABB over every wire, edge sampling); trim polygons of a cylinder face with touching cycles read as one spliced walk, its NURBS edges sampled in every knot span, run down the parameter when exactly one of the coedge and the stored trim is reversed (`face_trim_polygons`) | `util.rs` |
| Ray-surface intersection (all types + solvers) | `classify/ray_surface.rs` |
| UV boundary polygon, containment tests | `classify/boundary.rs` |
| Trim membership of a point on a face's carrier: one-shot `surface_point_in_face`, and `PreparedFaceTrim` reading the trim once for repeated queries against one face (same answers) | `classify/boundary.rs` |
| Point-in-solid classification (ray casting) | `classify/mod.rs` |
| Winding number classifier | `classify/winding.rs` |
| Operation-local prepared context for repeated point classification (`PreparedSolid`) | `classify/prepared.rs` |
| Conservative NURBS span hulls for boundary-distance and ray pruning, with bounded quadratic-strip subdivision for long narrow bands; the original surface and solver remain authoritative | `classify/prepared/ray_prefilter.rs` |
| Persistent whole-topology classification cache (`ClassificationCache`, PERF-Q02) | `classify/cache.rs` |
| Narrow-bump far-flank crossing through the classifier's NURBS ray path (tests) | `classify/boundary/nurbs_bump_ray_tests.rs` |
| Torus crossings over exterior, interior, triple and quadruple line contacts: a ray counts with the right parity or abstains, never miscounts; a contact whose window reaches the ray origin abstains (tests) | `classify/boundary/torus_contact_tests.rs` |
| Exact trim of sphere faces bounded by circle arcs on the sphere, any number of supports, non-convex or reversed (first crossing along a great-circle walk) | `classify/boundary/sphere_arcs.rs` |
| Sphere trims the `(longitude, latitude)` chart cannot read (a pole-holding or axis-winding trim) and a cap's holes, read in a stereographic chart from a pole clear of every loop (B264) | `classify/boundary/sphere_stereo.rs` |
| Review reproducers for the stereographic sphere trims: a circle hole's sagitta between samples, a hole too near the cap's far pole for one chart, the boundary test on an exactly decided cap rim; correct or abstain, never a miscount (tests) | `classify/boundary/sphere_review_tests.rs` |
| Re-check reproducers for the stereographic sphere trims: a spline bump between chord probes (certified hull bands), circle samples a billion units from the origin at three scales, a hole below an absolute size cutoff, a rim of arcs on two nearly equal planes; correct or abstain, never a miscount (tests) | `classify/boundary/sphere_recheck_tests.rs` |
| Cylinder holes touching a doubled seam (the #2114 reviews): a triangle pinched to the seam's bottom vertex on either side, a seam-tangent hole beside a second one at the same vertex, a diamond across the seam between split vertices; trim membership for every outer-wire start and both rim trim directions; round 4: a slit on a partial wall and a ring drifting past the tolerance keep the stored trims from every start, a NURBS rim with short spans classifies the whole wall; round 5: that rim reversed under the descending trim `(1, 0)` classifies as the ascending one, and a second slit from rim to rim keeps the stored trims (the same reading) in every inner-wire order (tests) | `classify/boundary/pinched_seam_tests.rs` |
| Boundary skeleton that makes a ray through an edge or vertex abstain from the classification vote | `classify/graze.rs` |
| CheckId enum, ValidationReport, severity | `validate/checks.rs` |
| Wire topological checks | `validate/wire.rs` |
| Shell topological checks | `validate/shell.rs` |
| Solid checks (Euler, duplicate faces) | `validate/solid.rs` |
| Vertex geometric checks | `validate/vertex.rs` |
| Edge geometric checks | `validate/edge.rs` |
| Face geometric checks | `validate/face.rs` |
| Validation orchestrator | `validate/mod.rs` |
| Profile-region adapter to the shared certified inner-loop reader, its parent tree and planar winding parity; preserved trim-bound oracles (tests only) | `validate/planar_regions.rs`, `validate/planar_regions/trim_bounds_tests.rs` |
| GProps accumulator (Huygens' theorem) | `properties/accumulator.rs` |
| Closed-form formulas (box, sphere, cylinder, etc.) | `properties/analytic.rs` |
| AABB computation | `properties/bbox.rs` |
| Face Gauss integration, with area/volume/vector-flux-only orientation accumulation | `properties/face_integrator.rs` |
| Recover a knot-budget refusal by sweeping a nonperiodic trim the other way | `properties/face_integrator/knot_axis.rs` |
| Independent planar oracles for a trim crossing many spline knot spans (tests) | `properties/face_integrator/anisotropic_tests.rs` |
| NURBS faces certified as their carrier's whole parameter rectangle, so the fixed rule integrates them untrimmed: complete degree-(2,1) rectangles from iso-row and circular-section boundary images; ruled degree-(1, q) full-turn bands whose rows are whole circle edges closed on one straight seam; any clamped carrier whose wire runs along its four iso sides (NURBS edges either way round, lines, circles; gear and thread flanks); and bands closed in one direction between two whole rims and one seam (in-place helical sweeps) | `properties/face_integrator/natural_rectangle.rs` |
| Hole-free ruled NURBS trims across the closed u seam: identify moved samples even when the lifted outline stays in the native window, and integrate each window on the native knot spans | `properties/face_integrator/periodic_nurbs_trim.rs` |
| Oblique circular sphere bands read as the difference of caps in the two rim frames, with area, vector flux, and moments integrated by polynomial exactness | `properties/face_integrator/sphere_circular_band.rs` |
| Whole-span circle residuals and single-turn winding for complete rational quadratic sphere rims | `properties/face_integrator/sphere_circular_band/rational_rim.rs` |
| Bounded native Circle latitude domains, independent of trim sampling | `properties/face_integrator/sphere_latitude.rs` |
| Sphere faces bounded by latitudes and meridians of one frame (each edge a circle on the sphere; the frame a ring's normal or where two great circles meet) read on their exact `(u, v)` polygon, each pole visit a segment along the pole kept on the face's side (#2303: the pole's arbitrary `u` cut a corner off each face, which chords cancelled between faces sharing it and the curved limits did not); taken only where certified (#2308 review): exact circles only (no ellipses), the circles' departures from their iso-lines, the polygon's leaning segments and its coordinates' rounding bound within 1e-12 of the area, only meridian samples read as poles, latitudes at least 1e-6 from a pole, every side and pole segment at least 1e-8 wide; inner wires, winding loops and anything uncertified keep the sampled path | `properties/face_integrator/sphere_iso_trim.rs` |
| The exact sphere trim's polygon walk (pole vertices, poles passed between samples, winding and clockwise loops declined) and authored faces: the #2308 review's latitude within the pole tolerance, strip beside a small circle and 5e-10 pole wedge fall back, a small circle read as a meridian is not certified, and from its re-check a 2e-7 wedge whose rounding passes the certificate and near-round latitude ellipses fall back, and well-conditioned sector, strip and wedge controls read their closed forms to 1e-12 (tests) | `properties/face_integrator/sphere_iso_trim/tests.rs` |
| Bounded sampling of native-contiguous exact equator runs | `properties/face_integrator/sphere_latitude/partition_sampling.rs` |
| Bounded h-refinement on an already resolved rectangular analytic domain | `properties/face_integrator/adaptive.rs` |
| Gauss–Kronrod error control of the knot-aligned rule's `u` integral (RFC 0011 §3.3): the `(2m + 1)`-point Kronrod rule paired with the requested order, six moment groups (area, volume, first moment, second-moment terms, centroid flux, vector area) with frame-free magnitude bounds and a `64 ε` floor, global bisection until every requested group's estimates total at most `1e-8` of its magnitude over the face; every reading but an area-only one refined as a full one about a vertex of the face's trim (brought into the parameter box on a periodic axis), while each sample also adds the caller's reading about the caller's reference by the fixed rule's own expressions with its row's Kronrod weight folded in (those sums decide nothing; a volume it cannot sum, or sums after a subnormal offset, is the volume read about the trim vertex moved by the rule's own vector area in power-of-two units, as the face cache moves it; a full request's moment that is not finite, or every one after a subnormal offset, is read by the fixed rule, so each is finite wherever the fixed rule's is), so neither the reference nor the request changes which cells split or whether the face falls back; a depth, cell or line cap, a row error or any value that is not finite returns no reading, and the face is read by the fixed rule (its breaks and order, on the same span limits); run only on a face whose trim splits its parameter box and whose first Kronrod rows are fewer than the fixed rule's rows (an untrimmed gear flank stays on the fixed rule) | `properties/face_integrator/error_control.rs` |
| Smooth span limits for the error-controlled rule (RFC 0011 §3.1–3.2): sampler edge junctions and sharp turns as trim corners, monotone (Steffen) cubic Hermite limits between them, a clearance certificate that keeps a segment on its cubic only where no other segment comes within both deviations (so the curved order is the chord order at every `u`; each loop's segments moved by whole periods into a window within half a period of the first loop's, so any two loops read one row at most a period apart, keeping the shape they have where their loop reads them; a segment the move collapses onto one `u` conflicts with whatever it meets), cuts classified on their chords and ended on their limits, and `u` breaks only at corners, chord segments' ends, `u` extrema and the limits' knot crossings; every reading of a sampled trim (the error-controlled rule, the knot-aligned fixed rule and the analytic faces' trimmed rule) ends its spans on these limits, so faces on both sides of a sampled edge that chart it along the same parameter read it alike; a loop without sampler provenance reads its chords | `properties/face_integrator/smooth_trim.rs` |
| Differential oracle for the clearance certificate's sweep (segments sorted once, period copies merged, and left out on a trim spanning less than a period) against every pair of segments at every period shift, on random blobs across and inside the seam and wrapping bands; segments of two loops read through different period windows (a band and a hole `ulp(2π)` long near `u = 0`, two bands whose windows start two periods apart, a hole segment `2⁻⁵²` long collapsed by its period move) kept on their chords, and loops placed up to two periods from the first (tests) | `properties/face_integrator/smooth_trim/certificate_tests.rs` |
| The error-controlled rule against #2191's counterexamples, sampled circular holes on steep rational carriers (Simpson truth), the RFC 0011 review witnesses (hidden mass, flat peak, close segments, over-budget faces, the slit, frames, non-finite fallbacks read as the fixed rule bit for bit, moments overflowing as the fixed rule's), the re-checks' reproducers (a carrier bump under a hole never reaching the reading, references about which sums overflow (`x = −3e307`, `−3e102`) refining as the near one with its area and overflowing exactly where the fixed rule does, a volume of `−3.3e-171` about `(1e160, 0, 1e-170)` and a mixed moment about `(4e154, 0.55, 0)` finite where the fixed rule's are, a trim vertex a period below the parameter box read on the face, not on a bump `1e110` high, volumes overflowing at a Kronrod abscissa about `z = 9.05e307` or lost to subnormal offsets about `z = 1.3e-320` moved from the trim vertex and their moments read by the fixed rule bit for bit, a volume that fits about `x = −3e307` read finite where the fixed rule's product overflows), volume-only readings matching full ones bit for bit, the implementation review's reproducers (a reference 1e104 away read alike cold and cached, a face `main` refused on its chords refused still, an order past the tables), faces the row-count gate leaves to the fixed rule bit for bit, full readings moved to other references against the order-20 fixed rule, every rule reading a sampled hole on one limit, unmarked trims reading as the fixed rule, and the limits' deviation bounds (tests) | `properties/face_integrator/error_control_tests.rs` |
| Bucketed trim-loop segment lookup for trimmed quadrature (O06) | `properties/face_integrator/loop_index.rs` |
| Exact boundary reduction (Green's theorem) of cylinder, cone, sphere and torus face areas behind `analytic_face_area`, with the trimmed quadrature as fallback | `properties/face_integrator/boundary_area.rs` |
| Exact moments (volume, centroid, inertia) of a cylinder face trimmed by lines, circles, ellipses and fitted NURBS sections that lie on the cylinder, by Green's theorem on its own boundary read on the surface (fitted trims span by span, kept only where the halved-span reading agrees); the sampled trim quadrature stays the guard and the path for trims off the surface or unconverged; a reading that collects the vector area (the volume certificates) takes it too and gets the fitted edges' certificate (`FittedBoundaryReading`: span-by-span against halved-span volume disagreement, and a closure allowance bounding how far reading the rims at their projection moves the vector area, from the offsets read); `integrate_face_area` reads a fitted face with its moments, so its area takes this path too | `properties/face_integrator/cylinder_green.rs` |
| Operation-scoped reuse of converged fitted cylindrical trim readings on identical geometry during reblend attempts | `properties/face_integrator/cylinder_green/fitted_readings.rs` |
| Exact moments of a cone face trimmed by fitted NURBS curves that lie on the cone (wrapped profiles, oblique sections; pointed faces closing through the apex, bands, seams), by Green's theorem on its own boundary read on the cone at each point's own longitude and radius, fitted edges span by span and kept only where the halved-span reading agrees, with the cylinder's certificate for readings that collect the vector area; faces with only exact trims keep the sampled trim quadrature (`integrate_face_area` reads a fitted face with its moments, so its area takes this path), which also stays the guard and the path for trims off the cone, at or near its apex, or unconverged | `properties/face_integrator/cone_green.rs` |
| Closed-form oracles for fitted cone trims: obliquely cut cones (volume `π A B d / 3`, first moments from the cone's `3/4` centroid less the elliptic cap's) at scales 1e-3 to 1e3 and every fixed order, bands between two oblique sections, area against the boundary reduction, the area-only rule and the face cache's area family on the boundary, and the path's scope (exact trims, vector-area readings, a rim off the cone) (tests) | `properties/face_integrator/cone_green_tests.rs` |
| Cone faces on both nappes of their carrier (a face below the apex read on the reversed-axis carrier): quarter-turn bands above and below the apex on either carrier, every moment against an independent quadrature of the physical band at scales 1e-3 to 1e3 about the origin and off the axis, every area reader, the face cache cold, warm and translated, cone faces served only from identical cache entries (a translated hit near the apex refused like the uncached call, the nappe and wrapping-trim repros), a vertex of loose tolerance away from the apex not keeping a lower band on its carrier, and faces on both nappes or on a cone too flat to tell them apart refused (tests) | `properties/face_integrator/cone_nappe_tests.rs` |
| The fitted-boundary certificate against the stored boundary: the closure allowance holds how far projecting rims pushed off cones and cylinders moves the vector area (`½ ∮ C × dC` by quadrature) and stays within a hundredfold of it, volume-only readings take the full reading's path bit for bit, and the face cache serves fitted volume terms bit for bit (never re-referenced or translated) (tests) | `properties/face_integrator/fitted_boundary_tests.rs` |
| Closed-form oracles for faces whose outer wire wraps the axis with no seam: a pointed cone face bounded by one oblique rim (the cone over its elliptic section, area `π A B cos θ / cos a`) at scales 1e-3 to 1e3 on the boundary, the area-only and the sampled paths, the same rim below the apex read on the reversed-axis carrier, a cylinder band between an oblique rim and a circle (`2π r h`) with either one outer, a latitude over an oblique inner rim (the difference of two cones), and pointed faces whose seam to the apex is one edge or two, at any rim start (tests) | `properties/face_integrator/seamless_wrap_tests.rs` |
| Bit-identity oracle for the NURBS row and grid quadrature (per-axis basis tables) against the verbatim per-abscissa `integrate_parametric` (tests) | `properties/face_integrator/nurbs_rows_oracle_tests.rs` |
| Bit-identity oracle for `integrate_parametric` with its sliced request out of line and its knot-aligned path reached through `as_nurbs`, against the verbatim previous function (tests) | `properties/face_integrator/parametric_split_oracle_tests.rs` |
| A NURBS edge that leaves from and returns to one point inside a hull within 16 roundings of its position (a partial revolve's zero-radius arc at a profile vertex on its axis, rotation noise included) read as its chord, so its planar face keeps the exact Green reading off the origin; curves between distinct points never shortcut at any offset, the threshold on either side (tests) | `properties/face_integrator/point_edge_tests.rs` |
| Bound on the area a planar face's chord-polygon fan loses, chord by chord over the fan's own sample parameters (conics from closed-form derivative bounds, NURBS from halved rational Bézier hulls), its off-plane, unsigned-area and position-scaled rounding terms, the rebuilt sample sequence checked bit for bit against the fan's, carried as `planar_fan` (`PlanarFanBound`) on fixed-rule volume terms | `properties/face_integrator/fan_bound.rs` |
| The fan bound against closed-form chord slivers (native and rational arcs and holes, off-origin, three scales), within 1.55 of them, absent on exact readings, carried by cached rereferenced and translated terms (tests) | `properties/face_integrator/fan_bound_tests.rs` |
| The fan bound on the #1879 review's inputs: a closed NURBS hole trimmed short of its lapped carrier declines, a detour with subnormal weights, samples off the plane and an edge end short of its vertex are charged (tests) | `properties/face_integrator/fan_bound_review_tests.rs` |
| Full-turn cylinder bands with rims split into many arcs, integrated over their exact `(u, v)` rectangle past the trim budget (tests) | `properties/face_integrator/cylinder_band_tests.rs` |
| Full-turn cylinder bands with rims split into many arcs, integrated over their exact `(u, v)` rectangle past the trim budget (tests) | `properties/face_integrator/cylinder_band_tests.rs` |
| Independent polynomial Green-moment and authoritative-trim oracles (tests) | `properties/face_integrator/polynomial_boundary_tests.rs` |
| Planar faces with nested inner wires (hole, island, hole) alternate void and material: closed-form rectangle sums and signed single-loop compositions of every moment, exact and fan paths (tests) | `properties/face_integrator/nested_hole_tests.rs` |
| Differential oracle: on planar faces whose inner loops do not nest (lines, circles, split arcs, ellipses, trimmed and rational NURBS, a shallow arc of a far circle, overlapping boxes; flat, tilted and translated by 1e6 and 1e9 times the scale), the exact and fan paths match their pre-nesting subtract-every-hole versions, kept verbatim, bit for bit (tests) | `properties/face_integrator/flat_loop_oracle_tests.rs` |
| Certified nesting of a planar face's inner loops (`inner_loop_nesting`), with immediate parent indices and explicit caller-certified raw profile ranges in the report path (stored trims always win; default measurement stays strict): `Flat`, `Nested(depths)`, `Invalid` (contact within the edges' tolerances certified: subtract every hole, as always) or `Undecided` (refused, `CheckError::UndecidedLoopNesting`; operations measures the face on its mesh). Each wire read over its trims in a frame local to the face (NURBS spans inside the trim only, by blossoming), every piece enclosed with its certified chord deviation and an evaluation-error bound from the carrier's local magnitude, circles as annuli, containment by exact `orient2d` parity at an on-curve probe, disjointness of each loop and its container and of overlapping siblings certified before depths are reported, box-sweep pairing, and a work limit proportional to the pieces read; `wire_loop_nesting_report` reads a caller's wires the same way with no face built (a STEP import checking its `FACE_OUTER_BOUND` tag) | `properties/loop_nesting.rs` |
| Nesting depths and parent trees on shuffled branches, no partial parents on undecided/invalid readings, explicit raw ranges without document changes or relaxation of stored trims, and nearly touching curved loops in every order and edge split, trims that hide carrier spans, touching and crossing loops certified invalid, the review reproducers (200 glyph pairs, loops a billionth apart, unused NURBS spans, translated squares, a shallow arc of a 1e12 circle), shallow-arc families from radius 1e6 to 1e15, translated families, and linear cost in the number of pairs (tests) | `properties/loop_nesting/tests.rs` |
| The face-integral cache against the uncached integrator on nested faces, primed in both orders: identical content bit for bit, translated copies to rounding, and no translated reuse across a different nesting (tests) | `properties/loop_nesting/cache_tests.rs` |
| Planar-face loop containment for the validators (`face_loop_containment_defect`): an inner loop with a point certified outside the outer loop, or two inner loops one of which has points certified on both sides of the other, read with the nesting reader's enclosed pieces and dense on-curve probes; a probe counts only when farther than both loops' edge tolerances plus the caller's tolerance from the other loop, so touching and tangent loops pass; unreadable faces and spent work report nothing | `properties/loop_nesting/containment.rs` |
| Properties orchestrator (volume, area, CoM) | `properties/mod.rs` |
| Opt-in content-keyed memo of fixed-order face integrals (`FaceIntegralCache`, PERF-V02 subset); a cylinder or cone face with a fitted trim gets its volume term only from an identical entry about the same reference, with its certificate; volume terms are moved to another reference in power-of-two units where the plain product overflows, and only a finite moved volume is served (otherwise the request is integrated afresh) | `properties/face_cache.rs` |
| Knot-aligned basis-reuse bit oracle, independent ruled-generator quadrature and closed-form volume/flux oracles (tests) | `properties/face_integrator/knot_rows_oracle_tests.rs` |
| Point-to-surface distance (all analytic types) | `distance/analytic.rs` |
| Edge-to-edge distance | `distance/edge.rs` |
| Point-to-solid, solid-to-solid distance | `distance/mod.rs` |
| Exact planar trim membership for lines, circular arcs and complete elliptical loops (nested holes alternate), shared by face distance and the classifier's plane hits | `distance/plane_trim.rs` |
| Exact cylinder-wall trim between two complete planar conic rims joined by a doubled ruling, including oblique end cuts | `classify/boundary/cylinder_cap_band.rs` |
| Bounded global maximum-distance witnesses for planar polyhedra and complete spheres | `distance/maximum.rs` |
| Conservative face bounds for distance pruning | `distance/face_bounds.rs` |
| Operation-local prepared context for repeated point-to-solid distance (`PreparedDistanceSolid`, `DistanceScratch`, `DistanceOptions`) | `distance/prepared.rs` |
| Non-finite geometry detection | `validate/finite.rs` |
| Surface curvature interrogation (pointwise + min radius) | `analyze/curvature.rs` |
| Signed draft-angle samples and constant-angle reports for planar solids (native) | `analyze/draft.rs` |
| Deterministic work counters for the point-classification hot path and for face integration (planar readings, knot-aligned counting passes and Gauss lines; `perf-counters` feature) | `perf.rs` |

### L2: offset (`crates/offset/src/`)
| Task | File(s) |
|------|---------|
| Public API (offset_solid, thick_solid) | `lib.rs` |
| Error types | `error.rs` |
| Central data structures (OffsetData, EdgeClass, etc.) | `data.rs` |
| Edge/vertex convexity classification | `analyse.rs` |
| Per-face surface offset (analytic + NURBS) | `offset.rs` |
| 3D face-face intersection | `inter3d.rs` |
| Preflight refusal of trimmed curved edges between faces on two analytic carriers (phase 3 keeps their sections whole, so no loop can trim them): typed `UnsupportedTrimmedCurvedEdge` before any topology is built | `trimmed_boundary.rs` |
| 2D edge splitting from intersections | `inter2d.rs` |
| Wire loop reconstruction | `loops.rs` |
| Arc joints (pipe + sphere cap) | `arc_joint.rs` |
| Shell assembly + solid creation | `assemble.rs` |
| Self-intersection removal (BOP-based) | `self_int.rs` |
| Cavity (inner shell) extent checks | `cavity.rs` |
| Shell-interference certificates (slab collapse, cavity clearance, cavity inside the outer shell) | `interference.rs` |
| Topology-preserving planar face moves | `move_faces.rs` |
| Multi-face planar moves (B287): every selected plane offset by its own distance along its own outward normal, edges and vertices rebuilt once from their final supports; inverted or collapsed edges refuse naming the moved face; a coplanar group runs the coplanar move bit for bit | `move_faces/multi.rs` |
| Quarter-cylinder replacement clearance | `move_faces/quarter_cylinder.rs` |
| Clearance for coaxially resizing a general partial-turn boss wall: the swept slab against conservative boxes of every other edge (lines and circles in closed form, ellipses whole, rational edges by their control hull) and face (planes by their boundary, cylinders and cones by their axis segment over the boundary's axial range, spheres and tori whole, rational patches by their control hull); a straight edge along a wall vertex's slide line kept while its slid ends keep their order; its `unproven` refusals deferred to the caller's independent verification by `replace_surface_deferring_clearance` (`move_faces.rs`), which still runs every other check | `move_faces/partial_cylinder.rs` |
| Hidden block corners and face chords against a cylinder wall: a resize or planar face move refuses as a `limit` when the corner where two planes parallel to the wall's axis meet (absorbed in a boss, or exposed beside it) crosses the wall, or a plane that cut the wall leaves it or only touches it; planes read from the faces bordering the wall and their neighbours (past a seam chamfer); run after every other check | `move_faces/wall_corners.rs` |

### L2: sketch (`crates/sketch/src/`)
| Task | File(s) |
|------|---------|
| GCS system (CRUD, solve orchestration, `solve_detailed`) | `gcs/system.rs` |
| Constraint types (26 variants, Jacobians) | `gcs/constraint.rs` |
| Entity arena (Points, Lines, Circles) | `gcs/entity.rs` |
| DogLeg trust-region solver | `gcs/solver.rs` |
| Bounded sparse coupled-sketch solver | `gcs/sparse.rs` |
| QR factorization (rank detection) | `gcs/qr.rs` |
| DOF analysis | `gcs/dof.rs` |
| Solve diagnostics + classification | `gcs/diagnostics.rs` |
| Solve-local final-iterate evaluation sharing | `gcs/final_eval.rs` |
| Independent-component decomposition (PERF-S02) | `gcs/components.rs` |
| Error types | `lib.rs` (`SketchError`) |

Adding a `Constraint` variant requires an arm in `residual_count`,
`eval_residuals`, and `eval_jacobian` (all `gcs/constraint.rs`), plus
`validate_constraint` and the four `constraint_references_*` helpers in
`gcs/system.rs`, plus `direct_refs` in `gcs/components.rs` (structural free
parameters for the PERF-S02 decomposition). All are exhaustive matches, so the
compiler flags every site. Expose it to JS through `parse_gcs_constraint` in
`wasm/src/bindings/gcs_sketch.rs`. Every analytic Jacobian needs a
finite-difference test; `gcs/constraint/tests.rs` carries helpers for both a
fixed step (`check_jacobian_fd`) and a scale-relative one
(`check_jacobian_central`) — use the latter when testing at large
coordinates, where a fixed 1e-7 step loses too much to cancellation.

### L3: operations (`crates/operations/src/`)
| Task | File(s) |
|------|---------|
| Primitives (box, cylinder, cone, sphere, torus) | `primitives.rs` |
| Independent carrier and manifold oracles for the sphere equator | `primitives/sphere_equator_tests.rs` |
| Boolean (union/cut/intersect) | `boolean/` (mod, types, classify, assembly, tests, nway_pairs_tests, disjoint_witness_tests) |
| One-sided material contradiction detector for established Boolean results built after dropped sections; grid agreement is not a certificate. Also held to the crossings phase FF certified and left out (`MaterialChecks`, `certified_crossings_agree`, B288): each crossing's ladder read level by level, its four points classified by the analytic ray cast in both operands and the result, the on-boundary band narrowed to a quarter of the level's reach and never under one linear tolerance, until a level holds its points, each decided in the result too, in four different combinations of the operands' material or the last step, 1.25 linear tolerances, is read (material over 2.25 tolerances thick beside a crossing holds a decided point; two tolerances or less holds no point a tolerance clear of both its faces, and is contact), a cluster's union down the whole ladder (members with no part in the crossing can make up four combinations); a decided contradiction at any level read, or a certified crossing with no ladder, rejecting on every exact gate, and a crossing whose points never separate (a tool standing on the blank's top) contradicting nothing (the plain boolean then retries under the thin cap-lens keep, as do the history-returning entry points through `with_thin_cap_lens_retry`, which returns a resource limit or cancellation its second run meets and the first run's refusal otherwise; the store-local and N-ary routes decline) | `boolean/material_witness.rs`, `boolean/mod.rs` |
| Two parallel cylinders whose walls overlap by a thin lens (#1742, B288): fuses with caps flush or offset, the former mesh-fallback fixture, the #1770 sweep subset, and with the tool raised every cut, fuse and intersection held to the lens itself (its middle by ray cast, its volume to the closed form, a closed mesh, an analytic census) at overlaps from just past the depth gate to 0.34, the tool in five directions round the blank (on a vertex of the rim polygon, between vertices, on a chord's middle, the rim's seam inside the lens), and with the tool's cap 0.5 down to 3e-6 under the blank's top (a lens thinner along the axis than across it), through `boolean`, `compound_cut`, `fuse_solids` and the entity-evolution, face-evolution and journaled entry points; with 2e-6 down to 2.5e-7 shared each of them builds the lens or refuses with both operands unchanged, never the blank; the cellular boolean builds it or refuses with both operands unchanged (tests) | `tests/regress_parallel_cylinder_thin_lens.rs` |
| N-ary planar General Fuse (`fuse_regions`, `fuse_body_regions`): regions, total face lineage and a per-operand disposition; typed refusals qualified in the arrangement's store before export (P-Class 4.8, first slice) | `boolean/nary.rs` |
| Three-box union grouping and order regression: exact volume, solid validation, closed oriented mesh, material probes, source preservation and STEP replay (OpenZCAD 1246) | `tests/regress_issue_1246_box_union_grouping.rs` |
| Nested inner wires measured with alternating material: a standalone face's area and a pocketed block with a standing, holed island (face area, volume, centre of mass, surface area against signed boxes) (tests) | `tests/nested_inner_wire_measure.rs` |
| Certified inner-loop nesting through the public measures at three scales: an island nearly filling its hole for every edge split, eccentric circles nearly touching, an elliptical island, three levels in every order, reversed and tilted faces, a trimmed NURBS hole whose unused spans surround its neighbour, and a pocketed cylinder whose `solid_volume`, `solid_properties` and `face_area` agree, read the same warm and cold, and fall back to the mesh when the nesting is left undecided (tests) | `tests/certified_loop_nesting_measure.rs` |
| A plate whose tangent S-curve outline clears a fused hub's foot by 0.137: a round of the outline or of its concave arc above the clearance refused with `CliffEncountered` naming the clearance and the input untouched, a round below it closed, validator clean and watertight, the chamfer never shipped with crossed loops, and the straight-wall plate's refusal and round unchanged (tests) | `tests/fillet_plate_edge_near_boss.rs` |
| The planar nesting contract end to end: the second review's reproducers through pre-existing entry points, the mesh fallback against the tessellator, and a seeded randomized differential of nested layouts (lines, arcs, circles, ellipses, trimmed and rational NURBS, up to four levels, translated, tilted, reversed) against their closed forms (tests) | `tests/nested_loop_contract.rs` |
| Round cutters on the wall of a shelled box (the rim's cavity opening is a hole of the section's face): closed-form volumes, validation, watertight meshes, edge-use and face censuses for cuts and fuses across scales, two walls in one cut, round bore rims on plates and tubes, tangent and pinched contacts, the L-bracket inner-corner cut, the off-centre post fuse, eccentric sections, and the review reproducers through the public boolean (exact or a typed refusal): notched slots, grazed sides, needles, a short arc of the cutter's own circle, a hole corner off an eccentric section, a crowded spline rim | `tests/regress_shelled_wall_rim_notch.rs` |
| Differential sweep of 1260 round-cutter booleans per scale on the shelled box, a bored plate and a tube, one outcome line per case; run against a baseline dump it fails on a case that was exact and is not, or was refused and is accepted with a defect (ignored; public API only) | `tests/sweep_shelled_wall_rim_notch.rs` |
| Closed-form cases for the mixed assembly's cylindrical span reading: a contact a few tolerances off its circle still closes; a thin cylinder admits no diagonal as a ruling and no open turn; an off-axis circle states no span (tests) | `boolean/assembly/span_tests.rs` |
| Qualified local drilled-hole cut (through and blind holes; stages 1–2 of the local boolean) and its GFA oracle tests | `boolean/local_cut.rs`, `boolean/local_cut_tests.rs` |
| Opt-in store-local cut, fuse and intersect: the GFA on the faces the tool touches, spliced onto the untouched ones (stage 4 of the local boolean), and its equivalence oracle tests | `boolean/store_local.rs`, `boolean/store_local_tests.rs` |
| OpSeq seeds `3445327923265845438`, `8285370106379019900`, `12882733980404029808` and F7: offsets of bodies with trimmed curved edges refuse typed (`Unsupported`) before construction on seven routes at three scales and placements, sources checked by closed-form volume or hand-derived material probes, the live arena unchanged; whole-rim primitives of the same seeds still offset (tests) | `tests/regress_opseq_offset_trimmed_arcs.rs` |
| Mesh fallback operand meshes refined where a cylinder wall breaks through a plane of the other operand along its axis by more than the tangency band and less than the deflection: the wall face's own triangles (the boolean mesh records each triangle's face) split along its deepest ruling (strip quads re-cut along it, new vertices lifted onto the wall; another face's chord across the ruling, an end cap's or a flat face trimming the wall short of the plane, left whole), the breakthrough read on the wall face's own mesh vertices where the ruling crosses each plane face's box (every breakthrough a wall makes, floor and ceiling alike, wherever its parameter origin lies), so a shallow breakthrough (a cross drill 1e-3 through a puck's floor) opens the slot wherever the seam lies; nothing written to the topology, operands without such a breakthrough meshed as before bit for bit, wall/plane pairs and touched triangles found through box trees, plane faces whose deepest lines on a wall coincide (one plane cut into many coplanar faces) sharing one ruling, so the line is read once (#2375); its unit tests: work counts linear in the walls meeting a plane and, for coplanar faces along one wall, in the wall's rows whatever the number of faces, coplanar faces kept to their finite boxes, distinct planes kept apart, a flat trim across the ruling left whole, face tracking leaving the boolean mesh bit for bit, a seam a hair off the ruling splitting nothing, only shallow breakthroughs ruled, refined operand meshes closed with no fold | `boolean/fallback_rulings.rs`, `boolean/fallback_rulings_tests.rs` |
| Tangent contact gate of an exact boolean result: closed-form tangent lines of the operand pair within phase FF's tangency band (a plane holding a cylinder ruling, parallel cylinders touching), and the refusal of a result in which one runs through the interior of two faces of one piece (a hole tangent to a wall from inside); closed-form tangent points of two cylinders with crossing axes (`\|d\| = r₁ ± r₂` within that band), the material sectors about each read from the walls' second-order shapes and the operation (reversed faces as bores), and the refusal of a result one piece of which holds two sectors meeting there, or one sector pinching air, read from the result faces on the two cylinders nearest the point grouped by shared edges, so a lump bounded by other faces is no piece of the contact however near it lies, wherever else that piece or other lumps lie (#2375), or with no boundary within the margin of a point where material and air meet; region routes (`boolean_regions`, `boolean_compound_regions`) held to both gates; a zero-thickness contact proven from the operands alone (a tangent point, or a tangent line where they overlap, the two walls whole about it) holding the mesh fallback to the same reading: a mesh piece takes part when it holds a face about the point (within a facet's chord of the walls' nearest faces, read to each face's polygon) on each wall clear of the other (on either, at an outside touch), a face on a wall only when it holds one of the wall's samples (a vertex on its carrier within the linear tolerance and on one of the operand's faces there, not on the carrier past the wall's end), so a box hovering in the gap between the walls is on neither, and so two bodies touching there are kept and one body touching itself is refused as non-manifold; at an outside touch, in the B-rep and the mesh alike, a piece holding faces on both walls is refused however many other pieces take part (another body on a wall's carrier, a lump hovering beside a wall); a fallback that builds no mesh is refused so only where a sector pinches air, else its own error (a work limit) stands; its closed-form and below-the-gate oracle tests | `boolean/tangent_contact.rs`, `boolean/tangent_contact_tests.rs` |
| Moving a face with a chamfered rim (#1957): journaled chamfers (symmetric, two-distance, distance-angle; full and one-edge rims over sharp and R3 corners) carried exactly by default (closed-form volumes, footprint, band area, prepared parity); history-free bands refused with `AmbiguousRimChamfer` on the direct, journaled and prepared paths and built as the caller reads them (`MoveFacesOptions`: carried as a chamfer, re-limited as a draft); crossing the far face refused, frustum sides re-limited, journaled drafts (a fixture entry, a journaled extrusion) re-limited whatever the caller's reading, a rim mixing a chamfer and a draft refused, prepared moves (one-cap and multi-face) refusing as the fresh move does once a barrier severs a band's history, multi-face moves refusing bands they cannot carry (prepared with their own options; parallel terraces read as two caps; a co-moving strip never hides the fixed ones; invalid distances refused as such) (tests) | `tests/regress_issue_1957_move_chamfered_rim.rs` |
| A face move over a chamfer joining the moved face to a boss wall lying across the move (#2119), on a block with a boss over its corner: a journaled chamfer refuses as unsupported whatever the caller's reading (direct, journaled, prepared), an unjournaled one as `AmbiguousRimChamfer` naming the band, source unchanged; `y_min` and the block top (a move along the boss axis) still build with closed-form volume changes (tests) | `tests/regress_issue_2119_seam_chamfer_move.rs` |
| An exact-only hole across a rounded post's cap outline: its wall arcs over the rim round land on the round's rims, and no sliver of its circle past the cap survives when its seam falls in the cap's box corner; the volume matches a closed-form oracle at every seam angle, with sharp-rim and on-cap controls (tests) | `tests/regress_hole_through_rim_round.rs` |
| A rounded corner post resized through its blend group with the block's front face off its axis: the re-walked front band's rail projects onto it, so `solid_volume` reads the same at 0.08 and 1e-3 and matches the part built at the new radius (tests) | `tests/regress_resize_rounded_post_volume.rs` |
| A boss wall resized through its blend group after a larger fillet met the junction rounds (#2298): a block with a corner boss rounded R2 at the junction and on the top edges beside it, then R4 on a top edge ending against the R2 band, which the R4 fillet refits as one NURBS face from the boss to the R4 band; the group is recognized with that face as a member and the foot torus's sharp arc ending on the block's front and left sides, and the wall grown Ø45 → Ø46 and shrunk to Ø44 (plain and journaled) carries the foot torus, against the part built fresh at the new radius (strict validation, closed manifold mesh, face census, volume to 1e-9, and in world space every vertex, the foot torus's trim and its restored sharp arc's ends to 1e-6, the R4 band on `x = 60`); the equal-radius (R2) and unfilleted controls still build (tests) | `tests/regress_resize_wall_torus_beside_nurbs_band.rs` |
| The partial boss-wall resize witness's booleans on a block with a boss over its side faces: a boss centred on a block face stripped and regrown, a boss over a block corner stripped on both side planes where the generator stands it, the sliver a cutter 0.1 off the face leaves, at three scales with closed-form volumes, validation, watertight meshes and ray-cast probes; a block with a boss has no analytic classifier (tests) | `tests/regress_boss_witness_booleans.rs` |
| The convex analytic classifier on a cylinder under an oblique cap steep enough to pass the cylinder classifier by, cut through the public split: the model is built, its elliptical rim read on the cylinder, and closed-form points classify at three scales (tests) | `tests/regress_convex_analytic_classifier.rs` |
| A cylinder converted to B-splines and stretched along its frame's bisector (an elliptic wall with the converted cylinder wall's fingerprint, #2091): exact-only cut, fuse and intersect with a box outside the ellipse but inside the circle its cardinal poles name, and with one inside the ellipse but outside it, answered right or refused (never the tool dropped or kept wrongly) at scales 1e-2 to 1e2, placed and not, `solid_volume` held to the closed form where the result stands and moved back; a converted true cylinder 1000 wide and 0.03 tall halved exactly by a slab across its axis under either policy at five placements (1e6 out and turned among them), `solid_volume` in place against the closed form (`gauss_unqualified_face` declines a NURBS face closed in `u` on a range other than `2π` whose boundary the integrator would read across the carrier's parameter seam, decided by check's `nurbs_trim_steps_across_period` on the trimmed rule's own reading (its outline, window and branch, shared through `nurbs_trimmed_reading` and `trimmed_branch`): faces past the rule's trim budget declined first, edge domains authoritative next, every foot within the tolerance contract's reach, a trimmed window kept only when its outline and every hole are the samples' own projections (the rule's `2π` unwrap lifted none by a turn), step at most half the period and span at most `π`, a collapsed outline only when it is the whole band between two iso rims and seam edges used once each way, every `2π`-window branch declined; whole full-turn bands and bands whose seam lies on the carrier's own still read exactly: a sheared sweep and a spring rescaled to a unit `u` range against `40π` and `162π²` at every deflection; the halved wall with both rims split at and near the seam (1e-12 to 1e-4 of the rim), as built and with `v`, wires and orientation reversed together, at radii 1000, 1 and 0.01, placed and not, against the half at a millionth of the radius; the sweep with its seam line's trim corrupted declined before the band's reading; the side of a radius-1000 cylinder 0.015 tall on a carrier reaching past it either way (rims and paired seam kept), placed and reversed, declined because the rule's own reading (its outline, window and branch) is not the band, and read by the mesh to 1e-5; its carrier's seam turned into the rims declined, and with its ruling in 2048 pieces declined before any projection, past the rule's trim budget, the certificate's projections counted (`scaling_`, `perf-counters`: one per outline sample within the budget, none past it); a circular segment (radius 1000, chord `x = 970`, 0.0005 tall) whose wall crosses the seam of a carrier over `[0, 7]`, both ways round, placed and not, declined because the unwrap lifts its far side by `2π` inside the domain, and read by the mesh within its arc's chord slab, with its seam turned off the wall still read exactly on periods 7, 1 and 0.5; the same segment on a `[0, 2π]` carrier held to its analytic segment volume; the band with its doubled ruling in many pieces held to its analytic volume and checked for a watertight, consistently oriented mesh with linear triangle growth; integrated mass, centroid and inertia of the halved wall and of the band on the taller carrier, including an aligned or turned seam, reversed parameterization, and far translations and rotations), a closed mesh and ray-cast probes; under the default policy every result at scales 1 and 1e-2 (placed) and 1 (unplaced), in both operand orders, with the tool in the air, the material, across the wall and on the axis, closed and wound consistently (area vector, directed edges), measured in place within the fallback's disclosed deflection times its area, classified where a probe clears that deflection, or refused with the arena unchanged (tests) | `tests/regress_issue_2091_elliptic_wall_booleans.rs` |
| A notched block's refused chamfer (its trial booleans hand the block top one straight section twice): the refusal's typed record and message unchanged, and with `perf-counters` the chart certificate never run on the coincident copies (tests) | `tests/regress_chamfer_notch_coincident_sections.rs` |
| Drilled holes tangent to a step wall and across an R4 fillet band (#1739): mirror-image setups agree, point contacts build exact with closed-form volumes, census, validation, watertight meshes and ray-cast probes, zero-thickness tangencies refuse under either fallback policy | `tests/regress_tangent_hole_cuts.rs` |
| Cross drills tangent to the wall or floor they cross (#2375): a radius-7 drill internally tangent to a radius-10 bar cut refused at three scales and seams on every boolean route (permissive as non-manifold, at scale 100 the mesh fallback's work limit, as on `main`) with the arena and operands unchanged, its intersection, union, reversed cut and cuts 1e-5 to 1e-3 either side exact against Simpson volumes; offsets within the tangency band (±1e-8) refused, ±3e-8 and ±5e-8 valid at their closed-form volume, ±2e-7 also watertight; the ±3e-8, ±5e-8 and ±2e-7 cuts' display meshes at deflections 0.5 to 0.01 and four seam placements closed, wound consistently, of the solid's Euler characteristic and within the chord slab of its volume, also at a hundredth of the scale;a distant cube fused to the bar or to a bored block not hiding the pinch, nor a 0.004 cube fused to the bar 2e-3 down to 1e-8 above the contact at a hundredth of the scale (every route, the region routes, one- and two-member compounds and the mesh fallback alone; clear cut and drill less bar and cube exact), an externally tangent drill fused once a block joins it to the bar refused, through the mesh fallback alone too, also with a coaxial cylinder past the bar's end or a box hovering 0.01 off either wall fused to the bar (alone or beside a distant cube, exact, and two or three closed mesh pieces through the fallback alone; with each of those extra bodies, three pieces exact and through the fallback; a box in the gap between the walls, 0.007 down to 2e-7 off either, or a tab on the bar reaching into it, refused bridged on every route and kept apart unbridged, exact and through the fallback, at lengths 3 and 60; a slab past the ends of 1.2-long walls with its corners on both carriers, and moved 1e-5 off them, three closed bodies exact and through the fallback with faces unified or not), the drill less the bar through the fallback alone two closed pieces within the deflection's slab at three scales while the bar less the drill refuses (permissive: the two bodies exact, at scale 100 the fallback's work limit, never non-manifold), and `boolean_regions` and `boolean_compound_regions` refusing the cut while their intersection, clear cut and the drill less the bar (two regions) stay exact; the same pinch through a bore's reversed wall refused on a fuse; a drill grazing a puck's floor along a line refused whatever its seam, permissive and mesh-only included (the pre-#2341 build stood only with the seam on the contact line), and cuts clear of the floor or breaking through it exact against the clipped-disc volume; cuts breaking 5e-2 to 1e-5 through the puck's floor open the slot through the mesh fallback (allowed or alone) at every seam angle, and 1e-5 to 5e-2 short of it keep the tunnel closed (Euler characteristic, slot and material probes, watertight, volume within the deflection's slab), also at scales 1e-2 to 1e2 turned and moved; a seam ±1e-6 and ±1e-5 off the floor's deepest line at 1e-3 either side of it keeping the fallback whole; a box side the drill stands 5e-4 inside of, a stepped side whose plane crosses the drill off its face, a drill through floor and ceiling (both opened), a short drill's blind slot between its end caps, and a drill tilted 5e-10 with its parameter origin moved 2e6 along its axis either way, each opened through the fallback (allowed or alone) with operands unchanged; a drill shaved flat 5e-4 above the floor along its length keeps the floor (a closed tunnel, the floor material under the trim) exact and through the fallback (allowed or alone); at a tenth to a thousandth of the scale the cuts `3e-8` and `2e-7` (before scaling) short of the wall keep the bridge and past it open the slot, read on the B-rep alone (`V − E + 2F − L`, section-loop components, the bar's wall trim at the contact point) with closed-form volumes and ray-cast material at every seam and under a `1e-10` tolerance, every operation in both orders through the plain and region routes reading at a hundredth of the scale as at full scale (refusals alike, arena and operands unchanged), and within the band at `1e-2` or at `1e-4` refused atomically (the region, compound and evolution routes as `ExactOnlyUnattainable`, as the plain route); #2375 review: every operation, both orders, plain and region routes, moved 2000 and 5000 along the bar at a hundredth of the scale reading as where it lies (the cut's bridge or slot with shifted material probes at every seam), at `8e-4` and `7e-4` the bridge built at every seam, the `7e-4` slot's neck and both `5e-4` cuts `3e-8` off refused atomically, the `2e-7` cuts built, and the `7e-4` bridge 2000 out built or refused, never a slot; round 4: the bar trimmed to `x ≥ 6.8` and the drill to `z ≥ 9.95` (`0.0351` apart) cut to the bar or the drill unchanged, no section edge (every edge clear of the other operand, every face on its own carriers), and fuse to both lumps, valid, from full scale to `1e-4`, exact-only and default, the intersection refused with the arena unchanged; one trim alone reads as before (tests) | `tests/regress_issue_2375_tangent_cross_drill.rs` |
| A half frustum whose cone walls are written on the carrier's lower nappe measures as on the upper: `solid_volume`, `mass_properties` (closed-form volume, centroid and `Izz`, the whole tensor against the upper carrier), `face_area` and the bounding box at three scales (tests) | `tests/regress_cone_lower_nappe_measure.rs` |
| Quarter, half and whole bored frustums whose cone walls are written on the carrier's lower nappe mesh as on the upper: closed and manifold, every wall vertex on the physical wall and in its trim, no triangle wound inward, vertices and normals equal to the upper carrier's mesh, mesh volume within the chord slab of `solid_volume`, standalone face meshes, `effective_face_normal` and `solid_edge_relations`, at three scales; review reproducers: a shallow wall's stale old-chart pcurve never steers the chart, `tessellate_with_uvs` parameters evaluate to their vertices on the stored carrier at several placements, a 5e-10 half-angle wall reads the normal it is meshed with (tests) | `tests/regress_cone_lower_nappe_tessellate.rs` |
| Mesh boolean (co-refinement) | `mesh_boolean.rs` |
| Robust triangle-triangle intersection: the narrow phase shared by mesh co-refinement and validation's component-overlap check; `triangles_cross`, triangles crossing through each other deeper than a given depth (contact excluded), for the overlap veto | `triangle_intersection.rs` |
| Extrude, Revolve, Sweep, Loft, Pipe | `extrude.rs`, `revolve.rs`, `sweep.rs`, `loft.rs`, `pipe.rs` |
| Exact path sweep along a tangent-continuous chain of lines and circular arcs: the profile carried in place by the path's rigid motions (translations along lines, turns about arc axes, the rotation-minimizing frame exactly), one face per profile edge per segment — planes, cylinders, cones and tori where they apply, exact rational tensor-product NURBS otherwise — shared rails and joint sections, capless rings for closed chains; arcs read on their carriers between their trims (vertices only link the chain); a run's crossing read both from its motion and where its two sections are placed, the two agreeing (a 1/8192 run 1e11 out, eight units in the last place of x, built; half a unit refused; a `0.9 · 2⁻¹⁶` run along a disc 1e11 out tilted to `(1, 1, 0)`, whose placed sections stand `1.1e-6` apart, refused), a closed chain's turn count allowing the rounding of turns re-read from joined points (an open chain's turns are its carriers' own, with no allowance); refusals for corners, folds, self-approach, non-line/arc paths and a run whose two sections round onto one plane (a disc 1e11 out on a 2.5e-6 run) | `exact_sweep.rs`, `exact_sweep/tests.rs` |
| Tight, tilted exact-sweep turns cleared by the separating-plane certificate against an independent section-pair oracle (two discs of the body sharing a point): clean bodies build with flux volumes at three scales, overlapping ones stay refused with a witness, radius sweeps across contact never accept an overlap (tests) | `exact_sweep/clearance_tests.rs` |
| `sweep_exact_with_options`: twist and end scale along a straight path with the profile square to it, built as a twisted or similar extrusion about the path's line (frustum volumes by Cavalieri, exact planes and cones without a twist, certified fits with one); refusals for arcs, corners, closed paths, tilted profiles and curves the construction cannot carry, each typed and atomic (tests) | `exact_sweep/options_tests.rs` |
| Exact sweep keeping the profile's orientation: the profile translated along any path curve (lines, arcs, conics, splines) and through corners, each face the exact translational NURBS `Q(u) + C(v) − C(v₀)` (control points summed, weights multiplied) or the rigid sweep's plane/cylinder along a line; self-clearance certified by a path strictly monotone along the profile normal on its Bézier spans | `exact_sweep/translational.rs` |
| Orientation-keeping sweeps against Cavalieri (area × rise along the normal): along a line, an arc, a spline, a corner and a corner next to an arc, a holed profile, unturned far-cap probes; typed refusals for a path that turns back, one tangent to the profile's plane, a closed and a broken path (tests) | `exact_sweep/translational_tests.rs` |
| Round corners: a corner between straight runs, or beside an arc in the corner's plane, replaced by the tangent arc of the given radius, checked by Pappus on the rounded centre line — a tube through one torus band, a square kept flat and round, a closed square path rounded into a ring, a line meeting an arc and two arcs meeting, each against its closed-form fillet, and runs two rounds use up exactly (an S-bend, a run beside an arc, a run between two arcs with both rounds beside them, a square rounded into a whole ring) left out with the rounds meeting tangentially, the run between two arcs 0.02 short refused as overlapping and 0.02 long kept, and a 2e-7 overlap refused 1e8 out along x, square to the run, where the exact run and the two-arc run still build; a 2e-7 run left between two rounds kept at the origin and ±1e8 out, either edge order (the planes either side of it separate the two rounds, and nothing else: the path coming back through its first run is still refused), and in a closed 20 × 10.0000002 rectangle started from each side, closed and manifold at deflections 0.05 and 0.01 (a square disc's 2e-7 run once meshed with 102 non-manifold edges); an R1 disc tilted to the normal `(1, 0.25, 0)`, or ±5e-7 and 1e-6 off square, keeps no run and runs of 2e-7 to 1e-3 at the origin and ±1e8 out, either order, valid, closed and manifold at both deflections, its mass to 1e-9 at the origin and 2e-9 far out (`solid_volume` reads the fitted faces 1e8 out 3.5e-4 low, as it reads the body built at the origin and moved there); an ellipse (1 by 0.7) and a D of a cubic spline tilted to `(1, 0.25, 0)` along no run and runs of 2e-7 to 1e-3, at the origin and `(1e8, 2e7, −5e7)`, valid with every mesh half-edge paired at 0.05 and 0.01 (the ellipse's 2e-7 band meshed 48 open edges, 138 non-manifold far out), the run's band the one face meshed as a narrow-band ladder (ellipse and spline runs of 2e-7 to 1e-5, circle runs of 1e-6 and 1e-5), the ellipse's mass to 1e-8 (its narrow band's integral reads up to 6.7e-9 low) and the circle control's to 1e-9 and 3e-9; typed refusals for a radius that does not fit, one inside the profile, a corner out of the arc's plane, a non-positive radius, and a round corner with a scale or with the orientation kept (tests) | `exact_sweep/round_corner_tests.rs` |
| Swept rings and hollow arcs (#2033): a disc and a radius-1.8-bored tube swept round a whole radius-20 circle (one closed edge, or two half-turn arcs) at the origin and 1e5 out (100 m in millimetres), the bore an inner shell, and round arcs from 30° to 359.9°, each read at Pappus by `solid_volume` at every deflection, `mass_properties` and a closed mesh, with material probes; path ends joined by one distance wherever the path lies (an R20 arc 0.00005 short of a turn stays open with both caps 1e5 out, an R1e5 arc 0.05 short of one with a radius-50 disc stays open with both caps, sound and exactly measured, centred 1e5 and 1e8 out (100 m and 100 km in millimetres), lines 0.009 apart never join 1e7 out, ends a rounding apart do); review of #2423: a ring of two half turns 5e-7 short closed exactly (Pappus, the bore a cavity) at the origin and 1e8 out, the path either way round, and 1.75e-6 short (in y) open with both caps there; halves running 5e-7 past each other at the closure or between them refused with the topology unchanged, and an exact turn, 5e-7 and 9.9e-7 short closed and 1.01e-6 and 1.75e-6 short open, every order and direction at the origin and 1e8 out; second scoped recheck: the overlapping halves refused 2e8 out along y too, where sixteen roundings of the coordinate hid them, the halves meeting exactly there ringed, travel clockwise also on descending trims, and each vertex at the joints stored 1.5e-7 off its arc (tolerance 2e-7) ringed at Pappus (it was refused as an overlap, and before that read half its volume), while an overlap whose vertex is stored at the joint is still refused; third recheck: halves 2e8 out along y 5e-7 and 9.9e-7 short ringed in every order (half were refused as turning more than once) and 1.75e-6 and 1e-5 short open at their own turn (half read half their volume); fourth recheck: an open path of halves whose second runs 1.75e-6 past the first's start (2e8 out along y, past the join), the second half whole or cut into two or three arcs, refused with the topology unchanged in every order and direction there, at the origin and 1e8 out, and cut halves 5e-7 short ringed and 1.75e-6 short open at their own turn; a 1/0.5 annulus and a disc swept 9e-10 and 1.1e-9 of a turn round a radius-1e7 arc at Pappus (tests) | `exact_sweep/ring_tests.rs` |
| Profile position: the anchor on the path where the profile stands — where the path crosses its plane, its closest point or closest endpoint to the profile's area centroid, or auto — with the profile never moved; from inside the path it is carried rigidly back to the start and swept forward, both ways as one body; checked against the full path's volume and probes on both sides, along a line, a line beside the profile and an arc; typed refusals for a missing intersection, a closed path and an orientation-keeping sweep (tests) | `exact_sweep/position_tests.rs` |
| Wrap a planar profile onto a cylinder preserving arc length, as the solid between two radii (B73 emboss/engrave): exact cylinder faces, planar walls for edges along or across the axis, exact ruled walls between certified Hermite fits of the other wrapped edges (fourth-derivative bound from the profile curve's derivative bounds); refusals for a profile not parallel to the axis, one spanning a full turn and rational curves other than circles and ellipses | `wrap.rs`, `wrap/tests.rs` |
| Wrap a planar profile onto a cone preserving arc length through the cone's development, as the solid between two normal offsets: exact cone faces, every edge a certified Hermite fit from a closed-form fourth-derivative bound of the homogeneous development map, walls ruled along the normal between an edge's two equal-span fits; refusals for a profile reaching the apex or spanning a full turn and an offset past an apex | `wrap/cone.rs`, `wrap/cone/tests.rs` |
| Independent divergence-theorem volume of a wrapped body's stored B-rep: cylinder and cone faces reduced to their rims in closed form in their polar chart, NURBS walls over their rectangles; shared with the integration tests' fitted-face oracle (`tests/fitted_face_oracle`) (tests) | `wrap/volume_oracle.rs` |
| Extrusion nesting preflight, separate island caps, and closed-form material/void regressions | `extrude/nesting.rs`, `extrude/nesting_tests.rs` |
| Main-comparison profile families, unnested sweep compatibility, disjoint ellipse/spline holes with overlapping boxes and split-circle seam alignment (tests) | `extrude/profile_compatibility_tests.rs` |
| Exact loft between parallel full circles: coaxial cylinder/cone bands, and laterally offset (oblique) circles as one exact rational ruled band per section pair with circular rims | `loft.rs` (`try_loft_coaxial_circle_stack`, `try_loft_parallel_circle_stack`), `loft/tests.rs` |
| Loft connections: each section re-entered from a chosen vertex (its outer loop rotated, nothing moved) so the correspondence starts there; a quarter-turn shifted square loft against the exact prismatoid volume, typed refusals for a point off the section's vertices and a count mismatch (tests) | `loft.rs` (`loft_with_connections`), `loft/connection_tests.rs` |
| Loft along a guide curve: straight-edged sections with equal corner counts, each section's guide corner on one NURBS guide; rails `G + D_i` (offsets interpolated at the guide's section parameters, linear or smooth) summed exactly, polynomial guides by degree elevation and knot merging, rational guides (arcs) in homogeneous form by Bernstein products; curved sections and unequal corner counts refused as `Unsupported`; closed-form Cavalieri volumes, guide-on-wall and section-interpolation checks (tests) | `loft/guide.rs` (`loft_with_guide`), `loft/guide/tests.rs` |
| Twisted extrusion: the straight extrusion's topology with the top cap turned, fitted helix edges and certified swept side faces (lands concentric with the axis stay exact cylinders while they sweep less than a full turn, and are swept like the rest past it); herringbone: two opposite-hand halves glued at their shared mid-plane edges | `extrude/twist.rs`, `extrude/twist/tests.rs` |
| Conical twisted extrusion (a tapered thread's ring segment): the straight extrusion's topology swept by a screw motion that also moves every profile point along its radius; concentric arcs become exact cone faces, radial lines ruled surfaces, spline edges certified sweeps carried with the caller's radial direction nets, handed on to the top edges for the next segment | `extrude/conical_twist.rs`, `extrude/conical_twist/tests.rs` |
| Similar extrusion: a planar profile perpendicular to an axis carried along it while it scales uniformly about the axis (linearly in the advance) and optionally turns about it — the conical screw motion of each point paired with its own offset from the axis, so any line, arc or untrimmed spline sweeps exactly; lines sweep planes and concentric arcs cones without a turn, certified NURBS with one; closed concentric circles become cones with a straight seam | `extrude/similar_twist.rs` |
| Tapered extrusion toward an apex: the straight extrusion's topology with the far cap scaled about the apex; lines sweep to planes through it, concentric circles to exact cones, other curves to ruled NURBS (a concentric hole stays a cylinder) | `extrude/taper.rs`, `extrude/taper/tests.rs` |
| Involute spur, helical, herringbone, internal (ring) and rack gears as one extruded (helical: twisted; herringbone: twisted both ways) outline: dimensions, warnings, typed refusals, certified flank fit | `gear.rs` |
| Gear outlines in the local frame: involute flanks, closed-form root fillets, tooth replication, rack profile | `gear/profile.rs` |
| Gear oracles: closed-form dimensions, exact-involute Green area, pitch-circle thickness probes, fit bound, rack trapezoid volume, construction face roles, refusals (tests) | `gear/tests.rs` |
| Helical gear oracles: ISO 21771 closed forms, Cavalieri volumes, flank points against the exact involute helicoid, hand and twist direction, refusals (tests) | `gear/tests/helical.rs` |
| Herringbone gear oracles: Cavalieri volumes, each half's flank points on its own involute helicoid, far cap in line with the start cap, unique half-qualified roles, refusals (tests) | `gear/tests/herringbone.rs` |
| Straight bevel gears: pitch cone from the tooth ratio and shaft angle, certified fit of the spherical involute centrally projected onto the flat heel, tapered toward the apex | `gear/bevel.rs` |
| Bevel gear oracles: closed-form cone angles and mate pitch angles, cap areas against the exact spherical-involute heel outline, apex-sweep volumes, flank points on the exact spherical-involute cones, pitch-cone classification, roles, refusals (tests) | `gear/bevel/tests.rs` |
| Cylindrical involute (ZI) worms: the involute helical gear with the starts as teeth and helix angle 90° − lead angle (a many-turn twisted extrusion), axial-module conventions, and the crossed-helical wheel that meshes with it | `gear/worm.rs` |
| Throated worm wheels without a boolean: each tooth tip rebuilt as two outside-cylinder strips and an exact torus patch, each flank stopped at the throat along a certified fit of its torus intersection (fourth-derivative bound carried through Faà di Bruno) | `gear/throat.rs` |
| Double-enveloping (Hindley) worms without a boolean: the hourglass blank cut by the wheel's straight-sided teeth swept with it; lands and root floors as exact torus patches between rails that are lines in the torus's `(u, v)`, cut every half turn; flanks as ruled patches between certified rail fits, split along straight rulings at the same cuts; end caps meeting the tori in exact circles and the flanks along certified section fits | `gear/enveloping.rs` |
| Interval bounds on a function and its first four derivatives through compositions and products (the gear fits' fourth-derivative bounds) | `gear/jet.rs` |
| Enveloping worm oracles: volumes against an exact interval integral of the axial sections (hourglass blank less straight-sided teeth), every sampled point's material in closed form, closed-form dimensions, hand, unique roles, refusals (tests) | `gear/tests/enveloping.rs` |
| Double-enveloping (Hindley) wheels: the worm used as a hob (`HobSweep`: material margin over every mesh angle, tabulated once per height and radius, bisected hobbed edges), flank laws fitted per side of the mid-plane (straight in every section, exact in the mid-plane, creased along it as the hobbed tooth is) by least squares raised until no sample is cut, each flank two ruled faces between certified rail fits, tips on the throat torus and outside cylinder | `gear/hindley_wheel.rs` |
| Hindley wheel oracles: volumes against a section integral of the straight-sided laws, the exact mid-plane tooth by classification, clearance from the worm used as a hob, the worm's backlash leaving the wheel unchanged, unique roles, refusals (tests) | `gear/tests/hindley_wheel.rs` |
| Differential oracle for the hob sweep: the depth and hobbed-edge search before the blank-margin skip, four-largest selection and per-edge table, kept verbatim; depths bit for bit, edges to the same outcome within 16 ulps on five worms and the probe wheel's fit grid, built wheels (vertices, NURBS control points, flank laws, relief, volume, counts) within 1e-12 of the verbatim build, the table's sample count against the per-point sweep's, and a margin-evaluation count guard (tests) | `gear/hindley_wheel/hob_oracle_tests.rs` |
| Worm oracles: closed-form dimensions, Cavalieri volumes, flank points on the exact involute helicoid, axial thread thickness and pitch read off the body by classification, hand, the matching wheel's dimensions and clearance; throated wheels' section-integral volumes (exact truncated-profile areas), throat and rim classification, throat curves on the torus, roles, refusals (tests) | `gear/tests/worm.rs` |
| Gear teeth on an existing boss or bore, along the whole face or over a band of it with collars either side: keep-diameter or given-module fit, exact tooth-band material proof, tube cut, then the gear ring glued on entity for entity as the fuse builds it (free ends and shoulders clear of the tips) or fused on one coaxial cylinder, circles started on the phase reference, roles carried through either | `gear/cylinder.rs` |
| Teeth-on-cylinder oracles: standalone-gear and closed-form volumes on a boss, a stepped bored shaft and a bored ring, flush and turned-down teeth over the middle of a hub or boss, turn-down fit and phase probes, internal teeth over part of a bore, any phase reference, cross-hole and span-outside-face refusals, the glued ring against the fused one (faces, loops, edges, vertices, roles, volume), flanks clear of coaxial walls never marched (tests) | `gear/cylinder/tests.rs` |
| Helical sweep: the legacy path sweep along a fitted helix (`helix.rs`), and the exact in-place screw sweep — each profile edge's exact NURBS swept into one round rational surface over every turn (rational quadratic arc spans, only the axial rise approximated within a proven bound), shared rails, rigidly moved end cap, refusals for axis contact and overlapping coils | `helix.rs`, `helix/in_place.rs` |
| Radial coil clearance against whole-turn translates using rational Bézier hulls, with circle, slanted ellipse and holed profile regressions | `helix/in_place/clearance.rs`, `helix/in_place/tests/clearance.rs` |
| Screw threads on an existing boss or bore: a trapezoidal form (independent flank angles, crest and root flats, starts, hand) swept as one twisted extrusion of its transverse outline (crest and root arcs, certified Archimedean-spiral flanks), stacked in half-turn segments, put on by a tube cut and a ring glue (shared with gear teeth through `glue_coaxial_ring`) or fuse after the band is proven solid | `thread.rs`, `thread/profile.rs` |
| Direct editing of chamfered through-thread ends, reconstruction of the screw form and comparison against its trimmed walls | `thread/face_move.rs`, `thread/face_move/recognize.rs`, `thread/face_move/certificate.rs`, `thread/face_move/fit.rs` |
| Tapered (pipe) threads on a cylinder: crest and root cones and conical screw flanks (`R = f(z − θ/k) + τ·z`), flank widths from the axial-section angles, sized at the gauge plane and checked against the cylinder at both ends; the NPT form and the flat-approximated BSPT form | `thread.rs`, `thread/profile.rs` |
| Cone chamfers at thread ends built into the ring without a boolean: a frustum below the root crossing, and above it the zone's twisted extrusion with crest faces dropped, flanks cut to triangles along certified conical-helix fits of the flank–cone curves, and one seamed cone face | `thread/chamfer.rs` |
| Cone runouts at thread ends that stop short of the face's end (or meet a shoulder), built into the ring without a boolean: the zone's twisted extrusion with root faces dropped, flanks cut to the triangle on the crest side of the same conical-helix trims, the cone over each groove cut along generators into pieces of at most half a turn (never across the root arc it shares with the full thread), and an end cap out to the crest circle | `thread/runout.rs` |
| Thread oracles: closed-form outline-area volumes (external, internal, multi-start, left hand, square flank, sharp crest), collars, chamfered ends against a quadrature of the exact cone-clipped thread, runouts against their closed-form section integral (flush and stepped collars, boss and bore, both ends, a shoulder, meeting runouts), face roles, the runout generator cuts, tapered threads against the NPT and BSPT tables (diameters on the gauge plane and at both ends read off the body, cone lands, closed-form volumes, a female thread from its mouth, taper with runout and chamfer ends), stored edge and vertex tolerances within the entity cap and the arena round trip over pitch, kind and end finish, typed refusals (tests) | `thread/tests.rs` |
| Chamfer, Fillet | `chamfer.rs`, `fillet/` (mod, rolling_ball, g1_chain, geometry, radius_law, helpers, notch_torus, tests) |
| Retained support-crown regression: exact rational ellipse, non-unit curve domain, unchanged source and closed-form volume at three scales | `fillet/retained_support_tests.rs` |
| Exact clipping of a complete orthogonal corner after earlier blends | `chamfer/curved_corner.rs` |
| Exact analytic chamfer cutters for ridges the boundary rebuild refuses | `chamfer/analytic_tools.rs` |
| Exact complete chamfers of trivalent orthogonal shells, including inner boundaries | `chamfer/orthogonal.rs` |
| Exact piecewise-analytic sweep tools joined across identical end sections | `chamfer/analytic_tools/joined_sweeps.rs` |
| Rolling-ball arc stripe between a plane and a coaxial cylinder as an exact torus, or a sphere triangle at the band's own radius (a fillet riding an earlier band's end) | `fillet/arc_torus.rs` |
| Two convex stripes mitred over a reflex corner whose concave edge stays sharp | `fillet/mitre.rs` |
| Rolling-ball stripe between a plane and a cylinder that crosses it at a lean (an earlier round's end on a drafted body): closed-form sections between the round's two seams, where the neighbouring wall stripes hand over | `fillet/oblique_arc.rs` |
| Lone straight rolling-ball stripes ending at a strictly convex planar corner, or a concave one at a strictly concave corner (a drafted pocket's floor) or under two convex rims (an undercut pocket's top, a hole corner): contacts run out past the vertex onto one side plane, or (convex only) onto two (a chamfered box's mitred corner) with the end boundary kinked where the band crosses their shared edge | `fillet/rolling_ball/split_runout.rs` |
| Lone straight convex rolling-ball stripes running end-on into a cylindrical wall (a block's top edge dead-ending in a round boss, a tongue's in a bore): contacts run on to the wall, the end boundary is the fitted curve where the two cylinders cross, and the wall's loop is restated edge by edge to grow over the uncovered sliver, as one wall face or as two of one cylinder | `fillet/rolling_ball/wall_runout.rs` |
| Spatial grid behind the rolling-ball Phase 5d vertex dedup and snap (the linear scans' winners and ties), with its oracle tests | `fillet/vertex_snap.rs` |
| Shell (hollow solid) | `shell_op.rs` |
| Shell closing gate: refuses a closed hollow whose cavity skin passes through itself, two inner faces sharing no edge crossing (pockets facing each other across a web thinner than twice the thickness, B369); refuses only a proven crossing: decided exactly from carriers and boundaries (plane/plane, plane square to or along a whole or partial cylindrical band, bands on parallel axes), searched exactly along the curve for a plane oblique to a band, skew bands and sphere faces (#2284), cone, torus and NURBS faces unchecked; placement-invariant; contacts within 1e-8 of the skin extent pass | `shell_op/cavity_crossing.rs` |
| Exact search of the shell gate's curved intersection curves: traced by one angle, cut at every root of every clearance condition (forward-mode jets and majorants with a third-derivative bound), each piece proven once, in halving sine levels; plane x band ellipses, skew bands, plane/band/sphere x sphere caps; bounded budget per pair | `shell_op/cavity_crossing/curve.rs` |
| Draft (taper faces): the sharp construction (corners relocated to three-plane intersections, only the wires they sit on rebuilt), which names the curved faces it refuses on, and carries a sealed cavity proven clear of the taper | `draft.rs` |
| Draft through blends: a box with rounded vertical edges drafted on four walls and on one (tilted planes, exact R5 bands along the tilted sections, closed-form volume, ray-cast probes, total face history), the sharp construction's own refusal naming the bands, the rounded-top-loop case as a typed refusal naming the blend step that stopped it with its ready repro, and a curved neighbour that is no blend keeping the sharp refusal (tests) | `draft/blend_tests.rs` |
| Section / Split (a face's side of the plane read from its edges and its carrier's interior critical points held by its trim: sphere poles, torus Gauss-map points and rings, a bounded Bezier-patch search on NURBS faces; a sealed cavity the plane misses is copied into its half, one it meets is opened by the half-space booleans) | `section.rs`, `split.rs` |
| Sections parallel to a cylinder's axis: solid cylinders and bored boxes cut through the axis, off it inside the radius, tangent and just outside, against closed-form areas; rulings on the cylinder and along its axis, a tilted carrier, a bore along x, a half-cylinder wall's rulings clipped to its trims, the parallel-within-tolerance boundary, and a planar face broken at the square hole it crosses (tests) | `section/parallel_axis_tests.rs` |
| Split planes through a curved face's interior clear of its edges: spheres at, off and below the equator, cylinders along, across and lying, tori through the tube and the axis, closed-form halves, closed meshes and side probes; tangent, miss and edge-contact refusals unchanged; B-spline sphere side judgement; `PreparedFaceTrim` parity (tests) | `tests/regress_split_curved_interior.rs` |
| Sealed cavities through booleans, split and draft: cylinder, frustum, sphere and mixed planar/cylindrical voids filed as their own inner shells with closed-form volumes and void probes, a two-lump tool, splits below, above and through a cavity, drafts that carry a cavity or refuse by name, and journaled lineage for carried cavity faces, at scales 1e-3/1/1e3, as built, rotated and far from the origin; review of #2287: a pocketed lump with a tall fin cut free of another lump stays a lump, a pointed-cone cavity, a ball cavity behind one small rim bounded by its whole sphere in split and draft, and a draft refused after assembly leaving no solid behind; a torus cavity (#2304) kept as its own one-face shell through a clip, a cut below, a boss, a pocket and a through hole, opened by a clip through it (or, tilted, refused by name), and a pocket the face splitter cannot make through it refused; review of #2319: a cavity placed in the region that contains it (a bar's ring beside a washer whose box is smaller), a tilted ring a clip clears by less than its carrier box, a lone ring from a region intersection; re-check: a ring in a cube nested in a hand-built split-rim drum's void whose corner box is the smaller (tests) | `tests/regress_sealed_cavity_shells.rs` |
| A boolean's plane-face holes rewound only where the shell contradicts them (#2377 review): a block with a crescent through-hole whose 16-sample winding reads the wrong way kept as wound through `boolean_regions`, `boolean_compound_regions` and `boolean` (a fuse beside it, a cut through its corner), the block operand and a disjoint fuse's passed-through member untouched, every result valid; a slit the hole runs out and back along neither shows nor vetoes a wrong winding, so a wrongly wound square hole with one is still rewound by a disjoint cut; a bored block with its wall turned inside out refused by `boolean_transacted` (tests) | `tests/regress_region_hole_rewind_evidence.rs` |
| Exact solid-face imprint with journal history | `imprint.rs` |
| Bounded interior planar polygon imprint with complete construction history | `imprint/polygon.rs`, `imprint/polygon/interval.rs` |
| Directional curve projection onto faces, solids, sketch planes (P-Class 7.4: sweep-plane sections, coaxial circles, fitted-arc cell, clipping/seams, sketch-plane maps) | `project_curve.rs` |
| P-Class 7.4 acceptance oracles (exact cells, approximate disclosure, refusals, solid/2D paths) | `tests/qualify_project_curve.rs` |
| Small cylindrical resizes: thin-sleeve cut and fuse below the chord sagitta, rim-rounded bores carrying their rounds, closed-form volumes (tests) | `tests/resize_cylinder_small_delta.rs` |
| Block faces moved outward past a boss wall they cut, through the plain `move_faces` (edit-qualify seeds 89, 148 and 938's history move): each against a twin built fresh (faces, edges up to split rim arcs, volume, validation, watertight meshes, ray-cast probes), seed 89's box against its closed form; a move beside a chamfer it extends (seed 221) refuses with the rebuild's message and the source unchanged; review of #2133: a notch between two coaxial bosses and a side leaning 9e-13 over a 300 000 move refuse with the source unchanged, an imprint on the opposite wall survives the move, and a partition of the moved side (split at `y = 20`) is kept or the move refuses with the source unchanged (tests) | `tests/regress_move_face_past_boss.rs` |
| Block faces moved outward past a boss through the move boolean rung's slab fuse (edit-qualify seeds 592 and 280, rung 5: straight sections on the boss cap and a partial-turn boss wall the chart rescues now partition) against closed-form volumes, twins built fresh, validation, watertight meshes and ray-cast probes; a round along an edge the move extends (seed 756, rung 4) refuses with the rebuild's message, the arena byte-identical to the one the rebuild's own refusal leaves (tests) | `tests/regress_move_face_past_boss_slab_fuse.rs` |
| Direct edits and chamfers whose booleans split a boss wall the established face splitter cannot partition (#2158: #2151's unrescued-partition report refused them until the chart rescues certified the walls): edit-qualify seeds 773/5 and 238/1 (block sides moved past a boss, then a neighbour moved in), 745/0 (a side moved past a boss, its top edge chamfered, the boss shrunk) and the seed 48 and 283 chamfers (a top edge chamfered up to a flush corner boss, as the analytic cutter closes the corner) against closed-form volumes, strict validation, watertight meshes and ray-cast probes, the three edits also against twins built fresh (tests) | `tests/regress_issue_2158_wall_partitions.rs` |
| Block faces moved into the body past a boss they uncover, through the plain `move_faces` (edit-qualify seeds 0, 231, 335, 405 and 744), and outward past a boss tangent to the moved side (seeds 744 and 3): each against a twin built fresh (faces, Euler-matched edges and vertices, volume to 1e-9, strict validation, watertight meshes, ray-cast probes), seeds 0, 744 and 335 against closed forms; a move uncovering a boss that rises out of the block (seed 3) and one past a tangent boss flush with the block (seed 58) keep the rebuild's refusal with the arena as that refusal leaves it; review of #2157: two coaxial bosses with a gap between their levels build as the fresh part (the gap emptied, closed-form volume), and a split the caller placed on an untouched edge survives the move (tests) | `tests/regress_move_face_into_body_past_boss.rs` |
| Block faces moved, and boss walls resized, past the vertex splitting a fused boss's rim into two arcs (edit-qualify seeds 25 and 719 moved in and out, seeds 139 and 738 shrunk): each against the body built fresh at the edited extents (face count, volume to 1e-9, validation, watertight meshes, ray-cast probes); a side brought tangent to the boss (seed 206) still refuses `lost its source trim branch` with the source unchanged; review of #2144: persistent references to both of seed 139's joined arcs resolve after the journaled resize (tests) | `tests/regress_move_face_split_rim_arcs.rs` |
| Block faces moved along a boss whose foot ring is rounded, through the neighbour's blend group (seeds 137 in and out past the boss axis, 866 through a boss centred on the side): each against the part built fresh and rounded by the same fillet (face census, volume to 1e-9, validation, watertight meshes, ray-cast probes); a chamfered foot ring is covered by `tests/regress_chamfered_foot_ring.rs`; review of #2144: prepared moves, plain and journaled, build seed 137's move as the unprepared move does (census, counts, volume bit for bit); review of #2152: a journaled neighbour-group move, plain and prepared, keeps references to an untouched block edge and vertex and records every result edge and vertex as an output of the move (tests) | `tests/regress_move_face_beside_boss_round.rs` |
| Boss resizes and block-side moves beside a chamfered boss foot (a filling cone bevel, now a concave chamfer band of its blend group), through the cylinder-group and neighbour-group routes (seeds 275, 935 and 203 resized over their ladders; seeds 112 and 129 moved in and out): each against the part built fresh and chamfered the same way (face census, volume to 1e-9, strict validation, watertight meshes, material probes about the foot); journaled and prepared variants build the same bodies, and references to the moved side's bottom edge and vertices resolve after journaled moves, plain and prepared; a move the sharp body cannot take keeps its `unsupported_neighbor` refusal with the source arena unchanged (tests) | `tests/regress_chamfered_foot_ring.rs` |
| A corner boss resized with its block's front (or left) face off the boss axis: the side slides along that plane, closed-form section volumes shrinking and growing, a wall shrunk past the plane refused, and the rounded part through its blend group against the part built at the new diameter (tests) | `tests/resize_boss_off_axis_side.rs` |
| Partial boss-wall resizes the clearance certificate refuses `unproven`, built by the verify-after fallback (a block whose vertical edge beside the boss is rounded R10, the band's arc edges bounded by their whole circles; plain and journaled, with the preview frame and the deferred entry point), and generator seeds 2, 8 and 27 (shrunk and grown past inward top edges, beside a moved face, on a rounded block), which the certificate now proves, against the part built fresh at the new radius (census, volume to 1e-9, two-way surface distance, wall material), and the refusals the rebuild must keep: a rebuild the witness contradicts (seed 470, whose uncertified rebuild is 1e-3 off the part), the corner guards (an exposed corner swept, seed 57; an absorbed corner uncovered, seed 11), a proven `limit` returned as is, a preview frame; a declined fallback allocates no live handle slots. Seeds 470 and 11 change topology: the journaled resize keeps the refusal, the plain one builds the fresh part by the boolean rung (tests) | `tests/regress_boss_resize_verify_after.rs` |
| Boss-diameter resizes through the partial-wall clearance certificate on blocks whose other edges are rounded or chamfered (generator seeds 116, 75, 424, 537 and 162): curved faces bounded by their carriers, a chamfer run into a round read by its rational edge's control hull, a cap edge lengthening and a cap chord shortening along their slide lines, each against the part built fresh at the new radius (validation, closed mesh, census, volume to 1e-9, vertices on the other body); sweeps that really meet a source edge (seeds 57 and 45) and a hidden corner on a seam chamfer's plane (seed 766, `unproven`) refuse with the source byte for byte unchanged (tests) | `tests/regress_boss_resize_curved_clearance.rs` |
| Boss-diameter resizes on a block whose result changes topology, built by the plain resize's boolean rung at the generator's placements (seed 232: a boss tangent to a block side shrinking off it; seed 77: a growing boss swallowing the corner it stood outside; seed 246: a boss centred on a side growing past the one it touches; seed 470: past a second side) against closed-form volumes (block plus the disc's footprint outside it), an exact census, strict validation, watertight meshes and ray-cast probes; a shrink that detaches the boss (seed 299), and a pocket or a 1e-4 pad on seed 246's boss cap (review of #2076), still refuse with the source unchanged, while the same pocket and pad on the block top clear of the boss build; a boss with a flat (full or part height), two flats, or a flat short of the axis refuse unchanged; a flat in a block's side plane, a half-cylinder boss's flat through its axis and a keyway keep theirs against closed-form volumes (round 2 of the review; the latter two proven by the clearance certificate) (tests) | `tests/regress_boss_resize_topology_change.rs` |
| Boss-diameter resizes whose swept wall really meets the block, built by the plain resize's boolean rung once its witness builds: seed 57 (a boss past a corner, taller than the block, grown over both sides: coplanar arc sections, the unified wall's sample and ray reading) and seed 369 (a boss over a side, the witness cutter's seam moved off the wall's mirror line) against closed-form volumes, an exact census, validation, watertight meshes and ray-cast probes; seed 561, whose witness still fails, refuses with the arena byte for byte unchanged (tests) | `tests/regress_boss_resize_wall_contact.rs` |
| Direct edits that carry a hidden block corner across a boss wall (generator findings): a boss shrunk below its absorbed corner's radius, a block face moved until the corner leaves the boss (both ways, a corner 0.0045 out, a tangent corner), and faces moved until the boss detaches or only touches (with and without a seam chamfer) refuse as `limit` with the source unchanged; the neighbours short of each event build and match the closed-form block ∪ disc with material probes at the corner (tests) | `tests/regress_direct_edit_wall_corners.rs` |
| Boss walls standing outside a block and rising above its top, unified into one cylinder face with three touching cycles (lower part, seam slit, upper ring; edit-qualify seeds 3 and 102): closed manifold meshes at two deflections, mesh volume within the chord slab of `solid_volume` (against the exact disc–rectangle closed form), normals agreeing with `effective_face_normal`, grid classification and wall trim membership and distance; the same closed meshes and trim answers for every start of the wall's outer wire; the concave boss seams of seed 21 read concave and fillet (tests) | `tests/regress_boss_wall_touching_cycles.rs` |
| Display meshes of cylinder faces whose inner cycles touch the outer wire (#2114 review round 3): a boss-wall-like face (bottom rim, slit, top ring) meshed whole on the face and shared-edge paths for every rim split, start, trim direction and wire order; a ring winding with the outer rim, holes pinched to the seam and a diamond across it meshed with their holes open or refused with a typed error, never filled; round 4: a slit on a partial wall meshed as without the splice (same triangle count) for every wire start, a NURBS rim with short spans meshed whole at `1e-3` (either trim direction), a ring drifting in height read the same from every arc; round 5: where neither the stored wires nor the splice mesh a wall it is left empty as without the splice, never refused, and a sheet capping the NURBS rim with a disc keeps the cap's mesh at `1e-2` and adds the wall at `1e-3` (tests) | `tests/regress_seam_touching_cycles_mesh.rs` |
| Torus notches thousands of units along long box edges and on 3e-4 edges against slicing-integral volumes, and interior points of large torus-grooved cubes classified (tests) | `tests/regress_torus_far_line_roots.rs` |
| Rays tangent to a whole torus and a fillet's torus band (top/bottom circles, equators, tube, both horizontal rays touching) keep the GFA ray-cast parity: seeded sweeps against the closed-form solid, through the GFA and `remus-check` classifiers (tests) | `tests/regress_torus_tangent_ray_parity.rs` |
| Resolved line–torus contacts through their consumers: points a hair inside and outside large thin tori through the GFA and `remus-check` classifiers, tori far along a ray whose crossings the ray's parameter can or cannot separate, a box edge grazing a torus cut exactly (edge split at the closed-form crossings) or refused, and shallow notches 3e-7 to 1e-4 deep at scales 0.1 to 100 cut exactly (closed mesh, ray-cast material, the notch's volume against a slicing integral) or refused when thinner than the separation distance, never the unchanged box (B266) (tests) | `tests/regress_torus_contact_windows.rs` |
| Sphere pieces holding a pole (an offset bore's caps) or holed next to a rim (a box notch): closed-form ray-vote membership and `OnBoundary` support through the one-shot and prepared classifiers, three operators, three scales, rigid placements (tests) | `tests/regress_sphere_pole_piece_trims.rs` |
| Sphere faces trimmed along meridians against closed forms (#2303): a radius-3 ball half sunk into a cube face through its pole axis, normal to it and through planes tilted 0.4, 1 and −0.15, the cube less that ball, the `y ≥ 0` and `x ≥ 0` halves of a unit ball, a hemisphere cut by a meridian plane and the #2253 quarter cap (625π/12), `solid_volume` and `mass_properties` within 1e-9 relative at three placements (tests) | `tests/regress_sphere_meridian_trim_volume.rs` |
| A sphere cut by a box whose wall runs through the sphere's pole (B366: the hole's arc crosses the axis, so it bounds no polar collar): through the north pole on an `x = 0` and a `y = 0` wall, through the south pole, and a pocket clear of the pole, at three scales and three placements, against the closed form of a ball less a box (strict validation, census, ray-cast material, `solid_volume`) and with display meshes closed, manifold, wound outward and within the chord slab at four deflections; a sphere band whose tilted rim winds the axis within the deflection of it still a collar, closed and inscribed at four deflections, and one whose rim passes 4e-4 from the axis, at the origin and 1e5 out; a band with an octagonal equator closed whatever its stored axis (its winding read in the chart it is meshed in); ready repros (ignored): a pocket holding the pole and the tilted band's chord slab (B370), the tilted band's `solid_volume` (B371), the near-axis band open or half empty (B374) (tests) | `tests/regress_sphere_box_pole_collar.rs` |
| Transform, Mirror, Copy | `transform.rs`, `mirror.rs`, `copy.rs` |
| Pcurves carried into a transformed face's UV chart (exact plane chart map, revolved-carrier `u` rotation, re-derived lift counts) | `transform/pcurves.rs` |
| Map-based solid copy paths kept verbatim as differential oracles for `CopyPlan` (tests) | `copy/tests/legacy_oracle.rs` |
| Spliced copy's aligned coedge-authority restore checked against the per-snapshot search on a drilled plate (tests) | `copy/tests/spliced_authority_oracle.rs` |
| Measure (bbox, area, volume, CoM) | `measure/` (mod, volume, area, bounding_box, edge_length, helpers) |
| Volume of a long planar prism with local features, using the better-resolved end of each parallel edge for transverse coordinates | `measure/volume/long_prism.rs` |
| Opt-in per-thread `solid_volume` memo keyed by topology cache identity and complete solid content | `measure/volume_memo.rs` |
| Prepared-handle source and sharp-parent per-face guard readings, keyed on exact content, order and reference | `measure/guard_readings.rs` |
| Exact reusable face-area and handle-independent volume measurements | `measure/reuse.rs`, `measure/reuse/tests.rs` |
| Closed-form certificate that a straight-edged, axis-aligned planar outline passes the volume path's area-consistency probe without meshing | `measure/volume/planar_outline.rs` |
| Validate sampled area on horizontal rectangular plates with separated circular holes | `measure/volume/perforated_plate.rs` |
| Certificate-implies-probe oracle, refusal cases and probe-mesh work guard (tests) | `measure/volume/planar_outline_tests.rs` |
| Hash-map references for the sorted whole-mesh edge censuses (tests) | `measure/volume/edge_census_oracle_tests.rs` |
| Long open spline arcs retain their real winding, rather than their chord's (tests) | `measure/volume/periodic_winding_tests.rs` |
| A drill crossing a bar off its axis and breaking out through the bar's wall measures its closed-form cut and union volume wherever the bar's seam lies (tests) | `measure/volume/crossing_cylinder_breakout_tests.rs` |
| A cylinder wall bounded by an ellipse (a plane section not normal to the axis) integrates exactly (tests) | `measure/volume/oblique_cylinder_tests.rs` |
| Partial revolves (half frustum, half cylinder; π and π/2) about off-origin and origin axes at scales 1e-2 to 1e2: and about a tilted axis: every planar cap read exactly to its closed-form area, closure to 1e-12, `solid_volume` and `mass_properties` against closed-form sector integrals (tests) | `measure/volume/point_edge_cap_tests.rs` |
| The `u` window of a torus face that is a whole-tube band between two meridians (a circle swept round an arc: two closed meridian circles and one rail about the axis run once each way), read from the rail's own trim; its vertices all lie on one parallel, so the vertex-angle window read no `v` extent and the band measured zero (#2033); a meridian's lean off the axis's plane read as a length on the tube, so a centre rounded 2e8 out keeps the band | `measure/volume/torus_meridian_band.rs` |
| Fan-read planar caps in `solid_volume`'s face integrals: a half cylinder whose caps' chord errors cancel in closure is declined by the fan bound (it read 1.347e-4 short), a narrow sector within the budget keeps its face integrals (tests) | `measure/volume/fan_chord_bound_tests.rs` |
| Bounded opt-in exact-content scalar memo for trimmed NURBS face areas | `measure/nurbs_area_memo.rs`, `measure/nurbs_area_memo/tests.rs` |
| 128-bit exact content digest of a single face (handle-free; lets a consumer keep what it derived from faces an edit left untouched) | `measure/face_digest.rs` |
| Bounded opt-in exact-content memo of single-face bounding boxes (the move's swept-region refusal), and its bit-identity tests | `measure/face_box_memo.rs`, `measure/face_box_memo/tests.rs` |
| Test assertions that measure volumes and areas (tests) | `measure/test_support.rs` |
| Planar faces with several inner loops, flat and nested, flat, tilted and translated far from the origin, for the measurement paths' nesting oracles (tests) | `measure/loop_fixtures.rs` |
| Differential oracles: `planar_face_signed_volume` and the sampled planar area match their pre-nesting subtract-every-hole versions, kept verbatim, bit for bit on unnested loops, and add islands back on a nested stack (tests) | `measure/volume/flat_loop_oracle_tests.rs`, `measure/area/flat_loop_oracle_tests.rs` |
| Bounded opt-in host-clock phase timings | `performance.rs` |
| The thread's default cache scope, shared by kernels and the `*_thread_*` cache switches (RFC 0009) | `cache.rs` |
| Distance queries | `distance.rs` |
| Independent global maximum-distance oracles (tests) | `distance/maximum_tests.rs` |
| Tessellation | `tessellate/` (mod, face, planar, nonplanar, nurbs, solid, edge_sampling, mesh_ops, tests, tests/face_cache, tests/mesh_oracles, tests/mutation_oracles) |
| A scoped triangle allowance (`with_triangle_allowance`) for the meshes whose size is known before they are made: the analytic grids every cylinder, cone, sphere and torus band is meshed into (exactly), and planar triangulations (a simple outline's samples less two, two more per hole; an outline that is not simple charged what it took once made); one that would pass it is declined, with an error, before it is made (the overlap veto's refined levels hold their side's remaining triangles); NURBS patches and curved chart triangulations are not held to it; exact counts for every row kind, bit-identical meshes within it, scopes restored on exit, no effect outside a scope (tests) | `tessellate/planar.rs` |
| A planar face's triangle winding decided on the summed area of its whole triangulation (`winding_opposes_normal`), never its first triangle, a sliver between collinear samples whose sign far from the origin is rounding (#2091: a thin face 2e3 out wound backwards) | `tessellate/planar.rs`, `tessellate/solid.rs` |
| Certified display triangulation of a trimmed cylinder between angularly monotone rim chains | `tessellate/nonplanar/cylinder_strip.rs` |
| A trim of a NURBS band ruled in one direction (degree one in either parameter, two pole rows of equal positive weights, every pole within 1e-5 of its partner), bounded by two rims and two one-segment sides, meshed as one ladder zipping the rims' shared samples in the order of their along parameter (rims sampled unequally, thin trims anywhere on the carrier): the chart's CDT joins samples within 1e-6 and stitched each rim of a 2e-7 sweep run to the other, and on a thin partial trim lost boundary segments or covered the trim many times. Each rim sample is given its parameters on the carrier (a Gauss–Newton foot in the carrier's frame at its first pole, walked sample to sample from the span fitting both middle samples including the intervening degree-one bends between the projected samples even when both leave the seed span, pruning control hulls against the best residual and scanning intervening knots only once per bit-identical pair of starting parameters on a rim); taken only when both rims run one way along the carrier, every triangle faces within 60° of the carrier's normal at its own centroid and all the same way (the carrier's native orientation or its reverse, never the wire; the caller applies the face's reversal), and the distance from the carrier measured at every sample and at each triangle's four-division barycentric grid (rim chords and interior together; a measurement at those points, not a bound between them) is within the deflection; any other face keeps its chart mesh | `tessellate/nonplanar/narrow_band.rs` |
| The narrow-band ladder meshes the trim or declines (#2423 fifth and sixth rechecks): a reflex-cornered trim on a flat 20 × 9 nm sheet meshed with every triangle facing out and its 73.5 nm² area, a 1 × 9e-6 sheet facing the way the face does for either reversal and wire direction, a twisted band meshed at a 1e-6 deflection within it in either parameter layout, a trim of an extruded polyline oriented on its own leg even with a return leg inside the deflection or touching one end with or without a lead-in span, both span orders, layouts, wire directions and reversals, pruning distant zigzags and closely stacked returns after the flat span, clustered knots on both sides of a bend with a count of knot evaluations for uniform and rational rims, thin partial trims of a 1 × 9e-6 sheet (2e-9 tall; a strip between rational rims sampled unequally, or a line and a rational rim) laddered with every boundary segment and their area, and a band whose rims' chords sag 9.99e-7 at a 1e-6 deflection meshed within it, and laddered within 4e-6 (tests) | `tessellate/tests/narrow_band.rs` |
| Converted cylinder bands with two full shared rims and a doubled straight ruling: stitch the rim samples in angular order and split the two incident triangles at every ruling vertex, following the carrier orientation | `tessellate/nonplanar.rs` |
| Differential oracle for the interior grid's boundary scans: the `(i + 1) % n` indexed containment and clearance loops kept verbatim (tests) | `tessellate/nonplanar/polygon_scan_oracle_tests.rs` |
| Whole display meshes with the NURBS chart frame built over shared and over copied knots and weights, bit for bit (tests) | `tessellate/nonplanar/frame_storage_oracle_tests.rs` |
| Freshly generated swept bodies (threads, an in-place coil, a helical gear) and ordinary curved ones for the tessellator's bit-identity oracles (tests) | `tessellate/swept_fixtures.rs` |
| Bit-identity oracle for the NURBS edge sizing measures that carry each segment's end over to the next, with pinned evaluation counts (tests) | `tessellate/edge_measure_oracle_tests.rs` |
| Metric (first-fundamental-form) chart for an open NURBS face whose parameter lines run nearly parallel, e.g. a thread flank: interior grid and CDT in surface lengths; the averaged-metric `v` scale every other NURBS CDT chart triangulates with | `tessellate/nonplanar/sheared_chart.rs` |
| Collapsed NURBS domain sides (a pole, or a blend rail stopping at a corner of its own radius) read from the control net, and monotone chart placement of the CDT boundary samples on them | `tessellate/nonplanar/collapsed_boundary.rs` |
| Turned-over triangles of a cone face's CDT (B289: the chart chord's image runs beside its 3D chord): a sign test against the cone's chart normal at each centroid, on the triangle list emission already reads (a clean face allocates nothing more); only when one is turned over, the constrained CDT rebuilt from scratch without the interior vertex each is squashed onto, round by round (at most 16), kept only with strictly fewer turned over and every changed triangle within the deflection by `deviation_bound` (closed-form distance on a 6-division barycentric grid and 8 points per edge, plus a circumferential curvature term), else the plain CDT mesh; boundary and Steiner vertices never dropped | `tessellate/nonplanar/cone_fold_repair.rs` |
| Cone bands meshed with and without the repair (B289 reviews: rounds 1 to 3, a sweep of widths 1e-1 to 1e-5 over half-angles 0.05 to 1.4 at three deflections, apex at the origin and `1e8` out, both nappes and orientations): the plain mesh bit for bit, or strictly fewer inverted triangles with every changed one within the deflection (dense closed-form distance), one boundary cycle; clean cones pinned to `main`'s mesh fingerprints; the narrow bands the repair cannot fix kept no worse (#1979) (tests) | `tessellate/tests/cone_chord_fold.rs` |
| Thread flank display-mesh shading and density regressions (tests) | `tessellate/tests/sheared_chart.rs` |
| In-place helical sweep (coil) display meshes: no side facet folds into the tube, no slivers (tests) | `tessellate/tests/coil_chart.rs` |
| Boss-seam fillet walls (a full turn above the block, fillet contacts climbing the wall along rulings) declined by the structured band and meshed closed, outward and within the chord slab: edit-qualify twins of seeds 34, 86, 502 and 720 (tests) | `tests/regress_boss_seam_fillet_mesh.rs` |
| A cylinder wall whose wavy rim is split a fraction of a nanoradian from its start (radius 1000, bottom cap the plane `z = 0.1 x`, two-ring layout) keeps the structured band: closed, manifold and within the chord slab at deflections 0.1, 0.5 and 1 (tests) | `tests/regress_band_rim_short_piece.rs` |
| The touching-cycle splice only adds meshes: on every fixture (spliced, unspliced, two slits, the capped sheet) a spliced attempt failing before it starts or after it has meshed leaves the result bit for bit (positions, normals, indices) as with no attempt, a wall no splice is proven for is meshed bit for bit as without the splice, and a result that differs has the wall meshed, never refused, the faces before it unchanged; face and sheet paths (tests) | `tessellate/tests/spliced_attempts.rs` |
| Unrolled chart of wide thread-land cylinder bands: leaves cross-drilled bores and huge-radius sliver bands on the squared box (tests) | `tessellate/tests/unrolled_band.rs` |
| Projection retry for a NURBS face whose coarse seed grid fails: a narrow strip swept many turns, retried from a node in every knot span (tests) | `tessellate/nonplanar/frame_projection_tests.rs` |
| Interior grid samples reused at emission: meshes with the reuse on and off compared bit for bit (tests) | `tessellate/nonplanar/interior_sample_tests.rs` |
| Signed native vector-area qualification for a hemisphere chart | `tessellate/nonplanar/sphere_chart_orientation.rs` |
| Independent spherical-patch geometry and shared-boundary oracles | `tessellate/nonplanar/sphere_chart_tests.rs` |
| Row-wise interior-grid containment against the per-point polygon test (tests) | `tessellate/nonplanar/row_containment_tests.rs` |
| Pre-cache band emitter kept verbatim as a bit-identity oracle for its per-vertex outward reference (tests) | `tessellate/nonplanar/band_emit_oracle_tests.rs` |
| Sphere-cap ring stitching: longitudes that differ only by `atan2` rounding pick the same quad diagonals on every target (tests) | `tessellate/nonplanar/stitch_tie_tests.rs` |
| Measurement-only tessellation and cold/warm byte parity tests | `tessellate/measurement_tests.rs` |
| Whole-mesh passes kept verbatim as byte-identity oracles for the rewritten `mesh_ops` and `pool_index` (PERF-D07, tests) | `tessellate/tests/mesh_passes.rs` |
| One-pass boundary and non-manifold edge census (`edge_census`) against the hash-set and hash-map counts it replaced, kept verbatim (tests) | `tessellate/mesh_ops/edge_census_oracle_tests.rs` |
| Simple sampled outlines for planar faces (boundary-plan stage A4b): the longer curved chord of every crossing pair bisected on its curve, in the shared chains, until no two chords of a planar face cross (B276, B277) | `tessellate/planar_crossings.rs` |
| Display-mesh audit for tessellation witnesses: directed edge census, triangles wound against their analytic face's outward normal (cones counted apart), enclosed volume against the deflection × area chord slab (tests) | `tessellate/mesh_audit.rs` |
| Per-vertex analytic grid kept verbatim as a bit-identity oracle for the trig-table `tessellate_analytic` (tests) | `tessellate/tests/analytic_grid_oracle.rs` |
| Explicit shared-boundary plan and deterministic refinement reconciliation | `tessellate/boundary_plan.rs` |
| Circle contact refinement of the boundary plan: pool samples within 10 linear tolerances of a circle merged into its sample chain, except a sample of a circle in a parallel plane more than the linear tolerance away (the rims of a short swept run, which share no point) lying off the circle past every tolerance stated there (the linear tolerance, the refined edge's, and every owner circle's edge and end vertex tolerance), so a vertex pinned onto it within any owner's tolerance stays a contact; the tolerances stated at each sample read once from its owners, a candidate within them a contact without reading an owner, and one past them read against its owners only until one runs alongside (the pool's spatial scan for candidates is unchanged) | `tessellate/solid.rs` (`CircleOwners`) |
| The circle contact refinement against parallel circles: a seam vertex pinned within its 1e-6 tolerance onto a circle 3e-7 below its own joins both discs' meshes (plain, rotated, translated; level control), and still does beside a third circle through it whose vertex states 1e-7 (either face order; with every owner at 1e-7 the rims stay apart), two coaxial R100 discs 2e-7 apart with rims of 2000 to 8000 arcs keep each triangle on one level, and owner reads (per query, and once per sample for the stated tolerances) stay within four times the mesh's vertex count for those and a lone circle of 4000 and 16000 arcs (the spatial scan's candidates printed apart); a seam sample shared by 16 or 64 parallel circles, queried by as many tangent ones, read at most once per query (`n²` before) and a contact of every one when any owner, first, middle or last, states a tolerance reaching it, in either face order (tests) | `tessellate/tests/circle_contacts.rs` |
| Exact boundary/CDT reuse and incremental mesh connectivity | `tessellate/reuse.rs`, `tessellate/reuse/incremental.rs` |
| Content-keyed per-face mesh reuse across edits, with display-priority retention inside shared bounds (opt-in, per thread; PERF-D01) | `tessellate/face_cache.rs` |
| Interior chords two curved faces' triangulations both draw between the same shared boundary vertices across a sliver thinner than the deflection (#2375: the bar and drill walls 3e-8 past the cross drill's tangency): kept on one face and split on the others at their own surface point, before the coincident-triangle pass can cancel the faces' triangles into a handle; a face split only where all four new triangles face out of it (outward normal at each centroid, reversed faces turned over) by a margin clear of rounding, else no use of the chord split; only pool edges used more than twice, uses grouped by face by sorting (`n log n` however many faces draw one chord), a mesh without them untouched | `tessellate/shared_chord.rs` |
| The K10 cut either side of the tangency band meshed with the chord split on and off: two triangles and one vertex per split, at most one split per pair of over-used uses, the final mesh within those triangles plus the over-used ones of the mesh before, closed, wound consistently, of the solid's Euler characteristic and volume within the chord slab; sliver-free bodies bit for bit with no split; review of #2391: on a unit cylinder's wall, a split whose point lies past a triangle's side of the chord (it would face in) declined on the face and its reversed copy, a sound split made with every triangle facing out, and 8192 faces drawing one chord grouped in `n log n` steps (`scaling_`, where a search per use took 8192²) (tests) | `tessellate/tests/shared_chord.rs` |
| Spatial index of the shared vertex pool for the boundary plan's circle contact refinement (PERF-D07) | `tessellate/pool_index.rs` |
| Differential oracle for the circle contact candidates: the 27-key neighbour expansion kept verbatim against the merged z-run lookup (tests) | `tessellate/pool_index/oracle_tests.rs` |
| Cost-model full-scan fallback of the circle contact index: decision boundary and fallback-on/off mesh identity (tests) | `tessellate/tests/pool_fallback.rs` |
| Point classification (in/on/out solid) | `classify.rs` |
| Operation-local reuse of identical robust-classification meshes | `classify/mesh_memo.rs` |
| Bounded solid-angle intervals for the robust classifier's existing thresholds | `classify/winding_tree.rs` |
| Offset face / solid | `offset_face.rs`, `offset_v2.rs` (delegates to remus-offset), `offset_trim.rs` |
| Offset wire | `offset_wire.rs` |
| Face filling (Coons patch) | `fill_face.rs` |
| Shape healing | `heal.rs` |
| Defeaturing | `defeature.rs` |
| Feature recognition | `feature_recognition.rs` |
| Pattern (linear/circular) | `pattern.rs` |
| Shape queries (edge filtering) | `query.rs` |
| Oracle for the prepared `ConcavityProbe` against the one-shot edge concavity on primitives, booleans and STEP bodies (tests) | `query/concavity_probe_oracle_tests.rs` |
| Opt-in exact-content memo of the edge-concavity probes' per-face ray crossing counts, a part of the owner's cache scope (RFC 0009 stage 1), so relations and recognition after an edit recount only changed faces (the WASM kernel enables it); a guard-private two-pass store for the convex material guard | `query/crossing_memo.rs` |
| Sewing | `sew.rs` |
| Thickening | `thicken.rs` |
| Untrimming | `untrim.rs` |
| Validation; the overlap veto for a shell of several components bounds each by its faces' patches of their carriers (not their boundary polygons alone: a ball's box was its equator), reads the triangles of a pair under a unit across at unit size (an exact power of two), and reads the meshes again where the surfaces come near (`component_surfaces_cross`: a two-hundredth of each diagonal, then three times a quarter of it on the faces within twice the deflections' sum, and twice more while its budget (and `2¹⁴` triangles a side) holds them, only triangles crossing through each other deeper than their faces' meshes may stand off them (the deflection on curved carriers, none on planes, stated tolerances always) and along their common line (a length, whichever way it runs) by more than curved boundaries' chords counting, so a concave wall's chords standing into the air past a post `0.05` from it, or an edge or point on a floor, read as contact, and two planar slabs crossing in a `0.05` cube are found however coarse their meshes; candidates from a bounding volume tree; refined levels held to `2¹⁸` triangles a side and `2²²` candidate pairs, a face meshed only while its side has triangles left for its last mesh and holding the rest, an analytic grid or planar triangulation past it declined before it is made, other meshes (NURBS patches, curved chart triangulations, outlines that are not simple) past it by their own size, after which it fails closed by the third level and keeps that reading past it), so lumps apart or sharing material thicker than about `1 / 6400` of their diagonals (between straight-edged planes, their stated tolerances) read alike at every scale and turn, also when one's box lies in the other's, where the middles of each one's faces (largest triangles first, at most 4 a face and 512 in all) are probed in the other clear of both meshes' chords (a probe outside the other's mesh box is outside; inside it, ray crossings decided by exact orientations, so a ray passing a shared triangle edge counts it once, and the parity two of up to four rays agree on, so a ray through a sliver between two faces' meshes is outvoted; rays through an edge or vertex are cast again, and a point with no agreeing pair is undecided, read as overlap), so a piece buried with a face flush with the other's, or inscribed with its edges on the other's faces, is found; where neither box holds the other, each one's vertices are read in the other's mesh only inside that mesh's own box grown by its chord error (a point outside a closed mesh's box is outside it), so a crack between two faces' independently sampled rim meshes never reads a lidded box's cap clear of its wall as inside it; thinner material (the K10 drill from `z ≥ 9.9099`, `2.9e-5` deep) is read as contact, not clearance | `validate.rs` |
| Polygon approximations of wires and faces (`face_polygon`, `wire_polygon`; re-exported from `boolean`) | `polygon.rs` |
| Types carried inside `OperationsError` variants (`HealingReport`, `ResizeBlendError`; re-exported at their original paths) | `error_payloads.rs` |
| Assembly management | `assembly.rs` |
| 2D sketch constraint solver | `sketch.rs` |
| Persistent planar sketch attachments and external line inputs | `linked_sketch.rs` |
| Evolution tracking | `evolution.rs` |
| Result-aware edge/vertex evolution induced from an exact face map (typed unresolved reasons, F/E/V completeness); ambiguous incidences settled only where exactly one candidate is the same entity bit for bit (a vertex at the same position; an edge with the same stored carrier, ends and trim, as stored or, both trims explicit, exactly reversed; no tolerance; non-finite values never match), and only such a proven source struck from the claims left unresolved | `boundary_evolution.rs` |
| Compound operations | `compound_ops.rs` |
| Blend v2 wrappers (fillet/chamfer), including rollback of all steps when a touching feature refuses | `blend_ops.rs` |
| Immutable deferred measuring obligations that certify adoption of a private prepared preview | `blend_ops/preview_checks.rs` |
| Clearance of a fillet whose bands run out at both ends (a pipe tee's seam halves), proven on rational Bézier hulls, never samples: each contact edge meets no boundary edge of the support it rolls on (its periodic seam excepted) and it lies on that face (read at the first of its interior sixteenth points a ray settles, the middle first); each band is clear of every other input face, by a lower bound on the distance to its carrier (plane, cylinder, sphere, cone, torus), or, for a plane or cylinder (which a ball meets in one connected patch), by a ball clear of the face's boundary whose carrier point lies off the face, or by halved box pairs against a NURBS face; which side of a trim a point lies on read by the parity of a path's crossings with the exact boundary pieces (an in-plane ray; the ruling, or an arc of the circle and then the ruling there for a point on a periodic seam), never a sampled polygon; nets read with weights scaled to a largest of one before knot insertion, refused below `1e-150`; everything read relative to a vertex of the part, so rounding follows the part's size, not its placement; pieces halved until proven or smaller than the faces' tolerance, refused otherwise, within a work limit; only a ball of `1e-4` of the radius (at least `4e-4`) about each run-out vertex (on the band and on both supports) left unproven | `blend_ops/runout_clearance.rs` |
| Run-out clearance readings against closed forms: a unit disk's and a cylinder wall's trims read exactly between any rim samples (`0.9975` in, `1.0025` out), a band patch crossing the disk in that sliver refused, a point on the wall's seam ruling read round the circle, subnormal and wide-ranging weights on one span and across a knot, exact splits, and boxes at `2^28` read in the part's frame (tests) | `blend_ops/runout_clearance/tests.rs` |
| Differential oracle for the fillet feature grouping: the pairwise polyline grouping before its connected-pair skip, box prefilter and early-exit scan, kept verbatim (tests) | `blend_ops/grouping_oracle_tests.rs` |
| Sphere-boss seam fillet work counters (no whole-solid robust mesh, pinned walker steps) and the governed fillet cancellation/step-budget contract with rollback (tests) | `blend_ops/governed_fillet_tests.rs` |
| The fillet setback guard's rim band check (#2129) on a cylinder rim split into 4 to 512 arcs: the band read once per rim however many arcs are selected, a cancelled run stopping before the read, and a governed fillet of every arc with no walker steps refused with the live arena restored and two band reads at 64 and 512 arcs alike (tests) | `blend_ops/rim_band_tests.rs` |
| Complete stepped fillet with a face record and the merged-boss fillet retry on its own, with the arena counted immediately before and after it: a retry that stands down leaves it as it found it, one that stands leaves its result and nothing else (no scratch solid, no holder of displaced cycles, no wire without a face) (tests) | `blend_ops/merged_boss_tests.rs` |
| Boss corner fillets across seam angles, partial-arc and exhausted-retry refusals preserving the arena and journal, and a complete fillet on the same input (tests) | `tests/fillet_boss_corner_seam_angle.rs` |
| Convex blend material-side acceptance (its input and result classification passes share per-face crossing counts of the faces the blend left unchanged) | `blend_material.rs` |
| Exact standalone face-face blend sheets | `face_face_blend.rs` |
| Offset v2 (delegates to remus-offset) | `offset_v2.rs` |
| Shared winding utilities | `winding.rs` |
| Edge projection with hidden-line removal | `projection.rs` |
| Shared visibility probes for projected edges and silhouettes, including trimmed cylindrical blockers along the view ray | `projection/occlusion.rs` |
| Cylindrical occlusion regression cases for bores, bosses and planar controls (tests) | `projection/occlusion_tests.rs` |
| Exact silhouettes of cylinder, cone, sphere and torus faces (torus branches sampled adaptively), trimmed and split by the same occlusion probe; NURBS faces' traced ones, reported approximate | `projection/silhouette.rs` |
| NURBS silhouette tracing: `n·d` sampled on a knot-aligned grid, marching squares, crossings bisected onto `n·d = 0`, refined to the deflection | `projection/silhouette/nurbs.rs` |
| Closed-form oracles for silhouettes: side, axial and oblique views, seam rulings, bores across scales, notch trims, the torus condition and torus views, and traced NURBS cylinders, spheres and tori against their exact outlines (tests) | `projection/silhouette_tests.rs` |
| Shared loft/sweep/pipe/revolve end caps | `cap.rs` |
| Journal ingestion for modeling operations | `journal_ops.rs` |
| Direct push/pull face editing | `push_pull.rs` |
| Rim arcs of one circle split at a vertex that carries nothing else (a fused boss's foot or top rim cut where the block side met it), joined in a private arena so a planar face move or a partial boss-wall resize can slide a corner past that vertex: on the rebuild's `lost its source trim branch` refusal, the refused arc is joined with the one beyond its fixed end (contiguous parameters, under a full turn, the second arc moved onto the first's circle by at most a bound from the circles' own centres, radii and frames that lies within both edges' tolerances, both far vertices met, one after the other in both faces' wires), a cylinder seam whose foot is there re-cut clear first, and the rebuild retried (at most 16 joins); only an accepted build is copied into the caller's arena, joined and split source edges reported with their result edges for the edit's history; otherwise the refusal stands with the arena as the plain refusal left it; the move boolean rung's finish joins two straight pieces of one segment the same way (`merge_lines_at`: the shared vertex strictly between the far ends and its outward-rounded distance from their chord within both edges' tolerances) | `push_pull/arc_merge.rs` |
| A cylinder's periodic seam moved off a planar face move's path: when the moved face's corner stands on an unmoved boss or bore wall's seam ruling (a block corner on the boss axis), the seam is re-cut on a private copy at a clear ruling (fewest rim-arc splits first, starting from a block seam ruling's end where one stands there) and the frame turned to wrap there, so the topology-preserving move can slide the corner round the wall; a split arc is reported with both pieces for edge history; the plain move's refusal stands when no clear ruling exists | `seam_relocation.rs` |
| The rigid blend translation never carries a boss wall: a wall subtending a half turn or more is a support, not a local blend, so moving a block face rounded into a boss refuses with the non-invariant-support reason instead of translating the boss (tests) | `resize_blend/boss_support_tests.rs` |
| A block with a corner on the axis of a boss sharing its bottom, its boss seams and top rounded R2 and every other edge (the boss's foot ring, past half a turn) R1: the foot ring is one torus round, and the front face moved by +20, +6 and −10 through the whole group keeps the boss's axis and matches the part built at the new plane (tests) | `tests/regress_fillet_boss_foot_ring.rs` |
| Boss resizes through rounded boss seams whose rounds end in coplanar caps on the block top or bottom (seeds 568, 205 and 741 of the block-and-boss generator): shrunk and grown through the group route on a copy with the rounds' end caps merged into the faces they continue, against the part built fresh at the new radius (validation, closed mesh, face census, volume to 1e-9, vertices on the other body's faces); contacts with descending trims restored the right way round; a merged-copy group that does not rebuild keeps the certificate's refusal with the source unchanged; the merged route's history covers every source face, one source per result face and caps deleted; a 5e-5 pyramid on another face kept or the resize refused with the source unchanged; a journaled resize keeping a persistent reference to an untouched edge; a coplanar partition beside the round (the cap's edge rerouted 7 mm away) never merged as a cap; partitions a hair off the round's supports (the edge 0.003 off the block side, the arc's centre 0.0007 off the boss axis) never caps at the origin or moved 1e4 and 1e5 (tests) | `tests/regress_boss_seam_round_caps.rs` |
| A boss resize through its blend group journals construction history: on a block with a corner boss whose seam and the block-top edges running into it are rounded in one stepwise fillet, and whose rim is rounded in another, the stepwise fillet reports the composed face record of its steps (every input face carried, every round built between two or three input faces), and the journaled resize binds every face reference by construction to a face of its own carrier kind, with every edge reference kept by construction or refused, never inferred; the journaled resize reports its route (`ResizeRoute::Group` there, `Local` for a wall with no blend group) (tests) | `tests/journal_group_resize_construction.rs` |
| Blend radius edits and face moves through blend groups on the block-and-boss generator's bodies: boss seam rounds whose end caps continue the block top and bottom (seeds 21, 115 and 353), resized band by band and moved, through the group route on a copy with the edited group's caps merged into the faces they continue and another round's caps left as they stand; the four seam rounds of a boss standing through two block sides (seed 318), each beside a wall strip, resized against the twin and the closed-form volume; a block side beside a boss moved through its top-edge rounds (seeds 187 and 998), which the rigid translation stops at the boss wall; each against the part built fresh at the new radius or side (validation, closed mesh, census, volume to 1e-9, vertices on the other body); the band resize's history (own caps deleted, the other round carried one to one), journaled and prepared variants (prepared band and boss edits' frames and commits against the unprepared edits), persistent references to an untouched block edge, boss rim arc (one of four arcs sharing a face pair, told apart by geometry) and their ends resolving through journaled group moves, plain and prepared, with every result edge and vertex an output of the move, and refusals (a radius the merged copy cannot round, plain and prepared, a move past the boss, a group route refusal on the plain or merged copy named in the move refusal) with the source solid byte for byte unchanged (tests) | `tests/regress_blend_group_seam_caps.rs` |
| A blend-aware planar move keeps the limit of a carried blend reaching a fixed rim of its wall: the blended union's top raised into the boss rim refuses as `limit` (unprepared and prepared alike, each route's refusal still named, the source untouched) and builds just short of it (tests) | `tests/regress_blend_move_limit.rs` |
| A boss's top rim split into arcs by the fuse rounded (one torus) and chamfered (one cone) as a full rim where the unified wall carries it in an inner wire (the boss on the block's corner), with the back-face layout as the control on the existing paths: closed-form volumes, validation, closed meshes, material probes across the split points; review reproducers: a setback past the block top on a boss 1 above it refused (shorter ones built against closed forms), mixed setbacks on a split rim 1e6 from the origin refused (tests) | `tests/regress_split_rim_blend.rs` |
| A boss's top rim split into arcs in its wall's outer wire, over a cross-hole 1 below it (#2129): rounds that reach the hole (R1, where the band touches it, to R2) refused with `CliffEncountered` naming the wall and its clearance (1 to within 1e-6, the hole's NURBS rims read over their trims) through `fillet_cascade`, one arc, `fillet_v2`, the governed and per-set entry points, the arena byte for byte unchanged (the rim chamfer's refusal too); rounds that clear it (R0.25 to R0.99999) keep the hole open, valid and closed at 0.05 and 0.01, the holed volume less the closed-form round; the hole's rims moved onto carriers running on past their trims above the rim, over a span 1 or 5e-13 wide, still read on their trims (R0.5 built, R1.5 refused at 1; on the 5e-13 span R0.5 and R0.99999 built, R1 and R1.5 refused at 1); the part turned upside down refused alike (its clearing rounds build open meshes on `main` too, a separate defect); a lone boss drilled 1 above its bottom rim, refused at 1 and built a hair short of it; controls: no hole, a turned boss (three arcs), a lone boss (one closed rim), and the corner layout's inner-wire rim (its round built, a boss 1 above the block refused at the block top) (tests) | `tests/regress_issue_2129_rim_round_cross_hole.rs` |
| A block face rounded into a boss whose seam round meets the boss's round on the block top, moved by +5, +2 and −3: the boss keeps its axis and the result matches the model built at the new plane; the two rounds come off to the plain fused body; the sharp face moves off the boss seam with a closed-form volume (tests) | `tests/regress_move_face_rounded_boss_seam.rs` |
| Multi-face moves (B287): stepped tops, pocket and boss walls moved together along their own normals, swept-region refusals per face, journaled and prepared (weights) variants | `multi_move.rs` |
| Multi-face move acceptance against chained single moves: stepped tops, pocket walls in and out, boss walls, per-face distances, collapse refusals naming the face, prepared parity and staleness (tests) | `tests/move_faces_multi.rs` |
| Conservative radial separation proofs for periodic face sweeps, NURBS faces bounded by their control hulls (an upper reach about an axis along the move, or a lower bound when the axis misses the projected hull), and the radial clearance of faces a swept selection carries (a junction torus beside a threaded bore) | `push_pull/radial_clearance.rs` |
| Control-hull radial bounds against closed-form hulls, NURBS thread flanks inside and across a block top's clearance, a carried torus band beside threaded posts inside, under and off its tube; review fixtures: overflowing hulls, a sewn rim past its cylinder, a short move normal, a carried chamfer cleared by its own cone sweep (tests) | `push_pull/radial_clearance/hull_tests.rs` |
| Clearance of faces carried rigidly by a swept selection (a cap's chamfer): cone and cylinder companions about the move checked against every face they may reach, by certified boxes or by (radius, height) profiles bisected over the candidate's heights; cones and cylinders across the axis read over their own angles, torus and sphere candidates as their whole carrier within their certified box | `push_pull/companion_sweep.rs` |
| A cap's 45° chamfer carried into a coaxial collar or a tab below the cap's swept box refuses; clear controls return the oracle fuse (tests, #1949) | `tests/regress_issue_1949_carried_chamfer_clearance.rs` |
| A block top wrapping a boss moved up past an internal thread in the boss whose flanks its box and its junction round's box cover: +1 and +10 build with closed-form volumes, valid and watertight; a cup lip moved down onto a threaded post refuses (tests) | `tests/regress_move_face_threaded_bore_clearance.rs` |
| Coaxial resize of a full-turn cylindrical wall whose rims meet a sphere off-axis (re-intersected rims, sliding rim vertices) | `push_pull/sphere_rim_resize.rs` |
| Fixed-support edit refusals retyped as unproven when the failing face is a blend, using journal lineage and geometric recognition; a hidden block corner limit likewise when one of its planes is a blend (a seam chamfer) | `push_pull/blend_support.rs` |
| Face moves with explicit permission and quality disclosure for sampled cap reconstruction | `face_move_quality.rs` |
| Prepared face moves: repeated moves of one source selection to new distances, distance-independent analysis read once (`PreparedFaceMove`) | `prepared_move.rs` |
| Work-count guards for interactive face moves: writes independent of unrelated bodies, constant slots per drag tick (tests) | `prepared_move/tests/scaling.rs` |
| Exact support-surface replacement with topology-preserving re-limitation | `replace_surface.rs` |
| Verify-after fallback for direct edits (edit-capability program, Phase 2): the shared `Ladder` started only after an `unproven` certificate refusal (each rung in its own transaction, the refusal returned unchanged when none is accepted, skipped on display-only preview frames) and `bodies_agree`, the exact acceptance check of a candidate against an independently built witness (strict validation, closed manifold meshes, census with split edge chains joined, exact volumes, seeded two-way surface distance and matching vertex and edge layouts, each point within the tolerances of the entities around it, never the bodies' size) | `verify_after.rs` |
| The agreement check's per-point allowance (twice the kernel's tolerance, or the looser tolerance a vertex or edge states, lent only to points whose certified distance to that entity is within it; boxes only rule entities out) and its certified edge-layout comparison: edges as segments (lines, degree-1 rational curves), arcs and other curves read whole, each piece covered under certified rules after halving (convexity against a segment, arc carriers and angular ranges, a ball around a midpoint, other curves only by themselves), the other body's pieces found through certified boxes | `verify_after/layout.rs` |
| A verify-after rung that declines at its last decline point, forced by test-only hooks (one also reads a passing certificate as refusing, to reach the fallback on a rounded boss's blend-group route): the refusal, the source and the live arena's handle slots unchanged on the plain, journaled and blend-group routes (tests) | `push_pull/verify_after_tests.rs` |
| The partial boss-wall resize's verify-after rung: the witness built from the untouched source by booleans (the old boss cut away outside the prism behind its side planes, the new cylinder fused over the wall's span, seams turned clear of the prism) that the rebuild run without its sweep-clearance certificate must match, with the edit's reading it builds (`Reading`: the old boss less the prism, the new cylinder); planned from the source alone (`plan_witness`: reading, seam direction, prism footprint) before any boolean runs (`construct_witness`); when the engine refuses that construction (a boss tangent to a block side), a detour on a copy whose unified wall is split back at the block's top: the fuse with the new cylinder for a wall that grows, or the strip and fuse after growing a shrinking wall 1 % off the planes it touched, taken only when the grown wall's sides only narrow the prism, the region the growth keeps holds no source face, no edge of the old wall and only material (a classified point just outside the old wall in each arc of it the prism keeps), and each region an added side strips holds no source face and only air, regions read to the part's rounding (past the placement envelope, where that passes a sixteenth of the linear tolerance, the detour declines), planar faces by their outer wire and stored plane (lines by their ends, circles about the axis by their disc or box), tolerances past the linear one as slack (`detour_keeps_the_reading`) | `push_pull/wall_witness.rs` |
| The plain partial boss-wall resize's second verify-after rung, for resizes whose result has another topology than the source (a wall tangent to a block side, an exposed corner swallowed, a boss centred on a side growing past another): the witness's boolean construction, declined unless every source face meeting the regions it strips or fuses is one it understands (read from conservative face boxes and exact topology: sharp side and cap planes, caps with no loop but the wall's, no face in the strip's region outside the side planes' prism, only block planes with no concave edge where the new wall reaches) and the old boss is a full cylinder of material over the wall's levels (no edge or face of the source inside it, proven from exact topology: a flat, a keyway or a half-cylinder boss declines), and accepted only as one connected lump matching the edit's reading `(S \ X) ∪ N` point by point, read without the boolean engine (the source's exact classifier and distance, `X` and `N` in closed form): its surface on the reading's, the reading's (source points clear of `X` and `N`, samples on `N` and the prism inside the old wall) on its surface, and material on both sides of both meshes; the old-boss check runs before any boolean, and a witness the rebuild rung already built for the edit, or its failure, is taken instead of built again | `push_pull/wall_boolean.rs` |
| The plain planar move's verify-after rung for an outward move past a boss wall it cut (the rebuild's "support-surface intersection produced 1 records and 0 replacement edges"): the reading `E = S ∪ P` (`P` the slab the sides' square prism sweeps, a side's lean over the slab within a tenth of the tolerance), declined unless every face across the selection is a side plane, a non-blend boss wall or a cap, the part of the section the selection leaves out is proven material on the plane (trapezoids no face meets, midpoints classified inside), no face the move extends meets a blend and every face the slab reaches is a plane along the move or a cylinder across it with no concave edge, and no plane on the slab's far level faces back at the moved face (the move would close onto it); the candidate (the source fused with the slab, unified keeping one ruling as the seam of a split boss wall, else planes only, else as fused; a merge never joins faces from two source faces, and straight edges are joined only at the boolean's own vertices, never at a source vertex the move leaves in place) accepted only when every edge lies on the faces it bounds (closed-form bounds on planes and cylinders, rounding read from the part, not its coordinates; an edge not carried from the source with its trim, or with no bound, is read or declines), it matches `E` point by point without the boolean engine (every face's interior read) and `bodies_agree` with a witness built another way (an overlapping prism, else the slab in two halves) | `push_pull/move_boolean.rs` |
| The same rung's inward reading, for a planar face moved into the body past a boss it uncovers (the rebuild's "swept face reaches nonadjacent face" and "moved source vertex does not lie on every rebuilt incident edge"): `E = S ∖ (P ∖ C)`, `P` the emptied slab and `C` the bosses reaching it (outward cylinders, one per run of walls whose levels meet, between that run's lowest and highest levels, bounded by rulings and coaxial circles, every face across them a plane along or square to the axis, no blend); declined unless no other face enters the slab, the section the selection leaves out lies in a boss, notches are boss caps and every boss reaching the slab is whole (each end's rim met only by planes facing away from it; a boss rising out of the block runs on hidden); the candidate the source cut by the prism less the bosses, retried with sides and the old plane a boss wall is tangent to carried outward by half their clearance; accepted as the outward rung accepts, against witnesses built from a raised prism, the slab removed and the bosses' parts fused back, or two layers | `push_pull/move_boolean/inward.rs` |
| Exact constant-radius blend-band resizing; a bore resize that carries its rim rounds (`resize_cylindrical_face_with_blends`) | `resize_blend.rs` |
| Rolling-ball seam blends between a full-turn cylindrical wall and a sphere: exact torus / measured freeform-band recognition, exact sharp-seam removal, and the transactional wall resize that re-blends at the source band's quality (`resize_cylindrical_face_reblended`) | `resize_blend/sphere_seam.rs` |
| Topology-preserving radial edits of closed analytic surfaces of revolution | `resize_blend/radial_resize.rs` |
| Curved-carrier sharp termination (#2298): a plane-to-plane band ending on a NURBS face removed exactly when the end face's traces on both supports are iso-parametric curves, one in `u` and one in `v`: the corner is their crossing `E(u₁, v₀)` proven on both support planes (the sharp-line piercing, resolved also where the line only grazes an end face tangent to one support), each trace re-cut along the carrier's exact iso-curve span (homogeneous contraction of the control net, cut by knot insertion, in the support plane by control-net certificate, a straight span kept a line); the kept trace edge certified to be that iso span by control net (a line by its chord, a NURBS edge refined to one exact knot vector with a proved bound on point and weight differences, a circular arc as one rational quadratic), never by sampling; a diagonal trace, traces in one direction, a degenerate chart at the corner, traces crossing off the line, a trace folding back, an uncertified existing trace and a carrier crossing the restored edge (any hit more than the linear tolerance from either end of the edge) each refuse with the measured reason; closed-form oracles for each, and the review's regressions (tests) | `resize_blend/curved_termination.rs`, `resize_blend/curved_termination/tests.rs` |
| Exact meridian collision and volume checks for the qualified radial cell | `resize_blend/radial_resize/profile.rs` |
| Exact axial travel limits between a moving shoulder blend and a full fixed rim on their shared cylindrical support | `resize_blend/axial_clearance.rs` |
| The travel limit of a planar face whose blend rolls on a cylindrical wall standing across the move (a block side rounded into a boss wall): the signed move past which a ball of the blend's radius has no position tangent to both, read in closed form from the supports and the blend's radius; a blend-aware move no route built that passes it by more than the linear tolerance, and whose translation refused for that wall, refuses as a typed `limit` naming that distance, and any other move keeps its own refusal (the stretch where the side has left the wall's cylinder but the round still bridges them included) | `resize_blend/wall_contact.rs` |
| Clearance for planar carriers with trimmed circular edges during a coordinate-axis face move | `resize_blend/planar_travel.rs` |
| Chamfer bands (oblique planar strips and cones) that ride with a translating planar blend cluster when every face they meet moves or slides | `resize_blend/riding_chamfer.rs` |
| Exact annular chamfers that travel with a planar cap and slide on a bore | `resize_blend/cap_chamfer.rs` |
| Chamfer bands on a moved planar cap's rim (#1957): recognized (exact constant setbacks on walls the move slides along); journal history tells a chamfer (carried with the cap) from a draft (re-limited); a band without history is ambiguous and read by the caller's `AmbiguousRimResolution` (refuse by default, chamfer, draft); multi-face moves, which can only re-limit, refuse a band read as a chamfer | `resize_blend/rim_chamfer.rs` |
| Chamfer bands joining a moved planar face to a fixed cylinder whose axis lies across the move (a seam chamfer on a block side under a corner boss, #2119): a plane through a line of the face and a ruling of the wall at one setback each from their seam; read for every selection (planar faces moving too, such as the band's own end faces, are its ends, never a reason to skip it); no route slides it round the wall, so a single, prepared or multi-face move refuses on it (a blend in its history or the caller reading it as a chamfer: unsupported; no history or a kind the kernel does not know: `AmbiguousRimChamfer`), and re-limits it only when its whole lineage is known construction (the blend-support rule) or the caller reads it as a draft; a limit the single- or multi-face move proves with the band re-limited still wins, probed on a private copy of the arena so a refusal allocates no slots in the caller's | `resize_blend/seam_chamfer.rs` |
| Approximate cap reconstruction after a translating shoulder reaches a fixed rim, or a rounded cap descends into its fixed shoulder, with construction history | `resize_blend/axial_rim_join.rs` |
| Closed-form vector area of a translating region's construction boundary for the swept-volume sign guard | `resize_blend/translation_shadow.rs` |
| Fillets onto earlier bands: remove them, fillet, rebuild largest first, so fillet order does not matter (the cascade's last fallback) | `resize_blend/fillet_reorder.rs` |
| Differential oracle for the blend move's translation path: the whole-document scratch-copy version kept verbatim, also with its copy-validation refusal forced through a test hook (tests) | `resize_blend/translation_oracle_tests.rs` |
| Blend-translation move carrying an imported edge's stamped endpoint certificate through the strict arena I/O gate (tests) | `resize_blend/endpoint_certificate_tests.rs` |
| Exact local reconstruction of analytic wounds | `local_wound.rs` |
| Cylindrical blend removal with certified affine NURBS caps | `affine_blend_caps.rs` |
| Atomic removal of explicitly selected connected blend groups | `remove_blends.rs` |
| Read-only blend-cluster recognition for a direct edit: the dependent blend group of a seed face (bands, exact and sampled corner patches measured against the rolling-ball closed form, walked transitions continuing an exact band, lofted arc patches (a cylinder strip between supports along its axis that are certainly clear of each other, such as a boss wall between two seam rounds, is their support and no band), and equal-distance plane/cone chamfer stripes as bands or corners, including cone bevels filling a concave circle such as a chamfered boss foot; a stripe is read in a local frame at a contact, its supports' stored numbers moved there in double-double arithmetic, its setbacks equal only within a certified bound scaled by the section's conditioning (none near tangency, for skew cylinders or through a rounded plane normalisation), its section branch named by index with a margin; a solid storing a coordinate, offset or radius past the placement envelope `tol / (16 · ε)` (about 2.8e7, where one rounding of a coordinate still fits a sixteenth of the tolerance), a normal, axis or other frame vector not of a length in [0.5, 2], or a rational weight that is not positive and normal, is refused before anything is read; every section, sharp vertex and foot on a sharp circle is computed through one conditioning gate (`sharp::condition`: refused when the construction's amplification factor times its rounding passes a sixteenth of the tolerance), in the local frame at the band it restores (sections, third-face meets with the travel along the edge in their bound, quadratics solved from the point nearest the carrier's centre or axis), only moving a result into place rounding at the part's placement (`sharp::placement_rounding`)), each member's supports, radius (or chamfer distance) and convexity, the closed-form sharp edges (with their certified error; a band's ends met on the third faces of the members at each end; where that reading refuses, as when a member there is one face over several corners such as a band refit whole as NURBS with the corners at both its ends, it is read again without the third faces the sharp edge certainly misses (`sharp::misses`: a closed-form gap past the linear tolerance plus rounding), never one it meets or comes near, #2298) and vertices its removal restores (a chamfer's as recognition recorded them; two predictions joined only within the linear tolerance plus their certified bounds, compared within a weld radius of `1e-6` of the radius or chamfer distance of the band that predicts them, distinct vertices never within the weld; an arc's side voted on only by samples clear of its axis and ends), and a re-blend order (fillets, then chamfer chains) | `blend_cluster.rs`, `blend_cluster/sharp.rs` |
| Blend groups read the same wherever the part lies (#2164, #2165, #2167): the Gentle-Gecko and native shoulder groups and a 1 mm box chamfer removed to the same sharp body (entity counts, validation, volume to 1e-9, vertices to the offset's rounding) at the origin and 1e3, 1e6, 1e7 and 2e7 out, refused past the envelope; chamfered blocks with a bottom plane stored `(0, 0, −1.9)` 2²⁰ to 2²⁴ down restoring corners on that plane to its rounding; rounded foot rings 2e5 and 4e5 out restoring `(xc ± r, 0, 0.5)` exactly; thin features on long parts (a `0.001` chamfer on a `0.01 × 200 000` box, `R0.1` rounds on the unit face of a `1 × 300 000` box) restoring the whole box at the origin, 1e3 and 1e6; `SharpEdge` keeping its public fields (tests) | `tests/blend_cluster_placement.rs` |
| The side of a sharp circle a band spans: samples on the axis or at an arc's end do not vote, a tie is refused, the margin carries the section's error (tests) | `blend_cluster/midpoint_tests.rs` |
| Blend-cluster recognition on the Gentle-Gecko STEP against its sharp parent, the native boss shoulder at R4/R5, seam bands (with ridge-walked transitions joining their top bands), a boss wall strip between two seam rounds read as their support (also with the rounds' carriers stored 1e6 along their axes; a strip whose rounds' cylinders cross, or are apart by less than the certified margin as built or as stored, refused as before; the same answer at the origin and 2e7 out) and bored plates, with typed refusals for freeform faces; chamfer stripes: a chamfered boss foot as a concave band, filling bevels a drafted flange or unequal setbacks rule out (at the origin and 2e5 up), a cone between two branches of a sphere–cylinder section refused (also 2e5 out, its wire starting on either support), a rim chamfer read on a cylinder whose carrier origin lies exactly on its axis 2¹⁷ along it, chamfers refused between cylinders 9e-10 from parallel, the sharp vertices of a narrow face between two rounds kept distinct at the origin, 1e3, 1e6 and 2e7 out, foot-bevel setbacks compared at the stripe's scale 2e7 up; past the placement envelope (1e8 and 2e8 out, carrier origins 2³³ and 2⁴⁰ along their axes, a block top with a non-unit normal 2⁴⁰ out, a 1e6 block chamfered 2⁴⁰ down, narrow-face rounds 2⁴⁷ up) refused before anything is read (tests) | `tests/blend_cluster.rs` |
| Exact removal of a recognized blend group (or a dependency-closed part of it) back to its sharp parent: member faces deleted whole (corner patches never pierced), plane/cylinder supports kept on their carriers, closed-form sharp edges and vertices (feet on a sharp circle projected in the circle's own frame, carrying its certified error), retained wires re-cut in their old order and held to their carriers within a tolerance set by the blends removed (their largest radius or chamfer distance) plus the rounding of their coordinates (a retained edge whose ends both land on one sharp vertex, a side face's seam piece a band's end lifted above the corner, is dropped), face/edge/vertex and sharp-feature history for re-filleting | `blend_cluster/remove.rs` |
| Blend-group removal: Gentle-Gecko returns its sharp STEP face for face (8/19/13, volume to 1e-9) and re-fillets back; the native shoulder at R4/R5 returns its blank; rim-only removal keeps the other blends; dependency, stale-cluster and sphere-support refusals leave the arena byte-identical (tests) | `tests/blend_cluster_remove.rs` |
| Staged re-blend of a sharp restoration: candidate stage plans from the recognized order and radius overrides (equal radii merged into one call first; chamfer stages last, as tangent-chain or plain chamfers; after a two-stripe corner refusal, the same plans with each fillet stage joined by the next same-radius stage's edges at its corners), later stages' edges found again by their closed-form carriers, composed face history (carrier-identity inference where the engine reports no origins), strict-validation and watertight-mesh postconditions, typed `ReblendFailed` naming every attempt | `blend_cluster/reblend.rs` |
| Direct edits through a blend group, run on a private arena: a band radius edit (`resize_blend` falls back to it when the per-band path refuses), a cylindrical support resize (`resize_cylindrical_face`'s partial-turn fallback: remove group, exact sharp wall resize, edges carried through its history, re-fillet at recorded radii), a new fillet whose chain runs into a group (`fillet_cascade`'s fallback after the reorder: the new edges join the re-fillet plan in the planner's order), and a planar face move through the group it supports (the blend-aware move's third route after the per-band remove/rebuild and the rigid translation refuse: remove group, exact sharp move, edges carried through its history, re-fillet at recorded radii), and a planar face move the topology-preserving move refused for an unsupported blend neighbour (a boss's foot round, a walked seam round the moved side supports): the neighbour's group recognized from that blend face, every selected face outside it and one a support or boundary face, removed to sharp, the selected faces moved, re-filleted; the band, cylinder and move routes retry a group that does not remove to sharp on a copy with its own end caps merged into the faces they continue | `blend_cluster/edit.rs` |
| Reuse a grouped fillet refusal within one cylinder resize when another restoration order reaches the same copied solid, selected edges and radius | `blend_cluster/edit/repeated_refusal.rs` |
| Differential oracle: the group a route recognized on its private copy, carried back to the caller's solid, against recognizing the caller's solid again; boss resizes record the same history either way (tests) | `blend_cluster/edit/source_cluster_tests.rs` |
| Hand-built oracles for carrying blend-member identities through a group rebuild (`carry_member_identities`): a unique support match binds, an ambiguous one is never narrowed by touched blends, an empty one binds by touched blends only when nothing else could be the face, and an ambiguity found in one round is not erased by a later claim (tests) | `blend_cluster/edit/identity_carry_tests.rs` |
| Hand-built oracles for the member identities a group edit's own records prove (`members_by_record`, `proven`): a removed member is the one face rebuilt between its root supports, a member rolling on another member reads that member's supports, members or rebuilt faces sharing their supports are never named, bands of several faces and faces already claimed or unresolved are left alone, and an identity is construction history only when the incidence reading finds it and the records name it (everything incidence carried must be recorded; a pair only the records name is left out) (tests) | `blend_cluster/edit/record_carry_tests.rs` |
| The end-cap merge before a group is removed to sharp (`caps_and_continued_face`): a merge group is accepted only when every face but one is a named end cap and each cap lies on that face's plane up to rounding. On two fused boxes with a 5e-5 pyramid on a side, the general merge flattens the pyramid; the filtered merge joins the top and leaves the pyramid. Pyramid faces named as caps never merge, a group with no cap stays as it stands, and caps written a few roundings off the face they continue merge onto that face's plane whatever the shell order (tests) | `blend_cluster/edit/cap_merge_tests.rs` |
| A boss resize through a group read only through a concave chamfer band (a chamfered boss foot) keeps the partial-wall refusal byte for byte when the group fails without a typed limit, plain and journaled, unprepared and through a prepared edit's commits and frames, compared with the same resize through a declining route; the proven wall limit still answers (tests) | `blend_cluster/edit/concave_chamfer_refusal_tests.rs` |
| Prepared blend-group edits for live drags (`PreparedGroupEdit`): recognition, removal to sharp (with the unprepared routes' end-cap merge retry) and the learned per-band/partial-turn refusal read once; preview frames clone the sharp arena and re-blend with display-only blends under a closed-shell + strict-validation gate; commits run the unprepared route under every guard (plain and journaled) | `blend_cluster/prepared.rs` |
| Group edits on a body whose rounded cap was lowered into its shoulder with sampled permission: the cap is lifted clear on the private copy, the ordinary group route edits the lifted body, and the cap is lowered back with the permission read off its own sampled rim bands | `blend_cluster/joined_cap.rs` |
| A draft through blend groups: the recognized groups the sharp draft refuses on (bands on the drafted faces, and bands ending on a face it re-trims) removed to sharp one refusal at a time, the sharp body drafted, the restored sharp edges found again between their drafted corners, and every group re-filleted at its recorded radii in one woven plan; a re-fillet that stops at a vertex blend in every order is a typed draft refusal naming it | `blend_cluster/draft_route.rs` |
| Prepared band-radius and boss-diameter drags on the filleted Gentle-Gecko and the cumulative body: every frame equal to the unprepared edit (F/E/V, census, volume 1e-9) and on the verification bar, commits equal to the unprepared and journaled edits, cancel byte-identical, staleness and typed refusals (tests) | `tests/prepared_group_edit.rs` |
| Per-phase timing of blend-group edits and prepared drags on the Gecko and the cumulative body (example) | `examples/blend_group_edit_profile.rs` |
| Per-call timing of a notched block's refused notch chamfer, pocketed or with a lug, along the WASM `chamferDetailed` path (example) | `examples/chamfer_notch_refusal_profile.rs` |
| Per-phase timing of every geometry generator (primitives, extrude, revolve, loft, sweep, pipe, helix, gears, threads): construction, display tessellation and `solid_volume` medians with face and triangle counts (example) | `examples/geometry_generation_profile.rs` |
| Prepared blend-group edit prepare/frame/commit beside the unprepared edit (bench) | `benches/prepared_group_edit.rs` |
| The video's cumulative workflow on the filleted Gentle-Gecko: the boss diameter after the bottom chamfer chain, after a walked A2 band, after the A3 round and after the free-end chamfer chain, each against its fresh construction; A3 pinned on the 22.5 mm edge; a round larger than the band it crosses through the group; typed refusals byte-identical (tests) | `tests/blend_group_cumulative.rs` |
| The video's full order on one body after A1 shortens the rimmed cap to z26 into the shoulder: A2 R1.9, A3, A4 (the lone edge names its chain), A6 (seed chain and the twelve-edge closed outline, closed-form volume), A7 14.6/17/21.1 preview/14.7, each against its fresh construction with the cap lowered last; typed refusals (tests) | `tests/video_parity_full_order.rs` |
| Blend-group direct edits on the filleted Gentle-Gecko against fresh-cascade oracles: convex top band R4 -> 1.5/1.9 on each side, boss diameter 12 -> 14.6 -> 17 -> 21.1 -> 14.7 chained (and with an R1 cap rim), typed refusals for the R2 concave seam and oversized diameters with the body unchanged (tests) | `tests/blend_group_edit.rs` |
| The journaled boss resize through the Gentle-Gecko blend group pinned to its pre-reuse results (F/E/V, census, volume), its recognition count, `MeasuredCarrier` queries against fresh reads bit for bit, and display-only resizes building the checked bodies (tests) | `tests/blend_group_resize_reuse.rs` |
| Split-band blend fixtures shared by the blend-editing tests (tests) | `resize_blend/test_fixtures.rs` |
| Full-turn rim chain recognition | `tessellate/rim_chain.rs` |
| Outward surface normals of face carriers at a 3D point (shared by the mesh assembler and the fillet engine); a cone's normal below its apex is the lower nappe's parametric normal | `tessellate/surface_normal.rs` |
| The face a cone wall is meshed as: a wall below its carrier's apex charted on the reversed-axis carrier (`cone_chart_carrier`), every other face borrowed unchanged; a charted face never reads its stored pcurves, and its uvs map back to the stored carrier as `(π − u, −v)` | `tessellate/cone_chart.rs` |
| Sphere patches holding a pole (loop winds once around the axis) | `tessellate/sphere_pole_patch.rs` |
| Pure-topology test assertions (Euler characteristic, manifoldness, point distance, volume conservation); `test-utils` feature for downstream tests | `test_utils.rs` |

### L3: io (`crates/io/src/`)
| Task | File(s) |
|------|---------|
| FreeCAD saved-shape ASCII BREP read and bounded planar loop classification | `brep/mod.rs`, `brep/reader.rs`, `brep/planar.rs` |
| Saved-shape analytic line/circle and plane/cylinder carriers, rigid location words, bounded placed occurrences, circular caps and cylindrical seam bands | `brep/reader/carriers.rs`, `brep/reader/locations.rs`, `brep/reader/placed.rs`, `brep/reader/curved.rs` |
| STEP read/write | `step/reader.rs`, `step/writer.rs` |
| Affine conversion of STEP pcurves and the signed cone evaluation chart (ISO axial parameters, certified legacy generator and rim lifts) | `step/pcurve_chart.rs` |
| A fitted surface's generating record in STEP as a Remus property (the validation properties' shape-aspect chain to its `B_SPLINE_SURFACE`, the record's flat numbers as bit patterns in the description of a property on the aspect, all within AP203's `CONFIG_CONTROL_DESIGN`): written only while it verifies against its carrier, indexed once per import without ever failing it (incomplete, ambiguous or malformed chains ignored), attached to the imported surface only when the cap reader's check passes on the imported net | `step/generator_record.rs`, `step/reader/generator_record.rs` |
| Boss-corner records through STEP on the shoulder-cap part: the joined-cap moves after a round trip match the session, stale records not written, edited, swapped and doubled records dropped on read, malformed and foreign property text ignored, a file without the property read as before (byte for byte the export less the record entities), the validation, structure and assembly entry points, an orphaned record link that leaves the product geometry readable, one record per surface shared by two assembly solids, and every entity of an export with records inside AP203 `CONFIG_CONTROL_DESIGN` (tests) | `tests/step_boss_corner_record.rs`, `tests/data/config_control_design_entities.txt` |
| Derived trims on cylindrical circle edges: bounded angular coverage and axial deviation over the full pcurve, alternate degree-one branches qualified within the import budget, and a parse error naming the PCURVE when no candidate is certified (#2256) | `step/reader/derived_pcurve.rs` |
| STEP product structure: product-occurrence tree, every placed occurrence as its own exact root, `MAPPED_ITEM` placements (presentation maps ignored), `STYLED_ITEM` solid and face colours (`read_step_structure`, translator `importStepStructure`) | `step/reader/structure.rs` |
| Product-name storage and expansion budget regressions (tests) | `step/reader/structure/name_storage_tests.rs` |
| Exact IGES 5.3 B-rep (type 186) read and write: carriers kept exact, read through the STEP body reader (`read_iges_brep`, `write_iges_brep`) | `iges/brep.rs` |
| Verbatim STEP string-decoder oracle, deterministic fuzz, linear-work guards and hostile-name imports (tests) | `step/reader/directive_oracle_tests.rs` |
| Relative planar-bound sampling: loops whose areas the coarser chords cannot order are flagged for re-sampling at the absolute deflection (tests) | `step/reader/bound_sampling_tests.rs` |
| Untrimmed NURBS endpoint recovery: shared seed sweep matches a verbatim two-pass copy bit for bit, and refines each distinct seed once (tests) | `step/reader/projected_recovery_tests.rs` |
| STEP export seam placement: a cylindrical band whose seam runs through one of its own inner wires is written, on a private arena copy, with the seam and its rim vertices moved into the widest free angular gap | `step/writer/seam.rs` |
| Face moves over a history-free rim band after a STEP round trip (#1957): equal-setback (0.35 ring) and unequal-setback (0.3/0.6 edge and ring) chamfered boxes refuse with `AmbiguousRimChamfer` on the direct and prepared paths, naming the band; read as a chamfer or a draft they build exactly (bottom face position and area, x/y footprint, closed-form volume, watertight mesh) (tests) | `tests/step_ambiguous_rim_move.rs` |
| The direct-edit qualifier's corner-boss seam-chamfer moves (#2119; seed 199 rung 1 shrunk, seed 225 rung 2) as `body.arena` repros: `y_max` moved over its seam chamfer refuses as `AmbiguousRimChamfer` (direct, prepared at every distance, multi-face) with the source byte-identical, as unsupported when read as a chamfer, and is re-limited to the pre-fix body when read as a draft; review of #2121: a selection holding the band's end faces (block top or bottom) refuses on every entry point, a chamfer journaled under an application's own kind (`edge_break`) is ambiguous, refusals leave the arena's slot count unchanged (direct, journaled, prepared, multi), and a proven limit wins on the multi-face and prepared multi-face paths whatever the reading; round 2: a multi-face move that folds the seam chamfer's end edges (`y_max` +0.55 with `x_min` +0.1) is `unproven`, never `limit`, on the direct, journaled and prepared multi-face paths (tests) | `tests/regress_issue_2119_seam_chamfer_move.rs` |
| Complex rational B-spline curves and surfaces in the SolidWorks spelling, whitespace before every partial entity's `(` (`B_SPLINE_CURVE ( 2, ... )`): exact semicircle arcs and wall read with their knots and `cos 22.5°` weights, points on the circle, a valid closed half cylinder of volume 6π, the compact spelling reading identically, and neither `!USER` keywords nor nested components nor unclosed groups making a solid root (tests) | `tests/step_complex_rational_bspline.rs` |
| A vertex point off the corner where its edges' carriers meet, within the context's declared uncertainty: placed on the corner (`VertexMovedToCarrierCorner`) by the one rebuild of a refused solid, exact volume, validation, watertight mesh and arena/STL export; a move past the uncertainty still refuses atomically (tests) | `tests/step_vertex_carrier_corner.rs` |
| Whole-sphere `VERTEX_LOOP` faces: an independently produced one-face sphere imports as the native two-hemisphere sphere, framed and as a void; other vertex-loop layouts refuse atomically (tests) | `tests/step_vertex_loop_sphere.rs` |
| Cone faces closed at their apex by a `VERTEX_LOOP` (NIST CTC 05 and STC 06 drill points): a cone face bounded by one whole circle on the cone and a vertex loop at its apex imports with a straight seam from the circle's vertex to the apex, in either bound order: a drilled block's census, counts and material probes as its native read, a solid cone of volume 16π; vertex loops off the apex, two loops, a planar face's and a lone vertex loop refuse atomically; review of #2239: a rim bound written the wrong way round, two cone faces on one apex vertex and a face with a corner on the apex refused by a linear check of what the closure adds to the solid (the rim used once each way, nothing but the seam at the apex), a double cone whose two closed faces share one rim imported as one valid solid of volume 32π, a rim (centre, tilt and radius summed) or seam more than 1e-7 off the cone, a negative reference radius (its sign bit, read before unit conversion) and a rim pcurve on the cone's lower nappe refused, a lower-nappe rim without one closed (tests) | `tests/step_cone_apex_vertex_loop.rs` |
| Cylinder and torus faces bounded by two whole circles winding their period with no seam and no pcurves (NIST STC 10 and FTC 11): a tube whose walls are cylinder bands and rings whose outer or inner wall is a torus band between two parallels (the band across the tube's inner equator runs over its `v` period) import with an exact seam (a line, or a meridian arc of the tube) at closed-form volumes, validator clean, watertight and round-tripped, in either bound order; circles starting on different generators have one vertex moved along its circle onto the other's (`ClosedCircleVertexReseated`) only where nothing but its own closed edge holds it, no curved face but the band's own bounds it (a circle two bands share never moves, so a torus band stacked between cylinder bands imports or refuses alike in every face order) and it ends no seam (a cone's rim closed at its apex), else the band refuses atomically; a cylinder's straight seam kept only while its sagitta is within the linear tolerance (a thin rod's vertices half a turn apart never joined through the axis), a torus seam while it passes the far vertex within it; two torus bands sharing a tiny equator import in any face order; a cap whose hole is wound like its outline never reverses a built band's rim, and a torus band refuses a circle such a cap reversed (refused in every order, where a cylinder bore listed first imported invalid); every band rim used once each way in the built solid, so a cap with both bounds reversed beside a band is refused (it imported invalid beside a cylinder band); a torus band whose parallels are tagged `FACE_OUTER_BOUND` and `FACE_BOUND` (the FTC 11 AP203 export, #2251) read from its circles' senses like untagged bounds, whichever circle carries the tag, where it imported as the other band; a tagged face whose layout that resolution cannot read, refused before changing anything (rims 0.01 rad apart between cylinder bands, a 1000 mm torus, Villarceau circles), keeps its explicit reading once its circles are checked on the torus (2 048 samples each), wound as a band's rims are (two parallels, two meridians or two Villarceau circles of one family, opposite ways, read as linking numbers with the axis and the core circle, so Villarceau circles passing 0.001 mm from the axis import wherever they start) and apart (in space and once projected onto the torus, within the linear tolerance, read relative to one circle's centre: parallels 0.00015 mm apart along a 1000 mm torus import, two such circles apart along its normal and circles crossing at a 1e-6 tilt 1e10 mm out are refused), its rims then used once each way in the solid as a band's are, and one it finds defective (circles wound alike, a torus 0.05 mm off its rims, also on the 1000 mm ring, a parallel with a meridian on a torus of either size, Villarceau circles of the two families, two faces using both rims alike, two closed edges on one equator, an equator 0.0002002 mm off a 1000 mm torus wherever it starts) is refused (tests) | `tests/step_period_winding_bands.rs` |
| A file whose only bodies are tessellated (an AP242 `TESSELLATED_SOLID` and `TESSELLATED_SHELL` of triangulated faces, as NIST FTC 08's `-tg` export): no bodies and a `TessellatedBodiesOnly` diagnostic naming the first tessellated body and the count, through the flat, body-aware and structure readers, with or without units, in any case (complex instances' components too) and as a complex `REPOSITIONED_TESSELLATED_ITEM` shell, a solid in a geometric set no annotation presents (CAx-IF's tessellated assemblies) or named only in an annotation set's name still a body; tessellation beside a B-rep, annotation curve sets and filled annotations (a surface set in a `TESSELLATED_GEOMETRIC_SET` a `TESSELLATED_ANNOTATION_OCCURRENCE` presents) add none (tests) | `tests/step_tessellated_bodies_only.rs` |
| An untrimmed B-spline `PCURVE` on a cylinder used from the vertex half a period from its first pole (linkrods `PCURVE #377`): the use's two ends lifted by the same whole periods onto the branch the curve reaches, so a hand-written half cylinder whose semicircles carry such pcurves (poles from `u = 0` or from `u = π`) imports valid, closed-form volume at two deflections, watertight, each stored pcurve between its edge's vertices, and round-trips (tests) | `tests/step_pcurve_half_period_end.rs` |
| An untrimmed or trimmed B-spline `PCURVE` on a B-spline surface that moves slowly along one parameter (linkrods `PCURVE #7864`): an end that misses its vertex's projection in UV held to the vertex in model space (the surface over the whole step from the vertex's UV to the pcurve's nearest point certified within the linear tolerance of the vertex: on a plane both ends, on a NURBS surface every control point of the parameter rectangle the step spans, so a step across a fold or a closed sheet's seam is refused; never a tolerance the file can raise, nothing held past the placement where coordinate rounding passes the tolerance, and only on surfaces with no periodic axis, so a lift is refused), so a hand-written box whose side lies on a surface with `x = u / 1000 − 1` and whose vertices lie `5e-8` from their pcurves' ends (`5e-5` along `u`) imports valid, of its volume, watertight, each stored pcurve ending on its vertices, and round-trips; a vertex `5e-7` off, past its tolerance, is still refused, also under a looser declared uncertainty (tests) | `tests/step_pcurve_slow_surface_end.rs` |
| Overlapping-cylinder unions export a seam clear of every window in both orders and after reload, from native and independently produced inputs (tests) | `tests/step_crossed_seam_export.rs` |
| An independently produced box with `same_sense = .F.` planes shells like the native box, open and closed (tests) | `tests/step_reversed_plane_shell.rs` |
| A consumer's captured tilted sphere × cylinder pairs (#2374), the cylinder grown to r 7 and also with its free cap offset by 5: fuse, cut and intersect of both are exact, valid and closed, without cavities, of the sphere's and cylinder's closed-form volumes less the cylinder's part inside the sphere, integrated independently over its cross-section (tests) | `tests/regress_sphere_cylinder_tilt_closure.rs` |
| A planar face whose hole is tagged `FACE_OUTER_BOUND` and perimeter `FACE_BOUND` takes as outer the one bound the certified nesting reader proves contains every other (`OuterBoundRetagged`): exact volume, validation, watertight mesh and material probes as the clean file; review reproducers keep their tags with no diagnostic (a correct face 1e10 out, a spline excursion between sample points, bounds crossing, coincident bounds, a degree-256 bound, a bound off the plane, a bow tie, two cycles in one loop, a cusp whose carriers cross at the origin and 1e6 out, a second crossing inside a corner's disk), a 5e-5-walled tube with both caps swapped is retagged and validates, and a slot of tangent arcs, a tangent cusp and a major arc closed by a 0.002 chord are retagged (tests) | `tests/step_outer_bound_retag.rs` |
| Guards on a retagged outer bound, checked before and after the nesting reader: Bézier extraction work within a budget, every bound within its tolerance of the face's plane, and the new outer bound a simple closed curve (lines and circular arcs, every vertex met twice, one connected cycle, edges certified apart piece by piece except within a disk round each shared vertex sized from the angle they leave it at, every other meeting of their carriers, found in closed form, certified off an edge, cusps only between tangent carriers that do not cross, rounding read relative to the loop) | `step/reader/outer_bound.rs` |
| A tube swept round a whole circle written as `BREP_WITH_VOIDS` (its bore an `ORIENTED_CLOSED_SHELL(.F.)`) and read back hollow at Pappus with material probes; a tube swept 270° written and read as one `MANIFOLD_SOLID_BREP` (#2033) (tests) | `tests/step_swept_ring_voids.rs` |
| A STEP cone wall below its `CONICAL_SURFACE` apex (a lower-nappe half frustum through a STEP round trip) meshes closed on its own wall at three scales (tests) | `tests/step_cone_lower_nappe_tessellate.rs` |
| Fillets along an equal-diameter pipe tee's seams (`data/pipe-tee.step`, Ø30/Ø24 run and branch), which run out where the walls are tangent: the outer seam at R0.5, R2 and R4, either half alone, the bore's seam at R0.5 and R1, and both one after the other, each held to both validators, watertight meshes at two deflections, API against mesh volume, a square-corner volume bound and probes along each seam's bisector classified against a closed-form rolling-ball oracle (a point is filled, or cut, exactly when it lies farther than the radius from every centre that clears both cylinders); radii too large for the part (a bore R11 through a wall 3 thick, an outer R40 whose contact runs past the run's end, a bore R10.25 that pokes 0.002 through the outer ridge, a bore R4 through a 0.12 slot, an outer R4 whose contact runs past a branch cut off at 18.99) refused with the input unchanged, both seams at R0.5 in one call built, the outer seam at R2 on the tee placed `2^28` out built, the blend builder refusing run-out bands unless asked, and a cavity in the wall kept in its own shell when both halves are built in turn (tests) | `tests/fillet_pipe_tee_runout.rs` |
| STEP cone pcurves after #2418 (#2244): Remus exports of upper- and lower-nappe cones placed up to 1e9 mm from the origin reopen (the lift certificate is measured from the apex, so its rounding follows the part's size), traces 2.5e-7 mm off their edges there still refuse; a 2026.3.2 export whose rim pcurve is a two-pole degree-one B-spline (knots 8, 11) in the old apex chart reopens as the line it traces with its knots kept and unit weights (equal weights from 1e-18 to the largest float, either pole order, spans down to 1e-3, the kept rim on its edge over the whole trim), its recovered curve charged before it is built and only when used (six and twelve roots sharing one shell read at exactly 18 constructed items each and refuse one short with the arena unchanged; the ISO re-export needs the same budget under the old header), and foreign headers, interior poles, unequal weights, malformed knots, half turns, offset rims and trims past the knots refuse atomically (tests) | `tests/step_cone_pcurve_compat.rs` |
| Nested-inner-wire top face of `oring_nested_holes.step`: face area, solid volume, mass properties and centre of mass against rounded-square closed forms, warm and cold through the face cache, and on the mesh when the nesting is left undecided (tests) | `tests/regress_measure_nested_holes.rs` |
| IGES read/write | `iges/reader.rs`, `iges/writer.rs` |
| STL read/write/import | `stl/reader.rs`, `stl/writer.rs`, `stl/import.rs` |
| 3MF read/write | `threemf/reader.rs`, `threemf/writer.rs` |
| Deferred OBJ and PLY polygon triangulation with a shared import work budget | `polygon_faces.rs` |
| OBJ read/write | `obj/reader.rs`, `obj/writer.rs` |
| PLY read/write | `ply/reader.rs`, `ply/writer.rs` |
| glTF read/write and static mesh placement in the selected scene | `gltf/reader.rs`, `gltf/writer.rs`, `gltf/scene.rs` |
| Exact arena (sub-topology) serialization, borrowing sparse attributes in dense order until the entity and journal checks succeed | `arena_io.rs` |
| Hand-written arena document JSON codec (`serde_json`-exact reads and writes; a NURBS face surface's generating record as the optional `generator` key, written only when present, skipped by readers that predate it, an unrecognized record dropped) | `arena_io/codec.rs` |
| Differential oracle: the derived `serde_json` arena codec kept verbatim; generating records round trip as the optional `generator` key, the verbatim reader (standing for a build that predates it) skips it, unrecognized records are dropped (tests) | `arena_io/codec_oracle_tests.rs` |
| Minimal non-generic JSON reader/writer shared by the arena and reference codecs | `json.rs` |
| Differential tests of the JSON reader/writer against `serde_json`, shared mutation fuzzer (tests) | `json/oracle_tests.rs`, `json/mutation.rs` |
| Resource limits for untrusted imports | `limits.rs` |
| Whole-session snapshot codec: magic, format version (writes 2, reads 1 and 2: format 2 tags a NURBS face surface with a generating record 7 and appends its numbers), build identity, canonical little-endian payload of a topology image (raw `f64` bits), 128-bit digest; all-or-nothing read with limits | `snapshot.rs`, `snapshot/payload.rs` |
| Snapshot round trip over every carrier, determinism, framing and limit refusals, the pcurve-copy budget on repeated pcurve back-references, re-sealed single-byte edits refused or accepted but never a panic; generating records round trip in format 2 and intern apart from unrecorded twins and from records differing only in a zero's sign, format 1 snapshots read and carry no records, unknown versions refuse `unsupported_format` (tests) | `snapshot/tests.rs` |
| Persistent-reference JSON codec | `naming_io.rs` |
| Differential oracle for the persistent-reference codec (tests) | `naming_io/oracle_tests.rs` |
| Differential oracles over the STEP fixtures and synthetic bodies for the prepared classifier's exact skips: the boundary test's trim-window prune and the crossing count's NURBS knot-span prefilter, with its skips counted on either side of its span cap (tests) | `tests/boundary_prune_oracle.rs` |
| Differential oracles on the hammer holder for the ray classifier's torus-trim memo (boolean result arenas with it off, cold and warm) and torus line cull (ray triples against the unculled vote loop) (tests) | `tests/hammer_ray_geom_oracle.rs` |
| Differential oracle on the hammer holder for the edge-concavity crossing memo: relations and recognition across two face moves and a cut, memo off against memo carried on (tests) | `tests/hammer_crossing_memo_oracle.rs` |
| The cylinder rim guard over the fixture corpus: no cylinder face of any STEP or arena fixture is counted as having no end along its axis, and nine in ten are read (tests) | `tests/cylinder_rim_guard_corpus.rs` |
| A consumer's captured region intersect of a Ø14.5 cutter with two coaxial plates `0.5 µm` apart (#2376): both rings, every face with fewer than three distinct corners, come back as lumps in the assembler's order, valid with their holes rewound, closed, of their closed-form volumes, as captured and moved up to `2.5e5` out (tests) | `tests/regress_coaxial_gap_region_intersect.rs` |
| Opt-in edge-on-carrier diagnostic for edge uses with no pcurve (which strict SameParameter skips): sampled edge points bracketed against the face's carrier, lower bounds from closed forms (plane, cylinder, sphere) or a branch and bound over positive-weight rational Bézier sub-patches (control-box and separating-plane bounds), upper bounds from evaluated carrier points only, never promoted to lower bounds; closed-form lengths scaled against overflow; inputs it cannot trust left undecided (distinct knots closer than the Bézier decomposition resolves, patches that do not tile both domains exactly, weights outside the normal range after exact power-of-two rescaling, control nets past 2⁵⁰⁰, non-finite arithmetic, a lower bound past an upper bound); rounding allowances estimated, not proven; verdicts `HasPcurve`, `NoMismatchAtSamples` (not a whole-edge proof), `Mismatch` with a certified witness, `Inconclusive` (work budget, rounding, untrusted input) and `Unsupported` (cone, torus) (test support) | `tests/edge_surface_consistency/mod.rs` |
| The diagnostic on the OpenZCAD NURBS fillet plate: its eight cap chords (`#69` on band `#257` among them) certified off their parabolic bands by 0.75·√2 mm mid-chord and invisible to strict SameParameter, every other use on its carrier; controls: a chord rewritten as its band's parabola, the analytic plate stripped of its pcurves (every plane and cylinder use on its carrier), offsets either side of the tolerance on a band and a plane, a zero budget inconclusive, cone and torus carriers unsupported; review reproducers left inconclusive, never off, 1e-7 − 1e-14 from their carriers: knots 2⁻⁵⁰ and 2⁻⁴⁹ (resolved knots decide), weights of the smallest subnormal (rescaled exactly: on and 1e-3 off decide), a sphere and cylinder of radius 2⁶⁰⁰ (twice the radius certified off) (tests) | `tests/step_edge_surface_consistency.rs` |

### L4: render (`crates/render/src/`)
| Task | File(s) |
|------|---------|
| Public API, `RenderOpts`, `RenderOutput` | `lib.rs` |
| Camera and view/projection matrices | `camera.rs` |
| Solid → GPU vertex/index/edge buffers (per-face indexed) | `mesh.rs` |
| wgpu device setup, render passes, readback | `pipeline.rs` |
| Reusable offscreen rendering session (sync + async submit/poll/wait) | `session.rs` |
| Asynchronous selective readback (tickets, selection, bounded pool) | `async_frame.rs` |
| Explicit prepared-render assets for camera-only frames | `prepared.rs` |
| GPU compute mesher for analytic quadrics | `compute_mesh.rs` |
| Interactive viewer (feature = `window`) | `viewer.rs` |
| Error types | `error.rs` |

### L4: wasm (`crates/wasm/src/`)
| Task | File(s) |
|------|---------|
| `RemusKernel` struct, constructor, private helpers | `kernel.rs` |
| Runtime qualification of the host’s fused multiply-add and installation in the kernel’s reserved WebAssembly function slot | `fused_arithmetic.rs` |
| Error types, validation helpers (`validate_positive`, `validate_finite`) | `error.rs` |
| Shape type wrappers (`JsMesh`, `JsEdgeLines`, `JsPoint3`, `JsVec3`) | `shapes.rs` |
| Entity handle resolution (`resolve_*`) & ID converters | `handles.rs` |
| Shared free functions, constants (`TOL`), 2D polygon helpers | `helpers.rs` |
| Checkpoint & sketch state structs | `state.rs` |
| Typed result structs (`GroupedMeshResult`, `UvMeshResult`, tsify) | `types.rs` |
| **Binding modules** (`bindings/`) | |
| Primitive solid creation | `bindings/primitives.rs` |
| Shape construction (vertices, edges, wires, faces) | `bindings/shapes.rs` |
| Modeling operations (extrude, revolve, sweep, loft, fillet, etc.) | `bindings/operations.rs` |
| Offset-circle ruled and two-section smooth lofts through direct and both batch routes: exact circular boundaries, curved side, validity and independent volume oracle (tests) | `bindings/oblique_circle_loft_tests.rs` |
| `loftWithOptions` `"guide"`: a guided loft through both batch routes against the exact volume, and its JSON refusals (with connections or an apex, malformed points or knots, a guide missing a section) (tests) | `bindings/loft_guide_tests.rs` |
| Boolean operations (fuse, cut, intersect) | `bindings/booleans.rs` |
| Typed modifier results (`moveFacesDetailed`, `resizeCylindricalFaceDetailed`, `filletDetailed`, `chamferDetailed`, `shellDetailed`, `offsetDetailed`, and the `filletV2`/`chamferV2`/`chamferDistanceAngle`/`filletVariable` twins) | `bindings/modifier_detailed.rs` |
| `faceContentDigests` contract: drag ticks keep the digests of untouched faces (tests) | `bindings/face_digest_tests.rs` |
| Source-relative live face moves preserve accepted geometry on refusal (tests) | `bindings/face_move_preview_tests.rs` |
| `moveFacesDetailedWithOptions` and `prepareMoveFacesWithOptions` (#1957): the default move over a history-free chamfered rim refuses with `ambiguous_rim_chamfer` naming the band's face, wall, cap and edge handles and setbacks; `ambiguousRim: "chamfer"`/`"draft"` build closed-form volumes directly, prepared and through the batch op; `moveFacesMultiDetailedWithOptions` (direct and batch) refusing, re-limiting or refusing as `rim_chamfer_not_carried`; malformed options refused (tests) | `bindings/ambiguous_rim_move_tests.rs` |
| Face moves over a corner boss's seam chamfer (#2119) through the WASM twins on the seed 199 repro: single, multi-face (with the block top selected) and prepared multi-face moves refuse with `ambiguous_rim_chamfer`, directly and through `executeBatch`, with the arena's slot count unchanged; a proven limit wins on the multi-face twin (tests) | `bindings/seam_chamfer_move_tests.rs` |
| Batch `getFaceNormal` returns the outward normal of reversed planar faces and refuses curved faces, matching the direct method (tests) | `bindings/face_normal_contract_tests.rs` |
| Differential oracle: the modifier twins' full-copy rollback envelope kept verbatim, against the rollback scope (tests) | `bindings/modifier_detailed/envelope_oracle_tests.rs` |
| Exact-only blend twins accept NURBS faces built as exact closed forms (the chamfer's elliptic cones over leaning rounds) and keep refusing lofted ones (#1824) (tests) | `bindings/modifier_detailed/exact_nurbs_tests.rs` |
| Bounded fillet twins (`filletDetailedWithCancellation`, `filletV2DetailedWithCancellation`): cancellation token, `maxWalkSteps` budget, typed `cancelled`/`resource_limit` refusals, `details.walkSteps` | `bindings/modifier_detailed/governed.rs` |
| Typed construction results (`extrudeDetailed`, `revolveDetailed`) | `bindings/construction_detailed.rs` |
| Certified spline-island success and undecided nesting refusals retaining the unsupported category and document/session state through direct and batch routes (tests) | `bindings/profile_nesting_tests.rs` |
| Gear construction from a JSON spec: new bodies (`makeGearDetailed`), straight bevel gears (`makeBevelGearDetailed`), worms and their wheels, plain or throated (`makeWormDetailed`, `makeWormWheelDetailed`), double-enveloping worms and their wheels (`makeEnvelopingWormDetailed`, `makeEnvelopingWormWheelDetailed`) and teeth on an existing cylinder (`cutGearTeethDetailed`), direct and batch | `bindings/gear.rs` |
| Screw threads on an existing cylinder from a JSON spec (`cutThreadDetailed`), direct and batch, with chamfered and runout ends, tapered (pipe) threads, `faceRoles` and `thread:<reason>` refusals | `bindings/thread.rs` |
| Live planar polygon imprint, direct and both batch adapters | `bindings/construction_imprint.rs` |
| Transform, copy, mirror, pattern | `bindings/transforms.rs` |
| Typed affine transform results and refusals | `bindings/transform_detailed.rs` |
| Topology query, edge/surface evaluation | `bindings/query.rs` |
| Every edge of a filleted body lies on each face it bounds, read through `getEdgeCurveType`, `sampleEdge` and `projectPointOnSurface`: quarter-arc rim, mixed-seam and union-junction fillets (tests) | `bindings/blend_edge_coherence_tests.rs` |
| Measurement (volume, area, bbox, distances) | `bindings/measure.rs` |
| Read-only global maximum-distance binding | `bindings/maximum_distance.rs` |
| Read-only signed draft-angle queries over live session handles | `bindings/draft_analysis.rs` |
| Tessellation & wireframe | `bindings/tessellate.rs` |
| Exact arena document bindings (`serializeSolids`, always compiled) | `bindings/arena.rs` |
| File I/O import/export (`#[cfg(feature = "io")]`; off in the shipped kernel package) | `bindings/io.rs` |
| Shape healing, validation, feature recognition | `bindings/heal.rs` |
| Checkpoint / restore | `bindings/checkpoint.rs` |
| Whole-session snapshots (`snapshot`, `fromSnapshot`, `snapshotDigest`, `snapshotBuildId`): the topology verbatim plus the session handle counters, `snapshot:<code>` refusals; the build identity names the snapshot format, so only the writing build reads a snapshot (format 1 compatibility is the io codec's) | `bindings/snapshot.rs` |
| Snapshot contracts: handle and counter parity, stale-handle refusals, journaled edits byte-identical after a restore (primitives and the Gentle-Gecko STEP), refusals of transient, poisoned, truncated, corrupt, foreign-format and foreign-build input, a format-1 snapshot of the previous build refused `build_mismatch` before decoding (tests) | `bindings/snapshot_tests.rs` |
| Prepared face moves for interactive drags (`prepareMoveFaces`, `moveFacesPrepared`, `moveFacesPreparedJournaled`, `releasePreparedMove`) | `bindings/prepared_move.rs` |
| Multi-face moves (`moveFacesMulti`, `moveFacesMultiJournaled`, `moveFacesMultiDetailed`, `prepareMoveFacesMulti`), direct and batch, with their contract tests | `bindings/move_faces_multi.rs`, `bindings/move_faces_multi/tests.rs` |
| Prepared blend-group edits for live drags (`prepareResizeBlend`, `prepareResizeCylindricalFace`, `previewPreparedGroupEdit`, `commitPreparedGroupEdit`, `commitPreparedGroupEditJournaled`, `releasePreparedGroupEdit`) | `bindings/prepared_group_edit.rs` |
| Prepared Gecko boss and band drags through checkpoint restores against the unprepared and journaled calls, typed refusals and the live-handle cap (tests) | `bindings/prepared_group_edit/tests.rs` |
| Imported Gecko A2/A6/A7 journaled direct edits, inferred handle continuity and preview cancellation (tests) | `bindings/gecko_edit_tests.rs` |
| Accounted checkpoint storage, allocated WASM pages and phase timing bindings | `bindings/performance.rs` |
| Boundary rollback fault matrix for every mutating family (batch arms, typed modifier twins, direct transactions, `fromBREP`) and retained session-state tests | `bindings/transaction_tests.rs` |
| 2D sketch constraint solver | `bindings/sketch.rs` |
| `fuseWithEntityEvolution` / `cutWithEntityEvolution` keep a round boss's seam lineage on the direct and batch routes: ring pieces `generated`, the surviving seam piece `modified` from the boss seam (tests) | `bindings/seam_edge_lineage_tests.rs` |
| Sketch input validation contracts: legacy `angle` second line, add-time deferred-constraint checks, positive GCS ellipse semiaxes (tests) | `bindings/sketch_validation_tests.rs` |
| Directional curve projection (P-Class 7.4 direct + batch, `project-curve:<code>` refusals) | `bindings/project_curve.rs` |
| Assembly management | `bindings/assembly.rs` |
| 2D polygon operations | `bindings/polygon2d.rs` |
| NURBS curve/surface manipulation | `bindings/nurbs.rs` |
| Read-only certified NURBS carrier reduction and cubic fitting | `bindings/nurbs_reuse.rs` |
| Batch execution & dispatch | `bindings/batch.rs` |
| Optional `executeBatch` arguments: absent reads as the default, present but malformed is refused (contract tests) | `bindings/batch_optional_args_tests.rs` |
| Differential oracle: the full-copy batch rollback dispatcher kept verbatim, in lockstep with the rollback scope (tests) | `bindings/batch_rollback_oracle_tests.rs` |
| Gridfinity integration tests | `bindings/gridfinity_tests.rs` |
| Fillet fail-closed contract tests | `bindings/fillet_fail_closed_tests.rs` |
| Browser-facing spline chamfer contracts through both batch envelopes | `bindings/chamfer_freeform_tests.rs` |
| Sequential fillet onto an earlier blend band (contract test) | `bindings/sequential_fillet_tests.rs` |
| Direct and both batch WASM qualification of `fuseAll` on crossing cylinders (bar and drill, centred, off-centre, equal radius, three scales): split, validator-clean and equal to the pairwise `fuse` | `bindings/cylinder_cross_fuse_all_tests.rs` |
| Direct (`cutDetailed`/`fuseDetailed`) and both batch WASM qualification of box × complete-torus booleans cut normal to the torus axis: Pappus closed-form volumes at three scales, both fuse orders, and the tilted cut refused rather than returned unchanged | `bindings/box_torus_cut_tests.rs` |
| Direct (`intersectDetailed`/`cutDetailed`/`fuseDetailed`) and both batch WASM qualification of the measured volume of equal-radius perpendicular cylinders against the Steinmetz closed form at three scales, both operand orders | `bindings/steinmetz_measurement_tests.rs` |
| Direct (`cutDetailed`/`intersectDetailed`) and both batch WASM qualification of the #2375 cross drill internally tangent to a bar: the cut refused with the session unchanged, the intersection exact against its Simpson volume, and `booleanRegions` refusing the cut and intersecting exactly through both batches; at a hundredth of the scale with a cube fused to the bar beside the contact, the cut refused directly and through `cut` and `booleanRegions` in both batches, the drill less bar and cube two regions; at a hundredth of the scale a drill just short of the wall keeps the bridge (a tunnel, two section loops) and just past it opens the slot, through `cutDetailed`, `cut` and `booleanRegions` in both batches, also moved 2000 and 5000 along the bar (the bridge's intersection exact in both orders, the slot's refused in both), and at `7e-4` the bridge kept and its slot's neck refused with the session unchanged; the trimmed pair clear of its contact at `7e-4` cut to the bar in both batches and through `cutDetailed`, and refused cuts and regions at `1e-4` reported as `quality_refused` (`exact_only_unattainable`) in the V2 batch, the session unchanged; the trimmed bar and the drill from `z ≥ 9.71` gathered into one shell at `3e-4` reported by `validateSolid` (a sliver they share), from `z ≥ 9.95` valid, at the origin and moved | `bindings/tangent_cross_drill_tests.rs` |
| Direct (`cutDetailed`/`fuseDetailed`) and both batch WASM qualification of a round cutter through the wall of a shelled box: closed-form volumes, validation, watertight mesh and analytic census at three scales | `bindings/shelled_wall_notch_tests.rs` |
| In-place helical sweep of a circle (esaueng/remus#1623): each cap one closed circle, one side face whose self-owned seam `getSolidSmoothEdges` reports smooth, `filletDetailed`/`chamferDetailed` on either cap rim through the batch ops (contract tests) | `bindings/helical_coil_cap_tests.rs` |
| Sphere-boss seam fillet through the batch ops (esaueng/remus#1561): closed display mesh at the consumer's settings, contacts on their supports within their recorded tolerance (contract test) | `bindings/sphere_boss_seam_fillet_tests.rs` |
| Direct and both batch WASM qualification of the B38 sphere–torus orientation repair (P-Class 8.1 seeds 5201 and 1146): exact, validator-clean, slice-integral volumes, watertight meshes, refusal rollback | `bindings/sphere_torus_orientation_tests.rs` |
| Entity-evolution and journal bindings | `bindings/evolution.rs` |
| N-ary region-fuse binding (`fuseRegions`) with its direct and batch contract tests | `bindings/fuse_regions.rs` |
| Typed persistent GCS sketch bindings | `bindings/gcs_sketch.rs` |
| Linked planar GCS attachment and fixed external lines | `bindings/linked_sketch.rs` |
| Faces with inner (hole) wires — validation & construction | `holed_face.rs` |
| `log` → JS `console` bridge | `logging.rs` |
| Panic capture for post-mortem diagnosis | `panics.rs` |
| Deterministic reproduction bundles | `repro.rs` |
| Entity lifecycle (delete / restore) | `bindings/lifecycle.rs` |
| Persistent-naming bindings | `bindings/naming.rs` |
| Holed-face integration tests | `bindings/holed_face_tests.rs` |
| Qualified-operation integration tests | `bindings/qualify_ops_tests.rs` |
| Direct/batch B6 primitive qualification | `bindings/qualify_primitives_tests.rs` |
| Direct/batch B6 convex-hull/Minkowski qualification | `bindings/qualify_convex_hull_tests.rs` |
| Direct/batch B6 plane-section/split qualification | `bindings/qualify_section_split_tests.rs` |
| Handle-only `split` and batch `split` across a sphere's or torus's interior clear of its edges: closed-form halves bit for bit across both routes, tangent and missing planes still refused with the session unchanged (tests) | `bindings/curved_split_tests.rs` |
| Per-edge convexity + face material-sense qualification (B16) | `bindings/qualify_edge_relations_tests.rs` |
| Ordered wire traversal contract (B16) | `bindings/wire_traversal_contract_tests.rs` |
| Growing-holder recipe `volume` contract (B54: closed-form −5440 width step through `executeBatch`) | `bindings/growing_holder_volume_tests.rs` |
| Store-local boolean switch (`setStoreLocalCuts` / `storeLocalCutsEnabled`, direct and batch) contract tests | `bindings/store_local_switch_tests.rs` |
| Sweep bindings refuse atomically (`multiSectionSweep` direct and batch; kernel review WASM-6) | `bindings/sweep_transaction_tests.rs` |
| `sweepExact` contract: the exact pipe bend directly and through `executeBatch`, and a corner refused with the session unchanged; `sweepExactWithOptions` scaling and turning a circle into the exact frustum directly and in a batch, unknown options refused, a twist along a bend refused with the session unchanged; rings and hollow arcs (#2033) at Pappus through `volume()`, a ring 5e-7 short and a 0.009-long band of a radius-1e7 torus included; halves running 5e-7 past each other refused directly and in a batch with the session unchanged, and a 2e-7 run between two rounds kept 1e8 out directly and in a batch; second scoped recheck of #2423: a disc 1e11 out on a 2.5e-6 run (both sections on one plane) refused, halves 5e-7 past each other 2e8 out along y refused (an exact turn there at Pappus), each directly and in a batch with the session unchanged; third recheck: a disc 1e11 out on one-step and 1/8192 runs built at `π × run` (half a step refused with the session unchanged), halves 2e8 out 5e-7 short ringed and 1.75e-6 short open at their own turn, and a disc tilted 0.25 or 5e-7 off square along rises of 10, 10.0000002 and 10.001 between rounds built closed and manifold at the origin and ±1e8 out, directly and in a batch; fourth recheck: a disc 1e11 out tilted to `(1, 1, 0)` along a `0.9 · 2⁻¹⁶` run in its own plane, and open halves 2e8 out whose cut second half runs 1.75e-6 past the start, refused directly and in a batch with the session unchanged | `bindings/exact_sweep_tests.rs` |
| `wrapProfileOnCylinder` and `wrapProfileOnCone` contract: a label wrapped directly and through `executeBatch`, and refused wraps leaving the session unchanged | `bindings/wrap_tests.rs` |
| Batch `sewFaces` without `tolerance` sews at the batch default `TOL`, not 1e-6 (contract test) | `bindings/sew_faces_default_tests.rs` |
| Direct and both batch contracts for the bounded P-Class 7.1 hollow taper | `bindings/tapered_hollow_sweep_tests.rs` |
| WASM contract tests for the mixed-notch L-bracket boundary | `bindings/mixed_notch_tests.rs` |

### L4: wasm-io (`crates/wasm-io/src/`)
| Task | File(s) |
|------|---------|
| `RemusIo` translator class: every format import/export over arena documents | `lib.rs` |
| Error type, `validate_positive` | `error.rs` |

The shipped browser kernel (`crates/wasm/pkg`) is built without the `io`
feature; STEP/IGES/mesh formats ship as the separate `remus-wasm-io` package
(`crates/wasm-io/pkg`), loaded only around import and export. Bodies cross
between the two as exact arena documents: `kernel.serializeSolids(ids)` →
`io.exportStep(bytes)`, and `io.importStep(file)` → `kernel.deserializeSolids(bytes)`.
`cargo xtask wasm-build` builds, validates, and version-locks both packages.
New capabilities pick a module first: see [WASM module tiers](#wasm-module-tiers).

### L5: facade (`crates/remus/src/`)
| Task | File(s) |
|------|---------|
| Owned native modeling session and curated front-door API | `model.rs` |

### Native tool: edit-qualify (`tools/edit-qualify/src/`)
| Task | File(s) |
|------|---------|
| Direct-edit qualification CLI: `run` (seed range, isolated cases, shrinking, ledger, `--baseline` gate), `case`, `recipe`, `gate`, `baseline`, and the `worker`/`emit` subprocess entry points | `edit-qualify/src/main.rs` |
| Recipe model (block, corner boss, prior offsets/fillets/chamfers, one edit) and the seeded block-and-corner-boss generator with its six-rung edit ladders; `Params::impossible` says when no single valid solid exists | `edit-qualify/src/recipe.rs` |
| `SplitMix64`, keyed by explicit seeds, so every case reproduces from (family, seed, case index) | `edit-qualify/src/rng.rs` |
| Shared construction (box + cylinder, fuse, unify), geometric edge/face selectors, blends through the editor's routes, the direct-edit steps (`move_faces`, `resize_cylindrical_face`, `resize_blend` per band) and the twin built from scratch | `edit-qualify/src/build.rs` |
| The independent oracle: edit side and twin on separate arenas, verdicts (`pass`, `gap`, `mislabelled_limit`, `limit`, `wrong`, `inconclusive`, `skipped`), an exact bidirectional surface-distance check (every B-rep vertex, three exact points on every edge and strided mesh vertices against the other body's boundary, bands from the kernel's tolerance, never an entity's), three-band volume/box comparison, seeded material probes confirmed by ray casting and mesh winding, the blend and tangent-move allowances, refusal classification | `edit-qualify/src/oracle.rs` |
| Point–triangle distance, generalized winding number and surface sampling for the probes | `edit-qualify/src/probe.rs` |
| One bounded worker subprocess per case (timeout reports the phase it stopped in) and the parallel driver | `edit-qualify/src/runner.rs` |
| Ledger (every non-passing verdict by class, the passing cases as index ranges, timeouts and crashes, edit timing, gap rate), Markdown, the committed baseline and the gate (any wrong or crash, a missing row, a baseline-passing case that no longer passes, or a class above its count) | `edit-qualify/src/ledger.rs` |
| Greedy recipe shrinking that keeps the verdict and gap class, and the repro bundle (`recipe.json`, `body.arena`, `edit.json` for `replay_edit`, a test skeleton asserting the failure: surface witnesses, a typed limit, or a refusal's kind and code) | `edit-qualify/src/shrink.rs` |
| Oracle qualification: identical bodies pass, a 0.25 larger boss, a missing R1 round and a 1.1e-3 corner notch (the generator's narrowest sliver, also beside a vertex loosened to 0.01) are not passed, seed 549/1's sliver face with every corner on the edited body is not passed, a 0.2 thick block is no limit, the off-axis-side resize passes, a detached boss is a limit, a few generated cases end to end (tests) | `edit-qualify/tests/oracle.rs` |
| Emitted repro bundles replayed through `replay_edit`'s own code to the qualifier's outcome: a split face move (`"all"`), one band of a two-band blend (`"near"`), a passing resize; skeletons asserting the failure (tests) | `edit-qualify/tests/replay.rs` |

## Ripple-Effect Checklists

**These enums appear in `match` arms across many files. Adding a variant requires updating
every match site or the code won't compile (unless a `_ =>` wildcard swallows it silently).**

**Delegate methods reduce ripple scope:** `FaceSurface` has delegate methods (`evaluate`,
`normal`, `project_point`, `estimate_radius`, `type_tag`, `is_planar`, `is_analytic`,
`as_analytic`) and `EdgeCurve` has delegates (`evaluate_with_endpoints`,
`tangent_with_endpoints`, `domain_with_endpoints`, `type_tag`) — see `math/src/traits.rs`.
Call sites using these delegates need no update when adding new variants (only the delegate
impl needs the new arm). The files below still use direct match arms.

### Adding an `EdgeCurve` variant

`EdgeCurve` is defined in `topology/src/edge.rs`. Current variants: `Line`,
`NurbsCurve`, `Circle`, `Ellipse`, `Hyperbola`, `Parabola`.

`EdgeCurve::` is matched in ~150 files. The compiler flags the exhaustive
direct-match sites, so you do NOT need a hand-maintained list for those — but
21 production matches carry a `_ =>` arm and will absorb a new variant
silently. See [Wildcard match arms](#wildcard-match-arms); auditing those is
part of the job, not an optional extra. Get the full set with:

```bash
rg -l 'EdgeCurve::' crates/*/src/
```

Many call sites go through the `EdgeCurve` delegate methods
(`evaluate_with_endpoints`, `tangent_with_endpoints`, `domain_with_endpoints`,
`type_tag` — see `math/src/traits.rs`) and need no update; only the delegate
impl needs the new arm. The high-traffic direct-match sites worth checking
first: `operations/src/tessellate/`, `transform.rs`, `copy.rs`,
`measure/edge_length.rs`, `section.rs`, `fill_face.rs`, `boolean/`,
`io/src/{step,iges}/{reader,writer}.rs`, and
`wasm/src/bindings/{query,batch,tessellate,nurbs}.rs`.

### Adding a `FaceSurface` variant

`FaceSurface` is defined in `topology/src/face.rs`. Current variants: `Plane`, `Nurbs`, `Cylinder`, `Cone`, `Sphere`, `Torus`.

`FaceSurface::` is matched in ~150 files. As with `EdgeCurve`, the compiler
flags the exhaustive sites — but 72 production matches carry a `_ =>` arm and
absorb a new variant silently, so
[Wildcard match arms](#wildcard-match-arms) applies with more force here than
anywhere else in the codebase. Get the full set with:

```bash
rg -l 'FaceSurface::' crates/*/src/
```

Many call sites go through the `FaceSurface` delegate methods (`evaluate`,
`normal`, `project_point`, `estimate_radius`, `type_tag`, `is_planar`,
`is_analytic`, `as_analytic` — see `math/src/traits.rs`) and need no update.
The high-traffic direct-match sites worth checking first:
`operations/src/tessellate/`, `transform.rs`, `copy.rs`, `section.rs`,
`distance.rs`, `feature_recognition.rs`, `boolean/`, `offset_face.rs`,
`io/src/{step,iges}/writer.rs`, and
`wasm/src/bindings/{query,batch,tessellate,nurbs}.rs`.

If the new surface is analytic, also update:
- [ ] `math/src/analytic_intersection.rs` — `AnalyticSurface` enum (4 match sites)
- [ ] `math/src/surfaces.rs` — surface definition

## Common Pitfalls

### Borrow checker: "snapshot then allocate"
When copying topology entities, you cannot borrow the arena immutably (to read) and
mutably (to write) at the same time. Read all needed data into local variables first,
then allocate new entities:
```rust
// ✅ Correct: snapshot first
let pos = topo.vertex(vid).position;
let new_vid = topo.add_vertex(pos);

// ❌ Wrong: simultaneous borrow
let new_vid = topo.add_vertex(topo.vertex(vid).position);
```

### Closure return type annotations
When `OperationsError` has multiple `From` impls, closures need explicit return type:
```rust
// ✅ Correct
let f = |x| -> Result<_, OperationsError> { ... };

// ❌ Wrong: compiler can't infer which From impl
let f = |x| { ... };
```

### Lint allows in tests
```rust
#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    // ...
}
```

### Complex functions
Add `#[allow(clippy::too_many_lines)]` above complex CAD operations rather than
artificially splitting them.

### WASM binding blocks
Multiple `#[wasm_bindgen] impl RemusKernel` blocks are needed — one for public
JS-exposed methods, one for private helpers. This is a wasm-bindgen requirement.

### Wildcard match arms
**The compiler does not flag every match site.** Roughly 93 production `match`
blocks over `EdgeCurve` (21) and `FaceSurface` (72) carry a `_ =>` arm, spread
over 39 files. The densest are `operations/src/measure/volume.rs` (13),
`algo/src/pave_filler/phase_ff.rs` (8),
`operations/src/tessellate/nonplanar.rs` (7), and
`operations/src/resize_blend.rs` (6).

Most of those arms are a deliberate "anything else is not the special case I
handle" (`_ => None`, `_ => false`, `_ => return Ok(None)`), which is why they
exist. The cost is that a **new variant lands in them silently**: the shape
does not fail to compile, it quietly degrades — a face skipped, an exact path
declined for a mesh fallback, a surface treated as non-planar. So adding a
variant is a two-part job:

1. Fix what the compiler flags (the exhaustive sites).
2. Audit the wildcard sites by hand and decide, per site, whether the new
   variant belongs with the handled set. Enumerate them with:

```bash
rg -n --multiline '(EdgeCurve|FaceSurface)::[\s\S]{0,600}?^\s+_ =>' crates/*/src/
```

Step 2 is the one that gets skipped; treat a variant addition as incomplete
until it has been done.

### Walking faces in a solid
A solid has both an `outer_shell()` and zero-or-more `inner_shells()`
(cavity shells produced by `shell_op` and boolean cuts). A function
that visits only `outer_shell()` will silently miss cavity faces on
hollow solids. Default to `topology::explorer::solid_faces`, which
flattens outer + inner shells into a single `Vec<FaceId>`:

```rust
// ✅ Correct: covers cavity faces too
use remus_topology::explorer::solid_faces;
let face_ids = solid_faces(topo, solid_id)?;

// ❌ Wrong: silently skips inner-shell faces
let solid_data = topo.solid(solid_id)?;
let shell = topo.shell(solid_data.outer_shell())?;
let face_ids = shell.faces().to_vec();
```

Exceptions: operations that are fundamentally per-shell (orientation
fixes, sewing, "don't empty this shell" guards) should still iterate
shell-by-shell — call `solid_faces` only when the operation is
solid-scoped (counting, recognition, type-conversion). The
`heal::fix::small_face` pattern (top-level loop over shells +
per-shell helper with its own guard) is the template for those.

### Dev-dependency cycles
Never add `remus-operations` as a dev-dependency of `remus-topology` — this
creates a "two versions" error. Use the `test-utils` feature flag instead.

## Cookbook: Common Agent Tasks

### Recipe 1: Add a new primitive

Pattern: see `primitives.rs` (`make_box`, `make_cylinder`, etc.)

1. **Create the function** in `operations/src/primitives.rs`:
   ```rust
   pub fn make_thing(topo: &mut Topology, params...) -> Result<SolidId, OperationsError> {
       // Create vertices → edges → wires → faces → shell → solid
   }
   ```
2. **Add WASM binding** in `wasm/src/kernel.rs`:
   - Add method to `impl RemusKernel` with `#[wasm_bindgen]`
   - Use `validate_positive` / `validate_finite` from `error.rs`
3. **Add test** in the same file or a dedicated test module
4. **Add to batch dispatch** in `kernel.rs` `dispatch_op` if applicable

### Recipe 2: Add a new IO format

Pattern: see `obj/` module (simplest), `step/` (most complex)

1. **Create module** `io/src/format/mod.rs`, `reader.rs`, `writer.rs`
2. **Add module** to `io/src/lib.rs`
3. **Writer signature**: text formats return `String`, binary formats return `Vec<u8>`:
   - B-Rep, text: `pub fn write_step(topo: &Topology, solids: &[SolidId]) -> Result<String, IoError>`
   - Mesh, binary: `pub fn write_ply(..., deflection: f64) -> Result<Vec<u8>, IoError>`
4. **Reader signature**: the input comes first, `topo` second, and B-Rep readers return
   every solid in the file:
   - B-Rep: `pub fn read_step(input: &str, topo: &mut Topology) -> Result<Vec<SolidId>, IoError>`
   - Mesh formats pair a `read_ply(data) -> TriangleMesh` with a
     `read_ply_solid(..) -> SolidId` that also needs `&mut Topology`
5. **Add WASM bindings** `importFormat` / `exportFormat` on `RemusIo` in
   `crates/wasm-io/src/lib.rs` (arena-document in, arena-document out) and,
   for the single-module `io` build, in `bindings/io.rs`
6. **Batch dispatch** (`bindings/batch.rs`) only exists in the single-module
   `io` build; the shipped kernel has no format ops to dispatch

### Recipe 3: Add a new operation

Pattern: see `extrude.rs` (basic), `boolean/` (complex)

1. **Create file** `operations/src/op_name.rs`
2. **Define function**: `pub fn op_name(topo: &mut Topology, ...) -> Result<SolidId, OperationsError>`
3. **Add module** to `operations/src/lib.rs` with `pub mod op_name;`
4. **Add WASM binding** in the appropriate `bindings/` module, or in the
   lazy module its [tier](#wasm-module-tiers) names (native-only ops skip this)
5. **Add to batch dispatch** in `bindings/batch.rs` if applicable
6. **Add test** — create a known shape, apply operation, verify with `measure`

### Recipe 4: Add a new WASM binding

Pick the appropriate `bindings/` module (or create a new one). Each module adds
methods to `RemusKernel` via a separate `#[wasm_bindgen] impl` block.

```rust
// In bindings/my_domain.rs:
use wasm_bindgen::prelude::*;
use crate::kernel::RemusKernel;
use crate::error::{WasmError, validate_positive};
use crate::handles::solid_id_to_u32;

#[wasm_bindgen]
impl RemusKernel {
    #[wasm_bindgen(js_name = "myOperation")]
    pub fn my_operation(&mut self, param: f64) -> Result<u32, JsError> {
        validate_positive(param, "param")?;
        let result = some_operation(&mut self.topo, param)?;
        Ok(solid_id_to_u32(result))
    }
}
```

Key points:
- `RemusKernel` is the `core` tier: confirm the capability's
  [tier](#wasm-module-tiers) is `core` before adding it here
- Use `js_name` for camelCase JS naming
- Validate inputs with helpers from `error.rs`
- Return entity IDs as `u32` (auto-converted to JS number)
- Errors use `?` operator (WasmError → JsError via blanket `From` impl)
- Add a `batch_*` companion fn if the op should be in `executeBatch`
- Add contract tests using `execute_batch()` (not direct method calls,
  since `JsError` can't be constructed on non-wasm targets)

## Commands

```bash
cargo build --workspace                    # Build all
cargo test --workspace                     # Test all
cargo clippy --all-targets -- -D warnings  # Lint
cargo fmt --all                            # Format
cargo build -p remus-wasm --target wasm32-unknown-unknown  # WASM
cargo xtask wasm-build                     # kernel + translator packages, validated
./scripts/check-boundaries.sh              # Verify layer deps
./scripts/check-det-hash.sh                # No new std HashMap/HashSet in geometry crates
./scripts/check-doc-paths.sh               # Verify doc file paths still resolve
```

The two npm packages receive one shared version during `cargo xtask wasm-build`.
Changed distributable bytes or exports advance the patch version from the committed
packages; identical output keeps its version. The matching WASM Cargo versions
provide the minimum release version and can explicitly advance major/minor releases.
The build runs `scripts/test-version-wasm-packages.mjs` before assigning the version.
The WASM version guard checks PR and merge-group package changes against their base.
The package publisher also checks the staged artifacts before any push; changed
packages cannot reuse or lower the shared version.

### Profiling

The `[profile.profiling]` block in `Cargo.toml` inherits from release with debug symbols and no LTO for fast builds with full symbol resolution.

```bash
cargo flamegraph --profile profiling \     # Flamegraph a single benchmark
  --bench cad_operations \
  -p remus-operations \
  -o /tmp/flamegraph.svg \
  -- --bench "bench_name_filter"
```

## Key Patterns

### Error handling
- `thiserror` for typed error enums per crate (`MathError`, `TopologyError`, `OperationsError`, `IoError`)
- Never `unwrap()`, `expect()`, or `panic!()` — return `Result`
- Use `#[error(transparent)]` for error propagation across crate boundaries

### Topology
- Arena-based allocation with typed `Id<T>` handles
- All entities owned by the arena, referenced by ID
- Edge-to-face / face-neighbor adjacency via the `adjacency` module

### Tolerance
- `Tolerance` struct with `linear` (1e-7) and `angular` (1e-12) defaults
- Compare floats via `tolerance.approx_eq(a, b)`, never `==`

### Types
- `Point3` (position) vs `Vec3` (direction) — separate newtypes
- `Mat4` for affine transforms
- NURBS curves/surfaces as the native geometry representation

## Lints

Workspace-level strict lints:
- `unsafe_code = "forbid"` — no unsafe, and no local `#[allow(unsafe_code)]` can re-enable it
- `unwrap_used = "deny"` — no unwrap
- `panic = "deny"` — no panic
- `clippy::pedantic`, `clippy::nursery` = warn
- `missing_docs` = warn
- `clippy::disallowed_methods` forbids `sort` / `sort_by` / `sort_by_key` and
  `sort_unstable` / `sort_unstable_by` / `sort_unstable_by_key` in the kernel
  crates (math through operations) and the wasm bindings (each has its own
  `clippy.toml`): use
  `remus_math::compact_sort::CompactSort`. The stable `compact_sort_by*` keep
  `sort_by`'s order, ties included. The unstable `compact_sort_unstable*`
  match `sort_unstable*` only where no two distinguishable elements compare
  equal (ties only between identical values, or unique keys), so convert an
  unstable sort only after checking that. A measured hot sort keeps the std
  sort behind a statement-level `#[allow(clippy::disallowed_methods)]` with a
  `// hot: <evidence>` line; an unstable sort whose tie order can reach its
  result keeps it with a `// ties: <reason>` line. Test code is exempt.

## Testing

- Unit tests in each module
- `proptest` for property-based testing
- Golden file tests in `tests/golden/`
- Integration tests in `tests/integration/`
- `criterion` benchmarks in `benches/`

## Git Conventions

- Conventional commits enforced by commitlint
- Pre-commit: fmt + clippy + taplo + machete in parallel (no tests)
- No pre-push hook: validation is delegated to CI (full test, deny, boundaries, lineage)
- Branch: `main` is the primary Apache-2.0 branch
- Never merge upstream v3 or later. Future upstream behavior must arrive under
  an explicit Apache-2.0 grant or be independently implemented.
