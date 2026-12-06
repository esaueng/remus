# RFC 0011: Error-controlled trimmed NURBS quadrature

Status: **proposed** (design only, no production code). Tier: `core` (the
face integrator runs inside measurement, validation and direct edits of the
live session; no new module). Owners: PERF-V01 / PERF-V05.

Builds on the [2026-12-04 deep dive](../performance/deepdive-2026-12-04.md)
(finding 1) and the [2× program](../performance/2x-program-2026-12-06.md),
which closed #2191 with the lesson that cutting the quadrature's sample count
needs an error-controlled rule, not a partition change.

Baseline: `main` at `7d6f7cf`. Measurements come from a prototype kept out of
the tree (§7). Timings are native `profiling` medians on the deep dive's
machine.

## 1. Problem

`integrate_knot_aligned` (`crates/check/src/properties/face_integrator.rs`)
is 60–75 % of every hammer-holder workload that reads volume or flux.

The fixed rule tiles `u` into intervals whose breaks are:

- the interior `u` knots;
- every abscissa where a trim segment crosses an interior `v` knot;
- **every vertex of the sampled trim polygon** (`UvTrim::u_breaks`).

Each interval gets `order` Gauss abscissas. Each abscissa integrates its
accepted `v` spans, cut at the `v` knots, with the fixed `v` rule.

Curved trim edges are sampled at `TRIM_SAMPLES = 128` points, so the vertex
breaks dominate. On holder validation (32 face readings):

| `u` breaks | Breaks | Gauss rows |
|---|---:|---:|
| as on `main` | 6 138 | 31 190 |
| knots, knot crossings, corners and `u` extrema only | 533 | 4 475 |

Every row is a full `v` integral, so the vertex breaks are about 86 % of
the 451 094 Gauss lines.

The vertex breaks make the rule exact for the polygon. The documented
contract is: "the quadrature is exact for the polylines these outlines are,
so the whole residual of a trimmed curved face is their chord error". That
contract hides two errors the rule does not control:

1. **Chord error.** A 128-gon hole on a flat carrier reads 1.6e-4 of the face
   area off the true circle at every order (§5.2). On the holder, reading
   the limits on an interpolant of the same samples moves the solid volume
   by 1.6e-7.
2. **`u` quadrature error on steep carriers.** Nothing refines where the area
   density varies quickly. `main` is accurate there only where trim vertices
   happen to subdivide `u`. On a rational carrier with weights 1 : 1000, a
   hole near the steep side reads 1.1e-2 off at order 8 (§5.2).

#2191 made the breaks band-local and lost the incidental refinement. Its
counterexamples (1.6e-3 and 1.8e-5) are the second error made visible.

## 2. Goals

- Remove the polygon-vertex breaks, since they are the cost.
- Replace the incidental accuracy with a stated, controlled one: an a
  posteriori estimate per cell, refined until it meets a tolerance tied to
  the face.
- Every closed-form face the integrator measures today reads at least as
  accurately as on `main`. The steep and curved cases read more accurately.
- On the holder, cost at least 2× less in Gauss lines on validation,
  mass and the face move.

Non-goals:

- Changing the `v` rule, which stays exactly as on `main`.
- Changing the analytic boundary readings (`cylinder_green`, `cone_green`,
  planar Green), which do not use this rule.
- Bit identity. This is an accuracy-qualified change (§6).

## 3. Design

### 3.1 `u` breaks

`u` breaks only where the row function `F(u) = ∫ f(u, v) dv` over the
accepted spans loses smoothness for a reason other than sampling:

- interior `u` knots (unchanged);
- abscissas where the trim crosses an interior `v` knot (unchanged);
- loop vertices where the polygon turns by more than a corner threshold
  (0.15 rad in the prototype, in the face's normalized `uv`);
- loop vertices that are `u` extrema, where a span appears or vanishes.
  Projection noise along iso-`u` edges makes many of these (up to 149 on one
  holder face). They are cheap and are kept.

The interior sample vertices of a smooth trim edge are no longer breaks.

### 3.2 Smooth span limits

With chord limits, `F` has a kink at every dropped vertex. A Gauss rule
integrates the kinks to chord-error accuracy only. Worse, a Gauss–Kronrod
estimate sees the kinks as error and refines towards the sample spacing
everywhere (§5.3).

The limits are therefore read on a C¹ cubic Hermite interpolant of the trim
samples, not on their chords:

- On each segment, the crossing `v` is the Hermite cubic in `u` through the
  segment's ends. Each end's slope comes from the nonuniform three-point
  formula, which is exact for quadratics.
- The slope falls back to the chord slope where the three-point stencil
  turns back in `u` (an extremum) or bends past the corner threshold.

The samples lie on the true trim, so the limits now follow it to `O(s³)`
instead of `O(s²)`. The interpolant changes `v` limits only. Membership,
parity and span order are still decided on the polygon. A later stage
could evaluate limits on the true p-curves (§8, item 5).

### 3.3 Error control

Each `u` interval between breaks is tiled into cells exactly as today. On
each cell, the integrator evaluates the rows at the 2m+1 Gauss–Kronrod
abscissas. Every requested moment (area, volume, moments, vector area) is
read twice: by the m-point Gauss rule and by the (2m+1)-point Kronrod rule
that extends it.

- **Pairing.** m = max(2, ⌈(2p − 2)/3⌉) for a requested order p, and the
  Kronrod value is reported. K_{2m+1} is exact to degree 3m + 1 ≥ 2p − 1, so
  it is at least as exact as the requested Gauss rule. A cell costs 7 rows at
  p = 5 and 11 at p = 8, against 5 and 8.
- **Acceptance.** A cell is accepted when every moment's Gauss–Kronrod
  difference is within its budget. The budget for a moment is
  `τ · S / n₀`, where:
  - `S` is that moment's absolute magnitude summed over the initial cells;
  - `n₀` is the number of initial cells.

  A cell that fails is bisected, down to a depth cap. The whole face
  stops refining at a cell cap.

The budget is **absolute per cell**, not relative to the cell's own
magnitude. With a cell-relative test, the noise slivers along iso-`u`
edges (cells 1e-8 wide whose rows change by O(1) across them) can never
pass. Both halves of every split fail again, and the holder grew to 13–25
million lines (§5.3). With the absolute budget, a sliver passes at once,
because its whole contribution is below the budget. A real jump costs one
chain of bisections, linear in depth.

**Caps.**

- Depth 30.
- Accepted cells at most 16·n₀ + 64; beyond that, cells are accepted as read.
- The existing `MAX_KNOT_ALIGNED_CELLS` line budget, with its refusal and
  `knot_axis::retry`, is unchanged.

A face that reaches the cell cap should be disclosed, for example through
the existing `ReadingCertificate`, so callers can decline it as they decline
the work-cap refusal.

**Tolerance.** τ = 1e-8 of the face's own magnitude for the fixed rule. The
trim interpolation error (3e-7 to 7e-6 of the face area on the §5.2
faces at 128 samples) stays the larger term. `PropertiesOptions`' adaptive tolerance
maps onto τ when the caller asks for one.

### 3.4 Kronrod tables

Gauss–Kronrod nodes and weights for m = 1..=20 go into
`remus_math::quadrature` beside the Gauss tables.

The prototype generates them in exact arithmetic:

- the Stieltjes polynomial's coefficients from a rational linear system;
- roots by bisection, and weights by elimination, in 90-digit decimal
  arithmetic.

Two checks:

- G7–K15 matches the published values to the last printed digit.
- Every rule integrates monomials exactly to degree 3m + 1 to within
  1e-60, with positive weights.

The generator ships with the tables, and a test re-checks exactness in
`f64`. Size: 440 nodes and 440 weights, about 7 KiB.

## 4. What changes for callers

- **`gauss_order`** keeps its meaning as the polynomial degree the rule is
  exact for: K_{2m+1} is exact to at least degree 2p − 1. Results change
  within the trim's chord error and towards the true face.
- **`solid_volume`'s guard** reads every face at orders 3 and 5 and refines
  to 8 when they disagree. That is an a posteriori check the integrator now
  makes itself. Keeping it is correct but pays twice (§5.1, volume).
  Stage 3 reads the integrator's estimate instead.
- **Validation's orientation check** needs the sign of a shell's volume.
  It does not need 1e-8. A sign certified against the estimate is the deep
  dive's third option, and a later stage.

## 5. Measurements

### 5.1 Holder lines

| Rule | Validation | Volume | Mass | Face move |
|---|---:|---:|---:|---:|
| `main` | 451 094 | 721 747 | 721 762 | 451 094 |
| Breaks of §3.1 only, no control | 63 636 | 101 813 | 101 832 | 63 636 |
| §3.1–3.3, same-order pair, Gauss reported, τ = 1e-8 | 175 584 | 321 442 | 256 380 | — |
| §3.1–3.3 as proposed, τ = 1e-8 | 145 858 | 456 618 | 181 787 | 145 858 |
| §3.1–3.3 as proposed, τ = 1e-9 | 230 250 | 743 326 | 263 592 | 230 250 |

Notes:

- The proposed rule is 3.1× fewer lines on validation and the move, and
  4.0× on mass.
- Volume is 1.6× fewer only, because its order-3 guard reading refines
  with a degree-2 pair. That is the stage-3 item.
- Wall time follows lines. Breaks alone measured 2.46× on validation,
  2.34× on volume, 2.75× on mass and 2.22× on the move. Both builds carried
  the prototype's switches, so `main` read slower than in the deep dive;
  only the ratios are quoted.
- Smooth limits cost about 3 %.
- The prototype's Kronrod path is unoptimized: fresh accumulators per row.
  Its wall times are not quoted.

Holder accuracy against `main`:

| Rule | Worst face area | Volume | Mass | Centroid | `Ixx` |
|---|---:|---:|---:|---:|---:|
| Breaks only | 3.4e-9 | 2.1e-11 | 1.2e-12 | 6.3e-12 | 4.4e-13 |
| §3.1–3.3 | 2.5e-8 | 1.6e-7 | 1.6e-7 | 1.1e-7 | 7.9e-9 |

`main`'s own spread between orders 5 and 16 is 2.9e-10 per face.

The proposed rule's shift is the chord error moved. The holder has no
closed form, so the direction is established on the closed-form faces
of §5.2.

### 5.2 Closed-form oracles against the true curved face

The steep-carrier cases use the rational carrier from #2191's first
counterexample:

- degree 1 in `u` with weights 1 : w, so the area density is
  `w / (1 + (w − 1) u)²`;
- unit `v` speed;
- a 128-gon circular hole at (c, 0.42) of radius r.

Truth is `1 − ∫∫_disk density`. The polar substitution `u = c + r sin θ`
makes the integrand smooth, and a 200 000-panel Simpson sum evaluates it.

Relative area error (lines):

| Case | Order | `main` | Breaks only | + smooth limits | + control (τ = 1e-10) |
|---|---:|---:|---:|---:|---:|
| w = 1, c = 0.5, r = 0.3 | 5 | 1.6e-4 (5 813) | 1.2e-4 (707) | 2.0e-5 (705) | 7.0e-6 (60 929) |
| | 8 | 1.6e-4 (9 300) | 1.5e-4 (1 130) | 4.1e-6 (1 130) | 7.0e-6 (78 093) |
| w = 100, c = 0.12, r = 0.1 | 5 | 1.1e-5 (8 597) | 6.1e-5 (864) | 7.9e-5 (864) | 2.9e-6 (55 384) |
| | 8 | 3.0e-5 (13 752) | 1.5e-5 (1 384) | 1.8e-5 (1 384) | 2.9e-6 (70 043) |
| w = 100, c = 0.2, r = 0.15 | 5 | 1.9e-3 (7 926) | 1.9e-3 (906) | 1.9e-3 (906) | 1.7e-6 (50 060) |
| | 8 | 3.5e-6 (12 680) | 3.1e-6 (1 452) | 2.5e-5 (1 452) | 1.7e-6 (53 914) |
| w = 1000, c = 0.1, r = 0.08 | 5 | 9.9e-2 (8 746) | 1.0e-1 (792) | 1.0e-1 (792) | 3.6e-7 (43 427) |
| | 8 | 1.1e-2 (13 996) | 1.1e-2 (1 270) | 1.1e-2 (1 270) | 3.6e-7 (44 529) |

The last column used the same-order pair with the Gauss value reported.
Its floor of 3e-7 to 7e-6 is the Hermite limits' own error.

Breaks alone are no worse than `main` in kind: within 2–7× of it, either
way. They are not a safe change by themselves. With control, every case
improves, by 2× (where `main` was already close) to 275 000×. These small
adversarial faces cost more lines than `main` (§6).

#2191's counterexamples, `|area − closed form|`, proposed pairing at
τ = 1e-8:

| Case | Order | `main` (lines) | Proposed (lines) |
|---|---:|---:|---:|
| Rational 1 : 100, step above the knot | 3 | 1.1e-3 (291) | 2.2e-16 (16 275) |
| | 8 | 2.0e-9 (776) | 5.6e-16 (2 563) |
| Folded density `√((u − ½)² + 1e-8)` | 5 | 3.2e-8 (630) | 2.4e-8 (34 482) |
| | 8 | 2.4e-8 (1 008) | 1.6e-8 (54 186) |

Breaks alone read both bit for bit as on `main`: their trims are
rectangles, and every vertex is a corner. The folded face's remaining error
is the closed form's own precision; #2191 tested it to 1e-7.

### 5.3 What did not work

| Variant | Holder validation lines | Why |
|---|---:|---|
| Control on chord limits, cell-relative budget, τ = 1e-8 | 13.2 M | Kinks at every dropped vertex read as error |
| Smooth limits, cell-relative budget, τ = 1e-6 | 1.40 M | Iso-`u` noise slivers never pass a relative test (depth cap reached at u = 0 and u = 1) |
| Chord limits, absolute budget, τ = 1e-10 | 548 k | Kinks again, at the tighter tolerance |
| Smooth limits, absolute budget, τ = 1e-10 | 382 k | Workable, but no saving at that tolerance |

## 6. Risks

- **Cost on adversarial faces.** Steep carriers and near-singular densities
  refine. That is the point, but on a small face it can cost 50–80× its
  `main` lines (the folded face: 34–54 k against 0.6–1 k). The cell cap
  bounds it at 16× the initial cells, and the cap is disclosed. The
  implementation must report the cap's hit rate over the fixture corpus.
- **Results change.** Every closed-form suite of the face integrator and
  `measure` must pass unchanged, and tolerances may only tighten. Fixtures
  whose expected values encode the polygon (exact-polygon tests) are
  re-derived against the true curve. Each one changed is listed in the PR.
- **Corner threshold.** A tangent-continuous join below 0.15 rad is
  interpolated through. The error is bounded by the slope fallback's
  chord error at that vertex. A test places joins either side of the
  threshold.
- **Noise extrema.** Counting every sign change of `du` as an extremum
  keeps slivers. They pass the absolute budget at once, so they cost rows,
  not refinement.
- **WASM.** No new allocation per row. Kronrod rows reuse the per-row
  `NurbsRows` tables. The tables add about 7 KiB raw.

## 7. Prototype

The prototype patch, the Kronrod generator and the perfprobe harness
extensions are kept locally, outside the tree.

- Every variant above is gated by an environment variable in
  `integrate_knot_aligned` and `for_each_v_crossing_with`.
- The counterexample and steep-hole probes are temporary tests in
  `face_integrator.rs`.

None of it is production code.

## 8. Plan

1. **Kronrod tables** in `remus_math::quadrature`, with the generator script
   and an exactness test (degree 3m + 1, positive weights, the Gauss subset
   bit-equal to the existing Gauss tables).
2. **The rule** in `integrate_knot_aligned`, covering §3.1–3.3 with the
   caps and their disclosure. Oracles:
   - the §5.2 steep holes against the true curve;
   - #2191's counterexamples;
   - exact-limit fixtures (iso-line trims) bit for bit or to rounding;
   - the existing closed-form suites;
   - holder lines and accuracy.

   Review at high effort.
3. **Callers.** `solid_volume`'s order-3/5/8 guard reads the integrator's
   estimate. Expected volume: 457 k → about 150 k lines.
4. **Orientation by certified sign** for validation and the face move.
5. **True-curve limits** (p-curve Newton from the polygon crossing) where
   p-curves exist. This removes the interpolation floor.

## 9. Open questions

1. τ = 1e-8 by default, or 1e-9? At 1e-9 the holder costs 230 k lines on
   validation and 264 k on mass, still 2–2.7× fewer than `main`.
2. Report the Kronrod value (proposed) or the Gauss value? The Gauss value
   keeps the m-point rule's numbers but pays for the more accurate value
   without using it.
3. Should a face that hits the cell cap fall back to `main`'s vertex
   breaks? The alternative is accepting the reading with its estimate
   disclosed.
