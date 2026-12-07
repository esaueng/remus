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
machine. Revision 2 answered a design review, revisions 3 to 7 its
re-checks (§10).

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
breaks dominate. Holder validation integrates 451 094 Gauss lines on
`main`, and 63 756 with the breaks of §3.1. The vertex breaks are about
86 % of the work.

The vertex breaks make the rule exact for the polygon. The documented
contract is: "the quadrature is exact for the polylines these outlines are,
so the whole residual of a trimmed curved face is their chord error". That
contract hides two errors the rule does not control:

1. **Chord error.** A 128-gon hole on a flat carrier reads 1.6e-4 of the face
   area off the true circle at every order (§5.2).
2. **`u` quadrature error on steep carriers.** Nothing refines where the area
   density varies quickly. `main` is accurate there only where trim vertices
   happen to subdivide `u`. On a rational carrier with weights 1 : 1000, a
   hole near the steep side reads 1.1e-2 off at order 8 and 3.4e-1 at
   order 3 (§5.2).

#2191 made the breaks band-local and lost the incidental refinement. Its
counterexamples (1.6e-3 and 1.8e-5) are the second error made visible.

## 2. Goals

- Remove the polygon-vertex breaks that come from sampling, since they are
  the cost.
- Replace the incidental accuracy with a controlled one: an a posteriori
  error *estimate*, refined until its sum meets a tolerance tied to the
  face.
- Read every oracle the integrator is tested against at least as accurately
  as `main`. The steep and curved cases read more accurately.
- On the holder, cost at least 2× less in Gauss lines on validation,
  mass and the face move.

Non-goals:

- **Certification.** The estimate is the difference of two quadrature
  rules. It is not a bound (§3.4).
- Changing the `v` rule, which stays exactly as on `main`.
- Changing the analytic boundary readings (`cylinder_green`, `cone_green`,
  planar Green), which do not use this rule.
- Bit identity. This is an accuracy-qualified change (§6).

## 3. Design

### 3.1 `u` breaks

`u` breaks only where the row function `F(u) = ∫ f(u, v) dv` over the
accepted spans can lose smoothness:

- interior `u` knots (unchanged);
- abscissas where a span limit crosses an interior `v` knot, computed on
  the limit actually integrated (§3.2). Crossings at a segment's end count:
  a dropped sample may lie exactly on a knot;
- **every edge junction**: the polygon points where one trim edge ends and
  the next begins;
- every sample that turns by more than 0.15 rad in the face's normalized
  `uv`;
- every `u` extremum of a loop, where a span appears or vanishes.

Only the interior samples of one curved edge, turning less than the
threshold, stop being breaks.

Junctions come from the sampler, not from geometry.
`wire_polygon_curve_sampled` knows where each edge's samples begin and
returns those indices with the polygon. A straight-edged feature is
therefore always resolved exactly as on `main`, however shallow its
corners: the review's 1.5e-4-high peak on a flat top reads to 7e-16.

The angle test is a second line of defence against a junction the sampler
does not report. The prototype matches vertex projections geometrically
instead, and that missed the holder's domain corners. The angle test
caught them (§5.4).

Projection noise along iso-`u` edges makes many `u` extrema (up to 149 on
one holder face). They are kept; §3.3 lets the slivers between them pass
cheaply.

### 3.2 Span limits

With chord limits, `F` has a kink at every dropped sample. A Gauss rule
integrates the kinks to chord-error accuracy only. Worse, a Gauss–Kronrod
estimate sees the kinks as error and refines towards the sample spacing
everywhere (§5.4).

The limits between dropped samples are therefore read on a **monotone C¹
cubic Hermite interpolant** of the samples:

- Each segment's crossing `v` is the Hermite cubic in `u` through the
  segment's ends.
- An interior sample's slope is the nonuniform three-point slope, exact for
  quadratics, limited as Steffen's method limits it:
  `sign(s₀) · min(2|s₀|, 2|s₁|, |p|)`, where `s₀` and `s₁` are the
  adjacent secants and `p` is the three-point slope. It is 0 where the
  secants change sign.
- At junctions, corners and `u` extrema the slope is the segment's own
  secant.

Each cubic is then monotone between its end values. That fixes three
things:

- it crosses a `v` level exactly when its chord does, and only once;
- the knot-crossing breaks keep the chord's count, and are found on the
  cubic by bisection;
- it never leaves its segment's `v` range. The review's overshoot above a
  `v` knot the chord never reaches cannot happen.

In smooth regions the limits follow the true trim to `O(s³)` instead of
`O(s²)`.

**Membership and order stay on the polygon.** Each cut carries its chord
value and its curved value. Cuts are sorted and classified (in or out,
pocket parity, band strands) on the chord values exactly as on `main`.
The accepted spans then end at the curved values.

**Clearance certificate.** A monotone cubic still deviates from its chord,
so another loop passing within that deviation could change the curved
order. Checking the order at the evaluated abscissas is not enough: two
limits can swap and swap back between Kronrod nodes (re-check finding 2).
So the order is proven per segment, once per face, before any row is
read:

- A curved segment of `u` length `h` stays within `d = |h| · M / 4` of its
  chord, where `M` is the larger of its two end slopes' departures from
  the secant `s`. The cubic's departure from the chord is
  `h · (t(1 − t)² (m₀ − s) − t²(1 − t) (m₁ − s))`, and the two weights'
  magnitudes sum to `t(1 − t) ≤ 1/4`.
- A segment keeps its curved limit only if, over every `u` interval it
  shares with another segment (of any loop, at every period shift), the
  two chords keep one sign apart and their least gap exceeds both
  deviation bounds plus a rounding margin of `64 ε` times the largest `|v|`.
- Two segments sharing a vertex and overlapping in `u` (a `u` extremum)
  compare their secant slopes against the sum of their slope departures
  instead.
- A segment that fails is read on its chord. Its end vertices then become
  breaks, since `F` kinks there.

Curved order then equals chord order at every `u`, not just at the nodes.
No cell needs a fallback for order, and the per-row reorder check of
revision 2 goes. A segment whose deviation bound is zero (a straight run)
is its chord already and joins its neighbours with their own vertex
slopes, so it adds no breaks. The check is a sweep over segments sorted by
`u` extent; it is `O(n log n + k)` for `k` overlapping pairs. The
prototype checks all pairs.

On the holder no segment fails. The review's strip, 1e-3 thick over a
sampled curve, keeps its close segments on their chords; no span is
negative and no hole is erased.

Wrapping loops keep chord limits on their first and last segments, as the
prototype does; the period shift there is not interpolated.

### 3.3 Error control

Each `u` interval between breaks is tiled into initial cells exactly as
today. On each cell the integrator evaluates the rows at the 2m+1
Gauss–Kronrod abscissas. Every requested moment (area, volume, first and
second moments, vector area) is read twice: by the m-point Gauss rule and
by the (2m+1)-point Kronrod rule that extends it.

- **Pairing.** m = max(2, ⌈(2p − 2)/3⌉) for a requested order p, and the
  Kronrod value is reported. K_{2m+1} is exact to degree 3m + 1 ≥ 2p − 1,
  so it is at least as exact as the requested Gauss rule. A cell costs 7
  rows at p = 5 and 11 at p = 8, against 5 and 8.
- **Groups.** The fields form six groups: area, volume, the first
  moment, the second-moment terms, the centroid flux and the vector area.
  A group's difference `G − K` is measured by its norm: the absolute value
  for the scalars, the Euclidean norm for the three-component groups, and
  `√(qxx² + qyy² + qzz² + 2(qxy² + qxz² + qyz²))` for the second-moment
  terms.
- **Magnitudes.** Each group also accumulates a frame-free bound on its
  integrand's norm, from the sample's offset `p` from the reference and
  its unnormalized normal `n`: `|n|` for the area and the vector area,
  `|p| |n| / 3` for the volume, `|p| |n|` for the centroid flux,
  `|p|² |n| / 2` for the first moment and `√(11/6) |p|³ |n|` for the
  second-moment terms. These bound the norm of the integrand in every
  frame; they are the magnitudes of the terms before they cancel. Only
  the requested groups carry a magnitude (a signed-volume reading has the
  volume group alone). A row
  bounds them as `c_k · (max |p|)^k · Σ w |n|`, with `|p|` and `|n|` taken
  as scaled norms (divided by the largest component before squaring), so
  squaring never overflows. The norm itself, a power or a product can
  still overflow where the true bound is barely finite (a vector
  `(1.3e308, 1.3e308, 0)`, or `|p|³` at `|p| = 1e103`); that takes the
  non-finite path below, which reads as `main`.
- **Non-finite values.** Nothing that is not finite reaches acceptance.
  An infinite floor would zero every estimate, an infinite `S` would pass
  any finite error sum, and an overflowing sum of finite cells would be
  returned as the result. So every value the rule computes is checked:
  each cell's magnitudes, readings and estimates; before every
  convergence test, the face-wide sums `S` and `Σ e`; and, before it is
  returned, the assembled reading itself. Any failure caps the attempt
  and the face is read by `main`'s rule, whose result is returned as
  `main` returns it. Re-checks 3 to 5 each found one of these in turn: a
  reference 1e160 away squared `|p|` to infinity; at 1e308 the cells
  were finite but `S` was not; and on a face of finite cells and finite
  `S` the assembled volume overflowed.
- **Estimate.** For each group of a cell,
  `e = max(0, ‖G − K‖ − 64 ε M)`, where `M` is the cell's Kronrod integral
  of the group's magnitude bound. A difference at the rounding level of
  the terms that produced it is not error. Measured against the integrand's
  own absolute value instead, the floor vanishes where terms cancel: a
  plane through the reference has volume integrand `p · n = 0` up to
  rounding, its noise never passes the floor, and the face caps
  (re-check 2, finding 1).
- **Budget.** A group's `S` is its magnitude bound summed over the initial
  cells. `S` and the floor are the same in every frame, so the accepted
  error `Σ e ≤ τ S` is bounded by the same amount in every frame, and a
  component that is zero in this frame (the holder's `ny` and `qyz` read
  about 1e-23) is not held to a zero budget.
- **Global refinement**, as QUADPACK's QAG does it. Refinement stops when,
  for every moment, the sum of `e` over all live cells is at most `τ · S`.
  Until then, the cell with the largest normalized estimate is bisected.

**What stays frame-dependent.** The first- and second-moment fields are
divergence-theorem fluxes such as `x² nₓ / 2` and `x³ nₓ / 3`. Face by
face they are not a vector or a tensor; only their sums over a closed
shell are. A single face's moment integrand therefore differs between
frames, and so can its refinement. The second re-check's witness is the patch
`(u + u², v, 0)`: unrotated, its moment integrands are zero and it needs
no split; turned 45° about `y` they are polynomials of degree 5 and 7,
and it takes 28 splits. Both readings meet the same `τ S`, which is the
contract. A frame-invariant decision would need either a conservative
auxiliary estimator that bounds the discrepancy over all rotations, or
covariant integrands (`p (p · n) / 4` and `p pᵀ (p · n) / 5`) everywhere a
face contribution is produced, including the analytic Green readings and
the face cache's re-referencing. Both are outside this design (§9).

The sum, not each cell, is held to the budget. Accepted estimates therefore
total at most `τ · S` per moment; an inherited per-cell allowance had no
such bound. Noise slivers along iso-`u` edges contribute their tiny
absolute error to the sum and are never split. A real jump halves its
error with every split. A per-cell budget proportional to the cell's width
fails both ways (§5.4).

**Work.** The rule refuses exactly the faces `main` refuses, and a
fallback always fits.

- First, `main`'s whole refusal sequence runs unchanged, in `main`'s
  order, on `main`'s own breaks: knot crossings are bounded by the break
  capacity left, the combined break count is checked before sorting and
  deduplication, and then `main`'s line count `L_main` is taken, counted
  without evaluation as `main`'s preflight counts. Each refusal takes the
  same `knot_axis::retry`. Above the line budget
  `B` (`MAX_KNOT_ALIGNED_CELLS` × order), the face takes `main`'s refusal
  and retry, at no evaluation cost. Where `main`'s static bound already
  proves `L_main ≤ B`, the bound stands in for the count, as it does on
  `main`. The review's 520 × 520-span face refuses with 0 lines on both,
  and so does the re-check's 2¹⁸-span face, whose lines are exactly `B`
  but whose breaks pass the break cap (re-check 2, finding 2).
- The Kronrod attempt may spend at most `B − L_main`. Its initial cells are
  counted first; if they exceed that, the face is read by `main`'s rule
  directly (re-check finding 1: a 450 × 450-span face at order 5 is 1.01 M
  lines on `main`, under its 1.31 M budget, but 1.42 M with Kronrod rows).
- Before each bisection, the two children's lines are counted. A split
  that would pass `B − L_main` caps the attempt (re-check finding 3).
  Spent plus fallback lines therefore never exceed `B`.
- Caps: depth 30, and live cells at most 16·n₀ + 1024, where n₀ is the
  number of initial cells. The constant lets small faces with few initial
  cells converge; the order-3 steep holes need up to 293 cells.

**Cap fallback.** If refinement reaches either cap or the line budget, the
face is read again by `main`'s rule: `main`'s breaks, chord limits and
fixed order. `main`'s breaks are computed on the chords exactly as on
`main`, not taken from the curved reading: a knot crossing found on a
cubic is not where the chord crosses (re-check finding 5). The fallback
reads bit for bit as `main`. A reading is never accepted silently at a
cap. The fallback is counted and disclosed, for example through the
existing `ReadingCertificate`, and its rate over the fixture corpus is
reported. No holder face reaches a cap.

**Tolerance.** τ = 1e-8. On the holder, τ = 1e-9 reads every face, volume
and mass identically (§5.1). The remaining shift from `main` is the
limits', not the quadrature's. `PropertiesOptions`' adaptive tolerance maps
onto τ when the caller asks for one.

### 3.4 What the estimate does not do

`|G − K|` estimates the error of the Gauss rule from samples. A feature
narrower than the node spacing that both rules miss stays missed.

The review's witness puts weights 1 : 1e12 on a degree-1 carrier. Half the
face's `x` range then lies in `u < 1e-12`. `main` and the proposed rule
both read area 0.5 for a true 0.75, at every order. No rule that samples
`u` sees it.

Two consequences:

- The rule claims no accuracy a sampled rule cannot have. Its accuracy
  claim is the oracle evidence of §5, and that it never reads worse than
  `main` on it.
- Validation's orientation check (stage 4) must not certify a sign from
  the estimate. It needs a certificate of its own, such as bounds on the
  integrand.

A carrier-conditioning check (the weight ratio within a span) would catch
the witness's family. It is separate work: `main` has the same blind spot.

The same holds for the limits. Curvature confined to segments much
shorter than the node spacing, beside long straight ones, can sit between
the nodes. The re-check's slit (§5.3) shows it: at τ = 1e-14 its order-5
reading still differs from the curved reading by 5.4e-10. What can be
missed is of the order of `Σ |h| · d` over such segments (3.3e-9 there),
the same order as the polygon's own sampling error, and the result stays
within τ of both the curved and the polygon reading at τ = 1e-8.

### 3.5 Kronrod tables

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
  It does not need 1e-8, but it does need a certificate the estimate is
  not (§3.4). That is stage 4.

## 5. Measurements

### 5.1 Holder lines and accuracy

Gauss lines:

| Rule | Validation | Volume | Mass | Face move |
|---|---:|---:|---:|---:|
| `main` | 451 094 | 721 747 | 721 762 | 451 094 |
| Breaks of §3.1 only, chord limits, no control | 63 756 | 102 005 | 102 024 | 63 756 |
| Proposed, τ = 1e-8 | 98 437 | 322 127 | 140 964 | 98 437 |
| Proposed, τ = 1e-9 (revision 2) | 144 852 | 619 638 | 156 100 | 144 670 |

Notes:

- At τ = 1e-8 the proposed rule is 4.6× fewer lines on validation and the
  move, and 5.1× on mass.
- Volume is 2.1× fewer only. Its order-3 guard reading refines with a
  degree-2 pair; that is the stage-3 item.
- No face reached a cap, and no segment failed the clearance certificate.
  Validation and mass read exactly as in revision 2; volume and the move
  changed a little with the magnitude bounds.
- Wall time, prototype against `main` in the same build (both carry the
  prototype's switches, which also slow `main`'s shared sample code, so
  `main` reads slower than in the deep dive; only the ratios are quoted):
  validation 335 → 217 ms (1.54×), mass 763 → 431 ms (1.77×).
- The prototype pays for the magnitude bounds with a square root per
  sample, where the design needs one per row; without them the ratios
  were 1.66× and 2.03×. It also counts `L_main` on every face, 5 % of the
  proposed time, which the static bound removes on most faces. The
  Kronrod path is otherwise unoptimized: fresh accumulators per row, and
  environment switches read per call.

Shift from `main`:

| Rule | Worst face area | Volume | Mass | Centroid | `Ixx` |
|---|---:|---:|---:|---:|---:|
| Breaks only | 8.5e-10 | 2.1e-11 | 1.2e-12 | 6.3e-12 | 4.4e-13 |
| Proposed, τ = 1e-8 | 3.8e-8 | 1.5e-7 | 1.5e-7 | 1.0e-7 | 5.4e-9 |
| Proposed, τ = 1e-9 (revision 2) | 3.8e-8 | 1.5e-7 | 1.5e-7 | 1.0e-7 | 5.4e-9 |

`main`'s own spread between orders 5 and 16 is 2.9e-10 per face.

The two tolerances agree to every printed digit, so the proposed shift is
the move from chord to curved limits, not quadrature error. The holder has
no closed form; the direction is established on the closed-form faces of
§5.2.

### 5.2 Closed-form oracles

The steep-carrier cases use the rational carrier from #2191's first
counterexample:

- degree 1 in `u` with weights 1 : w, so the area density is
  `w / (1 + (w − 1) u)²`;
- unit `v` speed;
- a circular hole of radius r at (c, 0.42), sampled at 128 points with one
  edge junction (the seam).

Truth is `1 − ∫∫_disk density`. The polar substitution `u = c + r sin θ`
makes the integrand smooth, and a 200 000-panel Simpson sum evaluates it.

Relative area error (lines):

| Case | Order | `main` | Breaks only | + monotone limits | Proposed, τ = 1e-8 |
|---|---:|---:|---:|---:|---:|
| w = 1, c = 0.5, r = 0.3 | 3 | 1.6e-4 (3 483) | | | 3.7e-6 (18 535) |
| | 5 | 1.6e-4 (5 813) | 1.3e-4 (707) | 1.5e-5 (705) | 3.7e-6 (21 518) |
| | 8 | 1.6e-4 (9 300) | 1.5e-4 (1 130) | 2.0e-6 (1 130) | 3.6e-6 (21 793) |
| w = 100, c = 0.12, r = 0.1 | 3 | 2.3e-3 (5 159) | | | 1.4e-6 (40 238) |
| | 5 | 1.1e-5 (8 597) | 6.1e-5 (864) | 7.9e-5 (864) | 1.4e-6 (23 564) |
| | 8 | 3.0e-5 (13 752) | 1.5e-5 (1 384) | 1.8e-5 (1 384) | 1.4e-6 (18 533) |
| w = 100, c = 0.2, r = 0.15 | 3 | 3.7e-2 (4 756) | | | 8.1e-7 (35 785) |
| | 5 | 1.9e-3 (7 926) | 1.9e-3 (906) | 1.9e-3 (906) | 8.1e-7 (17 431) |
| | 8 | 3.5e-6 (12 680) | 3.1e-6 (1 452) | 2.2e-5 (1 452) | 8.1e-7 (15 628) |
| w = 1000, c = 0.1, r = 0.08 | 3 | 3.4e-1 (5 248) | | | 1.7e-7 (45 402) |
| | 5 | 9.9e-2 (8 746) | 9.9e-2 (792) | 9.9e-2 (863) | 1.7e-7 (17 536) |
| | 8 | 1.1e-2 (13 996) | 1.1e-2 (1 270) | 1.1e-2 (1 382) | 1.7e-7 (13 556) |

- The proposed rule reads every case, at every order, to 1.7e-7 to 3.7e-6.
  That floor is the monotone limits' interpolation error at 128 samples,
  the same at orders 3, 5, 8 and 20, so the quadrature has converged.
- `main` ranges from 3.5e-6 to 3.4e-1 on the same faces.
- Breaks alone, or breaks with monotone limits, are no better than `main`
  in kind (within 2–7× of it either way). Neither is a safe change without
  control.
- The proposed rule costs 1.0× to 8.7× `main`'s lines on these small
  adversarial faces (§6).

#2191's counterexamples, `|area − closed form|`, proposed rule at τ = 1e-8
(lines):

| Case | Order | `main` | Proposed |
|---|---:|---:|---:|
| Rational 1 : 100, step above the knot | 3 | 1.1e-3 (291) | 3.3e-16 (19 575) |
| | 5 | 6.0e-6 (485) | 1.1e-16 (5 215) |
| | 8 | 2.0e-9 (776) | 4.4e-16 (2 365) |
| Folded density `√((u − ½)² + 1e-8)` | 3 | 4.0e-8 (378) | 8.0e-13 (2 870) |
| | 5 | 3.2e-8 (630) | 1.3e-12 (3 626) |
| | 8 | 2.4e-8 (1 008) | 7.6e-12 (4 730) |

Breaks alone read both bit for bit as on `main`: their trims are
rectangles, and every vertex is a junction. The folded face's 2–4e-8 is
`main`'s own quadrature error, which the proposed rule removes. (The first
revision attributed its residual to the closed form's precision; the
review recomputed the antiderivative at 50 digits and it agrees within
3e-17.)

### 5.3 The review's witnesses

| Witness | `main` | Proposed |
|---|---|---|
| Weights 1 : 1e12 hide half of `x` in `u < 1e-12` (area 0.75) | 0.5 at every order | 0.5 at every order (§3.4) |
| A straight-edged peak 1.5e-4 high, every turn below 0.15 rad (area 0.50000075) | exact to 1.2e-14 | exact to 6.7e-16 |
| Sampled curve under a flat top, `v` knot at 0.501 | the polygon | the polygon to 4e-16: the segments within their deviation of the top keep their chords, and nothing reaches the knot |
| Sampled curve 1e-3 below a straight top, within the interpolant's deviation | the polygon | the polygon to 4e-16: the close segments keep their chords; no negative span |
| 520 × 520 spans, a rectangle over the whole domain | refused, 0 lines | refused, 0 lines |

The re-check's witnesses:

| Witness | `main` | Proposed |
|---|---|---|
| 450 × 450 spans at order 5, under `main`'s budget only (finding 1) | admitted, 1 012 500 lines | admitted: Kronrod rows do not fit, read by `main`'s rule, 1 012 500 lines, bit for bit |
| 396 × 396 spans at order 3, a steeper first column (finding 3) | 470 448 lines | read by `main`'s rule, 470 448 lines; refinement never starts past the budget |
| A slit 3.1e-6 wide over a sampled curve with two dips, limits that would swap between nodes (finding 2) | 1 − 3.515625e-7, the polygon | the close segments stay on their chords; nothing is reordered; 0 to 1.8e-9 from the polygon at orders 3, 5, 8 (§3.4) |
| The same slit with a `v` knot between the chord's and the cubic's crossing, forced to fall back (finding 5) | the polygon | bit for bit as `main` at orders 5 and 8 |
| A degree-5 graph face, plain and turned 45° (finding 4) | 384 lines | 880 lines and 3 splits in both frames; area exact to 1e-16 |

The second re-check's witnesses:

| Witness | `main` | Proposed |
|---|---|---|
| `(u + u², v, 0)`, full moments about the origin, plain and turned 45° about `y` (finding 1) | 384 lines in both frames | plain: 640 lines, no split; turned: 5 120 lines, 28 splits, no cap. With the integrand's own absolute value as floor, the turned plane capped after 1 144 splits |
| 2¹⁸ `u` spans at order 3, lines exactly the budget (finding 2) | refused on its break count, 0 lines | refused on its break count, 0 lines |

The third re-check's witness, `x = u / (0.05 + 0.95 u)`, `z = u`, order 3,
reference 1e160 below (closed-form signed volume `1e160 / 3`):

| Reading | `main` | Proposed |
|---|---|---|
| Signed volume | 3.3184e159 (4.5e-3 off), 384 lines | 3.3333e159, 103 splits, 17 120 lines |
| Full moments (`|p|³` overflows) | 384 lines | caps on the non-finite bound and reads as `main`, 464 lines |
| Revision 4's `(max |p|²)^(k/2)` | | infinite floor, first reading accepted 1.1e-4 high |

The fourth re-check's witness, `x = t / (0.1 + 0.9 t)`, `y = 2 v`,
`z = 3 t` with `t = u / 256` over `u ∈ [0, 256]` (small normals, large
area), a `v` knot at ½, order 3, signed volume, reference 1e308 below (closed form
`2 · 1e308 / 3`): every cell's magnitude is finite, `S` is not.

| Reading | `main` | Proposed |
|---|---|---|
| Revision 5 (cells checked only) | 2.4e-4 off, 384 lines | `Σ e ≤ τ · ∞` passes: first reading accepted without refinement, 3.0e-6 off, 640 lines |
| Revision 6 (face sums checked) | | caps and reads as `main`, 2.4e-4 off, 1 024 lines |

The fifth re-check's witness, `x = t / (0.004 + 0.996 t)`, `y = 5.4 v`,
`z = 0.001 t` with `t = u / 65536` over `u ∈ [0, 65536]`, a `v` knot at
½, order 3, signed volume, reference 1e308 below: every cell and `S` stay finite, the assembled volume does
not.

| Reading | `main` | Proposed |
|---|---|---|
| Revision 6 (assembled reading not checked) | −9.2816e307, 384 lines | converges after 203 splits and returns `−∞`, 33 120 lines |
| Revision 7 | | caps and returns `main`'s −9.2816e307, 33 504 lines |

All fifteen are prototype tests and become regression tests in stage 2.

### 5.4 What did not work

| Variant | Result | Why |
|---|---|---|
| Control on chord limits, cell-relative budget, τ = 1e-8 | 13.2 M holder validation lines | Kinks at every dropped sample read as error |
| Smooth limits, cell-relative budget, τ = 1e-6 | 1.40 M | Iso-`u` noise slivers never pass a relative test |
| Chord limits, absolute per-cell budget, τ = 1e-10 | 548 k | Kinks again, at the tighter tolerance |
| Absolute per-cell budget `τS/n₀` inherited by both halves (revision 1) | 145 858 | Accepted estimates can sum past `τS` (review finding 1) |
| Budget proportional to cell width | folded face capped at depth 30 | Rounding noise and slivers scale with width too, and never pass |
| Each component its own budget | folded face capped | Components that are zero in the frame (1e-23) never converge |
| Corners by turn angle only (revision 1) | a 1.5e-4 peak read as 0 | Shallow straight-edged corners are dropped (review finding 2) |
| Three-point slopes without limiting (revision 1) | limits cross other loops | Overshoot changes order and membership (review finding 3) |
| Junctions by geometric vertex matching only | holder faces shifted 7.6e-6 | Domain corners not matched; the angle test is kept as a second line |
| Order checked at the evaluated abscissas, reordered cells read as the polygon (revision 2) | a slit's limits swap between nodes unseen | Order must hold between nodes too (re-check finding 2); replaced by the clearance certificate |
| A group's size as its largest component (revision 2) | different splits in a turned frame | Not rotation-invariant (re-check finding 4) |
| Kronrod lines counted against the whole budget (revision 2) | faces `main` admits refused; refinement past the budget | The attempt must fit in what `main` leaves (re-check findings 1, 3) |
| Zero-deviation segments read as chord-only | 1.68 M holder validation lines, 18 375 corners | Straight runs became breaks at every vertex; they are curved readings already |
| Group norms of the fields as scale and floor (revision 3) | a plane through the reference capped | The volume integrand cancels to rounding noise, and a floor scaled by it vanishes (re-check 2, finding 1) |
| Row bound from `max |p|²` (revision 4) | a far reference accepted its first reading | `|p|²` overflows where `|p|` does not; the infinite floor zeroes every estimate (re-check 3) |
| Finiteness checked per cell only (revision 5) | a 1e308 reference accepted its first reading | Finite cells can sum to an infinite `S` (re-check 4) |
| Finiteness checked on cells and face sums only (revision 6) | an infinite volume returned | Finite cells can assemble to an infinite reading (re-check 5) |

## 6. Risks

- **Cost on adversarial faces.** Steep carriers and near-singular densities
  refine. That is the point, but on a small face it costs more than `main`:
  - the steep holes, 1.0–8.7×;
  - the folded face, 4.7–7.6×;
  - the rational counterexample, 3–67×.

  The cell cap and the line budget bound it, and a capped face falls back
  to `main`'s rule. The implementation reports the fallback rate over the
  fixture corpus.
- **Results change.** Every closed-form suite of the face integrator and
  `measure` must pass unchanged, and tolerances may only tighten.
  Fixtures whose expected values encode the polygon (exact-polygon tests)
  are re-derived against the true curve. Each one changed is listed in the
  PR.
- **Sampler provenance.** Junction indices must come from the sampler
  exactly, for every path that builds a trim (stored wires, prepared
  holes, iso-edge chords, spliced walks, p-curve outlines). A path that
  cannot report them marks every point a junction, which reads as `main`
  does.
- **Not a certificate** (§3.4). Callers that need a bound must not read
  one into the estimate.
- **Noise extrema.** Counting every sign change of `du` as an extremum
  keeps slivers. They contribute their small error to the global sum and
  cost rows, not refinement.
- **WASM.** No new allocation per row. Kronrod rows reuse the per-row
  `NurbsRows` tables, and the cell heap is per face. The tables add about
  7 KiB raw.

## 7. Prototype

The prototype patch, the Kronrod generator, the oracle scripts and the
perfprobe harness extensions are kept locally, outside the tree.

- Every variant above is gated by an environment variable in
  `integrate_knot_aligned`, `for_each_v_crossing_with`, `v_spans_into` and
  `knot_crossing_breaks`.
- Junction marks are emulated by matching wire-vertex projections to
  polygon points, plus the angle test.
- The counterexample, steep-hole and review-witness probes are temporary
  tests in `face_integrator.rs`.

None of it is production code.

## 8. Plan

1. **Kronrod tables** in `remus_math::quadrature`, with the generator script
   and an exactness test (degree 3m + 1, positive weights, the Gauss subset
   bit-equal to the existing Gauss tables).
2. **The rule** in `integrate_knot_aligned`: §3.1–3.3 with sampler
   provenance, the clearance certificate, the work policy, the caps and
   the cap fallback with its disclosure. Oracles:
   - the §5.2 steep holes against the true curve;
   - #2191's counterexamples;
   - the §5.3 review and re-check witnesses;
   - exact-limit fixtures (iso-line trims) bit for bit or to rounding;
   - the existing closed-form suites;
   - holder lines and accuracy.

   Review at high effort.
3. **Callers.** `solid_volume`'s order-3/5/8 guard reads the integrator's
   estimate. Expected volume: 349 k → about 100–140 k lines (one reading at the guard's order, as validation and mass read).
4. **Orientation by certified sign** for validation and the face move, with
   a certificate of its own (§3.4).
5. **True-curve limits** (p-curve Newton from the polygon crossing) where
   p-curves exist. This removes the interpolation floor.

## 9. Open questions

1. The cell-cap constant: 1024 lets every oracle converge. Should it scale
   with the requested order instead?
2. Report the Kronrod value (proposed) or the Gauss value? The Gauss value
   keeps the m-point rule's numbers but pays for the more accurate value
   without using it.
3. A frame-invariant refinement decision (§3.3): a conservative estimator
   of the discrepancy over all rotations, or covariant moment integrands
   `p (p · n) / 4` and `p pᵀ (p · n) / 5`. The second changes every
   producer of face contributions and the face cache's re-referencing, so
   either is a separate proposal.

Settled by revision 2: τ = 1e-8, since the holder reads identically at
1e-9; and a capped face falls back to `main`'s rule rather than being
accepted with its estimate.

## 10. Review record

Revision 1 was reviewed by `gpt-6.2-sol` at high effort. Four blocking
findings and one non-blocking were raised; all were accepted.

1. **Both rules can miss the same contribution, and inherited per-cell
   allowances let the accepted sum exceed `τS`.** The budget is now global
   (§3.3). The rule's lack of certification is stated, with the witness
   (§3.4).
2. **Reduced breaks can hide an exact polygon feature.** Every edge
   junction is a break, from sampler provenance (§3.1).
3. **Hermite limits can cross and change membership.** The limits are now
   monotone, order and membership stay on the polygon, and a reordered
   cell falls back to the polygon (§3.2).
4. **The prototype bypassed the work refusal and accepted cells at the
   depth cap.** Lines are now counted before evaluation, and caps fall
   back to `main`'s rule (§3.3).
5. **The accuracy figures were attributed too broadly.** §5.2 now reports
   the proposed rule's own numbers. The folded residual is attributed to
   `main`'s quadrature, not the closed form.

Every number in §5 was re-measured on the revised prototype.

Revision 2 was re-checked by `gpt-6.2-sol` at high effort, scoped to those
fixes. Five blocking findings were raised; all were accepted, and each
has a witness in §5.3.

1. **The Kronrod preflight refused faces `main` admits.** The attempt now
   runs inside what `main`'s own count leaves, and a face whose Kronrod
   rows do not fit is read by `main`'s rule (§3.3).
2. **A reorder between Kronrod nodes went unseen.** Order is now proven
   per segment by the clearance certificate, between nodes as well (§3.2).
3. **Refinement could spend past the budget before capping.** Children are
   counted before each split, within the same allowance (§3.3).
4. **The largest-component budget depended on the frame.** Group errors
   are now measured by norms, and (revision 4) scaled by frame-free
   magnitude bounds (§3.3).
5. **The fallback inherited a knot crossing found on the cubic.** `main`'s
   breaks are computed on the chords, so the fallback reads bit for bit as
   `main` (§3.3).

Revision 3 was re-checked by `gpt-6.2-sol` at high effort, scoped to
those fixes. It confirmed the clearance certificate, the split counting
and the fallback's breaks, and raised two blocking findings:

1. **The moment groups still change the refinement decision under
   rotation.** Accepted in part. Testing the witness showed a sharper
   failure: the turned plane passes through the reference, its volume
   integrand cancels to rounding noise, and a floor scaled by that
   integrand never lets the face converge. Scale and floor now use
   frame-free magnitude bounds, so the accepted error is bounded by the
   same `τ S` in every frame and the plane converges (§3.3, §5.3). The
   decision itself cannot be frame-invariant while the per-face moment
   integrands are not vectors and tensors; that is stated in §3.3 and
   left as open question 3.
2. **The line-count gate missed `main`'s break-count refusal.** Accepted.
   The rule runs `main`'s whole refusal sequence first (§3.3). The
   prototype already did; the text omitted it.

Revision 4 was re-checked by `gpt-6.2-sol` at high effort, scoped to
those fixes. It confirmed the six magnitude constants (the second-moment
factor `√(11/6)` included), the row maximum, and the refusal fix, and
judged the remaining frame dependence not blocking for the stated
contract. It raised one blocking finding:

1. **The row bound could overflow into an infinite floor and accept an
   inaccurate first reading.** Accepted. Bounds now use scaled norms and
   `(max |p|)^k`, and any non-finite magnitude, reading or estimate caps
   the attempt (§3.3, §5.3). It also corrected the description of `main`'s
   refusal order and noted that a conservative estimator over all
   rotations is a second route to frame invariance; both are reflected in
   the text.

Revision 5 was re-checked by `gpt-6.2-sol` at high effort, scoped to that
fix. It reproduced the 1e160 witness (103 splits, the closed form) and
raised one blocking and one non-blocking finding:

1. **The face-wide `S` could overflow while every cell was finite**, and
   a finite error sum then passed against it. Accepted: the finiteness
   check now covers the face sums before every convergence test (§3.3,
   §5.3).
2. **Non-blocking: scaled norms alone do not keep every product finite.**
   Accepted as a wording fix: such an overflow takes the non-finite path
   and reads as `main` (§3.3).

Revision 6 was re-checked by `gpt-6.2-sol` at high effort, scoped to that
fix. It confirmed the face-sum check and raised one blocking and one
non-blocking finding:

1. **The assembled reading could overflow and be returned.** Accepted.
   Rather than add one more checked quantity, §3.3 now states the
   invariant: nothing non-finite reaches acceptance, the assembled
   reading included (§5.3).
2. **Non-blocking: a scaled norm can still overflow when multiplied back
   by its scale.** Accepted as a wording fix; that case already takes the
   non-finite path (§3.3).

Revision 7 was re-checked by `gpt-6.2-sol` at high effort, scoped to that
fix. No blocking findings: the invariant covers non-finite intermediates
before a clamp or comparison can hide them, and overflow in the final
assembly, and the fallback stays within the reserved budget. One
non-blocking note was accepted: the witnesses now state their interior
`v` knot, without which the integrator does not take this path.

The §5 tables were re-measured on the revision-4 prototype, except the
rows marked revision 2. The revision-5 prototype reads the holder with
the same lines and the same shift from `main`; no holder face has a
non-finite bound, and revisions 6 and 7 only add checks on values that
are finite there.

## 11. Implementation (stage 2)

Stage 2 implements §3 with the changes below from the design above. The
last four answer the implementation review.

**Every reading of a sampled trim ends on the curved limits.** The design
curved only the error-controlled rule. The operations suite then failed
one oracle: a throated worm wheel read 2.9e-6 off its section integral,
where `main` read 7e-9. Each of its 30 tooth flanks read its throat edge on
the curved limit, 0.0019 lower in volume than on the chords. The torus tip
patch across that edge, read by the analytic faces' trimmed rule, kept its
chords. On `main` both sides read chords, and their chord errors cancel in
the divergence sum. Curving one side removes the flank's error and leaves
the torus's. The per-face oracles of §5 cannot see this.

The knot-aligned fixed rule and the analytic faces' trimmed rule
(`integrate_with_trimming`) now end their spans on the same limits, with
their breaks, orders and line counts unchanged. Loops without sampler
provenance still read their chords. The exact boundary readings
(`cylinder_green`, `cone_green`, planar Green) are unchanged. They read
the true edge, which the limits approximate better than the chords: the
holder's NURBS edges mostly bound planes, whose Green reading is exact
for polynomial NURBS edges, so there curving the NURBS side was already a
gain.

Closed-form volume oracles in the operations suite, relative error:

| Body | `main` | Error-controlled rule curved alone | Every reading curved |
|---|---:|---:|---:|
| Throated worm wheel, 1 and 2 starts (worst) | 1.0e-7 | 2.9e-6 | 1.6e-7 |
| Hindley wheel | 7.0e-8 | 7.3e-7 | 2.5e-8 |
| Enveloping worm | 6.7e-7 | 3.7e-7 | 3.7e-7 |

Ten other closed-form bodies (twisted, tapered and conical extrusions;
spur, helical, herringbone, bevel and worm gears) read the same in all
three columns. The worm wheel's worse start moves from 1.0e-7 to 1.6e-7;
its other start moves from 7e-9 to 4.4e-8. Both stay well inside the
test's 1e-6. `main`'s 7e-9 there owes something to cancellation, as the
flank's own 7.8e-6 chord error shows.

**The cap fallback reads the fixed rule, not `main`, bit for bit.** It
keeps `main`'s breaks, order and line count, on the curved limits above.

**Every reading but an area-only one refines as a full reading about a
point of the face, and sums the caller's reading beside it.** The
design refined about the caller's reference, on the groups the request
asked for. The face cache re-references a volume term affinely and serves
a volume request from a full entry, on the premise that the quadrature
depends on neither. The review found both premises broken on the unit
patch `(100u / (1 + 99u), v, 0)` at order 5:

- About `(0, 0, −1e104)` the volume group's magnitude bound overflowed, the
  attempt fell back, and the face read area 0.964 and volume 3.214e103. A
  cache primed about `(0, 0, −1)` served area 1 and volume 3.333e103.
- A signed-volume request refined on the volume group alone and kept its
  reading, while the full request fell back, so the two public entry points
  returned different volumes.

The rule now refines about `R₀`, the carrier's point at the first vertex
of the face's trim (on a periodic axis, that vertex's image in the
parameter box), always on the full groups, so which cells split and
whether it falls back depend on neither the reference nor the request.
Every sample also adds the caller's reading about the caller's reference,
by the fixed rule's own sample expressions and with its row's Kronrod
weight folded in at the sample, as the fixed rule folds its `u` weight.
Those sums decide nothing; the reading returned is theirs, with the area
and vector area of the refinement, which do not depend on the reference.
A volume-only reading takes a full reading's volume bit for bit. Area-only
readings refine about the caller's reference as before: their one group
does not depend on it.

Two earlier versions of this fix moved the reading from `R₀` to the
caller's reference after, by expanding each sum in `d = R − R₀`. The
re-checks found the move itself to be the problem: it cancelled a bump
under a hole into the reading, overflowed where a sum fitted, and, retried
in units of a power of two, returned zero for a volume of `−3.3e-171`
about `(1e160, 0, 1e-170)` and `NaN` for a mixed moment about
`(4e154, 0.55, 0)`. Summing about the caller's reference has no move to
go wrong. Its abscissae are not the fixed rule's, though, so a sum can
still overflow where the fixed rule's does not (a Kronrod abscissa near
`u = 0` on `(2u / (1 + u), v, 0)`, where the Jacobian nears 2, about
`z = 9.05e307`), or lose its value to subnormal offsets (about
`z = 1.3e-320`).

Such a volume is the one read about `R₀`, moved to the caller's reference
as `V₀ − (R − R₀) · N / 3` with the refinement's own vector area `N`, in
units of a power of two near the shift's size where the plain product
overflows (as the face cache moves a volume term, below). The volume is
always this rule's: a third version of the fix took a volume it could not
sum from the fixed rule, and the fourth re-check found that the face cache
then moved the fixed rule's volume by this rule's vector area. On
`(10u / (1 + 9u), v, 0)` with a sampled hole at order 2, the error-controlled
rule sums its volume about `z = 1.61e307` but not about `z = 2.07e307`, so a
cache primed about one and served about the other differed from the cold
reading by 0.56% (`main`: 1.2e-14). One rule and one vector area now agree
to rounding in either order. The moved volume is finite wherever the true
volume fits (about `x = −3e307` on a `4 × 4` face, where the fixed rule's
product overflows before its division), carries the digits a subnormal
reference has (`4.12e-321` about `z = 1.3e-320`, where the fixed rule
reads `4.74e-322`), and overflows where the true volume is past `f64`.

A full request's other moments the rule cannot sum are the fixed rule's:
after the error-controlled reading, the fixed rule reads the face again,
and each moment that is not finite, or every moment after a sample's
offset was subnormal, takes its value. The cache never moves those
moments: it serves a full reading only from an identical entry. The area,
vector area, volume and every decision stay the error-controlled rule's.
A moment is therefore finite wherever the fixed rule's is, and where the
error-controlled rule cannot form it, it is `main`'s. The second witness's
mixed moment, `−4e307`, is `NaN` in the fixed rule too (`pₓ²` overflows in
every sample), so it stays `NaN`.

`R₀` decides only the refinement, so a poor `R₀` costs at most a fallback
to the fixed rule. It was first the carrier's point at the middle of the
parameter box, which may lie on a part of the carrier the trim cuts away,
and then a trim vertex clamped into the box: a pocket written from
`u = 2.8` on a face read over `[3, 3 + 2π]` put `R₀` on a bump `1e110`
high inside the pocket, and the face fell back. The vertex is now first
brought a whole period into the box.

The face cache moves a volume term to another reference as
`V − d · N / 3`. Where that overflows, it forms `d · N / 3` in units of a
power of two near `d`'s size and scales it back, which serves the cold
volume about `z = −1e307` from an entry about `+1e307`. Where the
correction itself is past `f64` (`z = −3e307` to `+3e307` on a `4 × 4`
sheet: `d · N / 3 ≈ 3.2e308`), the move is not finite. The cache serves a
moved volume only when it is finite and otherwise integrates the request
afresh. The fifth re-check primed a cache
where the holed sheet's volume is past `f64` (`z = 9.453e307` on the sheet
scaled by `√6`), and moving `−∞` served `−∞` about `z = 3e307`, where the
volume is `−5.7e307`; the sixth moved a finite entry across a shift whose
`x` overflows (`1e308` to `−1e308`), which read `∞ · 0 = NaN` against the
zero `x` component of the vector area.

**The counting pass counts the chords' lines too.** `main` counted the
lines its chord spans need and refused a face over the budget. The curved
limits keep the chords' cuts, but a span's knot pieces can differ by one
on a row where the limit and the chord fall either side of a `v` knot. The
review built a face `main` counted at 262 145 lines, one past its cap,
that the curved count admitted at 262 144. The pass now counts both and
refuses when either is over, so every face `main` refused is refused.

**Orders past the Gauss tables are clamped before the Kronrod pairing,**
as the fixed rule clamps them; `usize::MAX` overflowed `2p` in debug
builds.

**Limits are fitted in each face's own chart.** Two faces sharing a
sampled edge read it on the same limit when both chart it along the same
parameter. When one face charts the edge as `v(u)` and the other as
`u(v)`, each fits its own monotone cubic, and the two agree only to their
deviation from the chords, `O(h³)`. The review's witness, a unit square at
`z = 1` split along `y = (x + 127x²)/128` on affine carriers `(u, v, 1)`
and `(v, u, 1)`, overcounts the square's volume by 2.6e-8 where chords
agree to rounding. On curved carriers chords do not agree either: their
images on two carriers differ at `O(h²)`. This is within the accuracy the
holder measurements state and is left as it is; a shared limit per edge
would need the limits fitted in model space, outside this stage.

**Error control runs only where it reads fewer rows.** The design ran it
on every knot-aligned face. The operations suite's helical gear guard then
failed: its 120 flank faces are untrimmed rectangles, whose fixed rule
already reads one row set per knot cell, and the Kronrod pairing read
`2m + 1` rows per cell where the fixed rule read `m`, 280 320 lines against
`main`'s 163 840. The rule now returns no reading, before any row is read,
for a face whose trim does not split its parameter box, and for any face
whose first Kronrod rows (`2m + 1` per cell over its smooth breaks) are no
fewer than the fixed rule's rows (`m` per cell over its own breaks). Such a
face is read by the fixed rule as before, and counted neither as an
error-controlled face nor as a fallback. The gate reads only break counts,
so it depends on neither the reference nor the request. On the holder it
leaves 23 of 32 faces to error control; the fixed rule reads the other
nine in fewer lines, and the shift from `main` stays within the bounds
below (worst face area 3.8e-8, volume 1.5e-7).

**The curved limits' own cost.** Reading every sampled trim on its limits
(the first change) cost the gear's 40 cylinder lands, which are read by
the fixed rule on sampled helix trims, more than half again of their
reading: the certificate sorted every segment three times with a boxed
comparator on every reading, the row reading's tuple sort went through the
same comparator, and the sample loop lost an inlining boundary. The
certificate now sorts its segments once and merges the period copies
(and leaves out copies that cannot meet an unshifted segment, on a trim
spanning less than a period), and the hot sorts use the standard library.
A differential oracle compares the sweep with every pair of segments at
every period shift. What remains is reading two values per crossing: the
gear's volume reads about 6% slower than on `main` (see the timing table
below).

The re-check found that the certificate compared segments of different
loops at one `u`, while each loop brings a row's `u` into its own period
window and rounds it there. A band whose window starts at `−3` reads a row
at `0.81 ulp(2π)` as `1 ulp(2π)`, and with segments `ulp(2π)` long its
cubic rose above a hole's chord that its own chord stayed below. Segments
of different loops on a periodic axis are now compared over extents a
reach `16 ε (2 max|u| + 4π)` wider, and their gap must also clear what
their chords move over that reach; segments of one loop are read at one
`u` and compared as before. The allowance is `ε`-sized for any segment
not itself a few `ε` long. The second re-check found two bands whose
windows start two periods apart (at `6.2` and `0.2 − 2π`), which read one
row two periods apart, where the sweep compares copies a period apart
only. Each loop's segments are now moved by the whole periods that bring
its window within half a period of the first loop's, so any two loops
read one row at most a period apart. A segment keeps the shape it has
where its loop reads it; one shorter than the rounding where it is moved
collapses onto one `u` and is then taken to conflict with whatever it
meets.

On the holder, the first change moves no NURBS face's reading by more
than 3.2e-16 and the volume by 5.1e-12; the later ones move none by more
than the volume's 1.2e-12. The shift from `main` is that of §5.1. Gauss
lines, `main` against stage 2:

| Workload | `main` | Stage 2 | Ratio |
|---|---:|---:|---:|
| Validation | 451 094 | 97 379 | 4.6× |
| Volume | 721 747 | 327 833 | 2.2× |
| Mass | 721 762 | 136 384 | 5.3× |
| Face move | 451 094 | 97 379 | 4.6× |
| Helical gear volume | 163 840 | 163 840 | 1.0× |

Volume and validation read more lines than §5.1's prototype because their
volume-only readings now refine on every group.

Wall time, native `release` medians, `main` at `a201c38` against stage 2
on the same machine, run interleaved:

| Workload | `main` | Stage 2 | Ratio |
|---|---:|---:|---:|
| Holder validation | 266.5 ms | 143.2 ms | 1.86× |
| Holder volume | 382.0 ms | 259.6 ms | 1.47× |
| Holder mass | 647.0 ms | 301.0 ms | 2.15× |
| Holder face move | 288.2 ms | 166.0 ms | 1.74× |
| Helical gear volume | 105.3 ms | 111.9 ms | 0.94× |

Volume still pays for `solid_volume`'s order-3/5 guard (§4); stage 3
removes it.

The error estimates are estimates. On a hole of radius 0.1 on the steep
carrier with weights `1 : 2`, the order-5 reading passes its estimates
6.6e-8 off in area against the order-20 fixed rule on the same limits;
orders 3 and 8 read it within 3.3e-10.
