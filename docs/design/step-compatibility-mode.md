# STEP compatibility mode: certified splines with exact recovery

Status: foundations on `feat/r3d-step-compatibility` (`crates/io/src/step/compat/`).
Not yet wired into the writer or reader.

## Problem

STEP has no entity for the section of two perpendicular cylinders with
unequal radii (a quartic space curve, `PerpendicularCylinderSection`, #2459).
The strict writer refuses such an edge, and that stays the default. Some
recipients only need geometry a generic reader can import. Compatibility
mode is for them. It is **opt-in only**: the caller must request it
explicitly with a tolerance and a span budget. No global option or writer
default changes.

## What the mode emits

1. **A cubic `B_SPLINE_CURVE_WITH_KNOTS`.** The spline approximates the edge,
   and the approximation is disclosed. The entity name reads
   `Remus approximate perpendicular cylinder section: cubic B-spline within
   <bound> mm of the exact curve, <n> spans`. The bound is certified over the
   whole trimmed interval (below).
2. **A versioned Remus record** (`remus perpendicular cylinder section`,
   payload `v1`). A Remus reader uses it to replace the spline with the exact
   section after verifying it. The record uses the same payload form as the
   surface-generator record (`step/generator_record.rs`): IEEE-754 bit
   patterns in lowercase hex, and only the canonical spelling reads.

Equal radii are refused: that section is an exact ellipse, and the strict
writer carries it. Pairs the math crate does not qualify are refused too.
These include axes that are not exactly orthogonal or not exactly coplanar,
and scales it leaves unresolved.

## Construction

The spline is the piecewise cubic Hermite interpolant of the section carrier.
It is non-rational degree 3, and its parameter is the section angle `t`. The
end knots have multiplicity 4 and the interior knots multiplicity 2 (C¹).
Breakpoints start at the trim ends and at every multiple of π/2 inside the
trim, which covers the pinch points and the extremes. A span is bisected
until its remainder bound meets half the tolerance. The span count is capped
by the request's budget and by a hard ceiling of 2¹⁴. Construction is refused
when the budget is exceeded or a span can no longer be split in `f64`.

The carrier is rebuilt from the two support cylinders with the math crate's
formulas, because the math crate keeps its frame private. It is then checked
against the qualified section at 16 parameters.

## Certificate

For every `t` in the trim, `|S̃(t) − T(t)|` is at most the sum of the four
terms below. `S̃` is the spline as a reader parses it. `T` is the exact section
of the support cylinders as real surfaces.

| term | bound |
|------|-------|
| approximation | Hermite remainder `B₄ Δ⁴/384` per span. `B₄ = abs(u) + abs(v) + abs(w) H₄`, where `H₄` bounds the fourth derivative of `h = sqrt(g² + r² cos² t)` by a Cauchy estimate on discs where `Re(g² + r² cos² z) > 0`. |
| rounding | Largest error bound on a control point: evaluation, `Δ/3` scaling, seam closure. A B-spline is a convex combination of its control points. |
| carrier | Distance of the rebuilt `f64` frame (axis crossing, axes, gap) from the exact section. |
| serialization | Control points are formatted as the writer formats reals (`{:.17E}`) and parsed back. Any change is added. A knot that does not read back exactly is refused. |

Tolerances that are not finite, not positive, or smaller than twice the
rounding floor are refused. No part of the certificate comes from sampling.
The tests sample densely only to cross-check it.

Assumptions, stated in the code: `sin_cos` is within 2 eps absolute and
`hypot` within 1 ulp on the platform libm. The evaluation-error constants
carry roughly a 10× margin over the derivation.

## Record fields and verification

The record has 35 numbers:

- the file's length unit and the side `σ`
- the radii `r < R`, the axis crossing, and the oriented smaller and larger
  unit axes
- both face supports (radius, origin, axis)
- the face and edge senses
- the trim, the tolerance, the certified bound and the span count

Recovery (`record::recover`) trusts none of these numbers:

1. The payload decodes only in its canonical `v1` spelling and only when it
   is well formed.
2. The unit must match the file's unit exactly. The supports must match the
   independently imported `CYLINDRICAL_SURFACE`s: radius and origin bit for
   bit, axis within 4 eps. The face and edge senses must match.
3. The carrier is rederived from the imported supports. The recorded radii
   must match it bit for bit, the axes within 4 eps, and the crossing within
   twice the carrier allowance.
4. The imported spline must have exactly the emitted structure, the recorded
   span count and the recorded trim. The spline is rebuilt on the imported
   knots and re-certified. The imported control points' displacement from
   the rebuilt ones is added to the bound. The result must be within the
   recorded tolerance and must not exceed the recorded bound.

Any failure leaves the spline as the edge's geometry.

## Remaining blockers before integration

- **Live edge curve**: there is no `EdgeCurve` variant for the section yet. It
  is in progress separately. Recovery returns the qualified
  `PerpendicularCylinderSection`, its side, trim and edge sense, and the
  recomputed deviation. It does not yet build topology.
- **Writer and reader wiring**: the opt-in request on `StepWriteOptions`, the
  shape-aspect chain that attaches the record to the edge curve (as
  `generator_record` does for surfaces), and the reader index. All three wait
  for the live edge curve and the strict refusal.
- **Axis round trip**: a reader that re-normalizes an imported axis can break
  the exact orthogonality the math crate requires. The section is then
  unqualified and recovery is refused safely, so the spline stays. Cardinal
  axes are unaffected. Rotated axes are only partly covered by the tests.
- **Libm assumption**: the rounding term assumes a sin/cos/hypot accuracy
  that Rust's std does not guarantee. Removing the assumption needs an
  interval or correctly rounded evaluation.
- **Uniform derivative bound for the circular part**: `abs(u) + abs(v)` is
  loose by up to √2. This is conservative and only costs spans.
