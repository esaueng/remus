# STEP compatibility mode: certified splines with exact recovery

Status: prototype on a development branch (`crates/io/src/step/compat/`).
Not wired into the writer or reader, and not exposed through any public
API. The strict writer's refusal stays the default.

## Problem

STEP has no entity for the section of two perpendicular cylinders with
unequal radii (a quartic space curve, `PerpendicularCylinderSection`, #2459).
The strict writer refuses such an edge, and that stays the default. Some
recipients only need geometry a generic reader can import. Compatibility
mode is for them. It is **opt-in only**: the caller must request it
explicitly with a tolerance, a span budget and the file's length unit. No
global option or writer default changes.

## What the mode emits

1. **A cubic `B_SPLINE_CURVE_WITH_KNOTS`.** The spline approximates the edge,
   and the approximation is disclosed. The entity name reads
   `Remus approximate perpendicular cylinder section: cubic B-spline within
   <bound> <unit> of the exact curve, <n> spans`. The bound is rounded up to
   three significant digits. The unit is the file's length unit: `mm`, or
   the symbol and its size for other common units (`in (1 in = 25.4 mm)`),
   or `file length units (1 unit = <s> mm)` otherwise. The bound holds over
   the whole trimmed interval (below).
2. **A versioned Remus record** (`remus perpendicular cylinder section`,
   payload `v1`). A Remus reader uses it to replace the spline with the exact
   section after verifying it. The record uses the same payload form as the
   surface-generator record (`step/generator_record.rs`): IEEE-754 bit
   patterns in lowercase hex, and only the canonical spelling reads.

Equal radii are refused: that section is an exact ellipse, and the strict
writer carries it. Pairs the math crate does not qualify are refused too.
These include axes that are not exactly orthogonal or not exactly coplanar,
and scales it leaves unresolved.

## Units

Every length the mode handles — supports, tolerance, spline, certificate,
record — is in the file's length unit. A caller that scales its solids to
the file's unit (as OpenZCAD does) scales the tolerance with them and
passes the unit as a `LengthUnit`; the unit must be a positive normal
number of millimetres. The disclosure names that unit, and the record
carries it. Recovery works on the file's own values, before any
conversion a reader applies, and refuses a record whose unit is not the
file's bit for bit.

## Construction

The spline is the piecewise cubic Hermite interpolant of the exact section.
It is non-rational degree 3, and its parameter is the section angle `t`. The
end knots have multiplicity 4 and the interior knots multiplicity 2 (C¹).
Breakpoints start at the trim ends and at every multiple of π/2 inside the
trim, which covers the pinch points and the extremes. A span is bisected
until its remainder bound meets half the tolerance. The span count is capped
by the request's budget and by a hard ceiling of 2¹⁴. Construction is refused
when the budget is exceeded or a span can no longer be split in `f64`.

The carrier is rebuilt from the two support cylinders, because the math
crate keeps its frame private. Because the math crate qualifies only
exactly orthogonal, exactly coplanar stored axes, the crossing is exactly
the foot of the branch origin on the run axis, and the section has a
closed form in the exact unit axes. The rebuilt carrier is checked against
the qualified section at 16 parameters; that check only confirms the side
and parameterization and is not part of the certificate.

## Certificate

For every `t` in the trim, `|S̃(t) − T(t)|` is at most the certified total.
`S̃` is the emitted spline (the doubles, and equally the decimal values
written to the file). `T` is the exact section of the support cylinders as
exact real surfaces.

| term | bound |
|------|-------|
| approximation | Hermite remainder `B₄ Δ⁴/384` per span, `B₄ = √2 r + H₄`, where `H₄` bounds the fourth derivative of `h = sqrt(g² + r² cos² t)` by a Cauchy estimate on discs where `Re(g² + r² cos² z) > 0`. |
| enclosure | Per control point, the distance from the emitted double to every point of a rigorous enclosure of the exact control point (frame, crossing, unit axes, evaluation, the `Δ/3` scaling, seam closure), plus the rounding of the change back to model units, which is nonzero only for a subnormal coordinate. |
| serialization | Per control point, the distance of its `{:.17E}` text from the double (at most `2⁻⁵⁷` relative per coordinate); every coordinate and knot must read back to the same double. |

The total is the approximation plus the largest per-point enclosure and
serialization budget. A B-spline is a convex combination of its control
points, so that budget bounds the displacement of the whole curve.

### How the bounds are computed

Every quantity is an outward-rounded interval built only from IEEE-754
addition, subtraction, multiplication, division and square root (correctly
rounded in Rust) and `next_up` / `next_down`. No libm function is trusted.
Sine and cosine are enclosed by reducing the argument against an enclosure
of π/2 (`FRAC_PI_2 < π/2 < next_up(FRAC_PI_2)`, checked against π's decimal
expansion in a test) and a Taylor series with its Lagrange remainder;
`sinh` likewise. Lengths are never formed by squaring model-scale values,
and norms of tiny components are bounded without squaring anything that
could underflow. The same inputs give the same spline bit for bit on every
platform.

### Numerical scope

- **Dynamic range.** All computation runs in a normalized frame: the model
  divided by `2^e`, `e` the binary exponent of the larger radius. That change
  of units is exact for every normal value, and the qualified pair keeps
  `r ≥ 2⁻²⁶ R`, so nothing underflows or overflows there. Every radius the
  math crate qualifies (`r` from the least normal double, `R` up to
  `f64::MAX / 4`) is in range. Inputs that become subnormal when normalized
  are widened, not trusted. Control points whose model coordinates are
  subnormal carry that rounding in their budget.
- **Tolerances** must be positive normal doubles in the file unit. A
  tolerance no larger than eight times the enclosure radius of the trim's
  start point is refused as below the rounding floor. So are origins so far from the
  crossing that the crossing's enclosure swamps the tolerance, and models so
  large that the tolerance is below the normalized rounding.
- **Trims** must lie within `±4π` and span at most one period. Zero knots
  use positive zero in both the spline and the record because STEP writes
  either sign as `0.`.
- **Arithmetic.** The bounds assume IEEE-754 binary64 arithmetic in
  round-to-nearest, as on every target this crate builds for. x87-only
  32-bit x86 without SSE2 is out of scope.
- **Readers.** The bound covers a reader that parses the written reals
  correctly rounded, or that uses their exact decimal values. A reader that
  misrounds decimals is outside it.

Anything outside this scope is refused, never certified.

## Record fields and verification

The record has 35 numbers:

- the file's length unit and the side `σ`
- the radii `r < R`, the axis crossing, and the oriented smaller and larger
  stored axes
- both face supports (radius, origin, axis)
- the face and edge senses
- the trim, the tolerance, the certified bound and the span count

Recovery (`record::recover`) trusts none of these numbers, and neither the
recorded tolerance nor the recorded bound ever serves as an acceptance
threshold:

1. The payload decodes only in its canonical `v1` spelling, at its exact
   length (checked before anything is split or allocated), and only when it
   is well formed: finite numbers, positive normal unit, radii, tolerance
   and bound, a bound no larger than the tolerance, a valid trim, and a whole
   span count from 1 to 2¹⁴.
2. The unit must match the file's unit exactly. The supports must match the
   independently imported `CYLINDRICAL_SURFACE`s bit for bit (radius,
   origin and axis). The face and edge senses must match.
3. The carrier is rederived from the imported supports. The recorded radii,
   crossing and axes must equal it bit for bit.
4. The imported spline must have exactly the emitted structure, the recorded
   span count (checked against the knot count before anything is allocated)
   and the recorded trim.
5. The canonical spline is rebuilt from the imported supports with the
   recorded trim and tolerance under a budget of exactly the recorded span
   count. Its knots must be the imported knots, so an inflated or deflated
   tolerance changes the knots and is refused.
6. Every imported control point must lie within twice its canonical
   rounding budget of the canonical one. That budget comes from the rebuild's
   own enclosures and is a few ulps of the model scale; a wrong-side or
   unrelated spline, or a control point that drifts by more than rounding,
   is refused whatever the record's tolerance says.
7. If the imported spline would equally pass as the other side's canonical
   spline, the sides cannot be told apart and recovery is refused.
8. The edge's start and end vertices must be the canonical spline's ends in
   the edge's orientation, within the same budget.
9. The recorded bound must match the rebuilt bound bit for bit. Both
   writer and reader round a subnormal total up to the smallest positive
   normal double for the v1 record only. The actual error calculation and
   disclosure retain the tighter bound. Every accepted tolerance is at
   least this large.

Any failure leaves the spline as the edge's geometry.

## Remaining blockers before integration

- **Live edge curve**: there is no `EdgeCurve` variant for the section yet. It
  is in progress separately. Recovery returns the qualified
  `PerpendicularCylinderSection`, its side, trim and edge sense, and the
  recomputed deviation. It does not yet build topology.
- **Writer and reader wiring**: the opt-in request on `StepWriteOptions`, the
  shape-aspect chain that attaches the record to the edge curve (as
  `generator_record` does for surfaces), the reader index, and where the
  reader runs recovery relative to its unit conversion. All of these wait
  for the live edge curve and the strict refusal.
- **Vertices**: recovery requires the edge's vertices to be the spline's ends
  within rounding. A writer that emits topology vertices with a larger
  vertex tolerance would have its records refused (safely) until the
  integration settles which vertex points it writes.
- **Axis round trip**: recovery needs the imported supports to equal the
  recorded ones bit for bit. A reader that re-normalizes an imported axis
  refuses recovery safely, and the spline stays. Cardinal axes are
  unaffected; rotated axes the math crate does not qualify as exactly
  orthogonal are refused at the writer already.
- **Construction versioning**: recovery reproduces the `v1` construction bit
  for bit. Any change to the construction, its constants or its interval
  arithmetic needs a new version word.
