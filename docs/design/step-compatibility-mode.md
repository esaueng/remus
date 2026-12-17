# STEP compatibility mode: certified splines with exact recovery

Status: staged on a development branch. The certificate and record live in
`crates/io/src/step/compat/`; the opt-in writer entry point
(`step::write_step_bodies_compatible`, `step/writer/compat.rs`) and the
reader's verified recovery (`step/reader/section_record.rs`) are wired for
solids and sheets in one product. The strict writer's refusal stays the
default, and every existing entry point writes what it wrote before.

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
   payload `v2`). A Remus reader uses it to replace the spline with the exact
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
file's bit for bit. The Remus writer declares millimetres, so its public
entry point takes only `LengthUnit::MILLIMETRE` (below).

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

The v2 record adds the two face orientation flags to the original 35
numbers. The prototype v1 records cannot establish the face orientations,
so readers keep their disclosed splines and report a malformed record.

The 37 numbers are

- the file's length unit and the side `σ`
- the radii `r < R`, the axis crossing, and the oriented smaller and larger
  stored axes
- both face supports (radius, origin, axis)
- the two bound traversal senses and the edge sense
- the trim, the tolerance, the certified bound and the span count
- each face’s `ADVANCED_FACE.same_sense` flag in run, branch order

Recovery (`record::recover`) trusts none of these numbers, and neither the
recorded tolerance nor the recorded bound ever serves as an acceptance
threshold:

1. The payload decodes only in its canonical `v2` spelling, at its exact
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
   normal double for the v2 record only. The actual error calculation and
   disclosure retain the tighter bound. Every accepted tolerance is at
   least this large.

Any failure leaves the spline as the edge's geometry.

## Writer integration

`write_step_bodies_compatible(topo, solids, sheets, options, compatibility)`
is a new entry point beside `write_step_bodies_with_options`; no existing
function, option struct or literal changes. `StepCompatibilityOptions`
holds the tolerance, the span budget (`DEFAULT_MAX_SPANS = 1024`, at most
`MAX_SPANS = 2¹⁴`) and the file's length unit;
`StepCompatibilityOptions::millimetres(tolerance)` is the usual request.

- **Request checks, before anything is written.** The tolerance must be a
  positive finite normal double (subnormal tolerances are below the
  rounding floor), the budget between 1 and `MAX_SPANS`, and the unit the
  unit the writer declares. The writer always declares millimetres
  (`SI_UNIT(.MILLI.,.METRE.)`), so any other unit is refused as
  `UnitMismatch`: the caller's numbers are millimetres, and a record in
  another unit would never verify.
- **Plan, before any output.** Every section edge used by an exported face
  is bound to its supports: exactly two uses, on two distinct cylinder
  faces, with opposite senses, the run the larger radius. The edge's stored
  carrier must be the carrier the math crate qualifies for those supports,
  in their own chart or in the reversed chart (whose trim is negated), bit
  for bit; anything else is refused with a typed `SectionRefusal` naming
  the edge, and no partial text is returned. Each emitted face counts,
  including repeated roots and faces shared by multiple roots.
  A face sense accounts for the
  face's reversal and for inner shells, which the writer writes flipped.
- **Supports as written.** The writer prints `-0.0` as `0.`, so the
  supports are certified and recorded with negative zeros made positive:
  the record's supports are then the ones a reader imports, bit for bit.
- **Vertices.** Each loop's vertices are written at the certified spline's
  ends (the edge's orientation decides which end is the start). The move
  must be within the vertex's tolerance by a rigorous upper distance bound,
  and a vertex two sections would place differently is refused.
- **Edge.** The spline is written in place of the edge's curve, with the
  disclosed name, the edge's `EDGE_CURVE` same-sense flag the trim's
  direction, and no `PCURVE`s on the section edge. The record is written
  at the end of the data section through its own shape-aspect chain
  (`SHAPE_ASPECT` → `PROPERTY_DEFINITION` → `SHAPE_REPRESENTATION` holding
  the `EDGE_CURVE`, assignment `Shape for Remus Perpendicular Cylinder
  Section`, and the payload property), after every other entity, so the
  numbering of every entity that strict output also writes is unchanged.
- **Uncertainty.** The file's declared uncertainty is raised to the largest
  certified bound or vertex move, so a generic reader interprets the
  splines within what the file states. A file with no section edge is the
  strict writer's output byte for byte.

## Reader integration

The reader indexes record payloads once per import (the generator record's
shape-aspect index, parameterized by property name and assignment), and
consults the index when it builds an `EDGE_CURVE`, after its vertices. An
edge with a record is recovered only after every check below; recovery
happens in the file's unit, before the reader's conversion to millimetres.

1. The edge is read strictly: a simple `EDGE_CURVE`, `VERTEX_POINT`s, a
   simple non-rational cubic `B_SPLINE_CURVE_WITH_KNOTS` within the span
   ceiling (reserved against the import budget before allocation).
2. Its uses are found independently: exactly two `ORIENTED_EDGE`s, each in
   one `EDGE_LOOP` of one bound of one `ADVANCED_FACE`, on two distinct
   faces whose `CYLINDRICAL_SURFACE`s are read strictly in the file's unit.
   Check the traversal given by the oriented edge and its bound separately
   from the face orientation relative to its cylindrical surface.
3. `record::recover` then checks the record against those supports, senses,
   the file's unit, the spline and the vertices (above).
4. The exact edge is rebuilt from the imported supports converted to
   millimetres, and its ends must lie within the recovered deviation (plus
   rounding) of the imported vertices. Its tolerance is the larger of the
   default, the deviation and that residual.

Diagnostics: `PerpendicularSectionRecovered { edge_curve_entity,
deviation_mm }` for each exact edge, and `PerpendicularSectionKeptApproximate
{ edge_curve_entity, reason }` for a disclosed spline kept as a spline
(missing record, refused record, unreadable entity graph, wrong use count,
supports that are not cylinders, failed rebuild). A spline without a record
and without the disclosure prefix is an ordinary spline and reports nothing.

## Unsupported paths

- **Assemblies** (`write_step_assembly`) and the single-product strict entry
  points (`write_step`, `write_step_with_options`, `write_step_sheets`,
  `write_step_bodies`, `write_step_bodies_with_options`) keep refusing
  section edges; only `write_step_bodies_compatible` writes them.
- **IGES** keeps refusing them.
- **Edges the plan cannot bind**: an edge used once, by one face, by faces
  that are not cylinders, by two uses of one sense, or whose carrier is not
  the qualified carrier of its supports (equal radii, translated or
  re-derived carriers) are refused, not approximated another way.
- **Other units**: the writer declares millimetres only, so the public
  entry point accepts only millimetres. The reader recovers records in
  any unit a file declares (tested with inches through the internal
  writer); a writer that declares other units needs only the request's
  unit passed through.
- **Readers that rewrite entities**: a file re-exported by another system
  (renumbered, `SURFACE_CURVE`-wrapped, rational or re-knotted splines,
  re-normalized axes, edited supports or vertices) keeps its splines; the
  record never verifies against anything but the canonical spline.
- **Construction versioning**: recovery reproduces the `v2` construction bit
  for bit. Any change to the construction, its constants or its interval
  arithmetic needs a new version word.

## Recommended adapter API

Applications should call `write_step_bodies_compatible` only when a user
explicitly asks for a compatibility export, with
`StepCompatibilityOptions::millimetres(tolerance)` and the tolerance in the
same millimetres as the model, surface every `StepCompatibilityError`
(`Section { edge, reason }` names the edge), and show the
`PerpendicularSectionKeptApproximate` diagnostics on import. A future
`remus-wasm-io` binding (`exportStepCompatible(bytes, tolerance)`, tier
`lazy:io`) would pass the same options through the arena document; it is
not added here.
