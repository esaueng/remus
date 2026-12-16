# Unequal-radius concave boss corners

Status: implemented (`remus_blend` boss-corner module, `seam_chain` per-run
radii, `fillet_cascade_radii`, the blend-group planner's mixed concave stage,
and variable-radius corner recognition). Fixtures:
`crates/operations/tests/fillet_unequal_boss_corner.rs`.

## Problem

Spec step A2, concave half (video step 6): on the filleted Gentle-Gecko part
(30 x 18 x 24 block, R6 boss on its x = 0, y = 0 edge, R4 network), shrink one
vertical boss/block seam R4 -> R2 (video R5 -> R2.6) while the R4 shoulder
(torus 10/4) and both convex top rounds stay. Where a seam, the shoulder and a
top round meet, the corner patch must now join bands of different radii.

The W3 spike showed neither stage order builds it: a lone R2 seam ends on the
block top with a broken mesh, the shoulder then refuses
(`unsupported-vertex-blend`), and shoulder-first refuses the seam
(`trimming-failure`).

## Geometry

At the corner vertex (6, 0, 24) meet: the block wall y = 0, the block top
z = 24, the boss cylinder R6, the seam band (cylinder R`s`, axis vertical),
the shoulder torus (major 6 + `h`, minor `h`) and the convex round (cylinder
R`c` along X under the top edge).

Before the round, the concave run is built in one call, each run at its own
radius (`seam_chain` with per-run sizes): the seam cylinder and the shoulder
torus carry on past the corner until they meet in a mitre, exactly as the
equal-radius seam chain does. Both bands touch the boss at one point of their
boss contacts (`(5.809, -1.5, 28)` for R2/R4), where they are mutually
tangent, and the mitre runs down to the wall, which rises to the torus's
meridian section (`m = (7.746, 0, 24.696)`, `k = (10, 0, 24)`).

The round then closes the corner: a ball rolls on the boss over the round, its
radius running from `s` (where the round leaves the wall) to `h` (where it
reaches the top) by `r(t) = s + (h - s)(3t^2 - 2t^3)`, `t` the quarter turn
about the round's axis. Its centre lies on the boss offset `rho = 6 + r(t)` and
on the round's offset at `c + r(t)`. The corner patch is the envelope of that
sphere family: each section is the ball's characteristic circle, cut by the
plane `(X - c)·c' = -r r'`.

- Both contacts lie on it (`d|c_xy|/dt = r'`, and the round's offset grows at
  the same rate), so the patch is tangent to the boss and the round along them.
- `r'` vanishes at both ends: the first section is the seam cylinder's
  latitude, the last the torus's meridian, with the same spine direction, so
  the patch meets both bands G1.
- Equal radii are the special case `r' = 0`, built bit for bit as before.

Everything else stays exact: 7 planes, the seam, round and boss cylinders, the
shoulder torus. Only the corner patch is sampled (a rational degree-(2,1)
carrier through 513 exact sections). The equal-radius corner is a smooth
carrier instead (below); the unequal corner keeps its ruled stations, which
the blend group reads back as a variable-radius carrier.

### The equal-radius corner's smooth carrier

No NURBS patch is exact here: the ball-centre spine is where the offsets of
two perpendicular cylinders whose axes do not meet cross, a quartic of genus
one, with no rational parametrisation. The equal-radius corner
(`equal_radius_boss_corner/smooth_patch.rs`) keeps every exact section's
rational quadratic arc in U and joins them in V by cubic Hermite pieces of
the section's homogeneous control net, through the closed-form net and its
derivative at each station (double interior knots). The carrier is then:

- C1 across stations, hence G1, in the interior;
- the exact seam-cylinder latitude at `v = 0` and torus meridian at `v = 1`,
  with the exact derivative there, so G1 to both bands to rounding. The
  derivative is the closed form's own (the contacts' and centre's exact
  rates carried through the arc's construction), not a finite difference:
  on an R0.01 boss under R1 rounds a one-sided difference tilted the patch
  0.018 degrees off the torus at the shoulder, and halving the span did not
  change it;
- bounded by its own contact rows: the contact edges are those cubic curves
  (no polyline), so the patch boundary and its edges agree exactly, and the
  boss seam's crossing is a station whose contact is the exact one.

Stations are placed adaptively: a span is halved until the patch over it is
within half the target of the closed-form sections on 31 x 17 samples per
span (each sample's distance from the exact section circle at its own `v`,
which bounds its distance from the true surface, and each contact's distance
from the exact contact). The assembled carrier is sampled the same way, and
its largest sample, the station count and the target are logged under
`remus_approx`. That figure is a **sampled maximum, not a bound**: the factor
two between it and the target covers the gaps between samples (a grid four
times denser in both directions finds the true maximum within 5 % of the
sampled one on every test corner). The target is the modeling tolerance
(1e-7), or coordinate rounding (1e-11 of the patch's own reach from the
origin: its end contacts' largest coordinate plus four ball radii, which
every point of the patch stays within) where that is larger. The end
contacts are stored exactly, so a reader derives the same target from the
carrier alone. The reach is
the patch's, not its edges': a round run out to x = 1e7 once loosened the
target to 1e-4 and left the boss edge 4.2e-6 off the boss.

| Corner | Stations before / after | Deviation from the rolling-ball surface (sampled max), before / after |
|---|---|---|
| R12 boss, R1 rounds | 514 / 33 | 1.2e-6 / 3.5e-8 |
| R6 boss, R4 rounds (Gentle-Gecko) | 514 / 79 | 5.5e-6 / 4.9e-8 |
| R6 boss, R5 rounds | 514 / 100 | - / 4.9e-8 |
| R3 boss, R0.4 rounds | 514 / 33 | - / 1.7e-8 |
| R0.2 boss, R1 rounds | 514 / 91 | - / 4.9e-8 |
| R0.006 boss, R0.005 rounds | 514 / 17 | - / 2.5e-8 |
| R6000 boss, R5000 rounds | 514 / 431 | - / 1.6e-7 (target 3.2e-7, rounding-floored) |

"Before" is the ruled carrier through 514 exact sections, measured the same
way against the pipe of the ball radius about the spine. On the R12 / R1
corner the patch now meets the boss, the seam cylinder, the round and the
torus within 3.2e-5 degrees (before: steps of about 0.09 degrees) and its
edges lie within 9e-8 of both faces (before: about 5e-6).

A boss small against the ball bends the spine tighter than the ball: the
pipe of radius `r` about a spine of curvature `k` is regular at a section
direction `d` while `1 - r k (d . N) > 0` (`N` the spine's principal
normal), so it folds exactly where `r k (d . N)` reaches 1 on the arc
between the contacts. The equal-radius corner evaluates that measure in
closed form (the spine's first and second derivatives; the arc's largest
`d . N` is 1 when `N` lies within it, else its larger end) on 2049 points
with a golden-section refinement beside the largest, and refuses the corner
when it reaches 1. The threshold is a boss of about 0.0991 ball radii: R0.099
under R1 rounds measures 1.000084 (the carrier's normal turns over between
u = 0.3125 and 0.323 at v = 0.839) and is refused; R0.1 measures 0.999384
and builds, its carrier's normals all on one side. The former sampled fold
test, shared with the unequal corner, missed the R0.099 fold between its
samples; the former ruled corner built every one.

Readers of the corner: the blend group reads the carrier as a lofted
circular-section carrier (sections off the surface, one radius to 1e-3),
so group edits recognize it as before. The cap reconstruction (joined caps
and the shoulder it moves through) works on ruled stations. The builder
attaches the corner's generating record to its carrier (the frame, both
radii, the fit's target and the stations), and the strict read
(`cap_reblend/smooth.rs`) regenerates the ruled stations from that closed
form: at least 512 of them, at the record's stations and evenly between
them, each the exact section, within the ruled family's chord error (2e-5
of the radius) of the carrier, as the stored corner was before. A persisted
record is untrusted input, so before it does, the record must regenerate
the carrier: it passes the builder's fold guard, and the builder's whole
net, rebuilt from it at its stations, is the stored net (degrees, knots and
stations bit for bit; every pole within 64 units in the last place of the
stored net's largest coordinate, as a 3D distance; every weight within
what moves the surface by 64 more units). A surface point is a convex
combination of its poles, its coefficients normalized basis values times
weights, so weights within a relative `e` of the record's change those
coefficients by at most `2e / (1 - e)` in sum: the surface moves by at most
that times the poles' reach from their centre. The stored surface so lies
within 128 units of the record's, and that must be within 1e-5 of the
corner's own size (its smallest arc chord, or its ball radius if smaller),
the ruled read's own accuracy; a corner farther out is refused, since its
coordinates cannot tell its record's surface from an edited one (an R0.005
corner reads out to about 2e6 from the origin). Measured honest rounding
is under 10 units in poles and 8 in weights. A corner moved toward the
origin keeps the rounding of the coordinates it came from, so the reader
widens each allowance for earlier placements' rounding to 1e-6 of the
corner's size, capped at 1e-8, a tenth of the 1e-7 linear tolerance
(measured: 9.3e-12 for a corner moved from (2e5, 2e5, 2e5) to the origin,
1e-9 for one scaled in from 2e6). The cap bounds only that extra
widening; the 64 units at the stored coordinates still apply on top, and
far from the origin they are the larger. Near the origin, an R12 / R1
corner whose record's origin alone stands 5e-7 off its net, with no move
to account for it, is refused on load; near x = 2^27, where 64 units are
9.5e-7, an R3 / R0.25 corner with every pole moved 34 units (5.07e-7)
still reads. Rounding can also add up over a chain of placements, each
step within its own coordinates' allowance (60 translations of 3 * 2^-28
by that corner, its record's origin at x = 2^27, carry its poles 8.94e-7
from the record's). The guarantee is the whole allowance: 64 units at the
stored coordinates (poles and weights each) plus the widening for
earlier placements, at most `min(1e-6 * size, 1e-8)`, all within the
1e-5-of-size floor, so a kept record bounds the stored surface within
1e-5 of the corner's size.

A placement (`placed_carrier`) fails closed. It always keeps the
transformed net, so the face moves exactly as its edges do and stays
watertight by construction, and keeps the record only while it verifies:
against the source net to the source's own rounding (without the history
allowance, so a stale record is dropped there rather than carried to
coordinates coarse enough to hide it); then the placed net against the placed
record to the larger of the source's rounding, scaled by the map's
factor, and the destination's; and by the reader where it now stands. A
dropped record makes the next cap edit through the corner refuse
(`UnrecordedCorner`). Rounding accumulates over a chain of placements
(raw placed nets drifted 770 units over 2000), so a long chain drops the
record: an R6 / R4 corner kept it for 126 of 400 mixed rotations, scales
and mirrors. Storing the regenerated net instead, as an earlier revision
did, kept records but let the stored face drift from its edges (9.2e-7
after a round trip to (2e5, 2e5, 2e5) and a scale of 65536).
The record's own target is informational: nothing it states sets a
tolerance, and a decoded frame must be orthonormal. A review of the first
record reader found that a spot check of a few sections within the
record's target let a record name its own tolerance (an origin moved 1
along the boss axis with a target of 2 read, its ball centres 1 off), let
a local net edit between the sampled sections through, and let a restored
record of a folding corner skip the fold guard; the full regeneration
closes all three. Its re-checks found the first full-net bounds (1e-11 of
the coordinate) let a pole of an R0.005 corner near (2e9, 2e9, 2e9) move
by the whole ball radius and its weights move to 100, and that judging a
placement only at its destination dropped honest records moved toward the
origin, passed stale ones moved away from it, and compared coordinates one
at a time, and that storing regenerated nets let faces drift from their
edges over chains of placements; the owner chose to fail closed, and the
bounds and placement above replace them. The last re-check found that the
reader's 1e-6-of-size widening let a restored record stand 5e-7 off its
net with no move at all, and that a chain of placements adds up more than
one move's rounding; the owner chose to cap the widening at 1e-8.

An earlier reader inferred the closed form from the net (its sections, its
normals and its fold margin, all checked against tolerances scaled by the
carrier's target). Its review found it both too strict and too lenient:
valid corners of R0.0036 / R0.0003 and of R0.006 / R0.005 at (2e5, 2e5,
2e5) were refused by its tolerance cap, and an exact quarter cylinder whose
`v` folds back on itself, and a corner (R0.000495481 / R0.005) folding by
a margin of 1.57e-11, read. A record removes the inference.

The record travels with the surface wherever the surface is kept whole:
clones keep it, and a placement by a similarity (rigid motions, uniform
scales, reflections, and the translations the cap move itself makes) places
it with the carrier. Its sections are linear in its frame, so a mirrored
record, its frame left-handed, describes the mirrored corner; the read runs
its arcs the way the stored carrier's `u` does. Any new net drops it: an
edit, a refit, a non-uniform scale, an import from a file that does not
carry it. STEP export writes a record that verifies as a Remus property of
its `B_SPLINE_SURFACE` (see [STEP conformance](../production-readiness/step-conformance.md#remus-surface-generator-records)),
and STEP import attaches it again only when the same check passes on the
imported net; a stale record is not written and a mismatched or malformed
one is dropped on read. A smooth corner without
its record refuses the cap edit with a typed `UnrecordedCorner`
(`Unsupported`) rather than guessing; a degree-1 ruled carrier, such as a
corner built before the smooth carrier, keeps its own read. The arena
document stores the record as an optional `generator` key of its NURBS
surface and the session snapshot as format 2 (format 1 snapshots still
read).

Cap contours are solved on the stored carrier itself, with its own
normal, so the contacts lie on the face the trim cuts (solved on the ruled
read they stood 1.7e-6 and more off it, against a tolerance of 1e-7).

Booleans through the corner: the exact pipeline refuses a notch or slab
through it (`ExactOnlyUnattainable`), as it refused the same cuts through
the former ruled corner; the disclosed approximate fallback cuts it into a
valid closed solid. STEP export and import keep the carrier, its census,
its continuity and, while it verifies, its record.

### Alternatives considered

- **Great circles through the contacts** (the evolving-radius section of a
  walked variable fillet): also G1 at the contacts, but on this short, tightly
  bent spine it cuts up to 0.33 mm (a sixth of the 2 mm radius change) into the
  neighbouring balls. Rejected for the envelope.
- **A C2 quintic ramp** instead of the cubic: folds on essentially the same
  radius sets (below), so the cubic, which is all G1 needs, stays.
- **Setback vertex blend / spherical patch at the vertex**: would need its own
  trimming of four bands; the rolling ball reuses the equal corner's topology
  and cuts unchanged.

## Where the envelope folds

A growing ball over a small round is not a regular envelope: the
characteristic circles near the shoulder sweep back over themselves. The
builder detects that (a section point's motion reverses against its
neighbours') and refuses the corner; the group route then reports
`blend-cluster-reblend-failed` with the body unchanged. With an R4 shoulder on
the R6 boss (`F` folds, `.` builds):

| seam \ round | 0.5 | 1.0 | 1.5 | 1.6 | 1.9 | 2.5 | 4.0 | 6.0 |
|---|---|---|---|---|---|---|---|---|
| 0.5 | F | F | F | F | F | F | . | . |
| 1.0 | F | F | F | F | F | . | . | . |
| 1.5 | F | F | F | F | F | . | . | . |
| 2.0 | F | F | F | F | . | . | . | . |
| 2.6 | F | F | . | . | . | . | . | . |
| 3.0 | F | F | . | . | . | . | . | . |
| 5.0 | . | . | . | . | . | . | . | . |
| 6.0 | . | . | . | . | . | . | . | . |
| 8.0 | F | . | . | . | . | . | . | . |

The video's sets build: seam R2.6 with rounds R1.6 and R1.9. An R2 seam over
the R1.6 round folds; that edit is refused, which the sequence fixture checks.
Extending the corner past the round (letting the ball start growing lower on
the seam) would widen the domain at the cost of a variable seam band; not done.

## Measurements

All from the fixtures (bbox diagonal about 50):

| Body | API volume | Mesh volume (fine) | Relative |
|---|---|---|---|
| Seam R2 / R4, rounds R4 | 16319.356854 | 16319.299311 | 3.5e-6 |
| Seam R2 / R2, rounds R4 | 16291.051615 | 16290.978793 | 4.5e-6 |
| Seam R2.6 / R4, rounds R4 | 16327.084581 | 16327.031630 | 3.2e-6 |
| Seam R2 / R4, rounds R1.9 | 16418.675407 | 16418.643588 | 1.9e-6 |

Zero mesh boundary and non-manifold edges at `diag * 5e-5` and `diag * 2e-5`
for every body, both validators clean, and group edits match a fresh
construction from the sharp part (entity counts, census, volume to 1e-6).

G1 across every corner-patch boundary, measured at 63 stations per edge
(largest normal angle; largest distance of the edge off either face):

| Corner | Seam cylinder | Round | Torus | Boss | Gap |
|---|---|---|---|---|---|
| Equal R4 (former ruled corner) | 0.087° | 0.085-0.088° | 0.108° | 0.039-0.076° | 4.8e-6 |
| Seam R2, round R4 | 0.086° | 0.085° | 0.127° | 0.021-0.067° | 5.0e-6 |
| Seam R2.6, round R4 | 0.087° | 0.085° | 0.121° | 0.023-0.070° | 5.2e-6 |
| Seam R2, round R1.9 | 0.086° | 0.085° | 0.118° | 0.023-0.052° | 2.5e-6 |

The patch is ruled between its exact sections, so its normal turns in steps
of about 0.09° along every boundary, as the equal-radius corner's did before
it became a smooth carrier (now under 1e-3° and 2e-7 in the fixtures).
Between sections the patch stays within `2e-5` of the radius scale of the
exact section (unit test).

## Recognition after the edit

Later edits (video step 7: the same side's round R4 -> 1.6; A3; A7) remove the
group again, so the recognizer must accept the variable corner. A measured read
of a station carrier now accepts radii that change smoothly from station to
station (at most 2% apart). Its sections are characteristic circles, so each
station's ball is recovered: the centre is where the envelope normal at a
contact (normal to the section circle and to the contact rail, the rail
direction from a chord-length three-point quadratic) meets the section axis,
and both contacts must name one centre. Each station is then measured
against its rails at its own radius, and continuity with the seam and torus
bands compares radii point by point. A variable carrier recognized as a band
(not a corner) is refused: it would have no one radius to re-fillet at.

The planner builds all concave runs of a group as one mixed-radius stage
(`fillet_cascade_radii`) when their radii differ, before trying the
one-radius splits.
