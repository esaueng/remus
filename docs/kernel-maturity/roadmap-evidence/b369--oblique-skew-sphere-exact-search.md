---
row: B369
---
**Follow-up (2026-12-13, #2284, no state change):** the cavity-crossing
gate searches the oblique and skew curves exactly and now checks sphere
faces. Before this change, `main` (76bbf38c0) returned closed, strictly valid
hollows that count a crossing loop twice:

- a box with a V-groove over a bore, at contact + 2e-6 to 2e-5, where the
  old check sampled the plane × band ellipse at 256 angles and missed the
  loop between two of them;
- two bores on perpendicular axes 2.2 apart, at 0.1 + 2e-6 to 3e-5, where
  the skew quartic was likewise sampled;
- a ball-ended pocket over a flat-roofed pocket, at 0.26, 0.3 and 0.4,
  where the check ignored sphere faces.

The fix is in `shell_op/cavity_crossing/curve.rs`. Each curve is traced by
one angle. Every clearance condition is a function of that angle,
evaluated as a forward-mode jet with a running rounding bound and as a
majorant. Roots are isolated by bisection with a second-order Taylor test
that uses a third-derivative bound. The range is cut at every root of
every condition, and each piece's midpoint gets the pointwise proof. The
search runs in sine levels that halve down to 8m/r, so any point clear of
both faces' boundaries by twice the reach its meeting angle needs is
found. Skew bands and band × sphere use the resultant of the ruling
quadratic, restricted to arcs where its discriminant is non-negative.

A sphere face is modelled as a cap: the sphere cut by the planes of its
boundary arcs. Two independent witnesses must agree on each plane's side:

- the winding, counter-clockwise about the sphere's own normal whatever
  the face's `reversed` flag;
- the face's tessellation.

If they disagree, the face is not checked, so a cap is never modelled as
the rest of its sphere. A reversed cavity hemisphere with a single rim was
the failing control: taking its side from the `reversed` flag picked the
complement. The unit test keeps that control and checks that the
complement fails the mesh witness.

The search budget is 600,000 evaluations per pair. The shell bodies used
at most about 8k; the unit tests used up to 112k.

Review hardening (same PR):

- A condition that cannot vary is skipped. This covers a constant sine
  along a circle, including a sine exactly on a level, which used to
  exhaust the isolation. A sphere centred on a band's axis is searched as
  two circles.
- Every pair the search passes or abandons is also visited at 256
  witnesses: the old sampler for oblique and skew pairs, and the pair's own
  curve for sphere pairs. Crossings proven between one and two times their
  need (the levels' window) are therefore refused as before, and a sphere
  pair never passes silently.
- A point proves a crossing only where the carriers meet at a sine of at
  least `sqrt(6 m / r)`, besides `need < r/4`. Walking `need` across the
  curve, the overshoot `2m` loses at most `(14/3) m² / (r sin²)` to
  curvature, so the depth stays above `m`. Before this, a sphere dipping
  2e-9 through a plane (t = 0.250000001) was refused at a sine of 5e-5.

All three were reproduced on e58f2be2b and are covered by the regressions
below.

Scoped recheck hardening (same PR), each reproduced on 2031a0a5a:

- The `sqrt(6 m / r)` floor passed the ball over a roof at t = 0.25 +
  8.5e-8 to 2e-7, an overlap of 1.7e-7 to 4e-7 against a margin of
  1.46e-7. Circles of constant angle (plane or sphere against a sphere, a
  sphere about a band's axis) are now searched at the exact reach within
  which each face passes `m` beyond the other on both sides. The depth
  along a straight line or a great circle is computed in closed form, so
  they refuse from the margin; the 2e-9 control still passes.
- The coaxial tolerance grew with the band's distance from its origin
  (1.4e-3 at 1e11), so a sphere 2e-4 off the axis was snapped and falsely
  refused. Bands are re-parameterised near the other carrier, the offset
  is measured square to the axis, and only a centre within a quarter of
  the margin is snapped. The offset is added to the clearance, and twice
  to the margin.
- A sphere 1e-9 off a band's axis with a sliver trim exhausted the budget
  on the near-constant sine, and the 256 witnesses missed the sliver. Each
  condition now has its own share (100k per level). A condition that runs
  out leaves the pieces the trims' own conditions cut to be tested, and a
  ruled curve whose branch points are not all found is searched over the
  whole range.

**Tests:** `regress_2284_shell_oblique_skew_crossings.rs` covers all three
bodies at scales 1e-3, 1 and 1e3 (the ball at 1e-2, because the boolean
that builds it fails at 1e-3), placed at the origin, moved, turned and
tilted.

- Each body is refused typed just past its contact, with the source
  fingerprint unchanged.
- At and just short of contact, each body hollows strictly valid, closed at
  three deflections, with mass within 1e-9 of the closed form.
- With the roof at 2.14115427318801066 and t = 0.3 (meeting sine exactly
  one half, 0.24 deep), and the roof nudged 1e-11 either way, the ball is
  refused.
- Past contact within the margin (ball + 1e-9, groove and bores + 1e-8),
  every body still hollows exactly.
- The ball over a roof refuses at overlaps of 1.7e-7, 2e-7 and 4e-7 and
  hollows at 1e-7 and 1.3e-7 (margin 1.46e-7), at every scale and
  placement.
- The groove and bores turned at 1e3 now reach the cavity check. The
  placement correction keeps their rim arcs within tolerance, so the
  earlier #2279 assembly refusal no longer applies to those cells.
- The assembler still reports a diagonal or degenerate cylindrical face
  boundary before the gate for the ball turned at 1 and 1e3 and tilted
  at 1e3.

Unit tests in `curve.rs` check that each crossing between two witnesses is
found and that no gap or contact is refused. They also cover a constant
sine on a level (plane × sphere and a coaxial band × sphere), dips of
2e-9 and 5e-8 that pass against deeper ones that refuse (plane, band and
sphere against a sphere), and witness-proven oblique and skew crossings
inside the levels' window. The recheck adds a depth sweep at 0.9 and 1.2 times the margin for plane, coaxial band and sphere against a sphere. It also covers a band parameterised from z = -3, 1e6 and 1e11 at three angular origins, and a sliver trim on a sphere 0, 1e-9, 1e-6 and 1e-4 off the axis at four angular origins. On 120 random pairs, the
search crosses wherever a 50,000-point scan proves a crossing.

**Limits that remain:**

- cone, torus and NURBS faces are not checked;
- cylinder faces bounded otherwise, planar faces with ellipse or NURBS
  edges, and sphere faces whose witnesses disagree are not checked;
- the guarantee holds within the factor of two from the sine levels, away
  from the witnesses;
- near tangency, crossings on curves of varying angle with a curved
  carrier (oblique or skew bands, a band against an off-axis sphere) pass
  if they are deeper than m but within about 3m; circles of constant angle
  are exact down to m.

In the probes, cone and torus pockets, elliptic-rim cylinders and
spherical dimples were refused earlier, by the miter construction or the
assembler.
