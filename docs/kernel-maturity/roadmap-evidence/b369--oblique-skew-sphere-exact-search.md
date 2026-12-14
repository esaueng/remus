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
- Some cells are refused by the assembler before the gate, typed: #2279's
  arc tolerance for the groove and bores turned at 1e3, and "cylindrical
  face boundary is diagonal" for the ball turned at 1 and 1e3 and tilted
  at 1e3.

Unit tests in `curve.rs` check that each crossing between two witnesses is
found and that no gap or contact is refused. They also cover a constant
sine on a level (plane × sphere and a coaxial band × sphere), dips of
2e-9 and 5e-8 that pass against deeper ones that refuse (plane, band and
sphere against a sphere), and witness-proven oblique and skew crossings
inside the levels' window. On 120 random pairs, the
search crosses wherever a 50,000-point scan proves a crossing.

**Limits that remain:**

- cone, torus and NURBS faces are not checked;
- cylinder faces bounded otherwise, planar faces with ellipse or NURBS
  edges, and sphere faces whose witnesses disagree are not checked;
- the guarantee holds within the factor of two from the sine levels, away
  from the witnesses;
- near tangency, curved crossings shallower than about 3m pass.

In the probes, cone and torus pockets, elliptic-rim cylinders and
spherical dimples were refused earlier, by the miter construction or the
assembler.
