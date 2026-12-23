# Transport along a smooth spline

Tier: native

The in-place profile lies in the normal plane at the first path point.
Support open clamped polynomial cubics with simple interior knots and
single-span lines and quadratics. Keep the existing sweep defaults intact.

Use the exact cubic centre line and an adaptive polynomial approximation to
two transported axes. In path parameter, with velocity V, acceleration A
and twist per unit length q, each axis satisfies

    E' = (V × A / |V|² + q V) × E.

The first term turns only with the tangent, including at inflections.
Integrate length and the spin correction for the shortest rotation chart
by Gauss quadrature. Fit septic Hermite pieces from the endpoint frames
and their first three derivatives. Use the same affine map on every
rational profile pole and vertex. A closed edge has one shared seam.
The transported end sections supply two plane caps.

## Accuracy

Check the polynomial residual after multiplying the axis equation by
speed squared. Its degree is at most 13. On the cosine grid of 32
subintervals the nearest node in angle is at most pi/64 away. Bernstein's
trigonometric polynomial derivative inequality thus bounds its supremum
by three times the largest node norm (project onto the direction of the
maximum). Divide by a speed lower bound squared. Since the generator is
skew, the integral of the defect bounds the axis error from a common
initial frame. Budget this error over the path and the whole profile disk.
This is an absolute engineering accuracy target. The residual bound is in
exact arithmetic for the chosen twist rate. Floating point, profile endpoint
snapping and numerical arc length are outside that proof.

## Separation

Restrict the tangent directions to a common acute set and bound curvature
by the derivative control hulls on subdivided spans. For a fixed section
normal n, write theta for its angle with a later section normal. On the
ideal sweep, the advance along n is the integral of cos(theta) in arc
length. The later disk extends back at most R sin(theta), growing at
most R kappa cos(theta) per length. Thus R kappa < 1 separates every
pair of sections, including adjacent ones. Keep slack for frame and
derivative errors and refuse unresolved paths. This deliberately excludes
some valid returning paths. Require valid planar input loops and refuse
unsupported boundaries. Build transactionally.

For the fitted axes the same test has room to spare in exact arithmetic.
Each column has error at most 1e-6, so the fitted section's operator norm
is below 1.000002 and its unit normal N differs from T by less than 5e-6
(normalize the cross product). Per unit arc length the residual of each
column, times R, is at most 1e-5. Differentiating that cross product and
normalizing therefore adds less than 3e-5/R to the normal's rotation
under the skew generator. The generator's axial component rotates N
at speed at most 5e-6 times the twist rate, whose magnitude times R is
at most 100. Consequently R |N'| < 0.981 with the 0.98 bend limit.
Tangents have pairwise dot product above 0.0658 by the chord cone.
With n the first fitted normal of any pair, n·N exceeds 0.065 and
n·T exceeds n·N − 5e-6. This exceeds 1.000002 × 0.981 × n·N, the
bound on the rate of increase of the later disk's backward extent.
The argument applies across knot boundaries by continuity.

The geometry checks assume a valid planar face. The constructor checks
connectivity, planarity, the kernel's wire self-intersection test and,
for holes, certified loop nesting. The wire check samples circular arcs.
It does not prove simplicity for malformed input. Construction also
requires the resulting solid to pass the standard solid validator.
