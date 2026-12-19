# Rectangular height-field solid

Tier: native

`remus_operations::primitives::make_height_field` builds a solid in the local
frame. The footprint is `[0, width] × [0, depth]` at z = 0. The caller supplies
a rectangular grid of positive B-spline coefficients indexed by u then v.
Each cubic knot vector has four zeros, interior knots in increasing order
with multiplicity at most three, and four ones. Dimensions and coefficients
must be finite and exceed the kernel's linear tolerance.

The top is one unit-weight bicubic surface. Each control coordinate in x or
y is the corresponding extent times the mean of the next three knots.
Linear reproduction gives x = width × u and y = depth × v throughout.
The nonnegative basis and partition of unity keep the top above the base.
Clamping makes each outer row or column the exact cubic edge of the top.
Each edge also bounds one planar wall. Retain the native edge parameter on
both faces and reverse traversal where required for outward winding.

Validate the grid and knots before touching topology, then build and check
the closed shell in one rollback scope. Placement uses existing solid
transforms. There are no browser bindings.

For area queries, `measure::solid_area_with_ruled_walls` uses the
property integrator on a polynomial bicubic patch with four straight
parameter-space boundary segments tracing the complete rectangle and
no inner wires. This also integrates the curved edges of its planar
walls. An incomplete trim or a non-unit weight keeps the previous
deflection-based path. Solids with only ruled walls and analytic faces keep
their original integration options.

The surface geometry is exact. Area uses numerical quadrature because
the length of the cross product of the two partials can change sharply
even within a single polynomial span. Split at the knots and refine the
order-20 Gauss rule to a relative estimator target. Divide deflection by
the diagonal of the patch's control box, clamp to [1e-12, 1e-9] and take
the smallest target across qualifying patches. The estimator measures
quadrature convergence. Exhausting 12 levels of refinement or the
integrator's work budget returns an error.
