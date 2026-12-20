# Qualified solid plane sections

Tier: native

Two read-only queries share a boundary of straight segments and analytic
circle or ellipse arcs. The area uses the signed polygon and exact conic
segment integrals, with nesting parity for disconnected regions and holes.
Only the curves query discretizes arcs. The linear interpolation remainder
on an angular interval of width h is bounded by a h² / 8, with a the larger
semi-axis. Refuse requests beyond the chord budget.

For a closed solid the cut contains the union of the two one-sided limits.
An edge in the plane belongs to a side's limiting boundary when exactly one
incident wall extends to that side. A boundary present on only one side
survives the union where the other side is empty. For an inner shell only
the common interior of both limits is void, so a cavity end face remains
material. Isolated contacts enclose no area.

Qualify planar trims and complete analytic carriers before using them.
Reject unresolved trims, unsupported intersections, ambiguous joins and
open boundaries. The existing mutating section query retains its sampled
paths and its existing contract.

For a complete circular loft, accept a plane whose supplied normal is
exactly collinear with the stored cap axis. The transverse offset uses
the supplied coordinates before normalization. A direction scaled by a
power of two preserves alignment in normal floating-point range. Other
scales can introduce a small tilt that divides an end cap, in which case
the circular formula is unavailable. The control net, seams and all rim
uses must agree before the height interpolation applies. Shared stations
produce a single rim per loop. Material area includes the outer boundary
and removes its holes.

## Whole ellipsoids

A solid with one shell of four rational biquadratic quadrants can be
recognized as an affine image of the unit sphere. Each pair of adjacent
patches must share a complete meridian with opposite traversal. The four
patches must form one cycle between the same poles. Every control point,
weight and knot interval is checked, including the intermediate rows.
Knot spans must have a finite reciprocal and a representable interior.
Any stored trim in parameter space must trace the entire meridian at
the correct longitude. Lines and clamped splines with strictly monotone
control ordinates are supported.
The two meridian spans can have different parameter lengths.

For the map `center + M p`, a plane normal `n` pulls back to `Mᵀ n`.
Intersect the unit sphere with that plane and transform the circle back.
The resulting two radius vectors need not be perpendicular. The area
is π times the magnitude of their cross product. For curves, their
combined Euclidean norm bounds the second derivative, so the chord
budget covers the entire arc between each pair of samples. The budget
also covers control residuals and coordinate rounding.

This path declines poorly conditioned maps, unresolved contacts near
tangency and requests below placement precision. Separate shells and
partial trims remain subject to the existing section rules.
