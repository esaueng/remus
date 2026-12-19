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
