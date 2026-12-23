# Chamfer selection by turn angle

Tier: native

A caller may request a symmetric chamfer that follows a connected edge
chain with a specified maximum turn in radians. The explicit selection and
the existing tangent-chain command retain their defaults.

Walk from each seed in both directions. At a vertex compare the incoming
tangent with each outward tangent, allowing for descending curve domains.
Choose the smallest turn within the limit among compatible edges of the
same convexity. Resolve exact ties by edge ID. Visit each directed step
once, keeping one copy of each selected edge. A closed edge is its own loop.

The convexity test uses the kernel's oriented material frames. This covers
regular edges with consistent convexity. It does not certify sign changes
along a freeform edge. Unresolved continuation must not silently select a
partial bevel. Selection is read-only. The existing chamfer builder handles
the resulting edge set in one operation, with its usual restrictions on
runouts, intersections and corner geometry.
