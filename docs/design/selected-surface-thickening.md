# Selected-surface thickening

Tier: native

`remus_operations::thicken::thicken_faces` takes a solid, a nonempty set of
face handles and a signed distance. It returns only the material swept along
outward normals (inward for negative distances). The existing `thicken`
continues to sweep exactly one topological face.

A selection on a certified complete sphere names the entire smooth surface.
Its equator is an internal seam and generates no wall. The two radii bound
a new solid with an inward-facing cavity. Other single faces use the existing
exact planar and analytic sweeps. Reject unsupported joins or unqualified
same-surface seams before returning a partial sweep. Construction is atomic
and leaves the source unchanged.

Repeated picks count once. Empty selections, foreign handles and distances
within the kernel's zero tolerance are invalid. A spherical patch with a
real boundary, such as a hemisphere capped by a plane, retains that boundary.
A split spherical shell in a solid with voids does not pass the complete
sphere proof and is refused.

For two perpendicular rectangles sharing a full edge, the section normal
to the edge is an L. Measure each width from the edge along the negative
outward normal of the other face. Both widths must be positive at a convex
edge or both negative at a concave edge. Adding the signed thickness must
preserve each width's sign and leave its magnitude above linear tolerance.

The offset lines meet at the original corner plus the signed thickness times
the sum of the outward unit normals. Extruding this section along a convex
edge fills the outward corner and counts the inward overlap once. At a
concave edge the outward strips overlap and the inward corner needs filling.
Other multi-surface joins are unsupported.
