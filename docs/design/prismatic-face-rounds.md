# Face rounds on right prisms

Tier: native

The Rust operations `fillet::fillet_faces` and `fillet::full_round` return a
new solid. They accept distinct wall faces on a single polygonal right
prism, in any frame. The first operation removes a convex corner, including
any intervening planar bevels. The second replaces the common middle wall
of a rib. There is no edge-chain propagation.

Find the section from shared cap edges and check every wall against the
translation between caps. Work in cap order with material on the left.
For a specified radius, intersect the two support lines offset inwards.
For a full round, a turn through angle θ consumes r tan(θ/2) of the middle
edge. The two setbacks must sum to its length. This also gives half the
width on parallel walls. In both cases the radial directions are the wall
normals. Reject contacts beyond the trims, collapsed supports, and arcs
that would add material across a bevel.

Sweep the new line and trimmed-circle boundary with the existing analytic
extrusion builder. Validate the result inside the topology transaction so
a failed build leaves the source untouched. This first implementation
excludes holes, curved input, oblique sweeps, and nonconvex replacement
chains. No changes to tolerance policy, browser bindings or stored formats.
