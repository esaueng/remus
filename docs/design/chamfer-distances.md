# Independent chamfer distances

Tier: native

The opt-in Rust operation `remus_operations::chamfer::chamfer_distances`
takes parallel nonempty slices of edge IDs and finite positive setbacks.
Each pick assigns one straight distance on both supports of its entire
chain. Equal assignments may overlap. Conflicting assignments fail.
The existing symmetric and asymmetric operations keep their own semantics.

## Exact scope

Qualify convex, single-shell polyhedra with planar faces, straight edges
and no holes or coplanar seams. At either end of a ridge, follow the
closest continuation within five degrees. All sharp ridges on a qualified
body are convex. Refuse unsupported transitions instead of beveling only
part of a chain.

Compute every cutting plane from the **original** pair of outward support
normals and the chain's setback. Intersect their inward half-spaces with
the body's polygons in a stable order. The two contact lines on the
supports are perpendicular offsets of the ridge, even at oblique ends.
The planes trim each other at shared corners, including three-way miters.
No intermediate solid is built. Each plane must isolate its original
ridge from every other original vertex. This conservative test can refuse
a bevel that would fit by running past a short edge at a kink. Reject
cuts that lose contact, collide away from a shared corner or collapse a
face. Check the resulting vertices against the intended polygons after
assembly so a small bevel cannot disappear when vertices are welded.

Use the same topology transaction, shell traversal, assembly, validation
and volume checks as the planar chamfer. A refusal leaves no partial
result. There is no mesh fallback, browser binding or change to tolerances.
