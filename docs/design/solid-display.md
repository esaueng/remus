# Solid display

Tier: native

`tessellate::solid_display` is an opt-in Rust query for a valid, oriented,
closed manifold solid. It takes a positive finite chord tolerance in model
units and uses the native angular default. Existing mesh APIs stay unchanged.

Use the grouped solid tessellator's shared positions and face order. Reindex
each group locally, evaluating outward carrier normals with face orientation.
At a cone tip each incident triangle gets its own copy, shaded at the ruling
between its two other corners. Check directed closure and winding before
returning a display.

Walk unique topology edges and sample their authoritative trims with the
native edge sampler. The circular chord budget includes the ideal sag plus
the larger of the two distances from evaluated trim ends to stored vertices.
Refuse a polyline if this conservative sum exceeds the requested tolerance.
Omit collapsed poles. Return repeated uses by one face as separate seam
polylines. For two distinct faces keep both face indices and the minimum
and maximum signed turn at polyline vertices in radians.

Orient the tangent t along the first face boundary with the face on the left
as seen from outside. Determine planar loop directions from wire winding,
the outward normal and whether the loop bounds a hole. On curved faces
apply face reversal to the stored traversal. Require opposite directions
for a signed turn. Use the outward carrier normals a and b to compute
`atan2(t · (a × b), a · b)`. Convex turns are positive. This local test is
independent of nearby holes and wall thickness. Use the kernel angular
tolerance for tangency. A zero turn is a split only if the two supports
also coincide, so a tangent fillet remains a real edge.

The initial domain is analytic planes, cylinders, cones and spheres with
line and circular boundaries, including planar holes and cylindrical rounds.
Each edge must have two uses and one material sense throughout. A real
edge ending at a cone tip has no unique normal there and is refused.
The native per-edge and grid limits apply, plus aggregate limits of
1,000,000 polyline points and 2,000,000 triangles.
Refuse unsupported geometry, unresolved normals or turns, inconsistent meshes
and exhausted sampling budgets. No mesh-derived shading or substitute geometry
is used. Tolerance controls tessellation density, as in grouped tessellation.
