# Batch ray distances on analytic solids

Tier: native

`remus_check::classify::solid_ray_distances` borrows one solid for a batch.
Prepare its outer and cavity faces once. Normalize each finite nonzero direction
before intersecting analytic supports, then test each forward root against the
closed face trim. Return sorted lengths in input ray order. Adjacent faces can
both report their shared rim. Isolated touches are optional.

Keep this traversal separate from point classification. Parity, replacement
rays and sampled freeform intersections cannot establish an all-hit answer
for the supplied line. Reuse the qualified root solvers and prepared trim
predicates where applicable. Refuse unsupported surfaces, ambiguous contacts
and unreadable trims for the batch so a partial answer cannot look complete.

The query excludes the origin. Planes use algebraic line, arc and complete
ellipse tests. Spherical caps use the rim plane and the existing hole test.
Cylinders, cones and ring tori use prepared UV loops for coordinate curves,
with separate handling for qualified elliptical cylinder bands and whole
ring tori. The BVH covers faces with conservative bounds. Every other face
is visited for every ray.

A certified single torus root is usable even at shallow incidence. An
unresolved window can contain several crossings, so it fails the query.
Quadric grazes can be omitted when a constant coordinate proves the ray
stays outside the interior. A ray along a wall, a coplanar candidate or a
ray origin whose coordinate spacing exceeds the linear tolerance can also
cause refusal.
