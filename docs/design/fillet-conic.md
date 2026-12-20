# Conic fillets on right prisms

Tier: native

`remus_operations::fillet::fillet_conic` takes edge handles, a common
straight setback and a shoulder fraction strictly between zero and one.
Qualify a single polygonal right prism by its two cap loops, the translated
vertex pairs and the planar quadrilateral walls connecting corresponding
sides. Every selected edge must be a full generator. Its only neighbours
at either end are perpendicular to it, so its tangent chain ends there.
Refuse other topologies, including split generators, instead of truncating
a chain.

In the cap plane move from the corner P along each incident segment by
the setback to A and B. Require positive remaining lengths even on a side
trimmed at both ends. Keep each triangle APB clear of nonincident sides
and other selected triangles. A positive-weight rational quadratic lies
inside this hull, so the same clearance holds along the entire sweep.
A convex corner removes material and a reentrant corner adds it.

Use clamped quadratic poles (A, P, B) and weights (1, w, 1) with
`w = rho / (1 - rho)`. The endpoint derivatives are 2w(P − A) and
2w(B − P), along the supports. At half parameter the point is
`(1 - rho)(A + B)/2 + rho P`. Extrude with spline preservation so both
cap trims and every section have that same parameterization and the
tangent planes contain the generator direction. Validate the closed shell
and solid inside a transaction. Refuse unresolved geometry without
substituting another blend or keeping a partial result.

The planar mass reader anchors its Green integrals at the first stored
edge. If roundoff prevents qualification, cycle the wire start through
the other vertices without changing any curve, trim or orientation.
Require a qualified integral on both caps. If none of the anchors works,
refuse transactionally so the reader never needs its chord polygon.
