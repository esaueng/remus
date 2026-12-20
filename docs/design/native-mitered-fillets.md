# Mitered fillets on rectangular ridges

Tier: native

The opt-in native operation `blend_ops::fillet_mitered` takes the same solid, edges and constant radius
as the fillet cascade. The radius must be finite and greater than the
kernel's linear tolerance. It uses the transactional rolling-ball builder with
exact planar supports. It does not change the public cascade, its engine
order, or the browser bindings.

Two straight runs on the same side of a shared plane meet at a sharp
perpendicular third edge. With equal radii their cylinders intersect along
an ellipse in the plane bisecting the two edge directions. Trim both runs
to that plane. The shared contact is one radius from each wall. The other
contact lies one radius along the sharp edge. No corner face is needed.

* At an outside rim or a pocket floor, check space for both inset contacts
  before removing the axial setbacks.
* At a reflex rim or rectangular post foot, extend the cylinders past the
  vertex. The post's base must accommodate the square corner of the fill.
  Conservatively require straight base boundaries clear of a disk of radius
  √2 r around that vertex, excluding the two selected edges. This may
  refuse a tight but feasible fit.

Refuse unsupported junctions and failed exact trims without retrying a
different corner convention. This mode targets planar right-angle chains
with at least one two-edge turn and no higher-order junctions. It does not define a new
rule for three-way blends, variable radii, or oblique posts.

For a section at distance z from wall contact, the cut or fill has width
w = r − √(r² − z²). Integrating w over [0,r] gives (1 − π/4)r² per unit
length. Each inset corner subtracts the overlap ∫w² dz = (5/3 − π/2)r³
and each extended corner adds it. These signed volumes and points on
both sides of the crease distinguish the construction from a spherical
corner with a ledge or a horn torus.

## Choosing the corner convention in a single call

The native `blend_ops::fillet_cascade_mitered` selects the elliptical mitre
before building geometry. The whole expanded selection must consist of
straight planar ridges with at least one rectangular turn. Each such turn
must have two selected edges of the same convexity and exactly one sharp
edge at a trihedral vertex. An inset turn and an extended turn can occur
on the same contour. The two outgoing directions have equal signs against
the opposite wall normals precisely when both edges turn the same way on
the common plane.

Other selections, including all-edge box rounds, curved chains and bodies
with cavity shells, retain the ordinary cascade. Once the operation has
selected mitres, a clearance or trim failure is final. The caller never
receives a smooth corner as a fallback for an infeasible mitre.
