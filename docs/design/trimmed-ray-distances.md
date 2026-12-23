# Batch ray distances on trimmed solids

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

The query excludes the origin. The BVH covers faces with conservative
bounds. Every other face is visited for every ray.

The planar reader first tries the existing algebraic winding test, rotating
the in-plane casting direction when a circular endpoint is ambiguous. For
partial conics and rational spline trims it bounds each projected span
against its chord and subdivides if that bound reaches the query. A
chord cannot serve as a boundary witness. The native spherical reader also
uses great-circle, two-plane, qualified arc and stereographic predicates.
Near a cut plane it tests the sign at the appropriate quadratic root with
floating-point expansions, declining arithmetic outside their range.

Cylinder and cone walls with fitted cuts use rational Bézier spans along a
ruling. Complete meridian or parallel circles on a ring torus can define a
band by their traversal directions. A ray may cross both faces incident to
a rim. A plane-side test on the rim circle distinguishes actual incidences
from uncertain near misses.

A spindle torus has two sheets. For major radius `R`, tube radius `r > R`
and centre `c`, the sign of `|p - c|² - (r² - R²)` identifies the sheet
at a regular point `p`. Bound this expression over each complete trimmed
circular arc, including its interior extrema, edge tolerance and rounding.
Require one sign across the boundary and a matching angular chart. Horn
tori and trims that cannot establish a sheet are unsupported.

For each isolated root, include the width of the root interval and the
rounding of the reconstructed point in the sign test. A root on the other
sheet is outside the face. Near the singular axis, discard an uncertain
root only if the face's clearance excludes the whole interval. Otherwise
refuse the batch. The native query prepares this chart locally so point
classification and the browser kernel keep their existing behavior.

A ruled surface needs all four trim sides, with either a bilinear net or
complete degree-two Bézier spans across the rulings. Interval Newton
isolates projected determinant roots and bounds each forward distance.
A shared ruling at a span join has one owner. A split requires a certified
nonzero determinant or strict separation from the ruling, so a split cannot
drop or duplicate a crossing. Unresolved contacts, partial patches and
other freeform carriers still refuse the batch.

A certified single torus root is usable even at shallow incidence. An
unresolved window can contain several crossings, so it fails the query.
Quadric grazes can be omitted when a constant coordinate proves the ray
stays outside the interior. A ray along a wall, a coplanar candidate or a
ray origin whose coordinate spacing exceeds the linear tolerance can also
cause refusal.
