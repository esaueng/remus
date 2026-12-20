# Parallel spline prism intersections

Tier: native

For a straight extrusion normal to a planar spline, a transverse crossing
between two projected profiles gives a ruling shared by their walls. A
section at a constant height uses the same projected crossings as the
edges of the cap. Only complete, unperforated rectangular wall domains
qualify. The planar cap may have holes.

Subdivision separates disjoint control hulls. For a potential crossing,
positive weights and the cone of control point differences bound the
directions of all chords. Two cones transverse in either orientation
admit at most one crossing. The parameter uncertainty uses a lower
bound on projected speed over the whole local control polygon. Adjacent
windows share a root only if their union still admits a single crossing.

Tangencies, uncertain intersections and exhausted subdivision budgets
return to general intersection. The browser keeps its existing path.

On a complete right wall, the builder clips a ruling against its two
constant-height profile rows. It reads the height of a skew profile chord
at the common perpendicular, which is invariant under rigid motion. The
test for a complete wall excludes already trimmed surfaces. For a
cylinder ruling meeting an ellipse transversely, the builder tests the
crossing with the ellipse's plane against the arc trim. This avoids
extending the ruling to the height of a chord on the opposite side.

A thin planar region between curved edges can be narrower than the
sagitta of their sampled chords. The native classifier retries its interior
sample at higher densities up to 32,768 points. It uses a new point only
when that point is inside the polygon and clears it by twice the largest
measured midpoint deviation. This is a sampling heuristic. When it
cannot resolve a better point, the original sample stands.
