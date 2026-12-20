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

## Skew axes and oblique caps

A planar cap that is oblique to a right wall meets the wall in the wall's
profile projected onto the cap's plane along the axis. That projection is
a rational curve with the profile's knots and weights. It is cut where
the plane crosses the wall's two rows and where the cap's own edges cross
the wall, and those edge crossings are certified as for parallel prisms.
Each piece is kept when its middle lies between the rows and inside the
cap. A sloping edge crosses a wall at its plan crossings with the
profile.

Two right walls with skew axes `Da` and `Db` meet where `m · Ca(v) =
m · Cb(w)`, with `m = Da × Db`. Each profile's scalar projection is split
into monotone cells at its span junctions and at the roots of its
derivative. Those roots are isolated by Bernstein subdivision with a
rounding guard. Within a pair of cells whose ranges overlap, the zero set
is a single arc, and its heights along both axes are given in closed form.
The arcs are chained cell to cell. They are cut where either wall's rows
cross the other wall, using the crossings phase EF reads for those row
edges. A piece is kept when its middle lies between both walls' rows.

The kept section is fitted as a cubic interpolant. Its distance to both
carriers is measured at three points of every span and refined until it
is within a sixteenth of the linear tolerance. This is a sampled
measurement, not a bound. The skew path declines in the following cases,
and each falls back to the general intersection:

- nearly parallel axes;
- a cap within a thousandth of parallel to the axis;
- span junctions of both profiles at one height;
- a cut within the margin of a row or side ruling;
- a piece ending on a side ruling within the margin of a row, of the
  other wall's side ruling or of the cap's boundary. A row or edge that
  meets the carrier just past a side ruling lies outside the profile's
  domain, where neither the crossings nor phase EF look;
- a fit target finer than 256 rounding units of the coordinates'
  magnitude (with the boolean's target of a sixteenth of the linear
  tolerance, parts beyond about 1e5 from the origin). The target is never
  loosened to fit;
- a closed loop that no row cuts.

The fuse acceptance compares each operand's box with the result's. A
whole wall's control hull can stand off the wall by more than the
acceptance margin, while the result's pieces of that wall have tighter
hulls. Before the acceptance refuses, it halves the operand's NURBS
patches until each piece's hull lies within the result's box. A corner
of a piece outside the box, or an exhausted budget, still refuses. Only
the operand is read tighter: the result's box is still its measured box,
whose NURBS faces are bounded by their trimmed control hulls. The gate
therefore holds the operand's points within that box, not within the
result's material. A result missing part of an operand that lies inside
the hulls' stand-off passes this gate, as it would any box comparison.

Strict validation refuses a shell whose components overlap. Its overlap
reading meshed each NURBS face over its whole carrier. When a cut leaves
two lumps, a wall cut short in one lump has a carrier that runs on through
the other lump, so lumps that stand apart read as crossing ("shell is
disconnected"). This also refused a parallel prism cut in two by a slanted
band. The reading now triangulates a NURBS face with no inner wires
inside its own boundary, as the solid mesher does. If that triangulation
fails or is empty, the reading falls back to the carrier's mesh, as before.
Only the overlap reading changes; display and other standalone face
meshes still use the whole carrier.
