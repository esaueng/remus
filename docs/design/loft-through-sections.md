# Smooth loft through circular sections

Tier: native

The Rust entry point `remus_operations::loft::loft_through` accepts placed
planar faces. The first effective plane normal defines positive height.
Require strictly rising parallel sections with circular loops, each tracing
one complete turn. Match holes by unique projected disk overlap between
adjacent sections. Reject unsupported or ambiguous profiles before building
the shell. Existing loft operations keep their behavior.

For fractional height t in each interval, blend transverse centers and
radii with s = t²(3 − 2t). Height itself varies linearly. The transverse
and radial derivatives vanish at both ends, so adjacent bands have the
same height derivative even for unequal spacing. A repeated profile sweeps
its exact extrusion. A common angular frame removes seam and split choices.

A rational quadratic circle supplies the angular rows of a cubic Bézier
surface. Duplicate each endpoint row one third of the interval toward
the other end along the height axis. The equal angular weights make this
exactly the stated blend. The seam follows the corresponding cubic column.
Share analytic circle edges between adjacent bands and the planar caps.
Check every stored endpoint increment against its intended vector using
both linear tolerance and a quarter of angular tolerance times its length.
This bounds derivative error relative to the rise even on very short bands.
If rounding exceeds either budget, refuse the construction.

The shared blend preserves positive radii and disk containment by convexity.
Require separation of each pair of holes over its whole relative center
segment, allowing for both radii. Refuse uncertain cases. Validate the
completed solid within the same topology transaction as construction.
