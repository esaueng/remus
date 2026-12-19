# Orthographic solid drawings

Tier: native

`projection::project_drawing` returns visible and hidden polylines in one view.
It accepts the horizontal axis in world coordinates and orthogonalizes it
against the viewing direction. It keeps the origin fixed. The viewer looks along
the supplied direction. Both native passes receive the same chord deflection.

This entry point accepts planar line and circle boundaries, qualified circular
cylindrical bands and complete spheres. It refuses unqualified silhouettes,
including sampled clipping on fitted torus boundaries and traced spline
contours. Such contours remain available from the existing silhouette API
with its original quality disclosures. Projected curves are polylines.
Visibility is resolved by the native occlusion probes within their work
budgets. The drawing is intended for display. It does not establish an exact
visible-region decomposition for arbitrarily small occluders.

Coverage includes an oblique box, occlusion across disconnected components,
a drilled wall, the horizon of a sphere, direction scaling, invalid inputs,
and a notched torus whose clipped endpoint requires sampled trim data.
