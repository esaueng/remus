# Rigid placement of selected supports

Tier: native

`remus_operations::multi_move::move_faces_rigid` accepts a proper rigid
placement in world coordinates. It moves infinite supports, so a translation
along a plane leaves that plane fixed. Neighbours extend or trim to the
common intersections. The scalar move APIs keep their own behaviour.

For a single shell of straight-edged planar faces, solve each three-plane
corner once. For translations, vertices travel linearly. Require a common
separating direction throughout the move for each unrelated vertex and
face and each pair of disjoint edges. This compares positions at equal
times, allowing the two sides of a notch to travel farther than its width.
For a tilt, qualify one moving plane on a convex solid by strict support
sidedness and preserved corner orientation. Refuse singular or inverted
corners and changes of incidence.

For a lateral through-hole move, recognize the complete cylindrical wall
including seam splits and its circular rims on the two caps. Require the
swept disks to clear the other stock planes. Translate the shared boundary
and carriers once on a deep copy. Reject other curved arrangements,
cavities and edits that would open, close or split a feature. Use a
topology transaction and validate the resulting solid before returning it.
