---
row: B26
---

Tier: core (constraint recovery in the live Boolean analysis mesh).
The independent three-point case exercises mutually near-collinear
segments at the duplicate tolerance. It does not establish the cause
of the earlier unseeded B26 finding 18.

`crates/math/src/cdt/tests/collinear_index.rs` isolates the previous stack
overflow in a subprocess. It checks plain and Hilbert insertion, both
endpoint orders, scan and index lookup, a rigid move, and three scales.
The constrained triangle survives exterior removal with its original
vertices and positive winding. Further tests exercise 39 successive
crossings, a failed crossing after a recoverable prefix, and distinct
vertices with nearly equal parameters. Missing edges that need more
than one flip or require new points can incur a scratch copy of the CDT.

The cross-hole fillet regressions in
`regress_issue_2129_rim_round_cross_hole` also exercise a seam whose
first hole vertex lies inside the endpoint exclusion of the original
long segment. If ordinary flip recovery stalls, an existing vertex
strictly inside the piece and exactly collinear with it can split that
piece before midpoint bisection. The pending work stays iterative and
shares the same progress and rollback guards. The four-point seam
test checks both directions and both index policies, verifies all three
mesh edges, and requires no new vertices.
