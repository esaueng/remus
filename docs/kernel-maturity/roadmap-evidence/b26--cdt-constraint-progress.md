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
