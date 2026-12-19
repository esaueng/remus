---
row: PERF-B07
---

Tier: core (compound cut produces a new solid in the live topology).
Disjoint through drills can share the original blank and one shell
splice. Blind holes and ambiguous or overlapping tool envelopes stay
on the general compound route. The 256-tool limit remains in force.

The ignored native test `boolean::local_cut_tests::disjoint_grid_timing`
times only the public compound call. Set `REMUS_GRID_GENERAL=1` for the
general solver. A single shared-host debug run on the 16 by 16 grid
(40 by 40 by 10 plate, pitch 2.5, radius 0.5) measured 27.6 ms and 262
new faces against 81.14 s and 1,030 new faces. Both checked against
the analytic volume. This is a local diagnostic comparison, with no
release, browser or protocol speed claim. The common blank's face
bounds are still visited per tool. Reuse of those bounds and peak
memory characterization remain open.

Core size checks include changes to the live session. Pattern operations
now share their existing journal finalization and result serialization.
Strict and relaxed validation share three passes while retaining their
different severities and closure rules. The two prepared-edit tables
each hold at most 16 values and use opaque monotonic handles independent
of storage order. The prepared-move test releases a middle handle and
exercises the surviving handles repeatedly. Run the journal pattern
regressions, strict and relaxed validation tests and the prepared move
and prepared group edit binding tests alongside the size policy.
