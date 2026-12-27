---
row: B304
---

Fixed: a rational quadratic spline that trims a plane face along a circle or an
ellipse became the pcurve as written. It traces the conic at a speed of its
own, so no use of it is SameParameter, and an untrimmed one of the whole conic
passes the edge's vertex at both its ends, so an open arc could be bound to the
rest of the conic. Where the spline provably traces the edge's conic and covers
the use, the pcurve is now the conic itself in the edge's parameter; any other
spline is bound as before (`crates/io/tests/step_planar_conic_pcurves.rs`). Two
boolean tests on such an import excused its caps as unproved
(`regress_issue_1242_swept_tube_cut.rs`,
`regress_issue_1833_crossing_sweeps_cut.rs`); their results now validate clean.
Resizing a fillet of an imported plate was refused for the same reason and is now
exact (`crates/io/tests/resize_blend_step.rs`).
