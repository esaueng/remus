---
row: B367
---
**Done (2026-12-09, in the B369 PR #2281):** the miter now starts from the
stored outer point. Phase 2 of `shell_op.rs` still keys each outer vertex by
`quantize_pt`, to pool the normals of the faces that meet there. It now
passes `compute_miter_offset` the outer point stored under that key
(`outer_rep`), not the point rebuilt from the key, as the coaxial-bore
repair beside it already did. Measured on rigidly turned bodies at scale
1e-3, before and after: the arcs of one cavity rim spread 6.8e-8 to 8.4e-8
along their cylinder's axis, now 7e-17; planar cavity faces' vertices sat
8.6e-8 to 9.2e-8 off their planes, now 1.1e-16; inner planes, and the
boundaries of inner planar faces, sat 2e-8 to 4.3e-8 into a widened
cylinder they only touch, now 1e-18. The last two were measured on the B369
review's bodies (a 3 × 3 pocket beside a round one at t = 0.1, and a
filleted pocket beside a round one at t = 0.5). That displacement made the
[B369](#b369) crossing check refuse legal contacts at 1e-3, depending on the
turn about z. The rounding was also the cause of the refusals reported in
[#2279](https://github.com/esaueng/remus/issues/2279) (which stays open: the
review of this change found two turned placements still refused before the
gate, the skew bores at 1e3 and the rounded-rect body with a pocket, top
open, about one skew axis, as on `main`), where the assembler
refused some turned cylinder bodies at every thickness ("cylindrical face
boundary is diagonal or degenerate in parameter space"). The turned opposed
pockets at 1e3 and the turned side-by-side pockets at every scale and angle
now assemble and hollow to their closed forms. Exit, in
`regress_b367_shell_inner_points_unrounded`: the B365 pocketed cylinder (r6
h6, blind r1.5 pocket 4.27 off the axis) hollowed closed at 0.05 reads its
closed form to 1e-9 relative by `solid_volume` and by `mass_properties`. It
does so at scales 1e-3, 1e-2, 1 and 1e3, in place, moved and turned. Without
the fix `solid_volume` is 4.5e-5 off at 1e-3 and the test fails.
`regress_b365_shell_hollow_validation` now also checks `solid_volume` below
unit scale, where it was skipped. `regress_b369_shell_opposed_pockets` drops
its turned-frame volume allowances (1e-4 at 1e-3, 1e-7 at 1) and its #2279
skips: every placement is held to the 1e-9 bound used in place.
