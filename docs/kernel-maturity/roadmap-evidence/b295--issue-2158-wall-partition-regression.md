---
row: B295
---
Regression [#2158](https://github.com/esaueng/remus/issues/2158) closed (2026-12-06). Bisected with
cold `ci-test` builds of edit-qualify at `8e68ca19` (before), `48d96977` (#2151 alone) and main:
#2151 alone reproduces every symptom (238/0–5, 745/0–5, 773/5 and 280/5 at the support-surface
gap, seeds 48 and 283 skipped at their chamfer); #2149 is not involved. A scoped
`SectionDropScope` probe reads `unrescued_partitions` = 1 in each failing face move (the
move boolean rung's slab fuse, whether a history move or the edit itself) and 8 in each failing chamfer (the analytic chamfer cutter's
booleans) at `48d96977`, and 0 at every step on main. Before #2151 these same uncertified wall
partitions built bodies that matched their twins, so the report was conservative for these
inputs, not wrong: nothing certified the partitions. The report is kept unchanged. The chart
rescues now certify these walls instead: [#2173](https://github.com/esaueng/remus/pull/2173)
(`d57c7c56`: straight sections, rulings and plain partial-turn walls) restored the 13 passes,
238/0's true `boss_detached` limit and both chamfer constructions;
[#2187](https://github.com/esaueng/remus/pull/2187) (`093c0a55`: overlapping section rings)
restored the OpenZCAD R5.001 cutter (`regress_lug_oversize_cutter.rs`). Seed 48 is skipped
again at its R1 fillet (`TrimmingFailure`), and seed 283's boss resize refuses
`wall_boundary_curve`, both as before #2151. The committed edit-qualify baseline records the
13 cases as passing. Pinned by `operations/tests/regress_issue_2158_wall_partitions.rs` (seeds
773/5, 238/1, 745/0 and the seed 48 and 283 chamfers: closed-form volumes to 1e-9, twins
built fresh for the three direct edits, strict validation, watertight meshes, ray-cast probes); all five fail at
`48d96977` with the issue's refusals and pass at `8e68ca19` and on main. Seed 280/5 stays
pinned in `regress_move_face_past_boss_slab_fuse.rs`. The chamfers' volumes are those of the
analytic cutter's corner closure (bevel ended flat at the corner vertex, a sliver of the boss
top clipped by the corner plane), bit for bit as at `8e68ca19`.
