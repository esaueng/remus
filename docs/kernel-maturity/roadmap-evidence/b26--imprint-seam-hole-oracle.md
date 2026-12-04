---
row: B26
---
**Fuzz Smoke 2026-11-29 (run 46261392165, `modifier_ops`, "fillet: dropped
inner wires") was the hole oracle's false positive, not a kernel defect
([#2143](https://github.com/esaueng/remus/issues/2143)).** The 26-byte seed
decodes under arbitrary 1.4.2 to an 8 × 1 × 1 box fused with a frustum
(r 8 → 5.5, h 5) laid along +X at (y 3, z −4). The box's end face sits flush
on the frustum's base disk, so the fuse leaves the disk an annulus whose one
inner wire bounds the box's coplanar end face (same plane, same outward
normal). The rolling-ball `fillet_v2` of the box edge (5,0,0)–(8,0,0) at
r 0.05 unifies the two faces into one full disk (`unify_faces_with_history`
in `fillet/rolling_ball.rs`). Replayed natively, the result is correct. The
removed volume equals the closed-form wedge (1 − π/4)·r²·3 = 0.001609514 to
1e-9 at two deflections. The merged disk measures π·8². Ray-cast probes on
both sides of the old seam are unchanged. The B-Rep is closed and validates
clean, and the mesh is watertight. Fix (harness only):
`fuzz/fuzz_targets/invariants.rs` adds `Census::holes`, which is the inner
wires less the same-domain imprint seams. An imprint seam is an inner wire of
a planar face where every edge is shared with exactly one other planar face
that has the same outward normal. `assert_holes_preserved` compares
`holes`, and `inner_wires` stays the Euler `L`. A real mouth's edges border
its bore wall, so a filled bore still fails. Tests:
`operations/tests/regress_fillet_frustum_boss_inner_wire.rs`, plus the
`modifier_ops` target's own tests `fillet_unifying_a_flush_fuse_imprint_is_not_a_dropped_hole`
and `a_drilled_bore_still_counts_both_mouths`. The seed is committed as
`fuzz/corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base`.
