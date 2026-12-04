---
row: B26
---
**Fuzz Smoke 2026-11-29 (run 46261392165, `modifier_ops`, "fillet: dropped
inner wires") was the hole oracle's false positive, not a kernel defect
([#2143](https://github.com/esaueng/remus/issues/2143)).** The 26-byte seed
decodes under arbitrary 1.4.2 to an 8 × 1 × 1 box fused with a frustum
(r 8 → 5.5, h 5) laid along +X at (y 3, z −4). The box's end face sits flush
on the frustum's base disk, so the fuse leaves the disk an annulus whose one
inner wire bounds the box's coplanar end face. The rolling-ball `fillet_v2`
of the box edge (5,0,0)–(8,0,0) at r 0.05 unifies the two into one full disk
(`unify_faces_with_history` in `fillet/rolling_ball.rs`). Replayed natively,
the result is correct. The removed volume equals the closed-form wedge
(1 − π/4)·r²·3 = 0.001609514 to 1e-9 at two deflections. The merged disk
measures π·8². Ray-cast probes on both sides of the old seam are unchanged.
The B-Rep is closed and validates clean, and the mesh is watertight. Fix
(harness only): `fuzz/fuzz_targets/invariants.rs` counts hole mouths per
flat patch (`Census::holes`, `hole_mouths`). Planar faces that share an edge
form a patch when they face the same way and every vertex of each lies on
the other's plane to 1e-9 of the body's size. Each patch contributes
1 − χ holes, where χ = V − E + Σ(1 − L_f). Curved faces count their inner
wires. `assert_holes_preserved` and `boolean_tree`'s `fuse(a, a)`
`assert_idempotent` both compare `holes`, and `inner_wires` stays the
Euler `L`. An earlier per-wire seam exemption on this PR was rejected in
review: a bore inside a collar split into coplanar sectors, and a 4e-5-deep
pyramid pocket whose walls are within 1e-9 of the top's normal, both read as
hole-free under it. Both are now pinned. Tests:
`operations/tests/regress_fillet_frustum_boss_inner_wire.rs`, plus the
`modifier_ops` target's own tests. The seed must reach the oracle battery
(`Outcome::Judged`), and a self-fuse that unifies the seed's seam must pass
the idempotence check. A drilled bore, a bore inside a split coplanar collar
and a shallow pyramid pocket each count their mouths, and filling them still
fails. The seed is committed as
`fuzz/corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base`.
