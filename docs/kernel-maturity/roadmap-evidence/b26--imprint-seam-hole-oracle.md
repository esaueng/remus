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
(harness only, `fuzz/fuzz_targets/invariants.rs`): no loop count is
grouping-independent, so `assert_holes_preserved` combines two counts with
geometric probes. It fails only when BOTH the raw inner-wire count and the
per-flat-patch mouth count (`Census::holes`) drop. The raw count misreads
imprint seams, and the patch count misreads a crease across a mouth. It
also fails when a void probe taken under one of the input's flat-patch
boundary loops (`mouth_voids`) is inside the result. Each probe is pushed
1e-4 of the loop's size below the patch and certified `Outside` the input
first. Patches join planar faces that share an edge and face the same way
when every boundary sample of each lies on the other's plane to 1e-9 of the
SMALLER face's own size. A patch with k holes has χ = V − E + Σ(1 − L_f) =
1 − k. `fuse(a, a)` idempotence compares the patch count. Two review rounds
on the PR found these holes in earlier versions, and each is now a test:
- a per-wire seam exemption missed a bore inside a collar split into
  coplanar tiles and a 4e-5-deep pyramid pocket;
- a body-sized coplanarity tolerance missed a 1e-4-deep pocket in a
  400 × 400 × 1e6 block;
- a patch-only count rejected a correct 5° draft that creases a split top
  across a through-hole.

The `modifier_ops` tests also cover the seed reaching the oracle battery
(`Outcome::Judged`), a self-fuse unifying its seam, and a drilled bore. The
native kernel side is `operations/tests/regress_fillet_frustum_boss_inner_wire.rs`.
Known limit (pre-existing): a curved face's mouth cut into its outer wire
is not counted, for example a cross-drilled bore across a split of a
cylinder into half-cylinders. Mouths on curved faces get no void probe. The
seed is committed as
`fuzz/corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base`.
