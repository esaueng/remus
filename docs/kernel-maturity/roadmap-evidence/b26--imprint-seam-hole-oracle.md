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
The B-Rep is closed and validates clean, and the mesh is watertight.

Fix (harness only, `fuzz/fuzz_targets/invariants.rs`), scoped to removing
this false positive: `assert_holes_preserved` fails only when BOTH the raw
inner-wire count and the per-flat-patch mouth count (`Census::holes`) drop.
- Patches join planar faces that share an edge and face the same way, when
  every boundary sample of each lies on the other's plane to 1e-9 of the
  SMALLER face's own size.
- A patch with k holes has χ = V − E + Σ(1 − L_f) = 1 − k.
- The patch count absorbs a coplanar merge such as this seam. The raw count
  keeps a correct draft that creases a patch across a mouth from failing.
- `fuse(a, a)` idempotence compares the patch count.

Every fill the raw count caught on `main` is still caught, except where
the patch count shows the drop was a coplanar merge.

Known limits, pre-existing in `main`'s raw-count oracle and out of scope:
- a fill whose mouth no face carries as an inner wire is not seen, such as:
  - a bore inside a collar split into coplanar tiles, at any depth (pinned by
    `a_fill_inside_a_split_coplanar_collar_is_a_known_blind_spot`);
  - a plug midway through a through-bore;
  - a mouth cut into a curved face's outer wire;
- the coplanarity floor of 1e-15 × the largest coordinate would merge
  features shallower than about 1e-3 on a body 1e12 from the origin. That is
  far outside the generator's placement range.

Review history:
- The first round's per-wire seam exemption missed a 4e-5-deep pyramid
  pocket.
- A body-sized tolerance missed a 1e-4-deep pocket in a 400 × 400 × 1e6
  block.
- A patch-only count rejected a correct 5° draft that creases a split top.
- Void probes rejected a correct blend in a bore corner and a correct draft
  of a split-cap hole wall.

Each of these is now a passing test in `modifier_ops`. The draft fixture
runs at 3°, because the kernel refuses the review's 12°: the taper would
fold the cap strip. The tests also cover the seed reaching the oracle
battery (`Outcome::Judged`), a self-fuse unifying its seam, and a drilled
bore. The native kernel side is
`operations/tests/regress_fillet_frustum_boss_inner_wire.rs`. The seed is
`fuzz/corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base`.
