---
row: B369
---
**Done (2026-12-09, PR pending):** refused typed past half the web with the source unchanged; the true cavity (the union of the widened pockets) is not built. Root cause confirmed: the shell places each inner face from the miter
positions of its own vertices, so past half the web (t > 0.25) the top
pocket's widened floor (z = 3.25 − t) cuts the bottom pocket's widened wall
and the bottom roof (2.75 + t) the top wall. No face's loops cross, every
edge pairs up and each component is closed, so the B365 gate (strict
validation per face and per component) passes, and the body counts the
overlap of the widened pockets twice (183.371 at 0.4 by `solid_volume` and
`mass_properties` alike, against the true 180.537, the lens 9.447 × 0.3).
Fix: the shell's closing gate now also refuses a cavity skin two of whose
faces, sharing no vertex, pass through each other
(`crates/operations/src/shell_op/cavity_crossing.rs`, called from `gate`
in `shell_op.rs`): pairs are pruned by their conservative face boxes and by
exact carrier certificates (parallel distinct planes, cylinders on parallel
axes with disjoint or nested sections, a plane clear of a cylinder it runs
along, a planar face across a cylinder's axis wholly inside it), only faces
of a surviving pair are meshed (at the smaller of 1e-4 of the skin's
extent and 0.05 of the thickness), and a crossing is a mesh edge whose ends
lie more than `eps` (16 × the scale-relative linear tolerance) either side
of a triangle of the other face, piercing it more than `eps` inside that
face's own boundary, so contacts (the floor and roof coplanar at exactly
0.25) pass. The refusal is `OperationsError::Unsupported { operation:
"shell" }` ("the shelled body's cavity skin crosses itself"), the
vocabulary B365 uses: no new code, same wire code and category on `shell`,
`shellDetailed` and both batches, rolled back by the shell's transaction.
Cost, timed inside the check (opt-level 1): 0.05 ms on a 10 mm box,
0.35 ms on these pockets at 0.2, 0.4 ms on the B365 pocketed cylinder
(about 15 ms per shell) and 2.4 to 3.7 ms on a 40 × 40 plate with 16
alternating pockets (about 100 ms), all face boxes: no pair of any of them
is meshed. Without the carrier certificates the pocketed cylinder meshed
two pairs, 4 ms. Witness: `regress_b369_shell_opposed_pockets` (refusals at 0.251, 0.26,
0.3 and 0.4 at scales 1e-3, 1, 1e3, at the origin, translated and rigidly
turned, the serialized source unchanged; hollows at 0.1, 0.2, 0.24, 0.249
and 0.25 strictly valid beyond B368, closed at 0.1, 0.01 and the harness
deflection, `mass_properties` and `solid_volume` at the closed form, and
ray-cast probes in cavity, pockets, web skins and walls; a second witness
of the class, an r6 h6 cylinder with a rectangular pocket over a round
one, refused at 0.26 and 0.4 and hollowed exactly at 0.1 to 0.25), and the
wasm contract test
`shell_twin_refuses_a_crossing_cavity_skin_like_the_legacy_op`. No fuzz
seed: the `modifier_ops` `Case` builds one stock with one bore and cannot
express two opposed pockets. Measured along the way, not fixed: the
turned body at 1e-3 hollows 1.8e-5 relative off its closed form and 3.2e-8
at scale 1 ([B367](#b367)'s rounding, which a rotation does not cancel),
and at 1e3 turned the shell's assembler refuses every thickness, legal or
not ([#2279](https://github.com/esaueng/remus/issues/2279)). A plain closed cylinder is refused by the fold-removal pass before the gate ([#2280](https://github.com/esaueng/remus/issues/2280)).
