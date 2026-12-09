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
in `shell_op.rs`). Exact certificates clear most pairs first (face boxes
apart, parallel planes, cylinders on parallel axes with disjoint or nested
sections, a plane clear of a cylinder it runs along, a planar face across a
cylinder's axis wholly inside it, one face's box wholly on one side of the
other's plane or wholly inside or outside its cylinder or sphere). The
pairs left are decided from the carriers and the faces' exact boundaries,
with no meshing, so the verdict cannot follow a mesh's resolution or a
seam's position: plane with plane (their common line), a plane square to a
cylindrical band's axis (a circle), a plane along it (two rulings), and
bands on parallel axes (their sections' crossing). A band is a cylinder
face between two rims, whole (closed by a seam) or partial (between two
axial side lines, as a shelled fillet corner is). The curve is cut
wherever it enters or leaves the neighbourhood of a boundary edge
(segments and coplanar arcs of a planar face, the rims and side lines of a
band) and each piece is classified once. Any other pair no certificate
clears (a cone, sphere, torus or NURBS face, a cylinder face bounded
otherwise, a plane bounded by a non-circular curve, a plane oblique to a
band, bands on skew axes) is
refused typed ("could not be checked for crossing itself") rather than
passed on an approximation. The contact margin is 1e-8 of the skin's
(axis-aligned) box diagonal at every scale: each face must reach more than
that past the other's carrier along its normal. It widens only to twice
the two faces' own placement error where that is larger (the spread of a
planar face's vertices off its plane, a band's rim scatter): in the turned
frame at 1e-3, where the miter grid ([B367](#b367)) scatters the pocket
rims by about 2e-8 absolute, to about 1.5e-5 of the diagonal (3.2e-7
absolute), and to 1.4e-8 turned at 1. The first version compared chordal
meshes with an absolute 1.6e-6 floor, and its review found side-by-side
pockets crossing by 1e-5 to 1e-4 passing (depending on the seam) and every
t in (0.25, 0.2508] s building at 1e-3; both are pinned now. The refusal is
`OperationsError::Unsupported { operation: "shell" }` ("the shelled body's
cavity skin crosses itself"), the vocabulary B365 uses: no new code, same
wire code and category on `shell`, `shellDetailed` and both batches, rolled
back by the shell's transaction. Cost, timed inside the check (opt-level
1, three runs on a shared machine): 0.09 to 0.14 ms on a 10 mm box (about
6 to 10 ms per shell), 0.55 ms on the opposed pockets at 0.2 (about 92 ms),
0.5 to 1.6 ms side by side at overlap −0.05, where two pairs reach the
exact decision (about 105 to 125 ms), 0.59 ms on a pocketed cylinder at 0.1
(about 115 ms) and 3.9 to 7.2 ms on a 40 × 40 plate with 16 alternating
pockets (about 700 ms): about 1 % of the shell or less. Planar and cylindrical faces
are boxed from their boundary edges (each arc by its exact extremes), which
holds them; `face_bounding_box` alone cost 2.5 ms on the opposed pockets and
18 ms on the plate. Witness:
`regress_b369_shell_opposed_pockets`: the opposed pockets refuse at
t = 0.2500001, 0.2500005, 0.250002, 0.2505, 0.251, 0.26 and 0.4 (times s)
at scales 1e-3, 1 and 1e3, in place and translated (turned: from 0.2500005
at 1, from 0.2505 at 1e-3), the serialized source unchanged, and hollow at
0.1 to 0.25 strictly valid beyond B368, closed at three deflections, at
the closed form, with ray-cast probes; the review's side-by-side pockets
(r1.5 top pocket to z = 2, bottom pocket from z = 4, 0.2 web, axes along
0, 0.3 and π/4) refuse at overlaps 3e-7, 1e-6, 1e-5, 1e-4, 5e-4, 2e-3 and
1e-2 at every scale in place and translated (turned where the shell
assembles it: from 5e-4 at 1e-3) and hollow at overlaps −0.05, −0.01 and 0
to the closed form; a crossing of 1e-7 s (about 0.7 of the margin) builds
at every scale and one of 2e-7 s (1.4 of it) refuses; a rectangular pocket
over a round one in a cylinder refuses from 0.2500005 and hollows exactly
to 0.25; a D-shaped pocket (its half-round wall a partial band) over a
round one refuses from 0.2500005 and hollows at 0.25; a blind bore from the
side beside a round pocket from the bottom (bands on skew axes) refuses as
undecidable past half the 0.2 web and hollows at 0.05. (A cone or sphere
witness is refused earlier by the shell's miter check, so it never reaches
the gate.) The wasm contract test
`shell_twin_refuses_a_crossing_cavity_skin_like_the_legacy_op` pins the
binding. No fuzz seed: the `modifier_ops` `Case` builds one stock with one
bore and cannot express two pockets. Measured along the way, not fixed: the
turned bodies at 1e-3 hollow 1e-5 to 1.8e-5 relative off their closed
forms and 3.2e-8 at scale 1 (B367's rounding, which a rotation does not
cancel), and the shell's assembler refuses the turned opposed body at 1e3
and the turned side-by-side body at 1 (angles 0 and 0.3) and 1e-3 (π/4) at
every thickness, legal or not
([#2279](https://github.com/esaueng/remus/issues/2279)). A plain closed
cylinder is refused by the fold-removal pass before the gate
([#2280](https://github.com/esaueng/remus/issues/2280)).
