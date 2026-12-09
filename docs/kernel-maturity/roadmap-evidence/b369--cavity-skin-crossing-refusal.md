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
faces, sharing no vertex, are proven to pass through each other
(`crates/operations/src/shell_op/cavity_crossing.rs`, called from `gate`
in `shell_op.rs`). Only a proven crossing is refused: a pair neither
cleared nor proven to cross passes, as on `main`, so no hollow whose skin
does not cross is refused. Exact certificates clear most pairs first (face
boxes apart, parallel planes, cylinders on parallel axes with disjoint or
nested sections, a plane clear of a cylinder it runs along, a planar face
across a cylinder's axis wholly inside it, one face's box wholly on one
side of the other's plane or wholly inside or outside its cylinder or
sphere). Decided exactly from the carriers and the faces' exact
boundaries, with no meshing: plane with plane (their common line), a plane
square to a cylindrical band's axis (a circle), a plane along it (two
rulings), and bands on parallel axes (their sections' crossing). A band is
a cylinder face between two rims, whole (closed by a seam) or partial
(between two axial side lines, as a shelled fillet corner is). The curve
is cut wherever it enters or leaves the neighbourhood of a boundary edge
and each piece is classified once. Proven where found, at 256 evenly
spread points of the band and each point checked exactly (inside both
faces, farther than 2 m / sin(angle) from their boundaries): a plane
oblique to a band (an ellipse) and two bands on skew axes. Not checked:
cones, spheres, tori, NURBS faces, cylinder faces bounded otherwise and
planar faces with a non-circular edge; those pairs, and oblique or skew
crossings the sampled points miss, are the residual wrong-success class,
owned by [#2284](https://github.com/esaueng/remus/issues/2284). The contact
margin m is 1e-8 of the skin's extent (twice the farthest skin vertex from
the vertices' centroid, which no rigid placement changes) at every scale:
each face must reach more than m past the other's carrier along its
normal. It widens only to twice the two faces' own placement error where
that is larger (a planar face's vertices off its plane, half the spread of
a band's rim arcs along its axis), which since [B367](#b367) is fixed in
this PR is floating-point rounding (under 1.1e-16 at 1e-3, turned), so the
margin is the same fraction of the body in every placement and there is no
absolute allowance. Before that fix the shell's absolute 1e-7 miter grid put
rim arcs 7e-8 to 8.4e-8 apart along the axis, planar vertices 8.6e-8 to
9.2e-8 off their planes, and inner planes and their boundaries 2e-8 to
4.3e-8 into cylinders they only touch in turned frames at 1e-3, so the
check both passed crossings up to 1.5e-4 s there and refused legal
contacts depending on the turn about z (the third review's bodies below).
The
first version compared chordal meshes with an absolute 1.6e-6 floor, and
its review found side-by-side pockets crossing by 1e-5 to 1e-4 passing
(depending on the seam) and every t in (0.25, 0.2508] s building at 1e-3.
The second refused every pair it could not decide exactly, and its review
found legal hollows `main` builds refused, some only when turned about z
(a drafted enclosure with a bore, a chamfered edge over a pocket, two bores
on skew axes) because the box certificates are tighter in some frames than
others; with unproven pairs passing, a certificate only saves work, and
every verdict is placement-invariant. The refusal is
`OperationsError::Unsupported { operation: "shell" }` ("the shelled body's
cavity skin crosses itself"), the vocabulary B365 uses: no new code, same
wire code and category on `shell`, `shellDetailed` and both batches, rolled
back by the shell's transaction. Cost, timed inside the check (`ci-test` profile, opt-level 1, three runs
on a shared machine): 0.02 to 0.04 ms on a 10 mm box (2 to 3 ms per
shell), 0.1 to 0.2 ms on the opposed pockets at 0.2 (14 to 34 ms), 0.15 to
0.3 ms side by side at overlap −0.05 (13 to 38 ms), 0.1 to 0.15 ms on a
pocketed cylinder at 0.1 (12 to 15 ms), 0.7 to 2.9 ms on a 40 × 40 plate
with 16 alternating pockets (86 to 186 ms), and 0.06 to 0.36 ms on the
round-2 witnesses, turned or not, where the oblique and skew proofs run
(6 to 27 ms): at most about 2.5 % of the shell. Planar and cylindrical faces
are boxed from their boundary edges (each arc by its exact extremes), which
holds them; `face_bounding_box` alone cost 2.5 ms on the opposed pockets and
18 ms on the plate. Witness:
`regress_b369_shell_opposed_pockets`: the opposed pockets refuse at
t = 0.2500001, 0.2500005, 0.250002, 0.2505, 0.251, 0.26 and 0.4 (times s)
at scales 1e-3, 1 and 1e3, in place, translated and turned, the
serialized source
unchanged, and hollow at 0.1 to 0.25 strictly valid beyond B368, closed at
three deflections, at the closed form, with ray-cast probes; the review's
side-by-side pockets (r1.5 top pocket to z = 2, bottom pocket from z = 4,
0.2 web, axes along 0, 0.3 and π/4) refuse at overlaps 3e-7, 1e-6, 1e-5,
1e-4, 2e-4, 5e-4, 2e-3 and 1e-2 at every scale in place, translated and
turned, and hollow at overlaps −0.05, −0.01 and 0 to the closed form to
1e-9 in every placement; a crossing of 1e-7 s (about 0.7 of the margin)
builds at every scale and placement and one of 2e-7 s (1.4 of it) refuses; a rectangular pocket
over a round one in a cylinder refuses from 0.2500005 and hollows exactly
to 0.25; a D-shaped pocket (its half-round wall a partial band) over a
round one refuses from 0.2500005 and hollows at 0.25; two bores on skew
axes 0.2 apart refuse past half that and hollow up to it. The round-2
review's legal witnesses build, unturned at `main`'s volume (this check
switched off) up to B367's rounding there, under 1e-7, and turned 0.1, 0.5
and 1.0 about z and, closed, about two skew axes at the unturned volume to
1e-9:
the drafted enclosure (40 × 40 × 20, sides drafted 2°, r3 bore from the
bottom to z = 8 at (34, 20), top open, t = 1, 4800.25231), the chamfered
pocket (10 × 10 × 6, 1 × 1 chamfer on the top edge at x = 10, r1 pocket
from the bottom to z = 5 at (8, 5), t = 0.05 and 0.2, closed and top-open)
and the skew bores (r1 pocket to z = 4 at (5, 5), r1 bore along x at
y = 7.5, z = 3 to x = 4, t = 0.25 and 0.3); the chamfered pocket at 0.3
(its skins cross from t = 0.293) and the skew bores at 0.4 are proven
crossings and refuse in every placement. Twelve bodies, on each side of
their crossing, get the same verdict (and volume to 1e-9) as built, turned
0.1, 0.5, 1.0 and 2.0 about z and about two skew axes. The third review's
contacts build in every placement: a 3 × 3 pocket from the top beside an
r1.5 pocket from the bottom across a 0.2 web (t = 0.1, 0.099999, 0.09999
and 0.0999) and a 10 × 8 × 8 pocket with r2 corners beside one across a
1.0 web (t = 0.5), at scales 1e-3, 1 and 1e3, turned 0.1, 0.3, 0.5, 1.0
and 2.0 about z (and through 63 steps of 0.1 at 1e-3) and about two skew
axes, each at the volume as built to 1e-9; the same bodies refuse at about
three times the margin past contact (t = 0.1000002 and 0.5000005) and
well past it in every placement, the source unchanged. Unit tests pin the
oblique and skew proofs.
The wasm contract test
`shell_twin_refuses_a_crossing_cavity_skin_like_the_legacy_op` pins the
binding. No fuzz seed: the `modifier_ops` `Case` builds one stock with one
bore and cannot express two pockets. The assembler refusals of turned
bodies found along the way
([#2279](https://github.com/esaueng/remus/issues/2279)) were B367's
rounding too and go with it, except two turned placements the review found
still refused (recorded on the issue, which stays open). A plain closed
cylinder is refused by the fold-removal pass before the gate
([#2280](https://github.com/esaueng/remus/issues/2280)).
