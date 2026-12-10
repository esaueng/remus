---
row: B306
---
Exit met for #2031 (the row's state moves to Done at the next
reconciliation; torus-cavity blanks stay under B295, and a body with a blind
pocket far from the origin is #2286). Among several shells, a closed and
consistently oriented shell whose corner-fan volume is blind (every face has
fewer than three corners: a cylinder or frustum with its two discs, a whole
sphere) or does not close (some faces missing, so the volume moves with the
model origin) is read by its surface flux instead (`perform_areas`,
`shell_orientation_about_centre`), where that reading covers every face in
closed form (planar faces less their holes, bounded by lines and arcs of
circles and ellipses; whole hemispheres; cylinder and cone faces bounded by
rulings and parallels, by a boundary integral) and keeps its sign about
every point of the shell's box; no edge is sampled for its value, and a
shell with any other face keeps the old rules. An unclosed shell keeps the
corner-fan rule: a lone inward face read as a hole is dropped, which
returned a thin-lens cut's blank uncut. A contained tool of several closed
lumps now cuts one inner shell per lump. `split` copies a cavity the plane
is proven to miss into the half on its side and sends one it meets to the
half-space booleans, which open it as a pocket of each half; `draft` carries
a cavity proven to lie wholly inside each drafted face's new plane or wholly
beyond its old one, and refuses any other by name. Both proofs bound each
cavity face by what cannot be wrong about it (`cavity_plane_range`: a planar
face by its boundary, a sphere or torus face by its whole carrier, a
cylinder or cone face between its boundary's axial extremes with a cone's
apex counted, a NURBS face by its control hull), never by a trim domain
recovered from samples, widened by a bound on the rounding of its own
arithmetic, and a draft refused after its body is assembled is rolled back.
Carried cavity faces are in the operation's face history, so the journaled
split and draft resolve them by construction. Tests:
`regress_sealed_cavity_shells.rs` (the issue's cut, intersect and fuse cases
with shell lists `[6,6,3]`, `[6,3,6]`, `[6,3]`, `[11,3]` and the formerly
folded `[7,3]`; a mixed planar/cylindrical cavity; frustum and sphere
cavities; a two-lump tool; splits below and through the cavity both ways up;
drafts at ±3° and 1° and the −60° refusal; journaled split and draft
lineage; closed-form volumes at scales 1e-3/1/1e3, as built, rotated and far
from the origin; from the review of #2287: a pocketed lump with a tall fin
cut free of a second lump, a pointed-cone cavity, a ball cavity whose sphere
face has one small rim, split and drafted either side of the ball, and a
draft refused after assembly; from its re-check: a ball 2^38 from the origin
against a plane it crosses, a tube a ten-thousandth thick with rims in
different numbers of edges, and tubes whose rims would have to be sampled),
`qualify_section_split.rs` (the hollow box moves from the refusal cells to
48 + 8 and 28 + 28), `qualify_draft.rs`, the wasm batch split test, the
packaged `b6-section-split-packaged.mjs` step 9a, and unit oracles for the
classifier in `builder_solid.rs` and for the bounds in
`measure/bounding_box.rs`. Limits: the split through a cavity is refused for
a body far from the origin, where the half-space boolean misreads a lone
shell with a pocket (#2286); a draft that has to go through a blend group
refuses a body with cavities; a shell with a torus or NURBS face, a sphere
face that is not a whole hemisphere, a cylinder or cone face cut on a slant,
any face with a NURBS edge, or a cylinder or cone band with no seam is not
covered by the flux reading and keeps the old rules; the clearance bounds
are whole carriers for sphere and torus faces and count a frustum's apex, so
a split or draft close to such a cavity can go to the booleans or be refused
where a tighter bound would carry it.
