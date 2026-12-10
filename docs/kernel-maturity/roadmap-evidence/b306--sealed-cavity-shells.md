---
row: B306
---
Exit met for #2031 (the row's state moves to Done at the next
reconciliation; torus-cavity blanks stay under B295, and a body with a
blind pocket far from the origin is #2286). Among several shells, a closed
and consistently oriented shell whose corner-fan volume is blind (every
face has fewer than three corners: a cylinder or frustum with its two
discs, a whole sphere) or does not close (some faces missing, so the volume
moves with the model origin) is read by its surface flux about its own
centre instead (`perform_areas`, `shell_orientation_about_centre`). An
unclosed shell keeps the corner-fan rule: a lone inward face read as a hole
is dropped, which returned a thin-lens cut's blank uncut. A contained tool
of several closed lumps now cuts one inner shell per lump. `split` copies a
cavity the plane is proven to miss into the half on its side and sends one
it meets to the half-space booleans, which open it as a pocket of each
half; `draft` carries a cavity proven to lie wholly inside each drafted
face's new plane or wholly beyond its old one, and refuses any other by
name. Carried cavity faces are in the operation's face history, so the
journaled split and draft resolve them by construction. Tests:
`regress_sealed_cavity_shells.rs` (the issue's cut, intersect and fuse
cases with shell lists `[6,6,3]`, `[6,3,6]`, `[6,3]`, `[11,3]` and the
formerly folded `[7,3]`; a mixed planar/cylindrical cavity; frustum and
sphere cavities; a two-lump tool; splits below and through the cavity both
ways up; drafts at ±3° and 1° and the −60° refusal; journaled split and
draft lineage; closed-form volumes at scales 1e-3/1/1e3, as built, rotated
and far from the origin), `qualify_section_split.rs` (the hollow box moves
from the refusal cells to 48 + 8 and 28 + 28), `qualify_draft.rs`, the wasm
batch split test, the packaged `b6-section-split-packaged.mjs` step 9a, and
unit oracles for the classifier in `builder_solid.rs`. Limits: the split
through a cavity is refused for a body far from the origin, where the
half-space boolean misreads a lone shell with a pocket (#2286); a draft
that has to go through a blend group refuses a body with cavities.
