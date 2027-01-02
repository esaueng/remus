# Closed solids in STEP files

Tier: native

No package of this repository exports these calls. They compile for wasm32 for
programs that build the crates themselves, and
`scripts/test-step-solids-wasm.py` runs them there: it fails where they stop
compiling, answer otherwise than natively, or where the check alone carries
the exact integration of volumes.

## Check

`remus_io::step::check_step_solids(bytes: &[u8], options: &StepCheckOptions)`
returns a `StepSolidCheck` and changes nothing. The first of these that holds
is its `outcome`:

1. `Unreadable`: the file cannot be read, or states no face. The reason tells
   `Damaged` (cut short, no STEP file, nothing left without a missing
   entity, or a missing entity that says which bodies there are, where they
   stand or how large they are) from
   `Contradictory` (whole, but an edge misses its own end, say, or the edges
   of a loop do not follow each other) and from
   `Unsupported` and `LimitExceeded`, which say nothing against the file.
2. `FacesNotTriangulated`
3. `NoSolid`
4. `FaceSidesUndecided`: every edge is used once each way, and it cannot be
   told which side of the faces of a solid its material lies on.
5. `SolidWithoutVolume`: at most `max(diagonal³ · 1e-12, 1e-12)` mm³, by the
   solid's own diagonal.
6. `SolidVolumeUndecided`: whether a solid has a volume cannot be told.
7. `EdgesOffFaces`: every edge is used once each way, but some leave the
   surface of a face they bound.
8. `LooseFaces`: faces beside the solids, read or not, or surfaces that are no
   faces.
9. `ClosedSolids`

A solid is one the file states as a solid and whose shells close. An edge
used once does not open it where it lies along edges of other faces within
the uncertainty declared for the body (see below; `solid_audit.rs`,
`free_edges.rs`); such edges are counted in `open_edges`. However a body is stated, as exact faces, facets or
triangles, every edge has to be used twice, once each way. Faces whose
normals point into the material are found by rays and taken as turned when
that is asked; where rays cannot tell, as beside faces stated twice, the
edges decide (`solid_audit.rs`, `fits_a_solid`), and where they cannot either
the body counts as open. Faces of an open solid, and of every surface model,
closed or not, are loose. A shell may hold several separate bodies: that is
one solid, and its `pieces` tell.

### Faces that point into the material

A normal that points into the material makes its face count against the
volume, and the edges do not show it. A solid is turned round as a whole or
not at all:

| Normals found, over all separate parts | What is done |
|---------------|--------------|
| all out of the material | nothing |
| some into it, none out of it | every face is turned; `turned_solids`, `inverted_faces`, `step_solid_turned_round` |
| some into it and some out of it | nothing; `FaceSidesUndecided` |
| some not to be told | nothing; `FaceSidesUndecided`, or `SolidWithoutVolume` or `SolidVolumeUndecided` where that holds |

Everything that is said of a solid, its outcome, counts, triangles and volume,
comes from that one decision: nothing is turned before it is made, so an
undecided solid has the triangles the file states.

Turning only the faces found to point inward looked like the better repair and
was not: where one of the others had merely not been found, the result was
closed, and its volume wrong with nothing to show for it. So a block with one
normal wrong is `FaceSidesUndecided` too, though its volume could be guessed.
Nor is the volume of such a solid given: it is 0, with the box of the solid as
its error.

Where normals point is read in two steps. Rays from points beside the faces
settle most of them (`face_sense.rs`, `inward_faces`). For the rest the
triangles are asked (`face_sense/triangles.rs`): two faces that share a
stretch of boundary look the same way if their triangles run along it in
opposite directions. Where the triangles of faces related so close, the sign
of the volume they enclose says whether the faces look out of it. Whether that
is material or a void depends on how many other such groups they lie in, which
a ray from any of their corners tells, sent at those others alone.
Neither asks for triangles finer than a part is thick, so a ring a million
times thinner than it is wide is told as any other. It ends where the points of
triangles are merged, at a millionth of a millimetre: the triangles of a ring
not much thicker do not close, and a solid with one among its parts is
undecided. By itself one that is millimetres wide is `SolidWithoutVolume`, and
a smaller one undecided too. The sign is trusted where the volume is more than
fits between the faces and their triangles, or where no two of the triangles
run through each other, as those of a thin wall may whose rims are cut in
unlike numbers of pieces; it has to be clear of rounding as well. Where the
triangles do not close, a ray from one crosses the others an even number of
times on the outside. Triangles that contradict each other, or what the rays
said, make the solid `FaceSidesUndecided`, as does a volume that comes out
negative all the same.

Faces that share no vertex and no stretch of an edge belong to separate parts,
and nothing of one tells which way another points (`step/solids/sides.rs`).
One part whose faces point inward beside one that is not told is
`FaceSidesUndecided`. To be told, a part is meshed by its own size where the
triangles of the whole file are coarser: they say how near another part may
come before a corner could lie on either side of it. That is measured on the
triangles as they are, as those of a slender rod may be allowed more than it is
thick and keep far nearer. Where parts come nearer than that, as rings a fifth
of a millimetre apart, the faces themselves are asked whether they hold the
corner, with no finer triangles.

The work grows with the file and with how many parts come into each other's
boxes. A part whose corners lie in the box of no other lies in none, and takes
no ray; any other is held against those alone whose boxes it lies in, one by
one. Faces whose triangles are not related bound something only together, and
count as one. Triangles are held against each other only where faces come into
each other's boxes. Of 1,600 rings and blocks in one shell the check takes
about two and a half times as long as without all this, and some fifteen times
as long where half of them are rings ten thousand times thinner than wide,
whose triangles are each held against their neighbours. Rays, pairs of
triangles and faces read are bounded; what is not read by then is not told, and
the solid undecided.

One fault leaves every normal pointing out. A loop on a ball or a ring bounds
two regions, and the normal says which is meant, so a wrong one does not turn
the face but makes it the rest of the ball (`face_sense/regions.rs`). That is
told by how the face meets the others, and is `FaceSidesUndecided`, where

- it turns back along the face beside it, with no angle between them, as at
  every rounded corner, and goes on round the ball (the sides of a thin lens
  meet at next to no angle as well, and end soon);
- it runs through other faces;
- it makes all the others point into the material. Then the file is as right
  with that one normal turned as with all the others, and the two are different
  solids: a cap of a ball written inside out is the rest of the ball with one
  normal wrong. So some solids that are written inside out as a whole are not
  turned either.

Where it does none of these the file is a sound one of another part, and is
taken at its word: half a ball on a block with that normal turned is the block
with half a ball out of it. Nothing in the file tells that the other was meant.

### Which uncertainty counts

A file may declare several, each in the context of a shape representation. A
body is held to the one of the representation that lists it, the least where
several do, and never below the kernel tolerance. What another body of the
file is known to is no excuse for it, nor what an assembly round it is: there
the coarser one only says how far apart edges and vertices may be and still
be read (`reader/shared_uncertainty.rs`). Lengths are in the unit of their
context, and a file whose contexts differ in it is `Contradictory`.
`uncertainty_mm` is the coarsest of the file, for information.

### Loops out of order

An `EDGE_LOOP` lists its edges in the order they are walked. A list that does
not still uses every edge once each way, so the shell counts as closed while
the face is another region (`reader/loop_order.rs`).

The order of the list is stated once. Which way each edge is walked is stated
twice: by the loop, and by the neighbouring face, which walks it the other
way. So where these directions leave one order in which every edge is walked
once, that is the order. The loop is read in it, `reordered_loops` counts it,
`step_loop_reordered` names it, and a repair has the doubt `ReorderedLoops`.
Any other list makes the file `Contradictory`: an edge missing, twice, or the
wrong way round leaves no order, and two slits from one corner leave two.

What is compared is where edges end in space, not in the parameters of the
surface. Closed edges, seams walked up and down, and the ends of a wall at a
tip or a pole follow each other like any edges, and vertices of their own in
one place are one place.

Vertices of their own may also be a rounding apart. Edges that follow each
other but for a gap do so if it is within the uncertainty of the body, or
within 0.001 mm and a thousandth of the loop, and an order is found across
such gaps as well. Which ends are one place is not known beforehand, and two
corners of a small loop may be as near to each other as that. So ends are
joined by their distances, from a millionth of a millionth of the limit up, in
steps of at most two, and the first distance at which there is one order
counts. As soon as the two ends of an edge would be one place, corners can no
longer be told from ends of one, and the search stops.

So a list that is out of order is put in order where ends at two different
corners, whether an edge joins these or not, are always more than twice as far
apart as the ends that meet in a corner. Nearer than that they may be taken for
one place; the loop may then have no order, and the file is `Contradictory`,
even if a reader who knew the part could give one. A list that is in order but for
gaps is not put through this.

### Surfaces that are no faces

A representation may list a surface by itself, or in a `GEOMETRIC_SET`: a
trimmed patch, a spline, a whole plane. Nothing here makes a face of one.
A representation or a set may be written as an instance of several kinds,
`(GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION() REPRESENTATION('',(#1),#2)
SHAPE_REPRESENTATION())`; it is restated as one of the plain kind first
(`restate_complex` in `reader/restate.rs`), so what it lists, lacks and
declares counts as for any other.
Each surface is in `unread_surfaces`, with a diagnostic for each kind
(`reader/loose_surfaces.rs`), whether there is a solid or not. Beside closed
solids the outcome is `LooseFaces`; alone in a file, `Unsupported`. A surface
that a face lies on as well is not among them, nor are points and curves.
Faces and shells in a set are read, as if they were listed by themselves, and
a body nothing here builds is `Unsupported` in a set as well. Any number of
representations may list one set; it is opened once.

### Edges off their faces

An edge used once each way says that two faces share it, not that it lies on
them. Where one leaves the surface of a face by more than 0.001 mm and more
than the uncertainty of its body, the solid is closed edge by edge and its
surfaces do not meet: a plane may stand half a millimetre off its own corners,
and the mesh, which follows the edges, does not show it. Either the edge or
the surface is wrong, and nobody can tell which, so the outcome is not
`ClosedSolids`. `edges_off_faces` counts them and `widest_gap_mm` is the
widest gap. It is found at a few points of each edge, so edges may leave their
faces in between and not be counted; loose faces, and bodies past the bounded
work of `solid_audit.rs`, are not looked at.

The check meshes every face, and hands the triangles out per face in file
order, so a caller that draws the part need not mesh it again. Assemblies are
placed. A face that is built in parts here (a whole sphere) counts once.

### Volumes

`volume_mm3` is what the triangles enclose, and `volume_error_mm3` how far
that may be off: twice the deflection times the area of the curved faces, and
rounding. For flat faces it is next to nothing. Each solid is measured from a
point of its own, and the sum is compensated, so that the bound on its
rounding does not grow with the number of triangles. So is the sum over the
solids of a file, whose own rounding is part of its error. What the coordinates
themselves are rounded to is part of the error: it grows with the distance
from the origin. Where it passes what the solid encloses, as for a part of
1 mm some 1e15 mm out, the outcome is `SolidVolumeUndecided`, not that there
is no volume. Whether a solid has a volume at all is read from the same triangles (`measure/enclosed.rs`). Triangles that
enclose more than a thousand times the limit settle it. Below that, flat
faces are exact, and curved ones are read between their triangles, so a lens
thinner than the deflection is not called empty. What is not certain to be
empty counts as a volume.

A solid of several parts is integrated part by part, each counted as material
or as a void by its own triangles: taken together such solids mostly do not
meet what the exact rules ask for, and were read from triangles with no word
of how far that is off.

Exact volumes come with `StepCheckOptions::with_exact_volumes`. It holds the
integration as a function pointer, and nothing else names it: a program that
never calls it is linked without. On wasm32 (release, before `wasm-opt`) the
check adds 460 KB to a program that already reads and meshes STEP files, where
it added 1,554 KB with exact volumes always there.

### Faces the file does not state in full

A file may be whole and refer to an entity it does not hold. If it cannot be
read for that, the faces that rest on such an entity are left out and named in
`unread_faces`, with the entity that is missing and the one that refers to it
(`reader/unread_faces.rs`), and everything else is read. A body that lost a
face is not a closed solid, even where what is left of it closes: the file
says there is more to it. A file with no face left stays `Damaged`, as one
cut short does.

### Entities that are missing elsewhere

What else a file can lack (`reader/structure_damage.rs`):

| Missing | Outcome |
|---------|---------|
| surface, curve, edge, vertex, point, direction, loop or bound of a face, or the face itself | the face is in `unread_faces`; `LooseFaces` or `NoSolid` |
| shell, body, shape representation, set of faces | `Damaged`, naming both entities |
| unit, its conversion factor, context, uncertainty | `Damaged` |
| placement of a body, its point or directions, mapped item, transformation | `Damaged` |
| use of a part in an assembly, relationship of two representations | `Damaged` |
| product, its version, definition or shape, in a file that places bodies | `Damaged` |
| the same in a file that places none | no change, as it says nothing about the shape; a diagnostic |
| an entity nothing refers to that places a part | `unplaced_bodies` counts the bodies left where they are defined |
| names, colours, layers, dates, people | no change |

The repair refuses a `Damaged` file, and lists `UnreadFaces` and
`UnplacedBodies` among its doubts.

### What counts as the same file

ISO 10303-21 lets a file write one thing in several ways: a line break or
another control character may stand anywhere outside a string, in the middle of
a name or a number too, comments and print directives (`\N\`, `\F\`) between
any two of them, and files write names in lower case. None of this changes
what the check says. `reader/wording.rs` puts every statement in one wording as
`reader/shape.rs` takes it in, so the code shared with the other readers sees
only that one; and `kind_among` there is the one place where the check asks
what kind an entity is of, for an instance of one kind and of several alike.
The other readers take the text as it is written, as before.

A name that is in two parts, as a comment or a space inside it leaves it, names
nothing, and the file is `Damaged`. A name behind a `!` is the writer's own and
never one of the standard's, whatever it spells.

### What is read

`reader/shape.rs` builds every body or refuses the file. Beside the bodies
the other readers build, `reader/restate.rs` rewrites these as the entities
those builders read: `FACETED_BREP` and `POLY_LOOP`, `FACE_SURFACE`,
`FACE_BASED_SURFACE_MODEL` and `CONNECTED_FACE_SET`, shells and faces a
representation lists directly, and, in a file without any body, shells and
faces nothing lists. A file whose only body is tessellated is judged by its
triangles. The other readers behave as before, but for one gap closed for
all: a surface model may be listed by a `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`,
the one most systems write surfaces in, and by the other surface and facet
representations of the standard.

Refused as `Unsupported`: CSG and swept solids, faces without a surface of
their own, faces and shells that a representation lists and that are instances
of several kinds, surfaces with no face in the file, several DATA sections, several
or placed tessellated bodies, and compressed or UTF-16 files.

## Repair

`remus_io::step::repair_step_solids(bytes: &[u8], options: &StepRepairOptions)`
returns a `StepRepair` (the solids, their exact STEP file, the check of that
file and a report) or a `StepRepairError` with a typed `StepRepairRefusal`.
The work on the faces is `remus_operations::solidify::close_faces`, which
knows nothing of files.

1. Solids that close are kept as they are, or turned round as the check turns
   them. One whose faces point both ways refuses (`FaceSidesUndecided`). All
   other faces are joined within the tolerance, by default
   `min(0.05, max(1e-7, diagonal · 1e-3))` mm.
2. Only if the file then holds no solid at all, the openings that are left
   are covered: at most `max_openings` (16), and none if there are more.
3. The result is written, read back by the check and compared: every face in
   a closed solid with a volume and with triangles, the diagonal changed by
   at most 2 %, the volume, if there was one, by at most 5 %, and the volume
   of the file that of the solids to `1e-6`. No edge may leave a face by more
   than the representation that face came from declares, or than the tolerance
   where faces were joined (`EdgesOffFaces`). That is asked of the solids
   before they are written: one uncertainty holds for the whole file, no less
   than any its source declared, and the writer raises it to cover any gap. So
   what the file says of itself does not count here.

Volumes are exact there, except on wasm32, where they are read from triangles
unless asked for. That is enough for the 5 %: solids that were closed are not
touched and have the same triangles before and after, so only what was added
counts. The comparison of the written file is then no closer than the error of
the triangles, which for flat faces is still `1e-6`.

### Joining

- Two edges are one where each lies within the tolerance of the other,
  however they are parametrised (`solidify/stitch.rs`). One that runs along
  several is cut at their ends, and rings may start at different points.
  An edge that could be joined to several others is joined to none.
- The tolerance is worked up to in steps of ten from `1e-7`, so that what
  coincides exactly is settled before what does not.
- Surfaces never change. A corner moves to where its surfaces meet, by no
  more than the tolerance; the edge between two faces is the better of the
  curves they came with (`solidify/settle.rs`). What then still stands off a
  surface is stated as the tolerance of the edge or corner, and as the
  uncertainty of the file. A box whose top lies 0.00005 too high is therefore
  960.006 mm³, not 960: its top stays where it was drawn.
- Faces that lie on each other in great number have as many pairs as the
  square of them. What is looked at is bounded, and no pair is stored
  (`solidify/work.rs`); see below.
- A gap wider than the tolerance stays open. Nothing is stretched over it.
- A wall thinner than the tolerance whose two sides are both open is joined
  to itself. The tolerance is a statement about the part.

### Covering

Faces are only ever invented here, and `new_faces` counts them.

- An opening in a plane gets that plane, exactly. One inside another in the
  same plane is its hole, as at the end of a pipe.
- One with five or more corners is parted along straight lines between them,
  the shortest first, as long as each part is flat. This gives a box without
  two neighbouring sides those two back.
- Any other gets one exact rational patch whose sides are the edges of the
  opening (`solidify/fill.rs`): the surface ruled between them both ways,
  less the twisted plane through its corners. Four straight edges give that
  twisted plane itself.
- Refused: more than four corners that no straight lines part, open edges
  that form no loops, parabolas and hyperbolas out of a plane, and a cover
  that would run through another face.
- Sheets that lie in one plane have an outline, not an opening. They stay
  loose.

### What it may cost

Time and memory are in proportion to the faces and edges, but for these:

| Step | Bound |
|------|-------|
| edges that may be one (`stitch.rs`) | each edge is filed once, by its middle, and looks at the edges in the cells round it, until it has found two; two are kept at most |
| ends that may lie on other edges (`stitch.rs`) | each end looks at the edges whose boxes hold it |
| shells inside one another (`assemble.rs`) | only those whose boxes lie in each other: a few points of one against the triangles of the other |
| covers that run through a face (`assemble.rs`) | each triangle of a cover looks at those near it |
| all four together | one budget of comparisons, `Work` in `work.rs`: `LimitExceeded` past it |
| places a corner may take (`settle.rs`) | 64 of its own points, and the one where its surfaces meet |
| pieces that share an edge (`soup.rs`) | each use of an edge is read once |
| loops of open edges (`openings.rs`) | each open edge is read once at each of its ends |
| outlines within each other in one plane (`openings.rs`) | the square of `max_openings` |
| parting an opening along straight lines (`openings.rs`) | openings of at most 16 corners |
| the two halves of a ring (`fill.rs`) | each corner once, and a binary search |

### What is certain and what is a guess

`StepRepairReport::doubts` lists every reason to look at the result, and
`is_guess` says whether there is one:

- `SeveralNewFaces`: where neighbours or a wall between two parts are missing,
  covers of the same openings can enclose very different solids.
- `CurvedFace`: other surfaces have the same edges.
- `SeparatePieces`: the openings were in pieces that shared no edge.
- `SeveralSolids`: faces were added, and more than one solid came of it.
- `UnreadFaces`: the file names faces it does not state in full.
- `UnplacedBodies`: the file places bodies, and does not say where some
  belong.
- `ReorderedLoops`: the edges of a loop were put in order.
- `TurnedSolids`: a solid was written inside out and turned as a whole.
- `TurnedFaces`: faces of what the file states as a solid, and which did not
  close, lay the other way round than their neighbours and were turned when
  they were joined. In a surface model the way a face lies says nothing, so
  that is no reason there.
- `EdgesOffFaces`: edges left a face they bound, and joining moved them onto
  it. Which of the two was right is not in the file.

None holds where edges were only joined, or where one flat face, with or
without holes, closed one piece into one solid.

### What it does not do

- Keep what has no body. A component of the assembly that holds only points,
  curves and axes is no part of any solid; the result is without it, and the
  diagnostics say so (`ComponentsWithoutBody`). That holds only where all the
  file links to the component is known and has no body, surface or face, by
  whatever entity it is linked; any doubt refuses the file.
- Drop faces. A second copy of a face of a solid is a loose face and refuses.
  So do surfaces that are no faces (`SurfacesNotRead`).
- Cover an open body beside a closed one: which of the two was meant to close
  is not in the file.
- Find a face that was left out where faces around it were left out too: a
  patch over several missing faces is a guess at the shape. The report says
  so (`doubts`), and the limits on size and volume hold.
