# Closed solids in STEP files

Tier: native

## Check

`remus_io::step::check_step_solids(bytes: &[u8], options: &StepCheckOptions)`
returns a `StepSolidCheck` and changes nothing. The first of these that holds
is its `outcome`:

1. `Unreadable`: the file cannot be read, or states no face. The reason tells
   `Damaged` (cut short, no STEP file, dangling reference) from
   `Contradictory` (whole, but an edge misses its own end, say) and from
   `Unsupported` and `LimitExceeded`, which say nothing against the file.
2. `FacesNotTriangulated`
3. `NoSolid`
4. `SolidWithoutVolume`: at most `max(diagonal³ · 1e-12, 1e-12)` mm³, by the
   solid's own diagonal.
5. `LooseFaces`: faces beside the solids.
6. `ClosedSolids`

A solid is one the file states as a solid and whose shells close. An edge
used once does not open it where it lies along edges of other faces within
the declared uncertainty (`solid_audit.rs`, `free_edges.rs`); such edges are
counted in `open_edges`. Faces of an open solid, and of every surface model,
closed or not, are loose. Faces whose normals point into the material are
turned round before anything is measured, and counted. A shell may hold
several separate bodies: that is one solid, and its `pieces` tell.

The check meshes every face, and hands the triangles out per face in file
order, so a caller that draws the part need not mesh it again. Assemblies are
placed. A face that is built in parts here (a whole sphere) counts once.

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
their own, trimmed surfaces in geometric sets, several DATA sections, several
or placed tessellated bodies, and compressed or UTF-16 files.

## Repair

`remus_io::step::repair_step_solids(bytes: &[u8], options: &StepRepairOptions)`
returns a `StepRepair` (the solids, their exact STEP file, the check of that
file and a report) or a `StepRepairError` with a typed `StepRepairRefusal`.
The work on the faces is `remus_operations::solidify::close_faces`, which
knows nothing of files.

1. Solids that close are kept as they are. All other faces are joined within
   the tolerance, by default `min(0.05, max(1e-7, diagonal · 1e-3))` mm.
2. Only if the file then holds no solid at all, the openings that are left
   are covered: at most `max_openings` (16), and none if there are more.
3. The result is written, read back by the check and compared: every face in
   a closed solid with a volume and with triangles, the diagonal changed by
   at most 2 %, the volume, if there was one, by at most 5 %, and the volume
   of the file that of the solids to `1e-6`.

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

### What it does not do

- Drop faces. A second copy of a face of a solid is a loose face and refuses.
- Cover an open body beside a closed one: which of the two was meant to close
  is not in the file.
- Find a face that was left out where faces around it were left out too: a
  patch over several missing faces is a guess at the shape. It is counted,
  and the limits on size and volume hold.
