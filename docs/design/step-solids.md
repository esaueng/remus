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
turned round before anything is measured, and counted.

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
