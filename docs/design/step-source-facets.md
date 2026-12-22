# Explicit STEP source facets

Tier: native

The opt-in reader accepts one outward, connected, closed triangulation supplied
as product geometry in a tessellated shape representation. Each triangle
becomes one planar face with the source winding and shared straight edges.
The result identifies the representation, body, source faces and optional
surface links. A link records provenance only. The reader never samples a
carrier or substitutes triangles for a boundary representation.

This first subset requires a 3D context with SI length units, indexed points
and a single unplaced body. It rejects mixed geometry, occurrences and
ambiguous ownership. Presentation, drawing and supplemental geometry do
not contribute material. Existing STEP entry points retain their behavior.
Source area and signed volume are measured in millimetres before insertion.
Topology creation and validation share an append transaction.

## Supported input

Call `remus_io::step::read_step_source_facets(input, &mut topology, limits)`
with `ImportLimits::default()` or tighter budgets. As in the general reader,
entity types determine support independently of the header schema label.

* The single item is a `TESSELLATED_SOLID` or closed `TESSELLATED_SHELL`
  naming triangulated faces directly. Both ordinary and complex triangulated
  faces use one-based indices. An empty point index list selects direct
  indexing. An explicit list maps local indices into a coordinate list.
* A bare file may omit product records only for one unambiguous body
  with no other shape representations. If a product, formation, definition,
  product shape or product context is declared, the reader requires the
  complete ownership chain. A single shape definition representation must
  link the tessellated representation (directly or through a placement-only
  shape) to a product definition shape. That shape must reference the
  product definition, whose formation must reference the product. Both
  ordinary and specified-source formations are supported. Each role has
  one record, including one product context and one definition context
  with resolved application contexts. Shape aspects must refer to that
  same product shape. They cannot stand in for a product definition.
* Strips alternate winding even across repeated indices. The report counts
  repeated-index strip entries that emit no face. A face consisting entirely
  of such entries is refused. Fans keep their first vertex. Shading normals
  never change the order. Each linked surface is identified by type and ID.
  No claim is made about carrier accuracy, trims or shading attributes.
* Distinct coordinate lists can share identical rows. The reader refuses
  duplicate rows within one list, unused vertices and coordinates outside
  its numeric range (nonzero magnitudes from 1e-50 through 1e50 mm).
* The representation scan accepts a closed subset of product, property and
  presentation records. Drawing maps may reference placement-only shapes.
  A separate supplemental shell requires an explicit constructive geometry
  relationship to the product shape. An unowned mesh, even beside a valid
  part, is refused. Multiple DATA sections and unknown entity types are
  unsupported.

## Qualification

Every directed side has one reverse, every vertex link is a single cycle,
and all triangles are connected across edges. The overlap sweep uses
orientation predicates to check intersections beyond shared edges and
vertices. It stops after four times the entity budget in candidate pairs.
The indexed mesh preflight also bounds generated topology. Source triangles
must resolve above the linear tolerance and enclose positive signed volume.
After insertion, the reader validates the solid and walks its shell coedges.
It projects each triangle's local vector area onto its stored plane normal
and measures signed volume about the same source vertex used before
insertion. This keeps large world coordinates out of the area products.
A disagreement beyond the accumulation roundoff budget
rolls the import back.
