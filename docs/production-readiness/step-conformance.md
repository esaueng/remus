# STEP conformance

Remus writes solid B-Rep and first-class sheet-body geometry using the AP203
`CONFIG_CONTROL_DESIGN` schema and treats STEP entity support, not the header
schema label, as the reader boundary. This page records the implemented
interoperability contract and every known deviation from the current
[MBx-IF Recommended Practice for Geometric and Assembly Validation Properties](https://www.mbx-if.org/home/wp-content/uploads/2024/05/rec_prac_gvp_v46.pdf)
(version 4.6, 2023-04-21).

## Body roots

The legacy `write_step` / `read_step` entry points remain solid-only.
Body-aware native APIs write and read mixed roots without conflating arena
handle classes:

- `MANIFOLD_SOLID_BREP` and `BREP_WITH_VOIDS` remain solid-only;
- a tagged sheet body writes as `SHELL_BASED_SURFACE_MODEL` containing an
  `OPEN_SHELL`, or a `CLOSED_SHELL` when its topology is closed;
- the reader creates a tagged `ShellId` only from that explicit surface-model
  root and applies the owning shape representation's uncertainty cap;
- `exportStepSheet` / `importStepBodies` and their `executeBatchV2` companions
  return solid and sheet handles in distinct arrays;
- wrong body classes, malformed constituents, and later-root failures refuse
  transactionally. A solid-only caller never receives or allocates a sheet
  root implicitly.

CAx-IF geometric validation properties below are volume-bearing solid
contracts. Requesting them for a document containing sheets is a typed writer
refusal rather than a misleading partial declaration.

## Bare spline endpoint recovery

Bare polynomial NURBS edges normally use the owning representation's declared
uncertainty to match their natural endpoints. Projection of an interior
sub-domain remains capped at `1e-6` mm, even for a coarser model uncertainty.

A separate natural-domain recovery admits at most `1e-4` mm of endpoint
residual when the weights are exactly uniform and the opposite endpoint
pairing is more than 1000 times worse. For clamped splines, control-hull
half-spaces certify both natural ends as unique closest feet over the whole
carrier. An inconclusive certificate retains the existing bounded
natural-end projection check before falling back to the smaller interior
projection cap. Declared trims do not use this recovery.

Recovery retains the carrier, vertices and natural parameters, stores the
measured residual as an edge-local tolerance (floored at the existing vertex
and kernel tolerances), and emits `UntrimmedNurbsDomainRecovered` through
`read_step_with_report`. Recovered natural domains and declared spline domains
also raise only the affected vertex balls to their validated measured residuals,
recording each raise as a journal `Modified` event. This covers reimport,
so exported recovered edges retain vertex-ball containment. Control
points, vertex positions and model uncertainty stay unchanged. The absolute
recovery ceiling is in millimetres after unit conversion. Existing
declared-uncertainty matching is unchanged.

## Geometric validation properties

Validation properties are an explicit writer opt-in with
`validationProperties: true`; the default remains the historical STEP export
contract. When enabled, the writer:

- identifies Recommended Practice version 4.6 in `FILE_DESCRIPTION`;
- emits a product-level aggregate and a geometry-level declaration for every
  `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`;
- assigns each solid through the AP203-compatible `SHAPE_ASPECT` →
  `PROPERTY_DEFINITION('','Shape for Validation Properties',...)` →
  `SHAPE_DEFINITION_REPRESENTATION` → `SHAPE_REPRESENTATION` chain;
- combines volume, surface area, and volume centroid in one empty-name
  `REPRESENTATION`, distinguished by the required representation-item names;
- uses the Recommended Practice's derived cubic-millimetre and
  square-millimetre unit entities, and millimetres for the centroid.

Surface area includes inner-shell surfaces. Volume and centroid use Gauss
quadrature over the exact analytic or NURBS face geometry. Analytic and
supported planar face areas are analytic;
unsupported trimmed NURBS area uses the established tessellation fallback at
`1e-4` mm deflection. Declarations are rejected instead of written if any
value is non-finite or non-positive.

`read_step_with_validation` opts into verification. Ordinary `read_step`
remains tolerant of property metadata it does not consume. The checked API
parses the geometry-level assignment, resolves explicit area and volume units,
recomputes properties after import/healing, and returns one report per solid.
A property deviation does not discard otherwise valid geometry; a malformed
declaration is a typed error and the complete import rolls back.

Default comparison bounds:

| Property | Bound |
| --- | --- |
| Volume | 0.5% relative |
| Surface area | 0.5% relative |
| Centroid | max(0.02 mm, 0.1% of solid AABB diagonal) |

All four bounds are caller-configurable through `StepValidationOptions` and
the direct/batch WASM contracts. Bounds must be finite and non-negative.

Stable report/refusal codes:

| Code | Category | Meaning |
| --- | --- | --- |
| `step_validation_properties_missing` | `unsupported` | No complete per-solid declaration was present. |
| `step_validation_volume_deviation` | `tolerance_violation` | Volume exceeds its relative bound. |
| `step_validation_surface_area_deviation` | `tolerance_violation` | Surface area exceeds its relative bound. |
| `step_validation_centroid_deviation` | `tolerance_violation` | Centroid distance exceeds its scale-aware bound. |
| `step_validation_invalid_options` | `invalid_input` | A comparison bound is negative or non-finite. |
| `step_validation_broken_assignment` | `invalid_input` | The geometry assignment chain is incomplete. |
| `step_validation_ambiguous_geometry` | `invalid_input` | One geometry assignment does not identify exactly one solid. |
| `step_validation_broken_property_chain` | `invalid_input` | A property-to-representation reference is missing or ambiguous. |
| `step_validation_duplicate_value` | `invalid_input` | A combined representation repeats one value. |
| `step_validation_incomplete_declaration` | `invalid_input` | Volume, area, or centroid is absent. |
| `step_validation_invalid_measure` | `invalid_input` | A measure is non-positive, non-finite, or has the wrong select type. |
| `step_validation_invalid_centroid` | `invalid_input` | The centroid is not a finite 3D point. |
| `step_validation_invalid_unit` | `invalid_input` | The declared unit is missing, dimensionally wrong, or cannot be resolved. |

## Remus surface-generator records

A fitted B-spline surface may carry the generating record of the engine
that built it (today the equal-radius boss corner's rolling ball,
`SurfaceGenerator::BossCornerBall`). Cap edits read the corner only
through that record, so the writer exports it and the reader restores it.
It is Remus-namespaced metadata. The surface is identified with the
shape-aspect chain the geometric validation properties above use for their
solid, and the record is the description of a property on that aspect:

```text
#a = SHAPE_ASPECT('remus surface generator', 'surface #s', #product_definition_shape, .F.);
#b = PROPERTY_DEFINITION('', 'Shape for Remus Surface Generator', #a);
#c = SHAPE_REPRESENTATION('', (#s), #context);
#d = SHAPE_DEFINITION_REPRESENTATION(#b, #c);
#e = PROPERTY_DEFINITION('remus surface generator', 'v1 3ff0000000000000 ...', #a);
```

`#s` is the face's `B_SPLINE_SURFACE`. The payload is `v1` followed by
the record's flat number form (`SurfaceGenerator::to_values`, the numbers
the arena `generator` key and snapshot format 2 store), each number as its
IEEE-754 bit pattern in sixteen lowercase hexadecimal digits, separated by
single spaces, so every value (signed zeros included) reads back bit for
bit.

**Schema.** All five entity types are in `CONFIG_CONTROL_DESIGN`, the AP203
schema the header declares, and in AP214 and AP242. AP203's global rules
admit no plain `REPRESENTATION` (`subtype_mandatory_representation`) and a
plain `SHAPE_REPRESENTATION` only as a shape aspect's geometry
(`subtype_mandatory_shape_representation`), which `#c` is; the schema has
no descriptive or measure representation item, so the payload is a property
description (`text`) rather than a representation item.
`the_records_stay_inside_the_declared_schema` checks every entity of an
export with records against the schema's entity list
(`crates/io/tests/data/config_control_design_entities.txt`) and these two
rules. The opt-in validation properties above do not meet this: their
`MEASURE_REPRESENTATION_ITEM`s and plain `REPRESENTATION` are not
`CONFIG_CONTROL_DESIGN` (known limit below).

- **Write.** Only a record that regenerates its stored carrier under the
  cap reader's own check (`verified_corner_record`: the builder's fold
  guard, then the whole regenerated net against the stored one with the
  reader's allowances) is written. A stale record is left out, and the
  surface exports unrecorded. A file with no recorded surface is byte for
  byte the export it was before; the record entities follow the product
  shape's `SHAPE_DEFINITION_REPRESENTATION` and add nothing else. The
  assembly writer writes each surface's record once, on the first
  component whose solid uses it, however many solids share the face.
- **Read.** The index is built once per import and never fails the
  import. A chain that is incomplete, ambiguous (an assignment linked
  twice, even by a link whose representation does not parse; the record's
  shape representation named by a second link; a second declaration that
  reaches the surface by any path, through a simple representation or a
  complex one's `REPRESENTATION` partial, counted before any chain or
  payload is checked) or malformed anywhere (another
  entity type or name, a payload that is not exactly one string literal or
  is in any other spelling, numbers that are not a well-formed record)
  contributes nothing. A record that parses is attached to its
  imported `B_SPLINE_SURFACE` only when the same check passes against the
  imported net; otherwise the surface imports unrecorded and a cap edit
  through it refuses with `UnrecordedCorner`, as before. Units are not
  applied to a record: a file whose geometry is scaled on import (a unit
  other than millimetres) drops it. Declarations are counted by carrying
  who reaches each aspect, assignment, representation and item forward
  once, so the index costs time linear in the file however many
  declarations, links and items share a path. In a file with a
  declaration, every `PROPERTY_DEFINITION` and
  `SHAPE_DEFINITION_REPRESENTATION`, and every representation on a
  declaration's path, is read strictly and in full: lexed to the end of
  its statement as the statement parser lexes it (string literals and URI
  tokens opaque), with exactly its attributes, each exactly a string, a
  reference, `$` where the chain allows it, or a list of references. A
  complex representation must have exactly one `REPRESENTATION` partial,
  every other partial empty, and at most eight partials. If any of these
  does not read that way (a stray token or character such as U+00A0, a
  reference that overflows in any attribute, a second `REPRESENTATION`
  partial, too many partials), if a representation on a path is missing,
  or if a complex instance has a property or link partial, no record in
  the file is trusted: records are optional, and Remus never writes such
  a file. A file without a declaration reads as before.
- **Other readers.** The chain is the validation properties' shape-aspect
  method: readers that do not know the property ignore it as property
  metadata. FreeCAD 1.1.4 (OCCT) reads exported files with and without
  records as the same single valid solid, with no extra shapes. Remus's
  structure and assembly readers treat a `SHAPE_DEFINITION_REPRESENTATION`
  of a property definition (a shape aspect's geometry: this property's or
  the validation properties') as no product's shape. One whose definition
  the file no longer holds is skipped only when it can only be a record's
  surface link (its `SHAPE_REPRESENTATION`'s one item is a B-spline
  surface and nothing else, a complex item having only B-spline surface
  partials, and nothing else in the file references that representation:
  no representation relationship, map, other link or context-dependent
  shape representation could carry geometry through it). References are
  read as the statement parser reads them: a `#n` inside a string literal
  or a URI token (`<...>`) is no reference, a quote inside a URI token
  opens no string, and a file whose text cannot be read that way skips no
  link. A complex item is classified partial by partial and stops at the
  first that is not a B-spline surface's, so its size does not matter. So
  a record orphaned by metadata cleanup is dropped and the product
  geometry reads; any other dangling link still refuses, since it may have
  carried product geometry. The record links are found once per file, in
  time linear in its size, with each representation and each item
  classified once however many links share it.

## Known deviations and limits

- The opt-in validation properties write `MEASURE_REPRESENTATION_ITEM`s in
  a plain `REPRESENTATION` under the AP203 `CONFIG_CONTROL_DESIGN` header;
  neither is admitted by that schema (edition 1), so a schema-enforcing
  receiver may reject such an export. Default exports, with or without
  surface-generator records, stay inside the schema.
- The writer remains AP203; AP242 schema output is O5.3. The geometry-level
  assignment therefore uses the Recommended Practice's Shape Representation
  method rather than `GEOMETRIC_ITEM_SPECIFIC_USAGE`.
- The writer exports solids and first-class sheet bodies, but emits no
  independent curves or points. Sheet validation properties and
  independent-curve length are not implemented; B-Rep edge lengths are
  deliberately not mislabeled as independent-curve length.
- Product-level aggregate declarations are emitted but the checked reader
  compares geometry-level per-solid declarations only. Assembly-aware
  product/occurrence verification follows O5.1.
- Cloud-of-points sampling properties, tessellated validation properties,
  assembly validation properties, PMI validation properties, and QIF mappings
  are not implemented.
- Validation declarations are checked during import and returned to the
  caller; they are not persisted as topology attributes for a later re-export.

## Evidence

- `crates/io/tests/step_validation_properties.rs`: analytic box oracles,
  multi-solid product/per-solid round trip, both sides of the default volume
  boundary, missing-property reporting, unit/type refusal, and rollback.
- `crates/io/tests/step_sheet_body_roundtrip.rs`: deterministic trimmed-NURBS
  surface-model round trip, mixed-root separation, open/closed shell mapping,
  legacy isolation, body-class refusal, and rollback.
- `crates/io/tests/step_boss_corner_record.rs`: surface-generator records
  through a STEP round trip (the joined-cap moves match the session), stale
  records not written, edited, swapped and doubled records dropped on read,
  malformed and foreign property text ignored (a malformed second
  declaration still makes its surface ambiguous), a file without the
  property read as before, the validation, structure and assembly entry
  points, an orphaned record link that leaves the product geometry readable,
  one record per surface shared by two assembly solids, a second
  declaration through a complex representation counted, and every entity
  of an export with records inside `CONFIG_CONTROL_DESIGN`. With it,
  `crates/io/tests/step_structure.rs` refuses dangling product links that
  are not record links (a related surface, a surface-and-solid complex
  item) and reads an orphan record link whose number a label spells, and
  the unit tests in `crates/io/src/step/reader/generator_record.rs` count
  the record work per byte at 2 000 and 20 000 orphan links (each with its
  own surface, or all sharing one surface of that many bytes) and at 100
  and 1 000 shared declaration paths to check it stays linear. A URI
  token in another entity neither hides nor invents a reference to an
  orphan link (`step_structure.rs`), and a second declaration or record
  property that does not read strictly (a no-break space before its
  aspect, a token after its payload, an overflowing context, two
  `REPRESENTATION` partials, a run past the partial bound, a property
  inside a complex instance) drops every record
  (`step_boss_corner_record.rs`).
- `crates/wasm/src/bindings/io.rs` and `batch.rs`: direct and
  `executeBatchV2` contract tests.
- `scripts/test-wasm-smoke.mjs`: shipped-package direct/batch success,
  deviation diagnostics, stable malformed-measure refusal, and rollback.
