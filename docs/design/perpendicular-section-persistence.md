# Persisting exact perpendicular cylinder sections (R3d-3)

Status: codec foundations staged in `remus-io`; **not reachable** from any
public reader or writer until the live `EdgeCurve` variant lands.

## What is persisted

`remus_math::analytic_intersection::exact_perpendicular_cylinder_sections`
returns, for two cylinders with exactly perpendicular, intersecting axes and
unequal radii `r < R`, two closed quartic carriers

```text
C(t) = c + r cos t · L + r sin t · (S × L) + σ · S · sqrt((R − r)(R + r) + (r cos t)²)
```

`c` is the crossing of the axes, `S` the smaller cylinder's stored axis, `L`
the larger one's, `σ = ±1` the side. The persisted record
(`crates/io/src/perpendicular_section.rs`, `PerpendicularSectionRecord`) keeps
exactly the constructor's inputs, every `f64` bit for bit:

| Field | Meaning |
|-------|---------|
| `center` | `c` |
| `small_axis` | `S`, signed as stored on the smaller cylinder (never reoriented) |
| `large_axis` | `L`, signed as stored on the larger cylinder (never reoriented) |
| `small_radius` | `r` |
| `large_radius` | `R`, with `r < R` |
| `side` | `σ`, `+1` or `-1` |

The radial frame `(L r, (S × L) r)` and the factored gap
`R · sqrt(((R − r) / R)(1 + r / R))` are recomputed from the record by the
constructor's own expressions, so a carrier rebuilt from a record evaluates
bit for bit as the one written. A unit test checks this against the math
constructor for all four axis sign combinations and both radius orders.

Equal radii give the two Steinmetz ellipses, which already persist as
`Ellipse` edges; a record with equal radii is refused.

**Trim.** The record holds no trim. A section edge must store its explicit
trim (finite, nonempty, unwrapped across the seam as the edge uses it), and
readers never derive one. The math section's optional `upper` interval is
not persisted.

**Validation** (`record_defect`, shared by both readers and both writers):
finite centre, unit axes (to `4ε`), exactly perpendicular axes (exact
expansion of the dot product; undecidable products refused), `MIN_POSITIVE
≤ r < R ≤ MAX / 4`, placement and `R` within `r / sqrt(ε)`, a gap resolved
above sixteen units in the last place at that scale, `σ ∈ {+1, −1}`. These
mirror the constructor's qualification gates at `e5c76a1d`; keep them in
step if those gates change.

## Arena format 6

* New externally tagged edge-curve variant `PerpendicularCylinderSection`:
  `{"center":[..],"small_axis":[..],"large_axis":[..],"small_radius":r,"large_radius":R,"side":±1}`,
  byte-identical to `serde_json` on the derived record (tested).
* Document fields are version 5's. A version 3 or 4 request holding a
  section edge is promoted to 6 with empty `sheet_roots` and `wire_roots`.
* The writer emits 6 **only** when a section edge is present; every other
  document keeps its version and bytes (tested against the legacy writers).
* Versions 1–5 refuse the variant name as an unknown variant, exactly as
  before. Import budgets (`max_input_bytes`, `max_model_entities`) and the
  writer's byte limit apply unchanged.
* Staging: `codec::parse_document_up_to(bytes, limits, 6)` is the only reader
  of version 6, used by tests. The public `parse_document` still stops at 5
  and names `1, 2, 3, 4, 5` as supported. Replay of a parsed section edge
  refuses (`... have no topology variant in this build`) and never
  substitutes a carrier.

## Snapshot format 3

* Edge-curve tag 7, then centre, small axis, large axis (3 × `f64` bits
  each), small radius, large radius, and one side byte (`0` → `+1`,
  `1` → `-1`): 89 bytes after the tag. Never interned.
* A session without a section edge writes format 2, byte for byte
  (`required_format(false) == 2`).
* Formats 1 and 2 refuse tag 7 as `invalid edge curve`, unchanged.
* Staging: the production `read_edge_curve` has no tag 7 arm in any format,
  and the frame still refuses format 3 (`UnsupportedFormat`), digest intact.

## Remaining integration (after the live `EdgeCurve` variant lands)

1. **Live variant access.** The topology variant must expose the record's
   inputs (`center`, signed `S` and `L`, `r`, `R`, `σ`) and a constructor
   from them that reproduces `exact_perpendicular_cylinder_sections`'
   carrier bit for bit. The math `PerpendicularCylinderSection` keeps only
   derived fields (`u`, `v`, `side = σS`, `gap`) and no accessors today.
2. **Arena writer.** In `Builder` (`arena_io.rs`), map the live variant to
   `SerEdgeCurveView::PerpendicularCylinderSection(record)`; the codec then
   promotes the document to 6. Refuse an edge without an explicit trim
   before encoding (the codec already does).
3. **Arena reader.** Raise the public readers' ceiling from
   `WIRE_ROOT_FORMAT_VERSION` to `ARENA_SECTION_FORMAT_VERSION`
   (`codec::parse_document`), and make `SerEdgeCurve::into_curve` build the
   live variant (drop the `Option`). Add the variant to
   `curve_carrier_defect`/`analytic_carrier_error` as needed, and to every
   exhaustive edge-curve match in `arena_io.rs` (`owned_curve`, compaction).
4. **Snapshot writer.** Add the `write_edge_curve` arm calling
   `section_codec::write_section`, and choose the frame version with
   `required_format(has_section)` instead of the constant
   `SNAPSHOT_FORMAT_VERSION` (format 2 output must stay byte-identical).
5. **Snapshot reader.** Add the tag 7 arm to `read_edge_curve` calling
   `section_codec::read_section` (which refuses it under formats 1–2), widen
   the frame's accepted range to 3, and require the edge's explicit trim.
   The `In::version` field already carries the frame version.
6. **Tests to flip.** `the_public_reader_still_refuses_version_6`,
   `replay_refuses_section_edges_without_a_live_variant`,
   `the_production_edge_reader_still_refuses_tag_7` and
   `the_frame_still_refuses_format_3` assert the staged refusals and must be
   replaced by end-to-end round trips (live topology → bytes → topology,
   evaluation bit for bit, trims, mixed roots, malformed-input refusals).
7. **Downstream.** WASM bindings (`serializeSolids`/`deserializeSolids`,
   snapshots) need no change beyond the format bump; STEP/IGES writers need
   their own decision (a section edge has no STEP entity; NURBS fit or
   refusal) and are out of scope here.
