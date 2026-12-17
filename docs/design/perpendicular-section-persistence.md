# Persisting exact perpendicular cylinder sections (R3d-3)

Status: **live.** `EdgeCurve::PerpendicularCylinderSection` edges are written
and read by the public arena (format 6) and snapshot (format 3) codecs.
STEP and IGES writers still refuse them (`IoError::UnsupportedEdgeCurve`).

## What is persisted

`remus_math::analytic_intersection::exact_perpendicular_cylinder_sections`
returns, for two cylinders with exactly perpendicular, intersecting axes and
unequal radii `r < R`, two closed quartic carriers

```text
C(t) = c + r cos t · L + r sin t · (S × L) + σ · S · sqrt((R − r)(R + r) + (r cos t)²)
```

`c` is the crossing of the axes, `S` the smaller cylinder's stored axis, `L`
the larger one's, `σ = ±1` the side. Both formats persist exactly the
carrier's defining data, `PerpendicularCylinderSectionData` (the inputs of
`PerpendicularCylinderSectionCurve::new`), every `f64` bit for bit:

| Field | Meaning |
|-------|---------|
| `center` | `c` |
| `small_axis` | `S`, signed as stored on the smaller cylinder (never reoriented) |
| `large_axis` | `L`, signed as stored on the larger cylinder (never reoriented) |
| `small_radius` | `r` |
| `large_radius` | `R`, with `r < R` |
| `side` | `σ`, `+1` or `-1` |

**Validation.** Readers rebuild the carrier only through
`PerpendicularCylinderSectionCurve::new` (`perpendicular_section::section_curve`),
the one qualification of the math crate: finite data, unit axes, exactly
perpendicular axes (its exact predicate), `r < R` in the resolvable range,
the gap resolved at the placement's scale. A refusal is reported with the
constructor's static reason (`PerpendicularSectionError::reason`). There is
no second copy of these gates in `remus-io`. A carrier rebuilt from its data
evaluates bit for bit as the one written (unit test across axis signs and
radius orders against `exact_perpendicular_cylinder_sections`).

Equal radii give the two Steinmetz ellipses, which already persist as
`Ellipse` edges; equal radii are refused.

**Trim.** The carrier holds no trim. A section edge must store its explicit
trim, and readers never derive one (`remus_topology::edge::section_trim_defect`,
shared by both writers and both readers): present, finite, nonempty, and an
authority on the edge's loop by `Edge::strict_domain` (an open edge spans at
most one period, either way round; a closed edge exactly one period). It is
read off the carrier and the trim alone, without building a scratch
topology.

**Endpoints.** A live section edge's trim must also run between its actual
vertices (`remus_topology::edge::section_endpoint_defect`): the trim's start
evaluates to the start vertex and its end to the end vertex within the
effective tolerance (the edge's own, else the larger vertex tolerance), and
the carrier evaluates finitely, with a finite tangent, at the trim's
midpoint. Every tolerance it reads (both vertices', and the edge's when set)
must be finite, non-negative and at most `DEFAULT_MAX_ENTITY_TOLERANCE`, the
bound arena replay holds every entity to. This is the arena replay's
certificate (`certify_arena_edge_authority`), now applied by every path that
emits or admits a live section edge:

| Path | Trim authority | Endpoints |
|------|----------------|-----------|
| Arena writer (`encode_document`) | every section edge | every section edge (a document holds live edges only) |
| Arena replay | every section edge | every section edge |
| Snapshot writer | every slot, tombstones included | live edges |
| Snapshot reader (payload) | every slot, tombstones included | — |
| `Topology::from_image` (snapshot admission and direct image import) | live edges | live edges |

So a trim that is still a valid trim on its loop but no longer meets its
vertices (shifted along an open arc or a closed loop, reversed on an open
arc, read on the other side's carrier, or pointed at other vertices) is
refused on write and on read, and a trim either way round between its own
vertices (a genuinely reversed edge, or a wire using the edge reversed) is
admitted. Retired tombstones are not certified against their vertices: no
live entity reaches them, a vertex they shared may have moved since they
were retired, and restoring keeps them retired. Edges on every other carrier
keep their unchecked ends; nothing new is checked on legacy geometry.
The math section's optional `upper` interval is not persisted.

## Arena format 6

* New externally tagged edge-curve variant `PerpendicularCylinderSection`:
  `{"center":[..],"small_axis":[..],"large_axis":[..],"small_radius":r,"large_radius":R,"side":±1}`,
  byte-identical to `serde_json` on the derived record (tested).
* Version 6 uses the fields from version 5. Promotion preserves all supplied
  roots. Version 3 gains empty `sheet_roots` and `wire_roots` lists. Version 4
  keeps its `sheet_roots` and gains an empty `wire_roots` list.
* The writer emits 6 **only** when a section edge is present; every other
  document keeps its version and bytes (tested against the legacy writers).
* Versions 1–5 refuse the variant name as an unknown variant, exactly as
  before; versions past 6 are refused as unsupported. Import budgets
  (`max_input_bytes`, `max_model_entities`) and the writer's byte limit
  apply unchanged.
* The public readers (`deserialize_document`, `deserialize_solids`,
  `deserialize_wires`, ...) read versions 1–6. Every edge is replayed on a
  clone of the caller's topology and committed only when the whole document
  is admitted, so a refusal leaves the caller's topology unchanged.
* Compaction (`compact_document`) copies section edges with their trims.

## Snapshot format 3

* Edge-curve tag 7, then centre, small axis, large axis (3 × `f64` bits
  each), small radius, large radius, and one side byte (`0` → `+1`,
  `1` → `-1`): 89 bytes after the tag. Never interned.
* A session without a section edge writes format 2, byte for byte
  (`required_format(false) == 2`).
* Formats 1 and 2 refuse tag 7 as `invalid edge curve`, unchanged. The
  frame reads formats 1–3 (`NEWEST_SNAPSHOT_FORMAT_VERSION`); format 4 and
  later are `UnsupportedFormat`. `SNAPSHOT_FORMAT_VERSION` stays 2: it is
  the frame format of a session without a section edge. The WASM build
  identity names `NEWEST_SNAPSHOT_FORMAT_VERSION` instead (below).
* The writer refuses (`InvalidRequest`, naming the edge slot) a section edge
  the reader would refuse: a trim with no authority on its loop, or a live
  edge whose trim misses its vertices. The payload decoder returns `Corrupt`
  for invalid trim authority. For a valid trim that misses a live vertex,
  restore returns `Invalid` from `Topology::from_image`.

## WASM build identity

`remus-wasm` stamps one build identity into every snapshot it writes:
`remus-wasm <crate version> / snapshot format 3`, where 3 is
`NEWEST_SNAPSHOT_FORMAT_VERSION`, the snapshot generation the build supports
(the newest frame it reads). The identity names the build, not the frame:
a session without a section edge is still written as a format 2 frame
(byte for byte the earlier payload) and one holding a section edge as a
format 3 frame, both under that identity. `remus-io` callers keep their own
identities: the io writer's bytes for a session without a section edge are
unchanged for the same caller identity.

Earlier WASM builds stamped `/ snapshot format 2` (or `/ snapshot format 1`).
Restore requires the identical identity, so every snapshot cached by an
earlier WASM build is refused as `build_mismatch` before decoding, and the
consumer replays its history as documented in `docs/kernel-snapshots.md`;
the build check is not loosened for payloads the io crate could still
decode.

## Remaining gaps

1. **STEP and IGES.** Still refuse section edges before writing anything;
   a STEP representation (NURBS fit with disclosure, or refusal) is a
   separate decision.
2. **Producers.** No modeling operation emits section edges yet; the pipe-tee
   boolean must adopt the carrier before these formats see one outside
   tests. The WASM `toBrepJson` view refuses them.
