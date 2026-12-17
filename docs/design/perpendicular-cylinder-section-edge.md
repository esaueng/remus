# Exact perpendicular cylinder section edges: Rust migration notes

Status: foundation (R3d). The carrier, topology variant, exhaustive
migration, strict STEP/IGES refusal and exact persistence (arena format 6,
snapshot format 3; see `perpendicular-section-persistence.md`) are in
place. Booleans do not yet emit these edges, the pipe-tee production path
stays off, and the opt-in compatibility STEP export is separate work.

## What changed

Two cylinders of unequal radii whose axes cross at an exact right angle
(a pipe tee) meet in two closed quartic loops. #2459 constructs them
exactly as `remus_math::analytic_intersection::PerpendicularCylinderSection`.
This change lets a B-rep edge store one:

```rust
pub enum EdgeCurve {
    // ...existing variants...
    PerpendicularCylinderSection(Box<PerpendicularCylinderSectionCurve>),
}
```

Equal-radius pairs keep their existing `EdgeCurve::Ellipse` carriers; the
new variant is only ever unequal-radius.

### Breaking changes

| Item | Change | What to do |
|------|--------|------------|
| `remus_topology::edge::EdgeCurve` | New variant `PerpendicularCylinderSection` | Add an arm to every exhaustive `match`. Do not add it to a `_ =>` arm without deciding the case: see the audit rule in `CLAUDE.md` ("Wildcard match arms"). |
| `remus_io::IoError` | New variant `UnsupportedEdgeCurve { format, curve, edge }` | Exhaustive matches on `IoError` need an arm (the gauntlet tool maps it to `FailureCategory::Unsupported`, code `unsupported_edge_curve`). |
| Arena documents | Format 6: a document holding a section edge is written as version 6; the public readers read versions 1–6 | A reader of an older build refuses a version 6 document as unsupported. Documents without the carrier keep their version and bytes. |
| Session snapshots | Format 3: a session holding a section edge is written as format 3; the reader accepts 1–3. New `remus_io::snapshot::NEWEST_SNAPSHOT_FORMAT_VERSION` (3); `SNAPSHOT_FORMAT_VERSION` stays 2 (the format of a session without the carrier, named by the WASM build identity) | Code that treated `SNAPSHOT_FORMAT_VERSION` as the newest readable format should use `NEWEST_SNAPSHOT_FORMAT_VERSION`. `write_snapshot` refuses a section edge without a valid explicit trim (`InvalidRequest`). |
| `PerpendicularSectionError` | Two new variants, `NotSimilarity` and `OrientationReversing`, and `reason()`, a static description of each refusal | Only callers of `similarity_image` see the new variants. |

No existing variant, field or default changed. Bodies that do not hold the
new carrier write byte for byte as before in every format; a test checks
this for a clean body in the same arena as a refused one.

## The carrier: `PerpendicularCylinderSectionCurve`

Module `remus_math::analytic_intersection::perpendicular_cylinders::edge_carrier`,
re-exported from `remus_math::analytic_intersection`.

#2459's `PerpendicularCylinderSection` keeps only what evaluation needs
(the crossing, `r`-scaled frame vectors and the gap). That loses the large
radius's rounding and the large axis's sign, so it cannot be stored and read
back losslessly. The wrapper keeps the defining data as the source of truth
and rebuilds #2459's section from it, through the same validation:

```rust
pub struct PerpendicularCylinderSectionData {
    pub center: Point3,         // where the two axes cross
    pub small_axis: Vec3,       // unit axis of the smaller cylinder
    pub large_axis: Vec3,       // unit axis of the larger cylinder
    pub small_radius: f64,      // r
    pub large_radius: f64,      // R, with r < R
    pub side: PerpendicularSectionSide, // which loop: +small_axis or -small_axis
}
```

The curve is

```text
C(t) = center + r·cos t·L + r·sin t·(S × L) + side·S·hypot(g, r·cos t)
```

where `S` and `L` are the small and large axes, `g² = R² − r²`, and `t` is the angle
round the smaller cylinder, with period `2π`.

| API | Contract |
|-----|----------|
| `new(data)` | Validates the data as #2459 does: finite, unequal and ordered radii, unit axes, axes whose dot product is exactly zero, and a placement and radius ratio the exact construction resolves. Returns a typed `PerpendicularSectionError` naming the first failure. |
| `from_section(run, branch, section)` | Lossless conversion from one #2459 section. Returns `Ok(None)` for an equal-radius (elliptic) section. Refused as `Mismatch` unless the rebuilt carrier matches it bit for bit. |
| `data()`, `PerpendicularCylinderSectionData::bits_eq` | The stored data, and bitwise equality on it (for codecs and history). |
| `PerpendicularSectionSide::{sign, from_sign}` | `±1.0` exactly. `from_sign` refuses anything else, including `±0`, NaN and values one ulp off. |
| `section()` | The #2459 evaluator. |
| `ParametricCurve` impl | `evaluate`, `tangent` and exact `derivative_pair` delegated to #2459; `domain()` is `(0, 2π)`. |
| `period()` | `2π`. |
| `angle_of(point)` | The parameter of a point on the loop, in `[0, 2π)`. |
| `coordinate_bound()` | A per-axis bound on the loop's coordinates (used by the periodic-domain validity check). |
| `translated(offset)` | Exact translation, re-validated. Parameters and trims carry over. |
| `reversed()` | The same loop traced the other way: `S → −S` and `side → −side`, so `reversed().evaluate(−t) == evaluate(t)`. A trim `(t0, t1)` becomes `(−t1, −t0)`. |
| `similarity_image(center, S', L', N')` | The image under an orientation-preserving similarity, given the images of `S`, `L` and `S × L`. Each image is divided by its own length ratio. Translations, exact axis permutations and sign changes, and power-of-two scales therefore carry the axes over bit for bit. Mirrors are refused (`OrientationReversing`), and so are non-uniform maps and shears (`NotSimilarity`: the image of `S × L` must be orthogonal to the images of `S` and `L` up to the rounding of applying the map, `32ε` relative, since a shear can keep every length and the handedness while tilting the normal). A general rotation rounds the axes off exact orthogonality and is refused (`AxesNotPerpendicular`), as #2459's construction would refuse that pair. |
| `speed_bound()`, `curvature_radius_bound()` | Whole-loop bounds `|C'| ≤ hypot(r, r²/g)` and curvature `≤ 1/r + 2/g`. Tessellation no longer sizes samples by them (see below). |

### Edge rules

- **Trims.** Like circles and ellipses, a stored trim is required
  (`Edge::strict_domain` reports `Missing` without one). A closed edge spans
  exactly one period, and an open arc spans at most one.
- **Reconstruction.** `reconstruct_domain_from_endpoints` reads `angle_of` at
  both ends, forward, as for the conics.
- **Type tag.** `"perpendicular_cylinder_section"`.

### Persistence (arena v6, snapshot v3)

Both formats persist exactly the six fields of
`PerpendicularCylinderSectionData`: the centre, the two signed unit axes,
the two radii (the arena as `serde_json` numbers, the snapshot as raw `f64`
bits) and the side (`±1` in the arena, one byte in the snapshot), together
with the edge's explicit trim. Readers call
`PerpendicularCylinderSectionCurve::new` and nothing else: the curve is
never rebuilt from #2459's evaluator fields, and data `new` refuses is
refused, not repaired. Round trips are checked with `bits_eq`. Details,
trim rules and the remaining gaps: `perpendicular-section-persistence.md`.

## Strict exports

STEP AP203/AP214 and IGES have no entity for this quartic. Their writers
refuse a body holding one (Remus's own arena and snapshot formats carry it
exactly; see above):

- `write_step*`, `write_step_assembly`: these scan the roots
  (`remus_io::exact_edges::first_perpendicular_section_edge`) before seam
  relocation or any output. They return
  `IoError::UnsupportedEdgeCurve { format: "STEP", curve: "perpendicular_cylinder_section", edge }`.
- `write_iges` and `write_iges_brep`: same scan, `format: "IGES"`.
- The WASM `toBREP` (the STEP writer) and `toBrepJson`: an invalid-input refusal naming the edge.

No writer emits a partial file. The writers' inner `match` arms also refuse
the variant, as a second line of defence.

## How other operations treat the carrier

The carrier is exact everywhere it is handled. Where no exact handling
exists, the operation refuses with a typed error, and nothing is fitted
silently.

**Exact.** These operations handle the carrier exactly:

- evaluation;
- translation and reversal (`extrude`, `offset_face`);
- similarity transforms (`transform`, exact sweep, in-place helix end caps);
- angle-based trims and splits (`blend` trimmer, `split_types::sub_trim`);
- whole-loop bounds (`remus_geometry::bounds::curve::perpendicular_section_bounds`, chamfer clearance);
- adaptive chord sampling for tessellation (see below).

### Tessellation sampling

The whole-loop bounds above give one uniform step for the entire trim, and
near equal radii that step is set by the quarter turns (`cos t = 0`), where
`|h''| = r²/g`. A full turn of `r = 12`, `R = 12.01` at deflection 0.005 and
angular tolerance 0.5 asked for 18 826 points and was refused past the
16 384-point edge budget; `R = 12.001` was refused even for a quarter trim.

`operations/src/tessellate/edge_sampling/section.rs` bisects the stored
trim instead and accepts each piece once bounds over that piece alone
certify it: chord sag at most `M₂ w² / 8` and tangent turn at most
`w M₂ / r`, with `M₂ ≥ max |C''|` from the extremes of `|cos t|` over the
piece and `|C'| ≥ r`. Only pieces near a quarter turn are refined, so the
count grows with the logarithm of `1/g`: the reported full turn takes 185
points, a quarter trim at `R = 12.001` 46, and a full turn with radii one
unit in the last place apart 249. The sequence has at least four segments,
keeps the trim's exact ends, and is refused once it would pass the edge
budget.

Every deflection-driven sampler of the edge shares that sequence: the
sample count, the shared-boundary plan's points and retained parameters,
wire outlines and planar outlines (forward and reversed uses). Only
`sample_edge_fixed`, an explicit fixed-count request, still samples
uniformly in the parameter. Measurement in `remus-check` samples sections
at its own fixed counts and is unchanged.

Edge length is a Simpson integral of the exact speed. This is the same
numerical integration used for the other non-arc carriers.

**Typed refusals.** These operations refuse the carrier:

- conversion to B-spline (`heal` `convert_to_bspline`, WASM NURBS extraction);
- offset projection;
- plane sections of faces trimmed by the carrier;
- curve projection;
- sketch projection;
- STEP and IGES output.

The GFA boolean front door refuses inputs holding the carrier, so no
boolean path meets it yet.

## Remaining work

- The opt-in compatibility STEP export (sibling work, separate files).
- The persistence gaps listed in `perpendicular-section-persistence.md`
  (snapshot endpoint certification, the WASM build identity's format label).
- Booleans that emit the carrier, and the pipe-tee production path.
  Production stays off, and no budget changes.
- Mirrors and general rotations of tee bodies are refused. Supporting them
  needs #2459's construction to accept axes that are orthogonal only to
  rounding.
