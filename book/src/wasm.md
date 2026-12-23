# WebAssembly

Install the prebuilt package from Git or build it from a checkout with
`cargo xtask wasm-build` (nothing is on npm yet — see
[Getting Started](./getting-started.md)), then construct one kernel per
independent model:

```javascript
import { RemusKernel } from 'remus-wasm';

const kernel = new RemusKernel();
const box = kernel.makeBox(20, 10, 5);
const volume = kernel.volume(box, 0.05);
const inertia = kernel.inertiaTensor(box); // row-major 3x3, about the CoM
```

`meshQuality(solid, deflection, angularTolerance?)` inspects the same
tessellation controls as `tessellateSolid` and `tessellateSolidGrouped`.
Pass the render/export angular tolerance when checking that mesh; otherwise
both methods use the historical `0.35` radian default. The JSON result contains
`triangleCount`, `boundaryEdges`, `nonManifoldEdges`, `eulerCharacteristic`,
and `isWatertight`. Watertightness requires at least one non-degenerate
triangle, so an empty mesh never passes vacuously. Batch `meshQuality` accepts
the same optional `angularTolerance` field.

JavaScript receives opaque numeric handles. A handle is valid only for the
kernel instance that created it. Methods throw JavaScript errors for invalid
input or failed kernel operations; do not continue with a missing handle.

`cargo xtask wasm-build` keeps file exchange out of this package and builds
it as the separate `remus-wasm-io` translator. A direct Cargo build of
`remus-wasm` includes STEP, IGES, STL, 3MF, OBJ, PLY, and GLB I/O by default;
build with `--no-default-features` to leave it out:

```bash
cargo build -p remus-wasm --target wasm32-unknown-unknown \
  --release --no-default-features
```

Large sequences can use `executeBatch` to reduce JavaScript/WASM crossings.
`executeBatch` is the permanent compatibility entry point: each failure stays
`{"error":"human-readable message"}` and existing error text is not replaced
with a machine code.

Call `executeBatchV2` when code needs to branch on failures. It accepts the
same input and returns the same bare array and success envelopes, but errors
are structured:

`booleanWithQuality` is available in both batch versions and mirrors the
direct method. Its args are `operation`, `solidA`, `solidB`, and optional
`exactOnly`; success returns `{solid, quality, deflection?}`. With
`exactOnly: true`, a configuration needing mesh fallback returns an
`operation_failed` envelope whose category is `quality_refused` and whose
`details.kernelCode` is `exact_only_unattainable`.

The handle-returning booleans (`fuse`, `cut`, `intersect`, `fuseAll`, the
`*WithOptions` and `*WithEvolution` forms, and their batch ops) always behave
as if `exactOnly` were set: they have no field in which to disclose an
approximation, so they refuse with that same envelope rather than return a
mesh. `booleanWithQuality` without `exactOnly` is the one way to accept an
approximate result, and it says so in `quality`.

```ts
type BatchResultV2 =
  | { ok: unknown }
  | {
      error: {
        code: BatchErrorCodeV2;
        category: BatchFailureCategoryV2;
        message: string;
        details: Record<string, string | number | boolean | null>;
      };
    };
```

```json
{
  "error": {
    "code": "invalid_handle",
    "category": "invalid_input",
    "message": "invalid solid handle: index 42 is out of bounds",
    "details": {
      "entity": "solid",
      "index": 42,
      "operation": "volume",
      "operationIndex": 3
    }
  }
}
```

`details` is always an object. Per-operation errors always include `operation`
and zero-based `operationIndex`; other fields depend on the code. Parse and
whole-batch limit errors have no operation index because no individual
operation was dispatched.

| Code                      | Meaning                                                             | Stable details                                                        |
| ------------------------- | ------------------------------------------------------------------- | --------------------------------------------------------------------- |
| `invalid_json`            | The batch document is not valid JSON                                | `line`, `column`                                                      |
| `batch_limit_exceeded`    | The JSON byte or operation-count limit was exceeded                 | `resource`, `limit`, `actual`                                         |
| `missing_operation`       | An item has no valid `op` field                                     | `operationIndex`                                                      |
| `unknown_operation`       | The operation name is unsupported                                   | `operation`, `operationIndex`                                         |
| `invalid_argument`        | An argument is missing, non-finite, out of range, or the wrong type | `operation`, `operationIndex`, and `argument` when known              |
| `invalid_handle`          | A handle does not resolve to a live required entity                 | `operation`, `operationIndex`, `entity`, `index`                      |
| `topology_error`          | Referenced topology is absent or inconsistent                       | `operation`, `operationIndex`, and safe entity context                |
| `operation_failed`        | A modeling algorithm refused or failed the request                  | `operation`, `operationIndex`                                         |
| `resource_limit_exceeded` | A typed lower-layer import or model budget was exceeded             | `resource`, `limit`, `actual`; operation context when dispatched      |
| `internal_error`          | A failure cannot be safely classified                               | operation context when dispatched; no unstable internals are promised |

Each error also carries `category`, the kernel-wide coarse classification
from the failure taxonomy (`invalid_input`, `invalid_topology`,
`unsupported`, `nonconvergence`, `resource_limit`, `tolerance_violation`,
`quality_refused`, `cancelled`, `internal`). Today's ten codes project onto
`invalid_input`, `invalid_topology`, `resource_limit`, `quality_refused`, and
`internal`; the remaining categories are reserved for codes that arrive with
the operation contract. Branch on `category` for coarse handling and on
`code` for specific cases.

When the failure originated in a typed native error with a kernel registry
entry, `details.kernelCode` carries that fine-grained stable code (e.g.
`wire_not_closed`, `newton_nonconvergence`, `unsupported_edge_curve`) from
the native registry in `remus_math::diagnostic`. It is additive and
per-code optional: consumers must not require it.

A fillet or chamfer whose engine built a result that fails the operation's
own validation postcondition reports `operation_failed` with category
`internal`, `kernelCode` `postcondition-failed` and `details.errorCount`. The
input was valid; the engine failed. A request refused before the engine runs
(a non-positive radius, no edges) is `invalid_argument` /
`invalid_input` (`kernelCode` `invalid-input` on the blend ops).

A face move or cylindrical resize outside the qualified direct-edit cells
reports `kernelCode` `unsupported_move_face` with category `unsupported`.
`details.reason` names the typed cause: `unsupported_neighbor` (the selected
face borders a face the move cannot re-intersect; `neighborSurfaceType` names
its surface type), `partial_reversed_wall` (a partial wall facing into the
material, such as a blind bore) or `unclassified`. `details.surfaceType` is
the selected face's surface type. `resizeCylindricalFaceDetailed(solid, face,
radius)` returns the same refusal as a typed result instead of throwing, with
the blocking face's handle as `neighborFace`:

```json
{
  "status": "error",
  "value": null,
  "code": "unsupported_move_face",
  "category": "unsupported",
  "details": {
    "kernelCode": "unsupported_move_face",
    "reason": "unsupported_neighbor",
    "surfaceType": "cylinder",
    "neighborSurfaceType": "sphere",
    "neighborFace": 7,
    "operation": "resizeCylindricalFace",
    "message": "offset: move-face does not support face Id(7) (sphere): face is adjacent to selected move boundary edge 20"
  }
}
```

A full-turn wall whose seam with a sphere carries a rolling-ball fillet
resizes with the fillet: `resizeCylindricalFaceDetailed(solid, face, radius,
allowApproximate?)` removes the band to the exact sharp seam, resizes the wall
and rolls the measured radius back on, in one transaction, and reports it
under `details.reblend` (`radius`, `sourceBand`, and for a sampled band
`sourceDeviation` / `resultDeviation` in model units). An exact (torus) band
is rebuilt exactly. A sampled NURBS band has no exact form, so it is rebuilt
at the same approximate quality only with `allowApproximate: true`, reported
as `quality: "approximate"` with `approximateFaces`; without it the call
returns category `quality_refused` (`kernelCode` `exact_only_unattainable`,
`details.reason` `approximate_reblend_not_permitted`) and the body is
unchanged. The batch op takes the same `allowApproximate` argument.

Codes are lowercase ASCII snake case. New codes may be added, but an existing
code's meaning will not be broadened or reassigned. The `message` remains for
people and is not a branching contract. Direct WASM methods keep their current
thrown `JsError` behavior; E5b changes only the additive batch-v2 entry point.

Checkpoints use copy-on-write topology snapshots. `deleteSolid(handle)` retires
a solid and any topology entities not shared with another live solid. Retired
handles remain permanently invalid and are never reused. Deletion does not
compact the topology or reclaim its arena memory; create a new kernel when
memory reclamation is required. Deletion is rejected atomically while a live
compound, comp-solid, or assembly references the solid, and restoring an older
checkpoint never revives a retired handle.

`serializeSolid` and `serializeSolids` write version 2 arena documents; the
latter supports several solid roots with shared topology encoded once. Both are
bounded debug replay mechanisms, not geometry-interchange contracts. Frozen
version 1 input will remain readable by `deserializeSolid` and
`deserializeSolids`; new schema changes use additive versioned readers. Loads
always create fresh handles and do not restore unrelated kernel session state,
retired slots, assemblies, sketches, or checkpoints.
