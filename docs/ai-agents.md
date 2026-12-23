# Using Remus from an AI agent

This guide is for people who let a language model design parts with Remus:
the model writes a plan of kernel operations, a program runs it, and errors go
back to the model to fix. It lists what to give the model, what to keep out of
its hands, and how to report failures so it can repair its own plan.

The examples use the WebAssembly kernel's batch API (`executeBatchV2`); the
Rust `Model` front door has the same operations.

## Run plans through `executeBatchV2`

`kernel.executeBatchV2(json)` takes a JSON array of `{ "op", "args" }` items
and returns one result per item: `{ "ok": value }` or
`{ "error": { "code", "category", "message", "details" } }`. A refused item
leaves the session as it was.

Solid arguments are kernel handles (numbers returned by earlier items). Models
are bad at predicting handles, so let the model name its steps instead (`"id":
"base"`), run one item per call, and replace names with the handles the kernel
returned. Stop at the first failing step: later steps depend on it.

## Never let the model write matrices

`transform` takes a 4×4 matrix. A model writing a rotation by hand rounds
`cos` and `sin` to a few digits; that matrix is not a rotation to `f64`
precision, so the kernel reads it as a slight stretch. Planes and cylinders
survive that, but some faces cannot, and a filleted box's sphere corners are
refused. Give the model these operations instead; the kernel builds the exact
matrix:

| Op | Args | Effect |
| --- | --- | --- |
| `translate` | `solid`, `by: [x, y, z]` | Moves the solid in place. |
| `rotate` | `solid`, `axis: "x" \| "y" \| "z" \| "-x" \| … \| [x, y, z]`, `degrees`, `about: [x, y, z]` (optional, default origin) | Turns the solid in place by the right-hand rule about the line through `about`. Quarter turns are exact. |

Both return the solid's handle, which keeps pointing at the moved solid. The
direct methods are `translateSolid(solid, dx, dy, dz)` and
`rotateSolid(solid, ax, ay, az, degrees, px, py, pz)`; in Rust,
`Model::translate` and `Model::rotate`.

If a model still sends a `transform` whose matrix is close to a rotation but
not exact, the refusal says so: the message ends with a hint naming `rotate`,
also in `details.hint`.

## A starter operation set

Most mechanical parts need only these. Units are millimetres, z is up.

| Op | Args | Notes |
| --- | --- | --- |
| `makeBox` | `width`, `height`, `depth` | Corner at the origin; spans +x, +y, +z. |
| `makeCylinder` | `radius`, `height` | Base centred on the origin, axis +z. |
| `makeCone` | `bottomRadius`, `topRadius`, `height` | Axis +z; one radius may be 0. |
| `makeSphere` | `radius` | Centred on the origin. |
| `makeTorus` | `majorRadius`, `minorRadius` | Centred on the origin, in the xy plane. |
| `translate`, `rotate` | see above | In place. |
| `copySolid` | `solid` | An independent copy. |
| `mirror` | `solid`, `px`, `py`, `pz` (plane point), `nx`, `ny`, `nz` (plane normal) | A mirrored copy. Defaults: the plane x = 0. |
| `fuse`, `cut`, `intersect` | `solidA`, `solidB` | Booleans; `cut` is A minus B. |
| `fuseAll` | `solids` | Union of a list. |
| `solidEdges` | `solid` | Every edge, as handles for `fillet` or `chamfer`. |
| `fillet` | `solid`, `edges`, `radius` | Returns a new solid. |
| `chamfer` | `solid`, `edges`, `distance` | Returns a new solid. |
| `validateSolid` | `solid` | Number of validation errors (0 is valid). |
| `volume`, `surfaceArea` | `solid`, `deflection` (optional) | mm³, mm². |
| `boundingBox` | `solid` | `[minX, minY, minZ, maxX, maxY, maxZ]`. |

Batch ops do not reject unknown argument names: a misspelt optional argument
is ignored and its default used. Check the names you give the model against
this table.

## Rules that keep plans valid

Give the model these in its instructions:

- Place parts with `translate` and `rotate`, in degrees.
- Make every cutting tool longer than the material it cuts, so cuts go
  cleanly through rather than ending exactly on a face.
- Fuse solids that touch or overlap. Fusing solids that do not touch does
  not join them into one connected part.
- Keep a fillet radius below half the thinnest wall it rounds. A radius of
  exactly half, or more, makes two rounds meet and is refused.
- Fillet the edges a part needs. Every edge of a box fillets; on a more
  complex body, a corner where several rounds meet can be refused
  (`unsupported vertex blend`). Round simple bodies first, then combine
  them, or round only the edges that need it.

## Send failures back with their codes

When a step fails, send the model the step number, the operation, the error's
`code` and `message`, and the plan it wrote, and ask for a corrected plan. The
`category` (`invalid_input`, `unsupported`, `internal`, …) tells it whether to
change an argument or the approach; `details.argument` names a bad argument,
and `details.hint` says what to use instead when the kernel knows. A fillet
or chamfer refusal that stops at a corner, an edge or a face says where: its
message ends with the place (`vertex 25 is at (-20, -5, 45), where selected
edges 36 and 37 meet`; `face 56 is a plane facing (0, 0, 1) spanning
(-36, -21, 30) to (36, 21, 30)`), and `details.sites` lists the same entities
with their handles, so the model can drop or change the edges at that corner.
Allow two or three repair rounds before giving up.

See the [failure taxonomy](kernel-maturity/failure-taxonomy.md) for every
category and code.
