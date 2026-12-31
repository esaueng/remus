/* tslint:disable */
/* eslint-disable */

/** Stable error codes returned by `executeBatchV2`. */
export type BatchErrorCodeV2 =
| "invalid_json"
| "batch_limit_exceeded"
| "missing_operation"
| "unknown_operation"
| "invalid_argument"
| "invalid_handle"
| "topology_error"
| "operation_failed"
| "cancelled"
| "resource_limit_exceeded"
| "internal_error";

/** Kernel-wide failure categories carried by `executeBatchV2` errors. */
export type BatchFailureCategoryV2 =
| "invalid_input"
| "invalid_topology"
| "unsupported"
| "nonconvergence"
| "resource_limit"
| "tolerance_violation"
| "quality_refused"
| "cancelled"
| "internal";

/** Machine-readable error returned by `executeBatchV2`. */
export interface BatchErrorV2 {
    code: BatchErrorCodeV2;
    category: BatchFailureCategoryV2;
    message: string;
    details: Record<string, string | number | boolean | null>;
}

/** One parsed item in the JSON string returned by `executeBatchV2`. */
export type BatchResultV2 = { ok: unknown } | { error: BatchErrorV2 };


/**
 * A final-result face whose source could not be established.
 */
export interface UnresolvedEvolutionResultV1 {
    result: number;
    candidates: number[];
}

/**
 * A solid and the complete set of face handles relevant to one side of an
 * evolution operation.
 */
export interface EvolutionShapeV1 {
    solid: number;
    faces: number[];
}

/**
 * Atomic multi-source projection onto a solid.
 */
export interface SolidProjection {
    sources: SourceProjection[];
    quality: ProjectionQuality;
}

/**
 * Current attached plane and counts of refreshed external inputs.
 */
export interface LinkedSketchResolution {
    frame: SketchFrame;
    externalLines: number;
    externalCircles?: number;
    externalEllipses?: number;
}

/**
 * Disclosed projection quality; approximate deviation is a sampled maximum.
 */
export type ProjectionQuality = { kind: "exact" } | { kind: "approximate"; maxDeviation: number };

/**
 * Exact 2D curve returned in sketch-plane coordinates.
 *
 * NURBS are restricted to the source's trimmed interval. Their knots retain
 * that interval rather than being normalized to [0, 1]. Explicit tStart/tEnd
 * preserve the original parameterization and signed traversal, including
 * descending source intervals; the control net is never reversed.
 */
export type PlaneCurve2d = { kind: "line"; start: [number, number]; end: [number, number] } | { kind: "circle"; center: [number, number]; radius: number; startAngle: number; endAngle: number } | { kind: "ellipse"; center: [number, number]; semiMajor: number; semiMinor: number; rotation: number; startAngle: number; endAngle: number } | { kind: "nurbs"; tStart: number; tEnd: number; degree: number; knots: number[]; controlPoints: [number, number][]; weights: number[] };

/**
 * Handles for ordinary GCS constraints; the two point inputs are read-only.
 */
export interface ExternalLineHandles {
    line: number;
    start: number;
    end: number;
}

/**
 * Material side for `faceMaterialSense`: `"outward"` (boss-like) or
 * `"inward"` (bore- or pocket-like).
 *
 * A different question from edge convexity: a bore's top rim is convex
 * while its wall is inward. Report both; never collapse them.
 */
export type FaceMaterialSense = "outward" | "inward";

/**
 * One constant-angle planar face in a solid draft report.
 */
export interface PlanarFaceDraftResult {
    /**
     * Live source face handle.
     */
    face: number;
    /**
     * Signed angle in radians.
     */
    angleRadians: number;
    /**
     * Effective outward unit normal as `[x, y, z]`.
     */
    outwardNormal: number[];
}

/**
 * One counted healing repair category.
 */
export interface HealRepairDisclosure {
    /**
     * Stable machine-readable repair kind.
     */
    kind: string;
    /**
     * Number of repairs of this kind.
     */
    count: number;
}

/**
 * One issue reported by detailed solid validation.
 */
export interface ValidationIssueResult {
    /**
     * Issue severity: `error` or `warning`.
     */
    severity: string;
    /**
     * Human-readable description supplied by the operations validator.
     */
    description: string;
}

/**
 * One projected edge and its source parameter interval.
 */
export interface ProjectedEdge {
    edge: number;
    face: number;
    sourceStart: number;
    sourceEnd: number;
    planeCurve?: PlaneCurve2d;
}

/**
 * One row of `solidEdgeRelations`: the edge handle plus its convexity.
 *
 * Ship the bulk binding and tell the consumer to use it: a per-edge loop
 * over `edgeConvexity` on a 2 000-edge import rebuilds adjacency per call
 * (the quadratic trap), while this call builds it once.
 */
export interface EdgeRelationRow {
    /**
     * Edge handle (`u32` arena index).
     */
    edge: number;
    /**
     * Convex, concave, tangent, or unknown (never a guess).
     */
    relation: EdgeConvexityRelation;
    /**
     * Signed normal angle in radians, or `null` for unknown edges.
     */
    dihedralAngle: number | undefined;
}

/**
 * One source face and the final-result faces related to it.
 */
export interface EvolutionRelationV1 {
    source: number;
    results: number[];
}

/**
 * One source's first-hit projections onto a solid, in input order.
 */
export interface SourceProjection {
    source: number;
    edges: ProjectedEdge[];
    clipped: boolean;
}

/**
 * Optional controls for directional curve projection (P-Class 7.4 §8).
 */
export interface ProjectCurveOptions {
    allowApproximate?: boolean;
    approximationTolerance?: number;
    maxControlPoints?: number;
    planeFrame?: SketchFrame;
}

/**
 * Ordinary constraint handles whose ellipse geometry is read-only.
 */
export interface ExternalEllipseHandles {
    ellipse: number;
    center: number;
}

/**
 * Ordinary constraint handles whose external center/radius are read-only.
 */
export interface ExternalCircleHandles {
    circle: number;
    center: number;
}

/**
 * Per-edge convexity verdict for `edgeConvexity`.
 *
 * The `relation` retires the consumer adapter's `radialSense` inference
 * and its `'convex'` fallback: it is the kernel's own quadrant-probe
 * verdict, and `unknown` never guesses. `dihedralAngle` is the signed angle
 * between the two effective outward normals in radians — positive for
 * convex, negative for concave, near zero for tangent — and `null` when
 * the relation is `unknown` or the angle is unavailable.
 */
export type EdgeConvexityRelation = "convex" | "concave" | "tangent" | "unknown";

/**
 * Per-step entry in a `HealPipelineResult`.
 */
export interface HealStepResult {
    /**
     * Operator name that ran.
     */
    step: string;
    /**
     * Number of individual repair actions taken.
     */
    actionsTaken: number;
    /**
     * At least one fix was applied.
     */
    done: boolean;
    /**
     * At least one fix could not be applied.
     */
    failed: boolean;
    /**
     * Exact non-empty repair categories applied by this step.
     */
    repairs: HealRepairDisclosure[];
}

/**
 * Projection of one source onto a trimmed face.
 */
export interface ProjectedCurves {
    edges: ProjectedEdge[];
    face: number;
    quality: ProjectionQuality;
    clipped: boolean;
}

/**
 * Residual magnitude attributed to one constraint in a `gcsSolveDetailed`
 * report.
 *
 * A large magnitude is evidence about *where* a system is unsatisfied, not
 * proof that this constraint is at fault — one bad constraint pushes error
 * into every constraint sharing its parameters.
 */
export interface GcsConstraintResidual {
    /**
     * The `gcsAddConstraint` handle this magnitude belongs to.
     */
    constraint: number;
    /**
     * Largest absolute residual across the constraint's equations, measured
     * at the solver's final iterate — its best attempt, before any rollback.
     * Constraints the system could satisfy read ~0 here, so a magnitude that
     * survives marks where it could not.
     */
    maxResidual: number;
}

/**
 * Signed local surface draft. Angles are radians; this is not a trim or undercut test.
 */
export interface DraftAngleResult {
    /**
     * Signed angle relative to the pull direction.
     */
    angleRadians: number;
    /**
     * Effective outward unit normal as `[x, y, z]`.
     */
    outwardNormal: number[];
}

/**
 * Sketch plane coordinates; the y axis is normal × xAxis.
 */
export interface SketchFrame {
    origin: [number, number, number];
    xAxis: [number, number, number];
    normal: [number, number, number];
}

/**
 * Stable, versioned WASM contract returned by fillet/chamfer evolution APIs.
 *
 * `source.faces` and `result.faces` are the complete handle domains. A valid
 * payload accounts for every source as modified, deleted, or unresolved and
 * every result as modified, generated, or unresolved. The decoder rejects
 * handles outside those domains, duplicate pairs, overlaps between claim
 * kinds, and incomplete coverage.
 */
export interface FaceEvolutionPayloadV1 {
    /**
     * Contract version; currently always `1`.
     */
    schemaVersion: number;
    /**
     * Input solid and its complete source-face handle set.
     */
    source: EvolutionShapeV1;
    /**
     * Final solid and its complete final-face handle set.
     */
    result: EvolutionShapeV1;
    /**
     * Validated evolution claims between the two handle domains.
     */
    evolution: FaceEvolutionClaimsV1;
}

/**
 * Terminal state of a cancellable operation.
 */
export type CancellableOperationStatus = "completed" | "cancelled";

/**
 * Typed direct-method result for a mutating operation that returns a solid.
 *
 * O4.7 adds these envelopes alongside the legacy throwing methods. A failure
 * carries the same native registry code as `executeBatchV2`'s `kernelCode`,
 * falling back to its stable wire code when no finer native code exists.
 */
export type SolidOperationDetailedResult = { status: "ok"; code: null; category: null; details: Record<string, unknown>; value: number } | { status: "error"; code: string; category: "invalid_input" | "invalid_topology" | "unsupported" | "nonconvergence" | "resource_limit" | "tolerance_violation" | "quality_refused" | "cancelled" | "internal"; details: Record<string, unknown>; value: null };

/**
 * Typed result for `booleanWithCancellation`.
 *
 * Cancellation is returned as data rather than an unstructured JavaScript
 * exception, so callers can distinguish it without parsing prose. Other
 * operation failures still reject the call normally.
 */
export interface CancellableBooleanResult {
    /**
     * Discriminates a committed result from a rolled-back cancellation.
     */
    status: CancellableOperationStatus;
    /**
     * Stable native cancellation code, present only when cancelled.
     */
    code?: string;
    /**
     * Completed boolean result, absent when cancelled.
     */
    result?: BooleanQualityResult;
}

/**
 * Typed result for `booleanWithQuality`: a boolean result with its
 * disclosed quality, so a consumer can tell an exact result from a
 * mesh-fallback one instead of silently losing analytic surfaces.
 */
export interface BooleanQualityResult {
    /**
     * Handle of the result solid.
     */
    solid: number;
    /**
     * `"exact"` when the exact pipeline produced the result; `"approximate"`
     * when the mesh (co-refinement) fallback ran and analytic surface types
     * were lost.
     */
    quality: string;
    /**
     * Tessellation deflection the fallback ran at, in model units. Present
     * only when `quality` is `"approximate"`.
     */
    deflection?: number;
}

/**
 * Typed result for `boundingBox`.
 */
export interface BoundingBoxResult {
    min_x: number;
    min_y: number;
    min_z: number;
    max_x: number;
    max_y: number;
    max_z: number;
}

/**
 * Typed result for `edgeConvexity`.
 */
export interface EdgeConvexityResult {
    /**
     * Convex, concave, tangent, or unknown (never a guess).
     */
    relation: EdgeConvexityRelation;
    /**
     * Signed normal angle in radians, or `null` for unknown edges.
     */
    dihedralAngle: number | undefined;
}

/**
 * Typed result for `fixShapeWithConfig`.
 */
export interface HealFixResult {
    /**
     * Handle of the healed solid (may differ from the input).
     */
    solid: number;
    /**
     * Number of individual repair actions taken.
     */
    actionsTaken: number;
    /**
     * At least one fix was applied.
     */
    done: boolean;
    /**
     * At least one fix could not be applied.
     */
    failed: boolean;
    /**
     * Exact non-empty repair categories applied.
     */
    repairs: HealRepairDisclosure[];
    /**
     * Both independent validators accepted the returned solid.
     */
    verified: boolean;
}

/**
 * Typed result for `gcsDof`.
 */
export interface GcsDofResult {
    /**
     * Degrees of freedom remaining (under-constrained dimensions).
     */
    dof: number;
    /**
     * Rank of the constraint Jacobian.
     */
    rank: number;
    /**
     * Total solver parameters.
     */
    numParams: number;
    /**
     * Total constraint equations.
     */
    numEquations: number;
}

/**
 * Typed result for `gcsSolveDetailed`.
 *
 * Kernel-internal constraints (an arc's centre–endpoint tie) carry no
 * `gcsAddConstraint` handle. They are excluded from `constraintResiduals`
 * entirely and summarised by `internalMaxResidual` instead, so no internal
 * equation is ever attributed to a caller's constraint.
 */
export interface GcsSolveDiagnostics {
    /**
     * Whether the solver reached the requested tolerance.
     */
    converged: boolean;
    /**
     * Number of DogLeg iterations used.
     */
    iterations: number;
    /**
     * Maximum absolute residual at the solver's final iterate.
     */
    maxResidual: number;
    /**
     * Maximum absolute residual at the state now published in the sketch.
     * Differs from `maxResidual` only when `rolledBack` is set.
     */
    publishedMaxResidual: number;
    /**
     * Degrees of freedom remaining (`numParams - rank`).
     */
    dof: number;
    /**
     * Rank of the constraint Jacobian.
     */
    rank: number;
    /**
     * Total free solver parameters.
     */
    numParams: number;
    /**
     * Total residual equations, kernel-internal constraints included.
     */
    numEquations: number;
    /**
     * Per-constraint residuals for caller-added constraints only.
     */
    constraintResiduals: GcsConstraintResidual[];
    /**
     * Largest residual over kernel-internal constraints alone.
     */
    internalMaxResidual: number;
    /**
     * Whether the attempt was discarded and the pre-solve geometry restored.
     * A rejected solve never leaves partially moved geometry published.
     */
    rolledBack: boolean;
    /**
     * Whether some equation is linearly dependent on the others
     * (`rank < numEquations`). Reported independently of `classification`,
     * which can only name one state.
     */
    redundant: boolean;
    /**
     * One of `solved`, `underConstrained`, `redundant`, `unsatisfied`.
     *
     * `unsatisfied` means the solver did not converge — it does **not**
     * identify a conflicting constraint. Non-convergence is equally
     * consistent with contradictory constraints, a poor starting point, or
     * too small an iteration budget.
     */
    classification: string;
}

/**
 * Typed result for `gcsSolve`.
 */
export interface GcsSolveResult {
    /**
     * Whether the solver converged within tolerance.
     */
    converged: boolean;
    /**
     * Number of DogLeg iterations used.
     */
    iterations: number;
    /**
     * Maximum absolute residual after solving.
     */
    maxResidual: number;
}

/**
 * Typed result for `getFaceCurvature`.
 *
 * Principal curvatures at `(u, v)` on a face's surface, sorted `k1 >= k2`,
 * signed positive for convex-outward relative to the face's effective
 * outward normal (flipping the face orientation flips `k1`, `k2`, `mean`;
 * `gaussian` is orientation-independent). `directions` is `null` at
 * umbilic points (sphere, plane, near-umbilic NURBS regions), where every
 * tangent direction is principal.
 */
export interface FaceCurvatureResult {
    /**
     * Largest principal curvature (convex-outward positive).
     */
    k1: number;
    /**
     * Smallest principal curvature.
     */
    k2: number;
    /**
     * Gaussian curvature `K = k1·k2` (orientation-independent).
     */
    gaussian: number;
    /**
     * Mean curvature `H = (k1 + k2)/2` (flips with face orientation).
     */
    mean: number;
    /**
     * Unit principal direction of `k1` `[x, y, z]`, or `null` at an
     * umbilic point.
     */
    d1: number[] | undefined;
    /**
     * Unit principal direction of `k2`, or `null` at an umbilic point.
     */
    d2: number[] | undefined;
}

/**
 * Typed result for `healSolidDetailed`.
 */
export interface HealDetailedResult {
    /**
     * Handle of the healed solid.
     */
    solid: number;
    /**
     * Exact non-empty repair categories applied.
     */
    repairs: HealRepairDisclosure[];
    /**
     * Total number of repairs applied.
     */
    totalRepairs: number;
    /**
     * Both independent validators accepted the returned solid.
     */
    verified: boolean;
}

/**
 * Typed result for `massProperties`.
 */
export interface MassPropertiesResult {
    /**
     * Solid volume (mass at unit density).
     */
    volume: number;
    /**
     * Center of mass `[x, y, z]`.
     */
    centerOfMass: number[];
    /**
     * Inertia tensor about the center of mass, global axes:
     * `[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]` (unit density).
     */
    inertia: number[];
    /**
     * Principal moments of inertia, ascending.
     */
    principalMoments: number[];
    /**
     * Principal axes as three unit vectors, row-major
     * `[x0, y0, z0, x1, y1, z1, x2, y2, z2]`, matching `principalMoments`.
     */
    principalAxes: number[];
}

/**
 * Typed result for `meshQuality`.
 */
export interface MeshQualityResult {
    /**
     * Non-degenerate triangles retained after position welding. A value of
     * zero is never watertight.
     */
    triangleCount: number;
    /**
     * Edges used by exactly one triangle after position welding (0 for a
     * watertight mesh).
     */
    boundaryEdges: number;
    /**
     * Edges used by more than two triangles after position welding.
     */
    nonManifoldEdges: number;
    /**
     * Euler characteristic `V - E + F` of the welded mesh (2 for a single
     * closed genus-0 shell).
     */
    eulerCharacteristic: number;
    /**
     * True when the welded mesh is non-empty and has no boundary or
     * non-manifold edges.
     */
    isWatertight: boolean;
}

/**
 * Typed result for `offsetFaceWithQuality`: a face-offset result with its
 * disclosed quality, so a consumer can tell an exact analytic offset from
 * a sampled NURBS refit.
 */
export interface FaceOffsetQualityResult {
    /**
     * Handle of the result face.
     */
    face: number;
    /**
     * `"exact"` when the analytic rule of the face's surface family
     * produced the result; `"approximate"` when the NURBS face was offset
     * by sampling and refitting.
     */
    quality: string;
    /**
     * Grid resolution per parameter direction the refit ran at. Present
     * only when `quality` is `"approximate"`.
     */
    samples?: number;
}

/**
 * Typed result for `polygonUnion2d` and `polygonBoolean2d`.
 *
 * Each loop is a flat `[x0, y0, x1, y1, ...]` array of 2D coordinates.
 * `outer` loops are counter-clockwise, `holes` are clockwise; a loop is
 * implicitly closed (the last point is not repeated). Keeping the two
 * lists separate is the whole point of this type — a downstream consumer
 * building a face with holes must know which loops bound material and
 * which remove it.
 */
export interface PolygonBoolean2dResult {
    /**
     * Counter-clockwise outer boundary loops, each a flat `[x, y, ...]` array.
     */
    outer: number[][];
    /**
     * Clockwise hole loops, each a flat `[x, y, ...]` array.
     */
    holes: number[][];
}

/**
 * Typed result for `repairSolidDetailed`.
 */
export interface RepairDetailedResult {
    /**
     * Handle of the repaired solid.
     */
    solid: number;
    /**
     * Error count before repair.
     */
    errorsBefore: number;
    /**
     * Exact non-empty repair categories applied.
     */
    repairs: HealRepairDisclosure[];
    /**
     * Total number of repairs applied.
     */
    totalRepairs: number;
    /**
     * Error count after repair; always zero on success.
     */
    errorsAfter: number;
    /**
     * Both independent validators accepted the returned solid.
     */
    verified: boolean;
}

/**
 * Typed result for `runHealPipeline`.
 */
export interface HealPipelineResult {
    /**
     * Handle of the healed solid (may differ from the input).
     */
    solid: number;
    /**
     * One entry per executed step, in order.
     */
    steps: HealStepResult[];
    /**
     * Both independent validators accepted the returned solid.
     */
    verified: boolean;
}

/**
 * Typed result for `shellWithQuality`: a shell result with its
 * disclosed quality, so a consumer can tell an exact inner skin from a
 * sampled-NURBS one instead of silently losing analytic surfaces.
 */
export interface ShellQualityResult {
    /**
     * Handle of the result solid.
     */
    solid: number;
    /**
     * `"exact"` when every inner face is the exact analytic offset of its
     * source face; `"approximate"` when the sampled NURBS path built the
     * inner skin for the named faces.
     */
    quality: string;
    /**
     * Model-unit sample spacing the NURBS refit ran at. Present only when
     * `quality` is `"approximate"`.
     */
    deflection?: number;
    /**
     * Source-face indices whose inner skin is sampled. Present only when
     * `quality` is `"approximate"`.
     */
    sampledFaces?: number[];
}

/**
 * Typed result for `sketchSolve`.
 */
export interface SketchSolveResult {
    converged: boolean;
    points: number[];
    residual: number;
}

/**
 * Typed result for `tessellateSolidGrouped`.
 */
export interface GroupedMeshResult {
    positions: number[];
    normals: number[];
    indices: number[];
    faceOffsets: number[];
}

/**
 * Typed result for `tessellateSolidUV`.
 */
export interface UvMeshResult {
    positions: number[];
    normals: number[];
    indices: number[];
    uvs: number[];
}

/**
 * Typed result for `unifyFacesChecked`: the face merge plus the strict
 * validations `unifyFaces` performs on its input and its candidate, so a
 * caller gating a boolean result does not validate the same solid again.
 */
export interface UnifyFacesDetailedResult {
    /**
     * Faces removed by unification (zero when nothing merged or reverted).
     */
    facesMerged: number;
    /**
     * Strict validation error count of the solid before unification.
     */
    inputErrors: number;
    /**
     * Strict validation error count of the solid after the call: the merged
     * candidate when kept, the unchanged input when reverted.
     */
    resultErrors: number;
    /**
     * The merge was rolled back because the candidate failed strict
     * validation while the input had passed it.
     */
    reverted: boolean;
}

/**
 * Typed result for `validateSolidDetailed` and
 * `validateSolidDetailedWithOptions`.
 */
export interface ValidationReportResult {
    /**
     * Number of error-severity issues.
     */
    errorCount: number;
    /**
     * Number of warning-severity issues.
     */
    warningCount: number;
    /**
     * All validation issues in validator order.
     */
    issues: ValidationIssueResult[];
}

/**
 * Version 1 face-evolution claims.
 */
export interface FaceEvolutionClaimsV1 {
    provenance: EvolutionProvenanceV1;
    modified: EvolutionRelationV1[];
    generated: EvolutionRelationV1[];
    deleted: number[];
    unresolvedResults: UnresolvedEvolutionResultV1[];
    unresolvedSources: number[];
}

/**
 * Whether the payload contains construction history or an explicit refusal.
 */
export type EvolutionProvenanceV1 = "construction" | "unavailable";


/**
 * Edge polylines for wireframe rendering, exposed to JavaScript.
 *
 * Positions are flattened to `[x, y, z, x, y, z, ...]` format.
 * Offsets are float-array indices into `positions` (already multiplied by 3).
 */
export class JsEdgeLines {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Return all data in a single packed buffer for efficient FFI transfer.
     *
     * Layout: `[pos_bytes: u32 LE, off_bytes: u32 LE,
     *          positions: f64 LE..., offsets: u32 LE...]`
     */
    packedBuffer(): Uint8Array;
    /**
     * Number of edges.
     */
    readonly edgeCount: number;
    /**
     * Start index into the flattened positions array for each edge polyline.
     *
     * The i-th edge's positions span from `positions[offsets[i]]` to
     * `positions[offsets[i+1]]` (or to the end for the last edge).
     * Each offset is already a float-array index (vertex index × 3).
     */
    readonly offsets: Uint32Array;
    /**
     * Flattened vertex positions as `[x, y, z, ...]`.
     */
    readonly positions: Float64Array;
}

/**
 * A triangle mesh with per-face triangle grouping, exposed to JavaScript.
 *
 * The binary counterpart to the JSON `tessellateSolidGrouped`: positions and
 * normals are packed `Float32Array`s and indices/`faceOffsets` are
 * `Uint32Array`s, so the whole mesh crosses the WASM boundary as bulk memory
 * copies instead of a JSON string round-trip. `f32` matches what mesh
 * consumers (GPU vertex buffers) use, halving the transfer versus `f64`.
 */
export class JsGroupedMesh {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Move face offsets out once; subsequent getters return an empty array.
     */
    takeFaceOffsets(): Uint32Array;
    /**
     * Move triangle indices out once without cloning their Rust allocation.
     */
    takeIndices(): Uint32Array;
    /**
     * Move positions out once; returned JS storage remains owned after free.
     */
    takePositions(): Float32Array;
    /**
     * Per-face start offsets into `indices`: `faceOffsets[i]` is the start of
     * face `i`, and the final element equals `indices.length`.
     */
    readonly faceOffsets: Uint32Array;
    /**
     * Triangle indices (groups of 3).
     */
    readonly indices: Uint32Array;
    /**
     * Flattened per-vertex normals as `[nx, ny, nz, ...]`.
     */
    readonly normals: Float32Array;
    /**
     * Flattened vertex positions as `[x, y, z, ...]`.
     */
    readonly positions: Float32Array;
}

/**
 * A triangle mesh exposed to JavaScript.
 *
 * Positions and normals are flattened to `[x, y, z, x, y, z, ...]` format
 * for efficient WASM transfer and direct use as GPU vertex buffers.
 */
export class JsMesh {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Return all mesh data in a single packed buffer for efficient FFI transfer.
     *
     * Layout: `[pos_bytes: u32 LE, norm_bytes: u32 LE, idx_bytes: u32 LE,
     *          positions: f64 LE..., normals: f64 LE..., indices: u32 LE...]`
     *
     * This avoids three separate `.clone()` + FFI copies that the individual
     * getters (`positions`, `normals`, `indices`) would incur.
     */
    packedBuffer(): Uint8Array;
    /**
     * Triangle indices (groups of 3).
     */
    readonly indices: Uint32Array;
    /**
     * Flattened per-vertex normals as `[nx, ny, nz, ...]`.
     */
    readonly normals: Float64Array;
    /**
     * Flattened vertex positions as `[x, y, z, ...]`.
     */
    readonly positions: Float64Array;
    /**
     * Number of triangles in the mesh.
     */
    readonly triangleCount: number;
    /**
     * Number of vertices in the mesh.
     */
    readonly vertexCount: number;
}

/**
 * A 3D point exposed to JavaScript.
 */
export class JsPoint3 {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Create a new 3D point.
     */
    constructor(x: number, y: number, z: number);
    /**
     * X coordinate.
     */
    x: number;
    /**
     * Y coordinate.
     */
    y: number;
    /**
     * Z coordinate.
     */
    z: number;
}

/**
 * A 3D vector exposed to JavaScript.
 */
export class JsVec3 {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Compute the length of this vector.
     */
    length(): number;
    /**
     * Create a new 3D vector.
     */
    constructor(x: number, y: number, z: number);
    /**
     * X component.
     */
    x: number;
    /**
     * Y component.
     */
    y: number;
    /**
     * Z component.
     */
    z: number;
}

/**
 * A selected document copied into a fresh kernel, with ordered root remaps.
 *
 * Read the roots and call `takeKernel()` once. Each root belongs exclusively
 * to that new owner. Freeing this object before taking the kernel drops the
 * copied document; freeing it afterwards leaves the taken kernel intact.
 */
export class KernelDocumentCopy {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Transfer the new kernel to the caller. A second call throws.
     */
    takeKernel(): RemusKernel;
    /**
     * Sheet roots corresponding to the requested sheets, including aliases.
     */
    readonly sheets: Uint32Array;
    /**
     * Solid roots corresponding to the requested solids, including aliases.
     */
    readonly solids: Uint32Array;
    /**
     * Wire roots corresponding to the requested wires, including aliases.
     */
    readonly wires: Uint32Array;
}

/**
 * A one-shot cooperative cancellation signal for a modeling operation.
 *
 * Clones share one monotonic flag. Native multithreaded hosts can signal it
 * concurrently; cancelling before a call also refuses that call without
 * touching topology. A single-threaded browser worker cannot process a new
 * JS call while WASM is running, so active browser cancellation still needs
 * the app's worker/shared-memory transport.
 */
export class OperationCancellationToken {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Requests cancellation. The request cannot be reset.
     */
    cancel(): void;
    /**
     * Whether cancellation has been requested.
     */
    isCancelled(): boolean;
    /**
     * Creates an uncancelled token.
     */
    constructor();
}

/**
 * The B-Rep modeling kernel.
 *
 * Owns all topological state. JavaScript holds this reference and
 * invokes methods to create, transform, and query geometry.
 */
export class RemusKernel {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Add hole wires to an existing face, creating a new face with the same
     * surface but additional inner wires.
     *
     * Every hole wire is validated before the face is built: it must be a
     * closed loop, lie on the face's surface within tolerance, and — on a
     * planar face — be contained in the outer wire and disjoint from the
     * face's other holes. The scope of these checks, and why containment is
     * planar-only, is documented on
     * [`holed_face`](crate::holed_face). Hole winding is not
     * constrained; `extrude` handles either.
     *
     * The source face is left untouched — this returns a NEW face handle.
     *
     * # Errors
     *
     * Returns an error if any handle is invalid, or if a hole wire is open,
     * off-surface, outside the outer wire, duplicated, or overlapping
     * another hole.
     */
    addHolesToFace(face: number, hole_wire_handles: Uint32Array): number;
    /**
     * Returns a copy of the reference with a type discriminator
     * (`"surfaceType"` or `"curveType"`) appended.
     */
    addRefDiscriminator(reference: string, discriminator: string, tag: string): string;
    /**
     * Get faces adjacent to a given face within a solid.
     *
     * Returns an array of face handles.
     */
    adjacentFaces(solid: number, face: number): Uint32Array;
    /**
     * Approximate a curve through points (least-squares).
     *
     * Returns an edge handle.
     */
    approximateCurve(coords: Float64Array, degree: number, num_control_points: number): number;
    /**
     * Approximate a curve through points using LSPIA (progressive iteration).
     *
     * Returns an edge handle. A fit that does not reach `tolerance` within
     * `max_iterations` carries the iterate with the smallest maximum
     * deviation; this binding does not report whether it converged.
     */
    approximateCurveLspia(coords: Float64Array, degree: number, num_control_points: number, tolerance: number, max_iterations: number): number;
    /**
     * Approximate a grid of points into a NURBS surface using LSPIA.
     *
     * Returns a face handle.
     */
    approximateSurfaceLspia(coords: Float64Array, rows: number, cols: number, degree_u: number, degree_v: number, num_cps_u: number, num_cps_v: number, tolerance: number, max_iterations: number): number;
    /**
     * Add a child component to a parent in an assembly.
     *
     * Returns the component ID.
     */
    assemblyAddChild(assembly: number, parent: number, name: string, solid: number, matrix: Float64Array): number;
    /**
     * Add a root component to an assembly.
     *
     * Returns the component ID.
     */
    assemblyAddRoot(assembly: number, name: string, solid: number, matrix: Float64Array): number;
    /**
     * Get the bill of materials for an assembly.
     *
     * Returns a JSON string: `[{"name": "...", "solidIndex": n, "instanceCount": n}, ...]`.
     */
    assemblyBom(assembly: number): string;
    /**
     * Flatten an assembly into `[(solid, matrix), ...]`.
     *
     * Returns a JSON string: `[{"solid": u32, "matrix": [16 floats]}, ...]`.
     */
    assemblyFlatten(assembly: number): string;
    /**
     * Create a new empty assembly. Returns an opaque assembly handle.
     */
    assemblyNew(name: string): number;
    /**
     * Perform a bounded exact boolean between two Compound operands.
     *
     * Disjoint fuse, pairwise exact intersect, and a single cut-tool
     * distributed over target members are qualified. Fuse requiring member
     * merges and multi-tool Cut fail closed until recursive lineage composition
     * is available.
     *
     * # Errors
     *
     * Returns an error for invalid handles, overlapping input members, an
     * unknown operation, or an unqualified exact configuration.
     */
    booleanCompoundRegions(op: string, a: number, b: number): number;
    /**
     * Perform an exact boolean whose disconnected volumetric regions remain
     * separate solids in a Compound.
     *
     * `op` accepts the same spellings as `booleanWithQuality`. The returned
     * handle can be expanded with `getCompoundSolids`. This path is exact-only
     * and fails closed if any region or its construction lineage is invalid.
     * Existing single-solid `fuse`, `cut`, and `intersect` remain compatible.
     *
     * # Errors
     *
     * Returns an error for invalid handles, an unknown operation, or an
     * unqualified exact result.
     */
    booleanRegions(op: string, a: number, b: number): number;
    /**
     * Performs a boolean governed by a cooperative cancellation token.
     *
     * Cancellation is typed (`operation_cancelled`) and transactional: no
     * partial topology is retained. Result quality follows
     * `booleanWithQuality`, including the optional exact-only policy and the
     * optional SSI work-budget caps. The final four additive arguments cap
     * marching steps, pending branch seeds, traced segments, and branch
     * points per direction; omitted or `null` values preserve their kernel
     * defaults.
     */
    booleanWithCancellation(op: string, a: number, b: number, token: OperationCancellationToken, exact_only?: boolean | null, newton_iterations?: number | null, subdivision_depth?: number | null, march_steps?: number | null, queue_size?: number | null, segments?: number | null, branches_per_direction?: number | null): CancellableBooleanResult;
    /**
     * Perform a boolean with disclosed result quality.
     *
     * `op` is `"fuse"`/`"union"`, `"cut"`/`"difference"`, or
     * `"intersect"`/`"intersection"`. The plain `fuse`/`cut`/`intersect`
     * bindings are exact-only since B21: a pair the exact pipeline cannot
     * handle returns the typed `exact_only_unattainable` refusal instead of
     * a mesh. This binding is the explicitly permissive opt-in — it reports
     * whether the mesh (co-refinement) fallback ran (`quality:
     * "approximate"` plus the fallback deflection, which discards analytic
     * surface types), and `exact_only = true` turns that fallback into the
     * same typed refusal so an exact-or-nothing caller never receives a
     * faceted body.
     *
     * `newton_iterations` optionally caps the coupled Newton refinement
     * iterations of every NURBS surface-surface intersection inside the
     * operation (a non-negative integer; `0` disables refinement). Omitted
     * or `null` keeps the kernel default, reproducing prior behavior.
     * `subdivision_depth` likewise caps recursive SSI seed subdivision
     * (`0` disables recursive splitting; omitted or `null` keeps depth 6).
     * The additive `march_steps`, `queue_size`, `segments`, and
     * `branches_per_direction` arguments cap the remaining SSI marcher and
     * branch-exploration work. Omitted or `null` values retain the historical
     * defaults (200, 100, 50, and 10 respectively).
     *
     * # Errors
     *
     * Returns an error if a handle is invalid, the op string is unknown,
     * any work-budget argument is not a non-negative integer within the
     * public work budget, or (under `exact_only`) the exact pipeline cannot
     * produce the result.
     */
    booleanWithQuality(op: string, a: number, b: number, exact_only?: boolean | null, newton_iterations?: number | null, subdivision_depth?: number | null, march_steps?: number | null, queue_size?: number | null, segments?: number | null, branches_per_direction?: number | null): BooleanQualityResult;
    /**
     * Compute the axis-aligned bounding box of a solid.
     *
     * Returns `[min_x, min_y, min_z, max_x, max_y, max_z]`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or has no vertices.
     */
    boundingBox(solid: number): Float64Array;
    /**
     * Counters, entries and estimated retained bytes of every cache the
     * kernel reads, as camelCase JSON: `{ caches: { <name>: { scope, ... } },
     * estimatedBytes }`.
     *
     * `scope` is `"session"` for caches this kernel's cache scope holds (RFC
     * 0009) and `"thread"` for caches still shared by the whole module. A
     * cache that is off reads `null`; a byte figure the cache does not track
     * reads `null` and is left out of `estimatedBytes`. Byte figures are
     * estimates, not RSS. Contains no geometry or arena handles.
     *
     * # Errors
     * Returns an error when the diagnostic cannot be serialized.
     */
    cacheMemoryStats(): string;
    /**
     * Captures an entity's geometric signature as a portable reference
     * string — the inference-tier recovery anchor. `quantum` is the
     * tolerance-derived quantization (pass the model's linear
     * tolerance).
     */
    captureSignatureRef(kind: string, handle: number, quantum: number): string;
    /**
     * Compute the center of mass of a solid (uniform density).
     *
     * Returns `[x, y, z]`. Integrates the exact face geometry, so the
     * result is deflection-independent; `deflection` is accepted for API
     * compatibility and ignored.
     *
     * # Errors
     *
     * Returns an error if the solid has zero volume or integration fails.
     */
    centerOfMass(solid: number, deflection: number): Float64Array;
    /**
     * Chamfer edges of a solid.
     *
     * `edge_handles` is an array of edge handles. Returns a solid handle.
     *
     * # Errors
     *
     * Returns an error if distance is non-positive or edges are invalid.
     */
    chamfer(solid: number, edge_handles: Uint32Array, distance: number): number;
    /**
     * Cut corners of a 2D polygon with flat bevels.
     *
     * `coords` is a flat array `[x,y, x,y, ...]`.
     * `distance` is the chamfer distance from each corner.
     * Returns a flat array of the chamfered polygon coordinates.
     */
    chamfer2d(coords: Float64Array, distance: number): Float64Array;
    /**
     * Chamfer edges and return exact, disclosed-approximate, or refused
     * results as typed data.
     *
     * Additive twin of [`chamfer`](Self::chamfer_solid): the planar bevel
     * first, then the walking builder, with the legacy method unchanged.
     * `details.engine` is `planarBevel`, `walking`, or `mixed`; quality and
     * `exactOnly` follow [`filletDetailed`](Self::fillet_detailed).
     */
    chamferDetailed(solid: number, edge_handles: Uint32Array, distance: number, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * Chamfer edges with distance and angle using the v2 blend engine.
     *
     * Returns a new solid handle.
     *
     * # Errors
     *
     * Returns an error if the solid or edge handles are invalid, or the
     * blend computation fails.
     */
    chamferDistanceAngle(solid: number, edge_handles: Uint32Array, distance: number, angle: number): number;
    /**
     * Distance-angle chamfer on the v2 blend engine, as typed data.
     *
     * Additive twin of [`chamferDistanceAngle`](Self::chamfer_distance_angle),
     * unchanged; `angle` is in radians, inside `(0, π/2)`. Quality,
     * `details.engine` and `exactOnly` follow
     * [`filletDetailed`](Self::fillet_detailed), and skipped edges
     * [`chamferV2Detailed`](Self::chamfer_v2_detailed).
     */
    chamferDistanceAngleDetailed(solid: number, edge_handles: Uint32Array, distance: number, angle: number, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * Distance-angle chamfer with versioned face-evolution tracking data.
     *
     * Runs the same engine routing as
     * [`chamferDistanceAngle`](Self::chamfer_distance_angle) — the planar
     * bevel for planar-line selections, the walking builder otherwise — so
     * the returned solid is the same exact B-Rep the non-evolution entry
     * point produces. Both engines report construction history; when one
     * cannot, the payload carries explicit unresolved source/result sets
     * instead of inferring lineage geometrically.
     *
     * # Errors
     *
     * Returns an error if a handle is invalid, the distance is non-positive,
     * the angle is outside `(0, π/2)`, or the chamfer fails.
     */
    chamferDistanceAngleWithEvolution(solid: number, edge_handles: Uint32Array, distance: number, angle: number): FaceEvolutionPayloadV1;
    /**
     * V2 chamfer journaled as one evolution entry (kind `chamfer`).
     */
    chamferJournaled(solid: number, edges: Uint32Array, d1: number, d2: number): string;
    /**
     * Chamfer edges with two distances using the v2 blend engine.
     *
     * Returns a new solid handle.
     *
     * # Errors
     *
     * Returns an error if the solid or edge handles are invalid, or the
     * blend computation fails.
     */
    chamferV2(solid: number, edge_handles: Uint32Array, d1: number, d2: number): number;
    /**
     * Two-distance chamfer on the v2 blend engine, as typed data.
     *
     * Additive twin of [`chamferV2`](Self::chamfer_v2), unchanged. Quality,
     * `details.engine` and `exactOnly` follow
     * [`filletDetailed`](Self::fillet_detailed). A requested edge with no
     * dihedral to bevel (a closed face's seam, a tangent join) is left out
     * and listed in `details.skippedEdges` as `{ edge, reason }`, `reason`
     * being `"seam"` or `"tangent"`; the key is absent when none was.
     */
    chamferV2Detailed(solid: number, edge_handles: Uint32Array, d1: number, d2: number, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * Chamfer edges and return versioned face-evolution tracking data.
     *
     * This runs the same production engine cascade as [`chamfer`](Self::chamfer_solid):
     * the established planar bevel first, then the walking builder for
     * supported curved topology. The returned solid is therefore the same
     * exact B-Rep the non-evolution entry point produces.
     *
     * Generated bevel/corner faces name the input faces the builder used to
     * construct them. If an engine cannot provide construction history, the
     * payload reports explicit unresolved source/result sets instead of
     * inferring lineage geometrically.
     *
     * # Errors
     *
     * Returns an error if a handle is invalid, the distance is non-positive,
     * or the chamfer fails.
     */
    chamferWithEvolution(solid: number, edge_handles: Uint32Array, distance: number): FaceEvolutionPayloadV1;
    /**
     * Save a snapshot of the current kernel state.
     *
     * Returns an opaque checkpoint ID that can be passed to
     * `restore` or `discardCheckpoint`.
     *
     * The snapshot is a clone of all topology, assembly, and sketch state.
     * Existing entity handles remain valid after restore. Opaque topology,
     * session, GCS entity, and assembly component handles allocated after it
     * are retired and never assigned to later entities. Legacy sketch point,
     * arc, and circle indices retain their dense-array semantics.
     *
     * # Errors
     *
     * Returns an error if 33 snapshots are already retained (32 history
     * snapshots plus one temporary probe) or the checkpoint handle namespace
     * is exhausted. Discard a checkpoint to free capacity; existing
     * checkpoints remain valid and restore stays available.
     */
    checkpoint(): number;
    /**
     * Returns the number of saved checkpoints.
     */
    checkpointCount(): number;
    /**
     * Accounted live/retained topology bytes and unique NURBS payload bytes.
     * Excludes allocator overhead, session sketches, pcurves, journals, caches
     * and GPU data. Includes retired slots. Values are estimates, not RSS.
     *
     * # Errors
     * Returns an error if the diagnostic cannot be serialized.
     */
    checkpointMemoryStats(): string;
    /**
     * Create a circular pattern of a solid around an axis.
     *
     * Returns a compound handle.
     */
    circularPattern(solid: number, ax: number, ay: number, az: number, count: number): number;
    /**
     * Circular pattern journaled as one evolution entry (kind
     * `circular_pattern`). Returns JSON `{"compound", "op"}`.
     */
    circularPatternJournaled(solid: number, ax: number, ay: number, az: number, count: number): string;
    /**
     * Classify a point relative to a solid: inside, outside, or on boundary.
     *
     * Returns `"inside"`, `"outside"`, or `"boundary"`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    classifyPoint(solid: number, x: number, y: number, z: number, tolerance: number): string;
    /**
     * Classify a point using robust dual-method (winding + ray casting).
     *
     * Uses analytic ray casting within 0.2 of the mesh (twice its deflection)
     * and whenever the mesh winding number is ambiguous. Within 2e-12 of
     * the solid a ray can skip its first crossing. Use nearby trimmed
     * analytic faces when their sides agree. Otherwise keep the winding
     * decision. The boundary test uses the caller's tolerance.
     *
     * Returns "inside", "outside", or "boundary".
     */
    classifyPointRobust(solid: number, x: number, y: number, z: number, tolerance: number): string;
    /**
     * Classify a point relative to a solid using generalized winding numbers.
     *
     * Uses a mesh with deflection 0.1. Near curved walls the mesh can
     * disagree with the solid. Use `classifyPoint` or `classifyPointRobust`
     * for points close to the boundary.
     *
     * Returns "inside", "outside", or "boundary".
     */
    classifyPointWinding(solid: number, x: number, y: number, z: number, tolerance: number): string;
    /**
     * Keep a prepared group edit at `value`: returns what `resizeBlend` or
     * `resizeCylindricalFace` returns for the prepared source, face and
     * value, under every guard.
     *
     * # Errors
     *
     * As `previewPreparedGroupEdit`, with the unprepared call's refusals.
     */
    commitPreparedGroupEdit(prepared: number, value: number): number;
    /**
     * Keep a prepared group edit at `value` with its evolution entry: the
     * JSON `{"solid", "op", "route"}` and the journal entry `resizeBlendJournaled` or
     * `resizeCylindricalFaceJournaled` returns and records for the prepared
     * source, face and value.
     *
     * # Errors
     *
     * The unprepared journaled call's structured refusals, an unknown
     * handle or a stale source. A refusal restores topology and history.
     */
    commitPreparedGroupEditJournaled(prepared: number, value: number): string;
    /**
     * Find common (shared) edges between two adjacent 2D polygons.
     *
     * Both polygons are flat arrays `[x,y, x,y, ...]`.
     * Returns a flat array of common segment endpoints `[x1,y1, x2,y2, ...]`,
     * or an empty array if no common segments exist.
     */
    commonSegment2d(coords_a: Float64Array, coords_b: Float64Array): Float64Array;
    /**
     * Compose (multiply) two 4x4 transformation matrices.
     *
     * Returns the composed matrix as a flat 16-element array (row-major).
     * This computes `a * b`, meaning `b` is applied first, then `a`.
     *
     * # Errors
     *
     * Returns an error if either matrix doesn't have 16 elements.
     */
    composeTransforms(matrix_a: Float64Array, matrix_b: Float64Array): Float64Array;
    /**
     * Cut a target solid by multiple tool solids in a single pass.
     *
     * This is more efficient than sequential `cut()` calls when many tools
     * are applied to the same target — it avoids re-processing unchanged
     * faces at each step.
     *
     * `tool_ids` is a JS `Uint32Array` or array of solid handles.
     *
     * Exact-only, like `cut`: a tool the exact engine cannot cut returns the
     * typed `exact_only_unattainable` refusal rather than a mesh.
     *
     * # Errors
     *
     * Returns an error if any handle is invalid or the operation fails.
     */
    compoundCut(target: number, tool_ids: Uint32Array): number;
    /**
     * Convert all analytic geometry in a solid to NURBS representation.
     *
     * Replaces planes, cylinders, cones, spheres, tori with NURBS surfaces and
     * lines, circles, ellipses with NURBS curves. NURBS surfaces and curves
     * already in the model are left untouched. Returns the number of entities
     * converted.
     *
     * Converts every analytic surface and curve to a NURBS representation.
     * Stored pcurves are dropped during conversion — callers that depend on
     * pcurves should recompute them afterwards.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or conversion fails.
     */
    convertToBspline(solid: number): number;
    /**
     * Recognize and replace NURBS faces and edges with their analytic
     * (elementary) forms wherever possible (Plane/Cylinder/Sphere/
     * Cone/Torus surfaces; Line/Circle/Ellipse edges).
     *
     * Inverse of `convertToBspline`: useful after STEP/IGES import
     * to recover analytic types from B-spline-only exports.
     * Returns the total number of faces and edges converted.
     *
     * # Errors
     *
     * Returns an error if topology lookups fail.
     */
    convertToElementary(solid: number): number;
    /**
     * Build a convex hull solid from a point cloud.
     *
     * Uses the Quickhull algorithm for 3D point sets.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if fewer than 4 non-coplanar points are provided.
     */
    convexHull(coords: Float64Array): number;
    /**
     * Copy a solid and apply a 4×4 row-major affine transform in one pass.
     *
     * Equivalent to `copySolid` + `transformSolid` but performs both in a
     * single topology traversal, avoiding redundant NURBS clones.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid, the matrix doesn't
     * have 16 elements, or the matrix is singular.
     */
    copyAndTransformSolid(solid: number, matrix: Float64Array): number;
    /**
     * Copy a solid through an affine transform and return the exact,
     * disclosed-approximate, or refused result as typed data.
     *
     * Additive twin of
     * [`copyAndTransformSolid`](Self::copy_and_transform_solid): the same
     * single-pass copy engine and matrix contract, with the legacy
     * method's return and errors unchanged. On success `value` is the new
     * solid handle; quality and `exactOnly` follow
     * [`transformDetailed`](Self::transform_detailed).
     */
    copyAndTransformSolidDetailed(solid: number, matrix: Float64Array, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * Copy selected solid, sheet and wire roots into a fresh kernel.
     *
     * Retains exact document data and selected lineage without JSON transport,
     * omitting unrelated live entities and retired slots. Root order and
     * duplicate aliases are preserved. `maxEntities`, when supplied, can only
     * lower the native default entity/reference budget; it is not a byte cap.
     *
     * The source and its checkpoints stay intact. The returned kernel has no
     * checkpoints, sketches, assemblies or prepared moves. Rebuild selections
     * in that owner from the returned roots. Numeric handles remain scoped to
     * their kernel; equal numbers in two kernels do not imply equal identity.
     * Release the old owner and its wrappers explicitly to reclaim its data.
     * WASM linear memory need not shrink, and both documents coexist while
     * copying. This does not validate geometric correctness.
     *
     * Direct-only: a JSON batch cannot return ownership of another kernel.
     */
    copyDocument(solids: Uint32Array, sheets: Uint32Array, wires: Uint32Array, max_entities?: number | null): KernelDocumentCopy;
    /**
     * Deep copy a face, returning a new independent face handle.
     *
     * The copy shares no sub-entities with the original, so translating it
     * (to form a pocket or boss profile) does not mutate the donor solid.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid.
     */
    copyFace(face: number): number;
    /**
     * Deep copy a solid, returning a new independent solid handle.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    copySolid(solid: number): number;
    /**
     * Deep copy a wire, returning a new independent wire handle.
     *
     * # Errors
     *
     * Returns an error if the wire handle is invalid.
     */
    copyWire(wire: number): number;
    /**
     * Elevate the degree of an edge's NURBS curve.
     *
     * Returns a new edge handle.
     */
    curveDegreeElevate(edge: number, elevate_by: number): number;
    /**
     * Insert a knot into an edge's NURBS curve.
     *
     * Returns a new edge handle with the refined curve.
     */
    curveKnotInsert(edge: number, knot: number, times: number): number;
    /**
     * Remove a knot from an edge's NURBS curve.
     *
     * Returns a new edge handle with the simplified curve.
     */
    curveKnotRemove(edge: number, knot: number, tolerance: number): number;
    /**
     * Split an edge's NURBS curve at a parameter value.
     *
     * Returns two edge handles as `[u32; 2]`.
     */
    curveSplit(edge: number, u: number): Uint32Array;
    /**
     * Cut (subtract) solid `b` from solid `a`.
     *
     * Returns a new solid handle (`u32`).
     *
     * Exact-only: when the exact engine cannot handle the pair this returns a
     * typed refusal (category `quality_refused`, `kernelCode`
     * `exact_only_unattainable`) instead of silently handing back a mesh. To
     * accept an approximate result, call `booleanWithQuality` without
     * `exactOnly`; it discloses the quality and deflection it used.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty or non-manifold result.
     */
    cut(a: number, b: number): number;
    /**
     * Cut solid `b` from solid `a` and return success or failure as typed
     * data.
     *
     * Additive twin of [`cut`](Self::cut); the legacy method keeps its
     * existing return value and thrown-error behavior.
     */
    cutDetailed(a: number, b: number): SolidOperationDetailedResult;
    /**
     * Cut gear teeth along the whole length of a solid's cylindrical face,
     * as typed data: external teeth on a boss, internal teeth in a bore
     * (see the module docs for the fields).
     *
     * The input solid is left in place and a new solid is returned. Never
     * throws on a refusal: the envelope's `status` is `"error"` with a
     * `gear:<reason>` code and the session unchanged.
     */
    cutGearTeethDetailed(solid: number, face: number, spec: string): SolidOperationDetailedResult;
    /**
     * Cut solid `b` from `a` with journaled construction history.
     */
    cutJournaled(a: number, b: number): string;
    /**
     * Cut a screw thread along a solid's cylindrical face, as typed data:
     * external on a boss, internal in a bore (see the module docs for the
     * fields).
     *
     * The input solid is left in place and a new solid is returned. Never
     * throws on a refusal: the envelope's `status` is `"error"` with a
     * `thread:<reason>` code and the session unchanged.
     *
     * # Errors
     *
     * Only when the envelope cannot be converted to a JavaScript value.
     */
    cutThreadDetailed(solid: number, face: number, spec: string): SolidOperationDetailedResult;
    /**
     * Cut with full entity history; see `fuseWithEntityEvolution`.
     */
    cutWithEntityEvolution(a: number, b: number): string;
    /**
     * Cut (subtract) solid `b` from solid `a` and return evolution tracking data.
     *
     * Returns a JSON string: `{"solid": <u32>, "evolution": {...}}`.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty or non-manifold result.
     */
    cutWithEvolution(a: number, b: number): any;
    /**
     * Cut (subtract) solid `b` from solid `a` with post-processing options.
     *
     * See [`fuse_with_options`](Self::fuse_with_options) for the
     * `unifyFaces` semantics.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty or non-manifold result.
     */
    cutWithOptions(a: number, b: number, unify_faces?: boolean | null): number;
    /**
     * Remove specified faces from a solid (defeaturing).
     *
     * `face_handles` is an array of face handles to remove.
     * Returns a new solid handle.
     */
    defeature(solid: number, face_handles: Uint32Array): number;
    /**
     * Remove selected feature faces with construction history.
     *
     * Returns JSON `{"solid", "op"}`. Capping retains copied boundary identities
     * and records consumed boundaries as deleted. Unqualified reconstructed
     * boundaries remain unresolved. Batch uses `solid` and `faces`.
     */
    defeatureJournaled(solid: number, faces: Uint32Array): string;
    /**
     * Delete `faces` of `solid` and close the gap from the faces around
     * them, with face, edge and vertex history.
     *
     * `options_json` may be omitted, `null` or `{}` (no option is defined
     * yet; unknown keys are refused). Returns JSON `{ solid, op, route,
     * witness: { kind, reason? } }`, `route` one of `closure`,
     * `blend_cluster`, `remove_blends`, `defeature`, and the witness kind
     * `agreed`, `declined` or `not_run`. Refusals carry `kernelCode`
     * `delete_faces:*` and roll back topology and journal. Batch
     * arguments: `solid`, `faces`, optional `options` object.
     *
     * # Errors
     *
     * Throws `"<code>: <message>"` for malformed options, stale handles or
     * a refused delete; the session is left as it was.
     */
    deleteFaces(solid: number, faces: Uint32Array, options_json?: string | null): string;
    /**
     * Retire a solid handle and its unshared topology subtree.
     *
     * The handle becomes permanently invalid. This does not compact the
     * kernel or reclaim arena memory; future entities receive new handles so
     * a stale handle can never alias a different solid.
     *
     * # Errors
     *
     * Returns an error if `solid` is not a live solid handle, if a live
     * compound, comp-solid, or assembly still references it, or if its
     * topology tree contains an invalid reference.
     */
    deleteSolid(solid: number): void;
    /**
     * Reconstruct one first-class sheet body from a version 4 or 5 arena document.
     *
     * # Errors
     *
     * Returns an error if the buffer is malformed, does not contain exactly
     * one sheet root, or reconstruction fails.
     */
    deserializeSheet(data: Uint8Array): number;
    /**
     * Reconstruct standalone sheet roots from a version 4 or 5 arena document.
     *
     * # Errors
     *
     * Returns an error if the buffer is malformed, contains another root
     * class, or reconstruction fails.
     */
    deserializeSheets(data: Uint8Array): Uint32Array;
    /**
     * Reconstruct one solid from a version 1 through 5 single-root buffer.
     *
     * # Errors
     *
     * Returns an error if the buffer is malformed or reconstruction fails.
     */
    deserializeSolid(data: Uint8Array): number;
    /**
     * Reconstruct solid roots from a version 1 through 5 arena document.
     *
     * Every restored entity receives a fresh kernel handle. Documents with
     * Sheet, wire, and compound roots must be loaded through their dedicated
     * binding or the native Rust document API.
     *
     * # Errors
     *
     * Returns an error if the buffer is malformed, exceeds import limits,
     * contains a non-solid root, or reconstruction fails.
     */
    deserializeSolids(data: Uint8Array): Uint32Array;
    /**
     * Reconstruct one first-class wire body from a version 5 arena document.
     *
     * # Errors
     *
     * Returns an error if the buffer is malformed, does not contain exactly
     * one wire root, or reconstruction fails.
     */
    deserializeWire(data: Uint8Array): number;
    /**
     * Reconstruct standalone wire roots from a version 5 arena document.
     *
     * # Errors
     *
     * Returns an error if the buffer is malformed, contains non-wire roots,
     * or reconstruction fails.
     */
    deserializeWires(data: Uint8Array): Uint32Array;
    /**
     * Detect surface-level coincident face pairs between two solids
     * without performing a boolean operation.
     *
     * Useful for warning users about same-domain configurations
     * (face stacks, coaxial cylinders, concentric spheres) before a
     * boolean. Returns a JSON array string of objects:
     * `[{"faceA": <u32>, "faceB": <u32>, "sameOrientation": <bool>, "aabbOverlap": <bool>}, ...]`.
     *
     * `sameOrientation` is `true` when the surface normals point the
     * same way at corresponding parametric points (e.g., two coplanar
     * faces with the same `+z` normal). `aabbOverlap` filters pairs
     * that are same-domain on the surface but geometrically disjoint.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or any face /
     * edge / vertex lookup fails internally.
     */
    detectCoincidentFaces(a: number, b: number): string;
    /**
     * Detect small features (faces below an area threshold).
     *
     * Returns an array of face handles.
     */
    detectSmallFeatures(solid: number, area_threshold: number, deflection: number): Uint32Array;
    /**
     * Discard a checkpoint and all checkpoints after it, freeing their memory.
     *
     * # Errors
     *
     * Returns an error if `checkpoint_id` does not refer to a valid checkpoint.
     */
    discardCheckpoint(checkpoint_id: number): void;
    /**
     * Whether blends are built for display only (see
     * `setDisplayOnlyBlends`).
     */
    displayOnlyBlendsEnabled(): boolean;
    /**
     * Apply draft angle to faces of a solid.
     *
     * `face_handles` is an array of face handles to draft.
     * `angle_degrees` is in degrees, matching the batch `draft` op.
     * Returns a solid handle.
     *
     * # Errors
     *
     * Returns an error if angle is zero or faces are invalid.
     */
    draft(solid: number, face_handles: Uint32Array, pull_x: number, pull_y: number, pull_z: number, neutral_x: number, neutral_y: number, neutral_z: number, angle_degrees: number): number;
    /**
     * Draft selected planar faces with construction history.
     *
     * `pull_direction` and `neutral_point` each have three components.
     * The angle is in degrees for both direct and batch calls. Batch uses
     * `faces`, `pullDirection`, `neutralPoint`, and `angleDegrees`.
     * Returns JSON `{"solid", "op"}`. Boundary history requires a unique
     * complete incidence correspondence; ambiguous boundaries stay unresolved.
     */
    draftJournaled(solid: number, faces: Uint32Array, pull_direction: Float64Array, neutral_point: Float64Array, angle_degrees: number): string;
    /**
     * Drain up to 4096 phase and boolean-route events as JSON. Route
     * observations have zero duration and names beginning `boolean.route.`.
     *
     * # Errors
     * Returns an error if events cannot be serialized.
     */
    drainPerformanceTrace(): string;
    /**
     * Classify one manifold edge of a solid as convex, concave, tangent,
     * or unknown.
     *
     * Returns a JSON string `{ relation, dihedralAngle }` (see the
     * `EdgeConvexityResult` TypeScript type). `relation` is the kernel's
     * own quadrant-probe verdict and retires the consumer adapter's
     * `radialSense` inference with its `'convex'` fallback. `dihedralAngle`
     * is the signed angle between the two effective outward normals in
     * radians — positive for convex, negative for concave, near zero for
     * tangent — and `null` when the relation is `unknown` or the angle is
     * unavailable. Unknown never guesses: self-seams, non-manifold edges,
     * degenerate normals, and probes above 25 % of the local edge/face
     * scale report `unknown` with a `null` angle.
     *
     * `probe` is an optional override in model units. Omit it to use the
     * per-edge default `0.05 * local_scale`, where `local_scale` is
     * `max(min(face spans), edge span)`; the default keeps the probe local
     * from 1e-3 through 1e3. A zero, negative, or non-finite probe is a
     * typed `InvalidInput` refusal. A foreign or deleted solid or edge
     * handle, or a live edge that belongs to a different solid, is a typed
     * refusal naming the handle.
     *
     * For a whole solid, prefer [`solidEdgeRelations`](Self::solid_edge_relations_binding):
     * a per-edge loop over this call rebuilds adjacency per edge (the
     * quadratic trap on a 2 000-edge import), while the bulk call builds it
     * once.
     *
     * # Errors
     *
     * Returns an error for a foreign or deleted handle, an invalid probe,
     * or a topology or classification failure.
     */
    edgeConvexity(solid: number, edge: number, probe?: number | null): any;
    /**
     * Compute the length of an edge.
     *
     * # Errors
     *
     * Returns an error if the edge handle is invalid.
     */
    edgeLength(edge: number): number;
    /**
     * Get the edge-to-face adjacency map for a solid.
     *
     * Returns a JSON string: `{"edgeId": [faceId, ...], ...}`.
     */
    edgeToFaceMap(solid: number): string;
    /**
     * Edit the feature a face of `solid` belongs to, journaled.
     *
     * `spec_json` is `{ face, expect: { kind, parameters? }, edit }` with
     * `edit` one of `{ kind: "delete" }`, `{ kind: "set_parameter",
     * parameter, stage?, value }`, `{ kind: "move" | "copy", translation:
     * [x, y, z] }` or `{ kind: "pattern", translations: [[x, y, z], ...] }`.
     * `expect` is what `featureAt` returned as `expect`; a reading that no
     * longer matches refuses (`feature:stale`). Returns JSON `{ solid, op,
     * route, deleteRoute?, quality }`. Refusals carry `kernelCode`
     * `feature:*` (or the route's own) and roll back topology and journal.
     * Batch arguments: `solid`, `face`, `expect`, `edit`.
     *
     * # Errors
     *
     * Throws `"<code>: <message>"` for a malformed spec, stale handles or
     * a refused edit; the session is left as it was.
     */
    editFeature(solid: number, spec_json: string): string;
    /**
     * Evaluate a point on an edge curve at parameter `t`.
     *
     * Returns `[x, y, z]`.
     */
    evaluateEdgeCurve(edge: number, t: number): Float64Array;
    /**
     * Evaluate a point and tangent on an edge curve at parameter `t`.
     *
     * Returns `[px, py, pz, tx, ty, tz]`.
     */
    evaluateEdgeCurveD1(edge: number, t: number): Float64Array;
    /**
     * Evaluate a point on a face surface at (u, v).
     *
     * Returns `[x, y, z]`.
     */
    evaluateSurface(face: number, u: number, v: number): Float64Array;
    /**
     * Evaluate the outward surface normal at (u, v) on a face.
     *
     * Returns `[nx, ny, nz]`, oriented by the face's `reversed` flag —
     * boolean and blend assembly routinely emit reversed faces, and the raw
     * surface normal points inward on those.
     */
    evaluateSurfaceNormal(face: number, u: number, v: number): Float64Array;
    /**
     * Execute a batch of operations, crossing the JS/WASM boundary once.
     *
     * Accepts a JSON string containing an array of operation objects:
     * ```json
     * [
     *   {"op": "makeBox", "args": {"width": 2.0, "height": 2.0, "depth": 2.0}},
     *   {"op": "fuse", "args": {"solidA": 0, "solidB": 1}},
     *   {"op": "volume", "args": {"solid": 2, "deflection": 0.1}}
     * ]
     * ```
     *
     * Returns a JSON string with an array of results:
     * ```json
     * [
     *   {"ok": 0},
     *   {"ok": 2},
     *   {"error": "invalid solid id"}
     * ]
     * ```
     *
     * Operations are executed sequentially; an error in one does not
     * prevent execution of subsequent operations.
     */
    executeBatch(json: string): string;
    /**
     * Execute a batch and return stable machine-readable error codes.
     *
     * The returned JSON string contains the same bare result array and
     * success envelopes as [`executeBatch`](Self::execute_batch). Error
     * envelopes are additive structured objects with `code`, the unchanged
     * human-readable `message`, and an always-present `details` object.
     * Existing `executeBatch` behavior is unchanged.
     */
    executeBatchV2(json: string): string;
    /**
     * Extrude a planar face along a direction vector to create a solid.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid or the extrusion fails.
     */
    extrude(face: number, dir_x: number, dir_y: number, dir_z: number, distance: number): number;
    /**
     * Extrude a planar face along a direction vector, as typed data.
     *
     * Additive twin of [`extrude`](Self::extrude_face): the same validation
     * order (finite `dir_x`, `dir_y`, `dir_z`, `distance`, then the face
     * handle) and the same engine for exact-supported profiles. Closed
     * profiles needing line chords refuse with `exact_only_unattainable`;
     * the legacy method is unchanged. Success has `details.quality: "exact"`.
     */
    extrudeDetailed(face: number, dir_x: number, dir_y: number, dir_z: number, distance: number): SolidOperationDetailedResult;
    /**
     * Extrusion journaled as one construction-derived face, edge and vertex
     * evolution entry (kind `extrude`).
     *
     * Returns JSON `{"solid", "op", "evolution"}`. `evolution` lists every
     * result face, edge and vertex as `modified` or `generated` (both caps
     * `modified` from the profile face, every side wall `generated` from
     * it, shared boundary entities `modified` into themselves, translated
     * copies `modified` from their source, longitudinal edges `generated`
     * from the profile face), plus a `completeness` report (`accounted`,
     * `resolved`, and per-kind `omitted`/`phantom`/`unresolved` lists)
     * checked against the actual result. Nothing is deleted; the qualified
     * profile classes leave nothing unresolved.
     */
    extrudeJournaled(face: number, dir_x: number, dir_y: number, dir_z: number, distance: number): string;
    /**
     * Compute the area of a single face.
     *
     * Planar faces with line/circle/ellipse/parabola/hyperbola/recognized-
     * NURBS boundaries and all analytic curved faces integrate their exact
     * geometry, deflection-independent; `deflection` only controls the
     * NURBS-face tessellation and the sampled planar fallback.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid or tessellation fails.
     */
    faceArea(face: number, deflection: number): number;
    /**
     * Exact content digests of faces, one 32-character hex string per face
     * handle, in input order.
     *
     * Equal digests mean the faces have the same content: reversal, support
     * surface, and complete boundary (curves, trims, tolerances, vertex
     * positions, pcurves, and the relative arena order of the face's edges,
     * which the face mesher reads). Handles do not enter, so a consumer can
     * recognise faces an edit left untouched and keep what it derived from
     * them. Reals are compared by their bits; there is no tolerance. The
     * digest is a 128-bit hash, not a cryptographic one.
     *
     * # Errors
     *
     * Returns an error if a face handle is invalid.
     */
    faceContentDigests(faces: Uint32Array): string[];
    /**
     * Build an exact standalone blend sheet between two disjoint planar faces.
     */
    faceFaceBlend(first_face: number, second_face: number, radius: number): number;
    /**
     * Build a face-face blend sheet and verify one prescribed contact line.
     */
    faceFaceBlendWithHoldLine(first_face: number, second_face: number, radius: number, hold_face: number, start_x: number, start_y: number, start_z: number, end_x: number, end_y: number, end_z: number): number;
    /**
     * Material side of one analytic face: `"outward"` (boss-like) or
     * `"inward"` (bore- or pocket-like).
     *
     * The verdict compares the face's effective outward normal against its
     * radial direction at a boundary sample — no probe, no classification
     * call. Cylinder and cone walls read against their axis-perpendicular
     * radial, spheres against the centre radial, tori against the
     * tube-centre radial. Planes and NURBS have no axis or centre and are a
     * typed unsupported refusal.
     *
     * Edge convexity and face material sense are different questions: a
     * bore's top rim is convex while its wall is inward. Report both;
     * never collapse them into one value.
     *
     * # Errors
     *
     * Returns an error for a foreign or deleted handle, for a face that is
     * not part of the solid, or a typed unsupported refusal for plane and
     * NURBS faces.
     */
    faceMaterialSense(solid: number, face: number): string;
    /**
     * Compute the perimeter of a face.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid.
     */
    facePerimeter(face: number): number;
    /**
     * Get the wires (outer + inner) of a face.
     *
     * Returns an array of wire handles.
     */
    faceWires(face: number): Uint32Array;
    /**
     * Read the feature `face` of `solid` belongs to (read-only).
     *
     * Returns JSON `{ kind, seed, faces, parameters, editableParameters,
     * deletable, notDeletableReason?, quality, volume, detail, expect }`.
     * `kind` is one of `fillet`, `chamfer`, `through_hole`, `blind_hole`,
     * `counterbore`, `countersink`, `boss`, `pocket`, `through_slot`, `pad`
     * or `faces`. Each parameter is `{ name, stage?, value, editable,
     * reason? }`; `quality` is `{ kind: "exact" }` or `{ kind:
     * "approximate", maxDeviation, tier, sources }`; `expect` is the
     * expectation `editFeature` takes for this reading. Batch arguments:
     * `solid`, `face`.
     *
     * # Errors
     *
     * Throws `"<code>: <message>"` for a stale handle, a face of another
     * solid (`feature:foreign_face`) or a reading that fails.
     */
    featureAt(solid: number, face: number): string;
    /**
     * Fill a 4-sided boundary with a Coons patch surface.
     *
     * `boundary_coords` is flat `[x,y,z, ...]` for all 4 curves concatenated.
     * `curve_lengths` is `[n0, n1, n2, n3]` — number of points per curve.
     * Returns a face handle.
     */
    fillCoonsPatch(boundary_coords: Float64Array, curve_lengths: Uint32Array): number;
    /**
     * Fillet (round) edges of a solid.
     *
     * `edge_handles` is an array of edge handles. Returns a solid handle.
     *
     * # Errors
     *
     * Returns an error if radius is non-positive or edges are invalid.
     */
    fillet(solid: number, edge_handles: Uint32Array, radius: number): number;
    /**
     * Round corners of a 2D polygon by inserting arc-approximation vertices.
     *
     * `coords` is a flat array `[x,y, x,y, ...]`.
     * `radius` is the fillet radius.
     * Returns a flat array of the filleted polygon coordinates.
     */
    fillet2d(coords: Float64Array, radius: number): Float64Array;
    /**
     * Fillet edges and return exact, disclosed-approximate, or refused
     * results as typed data.
     *
     * Additive twin of [`fillet`](Self::fillet_solid): the same engine
     * cascade and whole-selection rule, with the legacy method's return
     * value and thrown errors unchanged. On success `details.engine` names
     * the blend engine (`walking`, `rollingBall`, or `mixed`). A result
     * that introduces a NURBS face approximating its surface — a sampled,
     * fitted or lofted blend wall with no closed form — reports `quality:
     * "approximate"` and lists those faces under `approximateFaces`. A
     * NURBS face its engine built as an exact closed form (the elliptic
     * cone a chamfer lays over a leaning round) is exact and not listed.
     * With `exactOnly: true` an approximate result is rolled back and
     * refused (`quality_refused` / `exact_only_unattainable`).
     */
    filletDetailed(solid: number, edge_handles: Uint32Array, radius: number, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * [`filletDetailed`](Self::fillet_detailed) bounded by a cancellation
     * token and an optional walker step budget.
     *
     * `maxWalkSteps` caps the blend walker's step attempts across every
     * engine the cascade tries; omitted or `null` leaves it unbounded. A
     * cancelled or over-budget call returns `status: "error"` with category
     * `cancelled` or `resource_limit` and leaves the topology untouched;
     * success adds `details.walkSteps`.
     */
    filletDetailedWithCancellation(solid: number, edge_handles: Uint32Array, radius: number, token: OperationCancellationToken, exact_only?: boolean | null, max_walk_steps?: number | null): SolidOperationDetailedResult;
    /**
     * V2 fillet journaled as one evolution entry (kind `fillet`).
     *
     * Returns JSON `{"solid", "op", "isPartial", "failedEdges"}`.
     */
    filletJournaled(solid: number, edges: Uint32Array, radius: number): string;
    /**
     * Fillet edges using the v2 walking-based blend engine.
     *
     * Returns a new solid handle. The engine runs transactionally and the
     * result is validated before commit; failures carry the stable
     * machine-readable code prefix from `blend_failure_code`. The current
     * overflow policy stops at a support-face cliff with
     * `cliff-encountered`; rollover onto the next face is not yet supported.
     *
     * # Errors
     *
     * Returns an error if the solid or edge handles are invalid, or the
     * blend computation fails.
     */
    filletV2(solid: number, edge_handles: Uint32Array, radius: number): number;
    /**
     * Fillet edges on the v2 walking engine alone and return exact,
     * disclosed-approximate, or refused results as typed data.
     *
     * Additive twin of [`filletV2`](Self::fillet_v2), unchanged. Quality,
     * `details.engine` and `exactOnly` follow
     * [`filletDetailed`](Self::fillet_detailed).
     */
    filletV2Detailed(solid: number, edge_handles: Uint32Array, radius: number, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * [`filletV2Detailed`](Self::fillet_v2_detailed) bounded as
     * [`filletDetailedWithCancellation`](Self::fillet_detailed_with_cancellation)
     * is.
     */
    filletV2DetailedWithCancellation(solid: number, edge_handles: Uint32Array, radius: number, token: OperationCancellationToken, exact_only?: boolean | null, max_walk_steps?: number | null): SolidOperationDetailedResult;
    /**
     * Apply variable-radius fillets to edges.
     *
     * `json` is a JSON string: `[{"edge": u32, "law": "constant"|"linear"|"scurve", "start": f64, "end": f64, "startSetback": f64, "endSetback": f64, "stations": [{"at": f64, "radius": f64}]}]`
     *
     * `stations` are optional interior control radii at normalized positions
     * strictly inside `(0, 1)` along the edge's own direction, increasing;
     * the law (linear or scurve) then runs between every pair of
     * neighbouring stations. Variable radii are built exactly only on a
     * straight edge between two planar faces; any other selected edge is
     * refused with `unsupported-variable-support`, and two or more selected
     * edges meeting at a corner without qualified setbacks with
     * `unsupported-vertex-blend`. `"ballCorners": true` on any spec closes
     * every corner of three or more selected edges with the exact ball
     * tangent to their supports, setting each stripe back to it; give no
     * `startSetback`/`endSetback` with it.
     *
     * Also accepts brepjs-style fields: `startRadius`/`endRadius` as aliases for `start`/`end`.
     * When `law` is omitted and `startRadius` != `endRadius`, the law auto-detects as `"linear"`.
     * Missing or `null` numeric fields retain their defaults. Every other supplied
     * numeric field must be a number, including aliases shadowed by `start`/`end`.
     * A supplied `law` must be `"constant"`, `"linear"`, or `"scurve"`.
     *
     * Returns a new solid handle.
     *
     * The call is transactional and validated: every named edge must carry a
     * blend, the result must validate against the input, and any failure
     * leaves the topology untouched — the error message carries the stable
     * machine-readable prefix from `blend_failure_code` (e.g.
     * `edges-not-blended: …`).
     */
    filletVariable(solid: number, json: string): number;
    /**
     * Variable-radius fillet, as typed data.
     *
     * Additive twin of [`filletVariable`](Self::fillet_variable), unchanged:
     * `json` is the same spec array. That engine carries no engine tag, so
     * success details hold `quality` (and `approximateFaces`) but no
     * `engine`; `exactOnly` follows
     * [`filletDetailed`](Self::fillet_detailed). Malformed JSON is an
     * `invalid_argument` refusal, not a thrown error.
     */
    filletVariableDetailed(solid: number, json: string, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * Apply a constant-radius fillet and return face-evolution tracking data.
     *
     * Returns a validated [`FaceEvolutionPayloadV1`] object. Blend faces
     * appear under `generated` and surviving faces under `modified`.
     *
     * A blend band is listed under **both** faces its rounded edge separated.
     * It was built between them, so both are its origin; `generated` is an
     * adjacency record, not an identity, and naming two sources for one new
     * face is the normal case. A band is never listed under `modified` — it is
     * not any input face cut back, and a selection stored against one of those
     * faces must not acquire it.
     *
     * The payload exposes construction history only. If an engine cannot
     * report history, every source/result is explicit under the unresolved
     * sets with `provenance: "unavailable"`; the binding never infers lineage
     * from proximity, traversal order, or approximate surface matching.
     *
     * # Errors
     *
     * Returns an error if a handle is invalid, the radius is non-positive, or
     * the fillet fails.
     */
    filletWithEvolution(solid: number, edge_handles: Uint32Array, radius: number): FaceEvolutionPayloadV1;
    /**
     * Fits approximate cubic carrier geometry with explicit position/derivative tolerances.
     */
    fitCubicCurve(edge: number, options_json: string): string;
    /**
     * Fix face orientations to ensure consistent outward normals.
     *
     * Returns the number of faces fixed.
     */
    fixFaceOrientations(solid: number): number;
    /**
     * Heal a solid with a per-fix configuration instead of the fixed
     * [`healSolid`](Self::heal_solid) recipe.
     *
     * `configJson` is `{ "tolerance"?: number, "fixes"?: { <name>: mode } }`
     * where every mode is `"off"`, `"auto"` (apply when analysis detects the
     * issue — the default), or `"on"` (always attempt). Unknown fix names
     * error rather than silently running with defaults. Fix names:
     * `reorder`, `connectivity`, `closure`, `smallEdges`, `selfIntersection`,
     * `degenerateEdges`, `gaps2d`, `gaps3d`, `lacking`, `notched`, `tail`,
     * `intersectingEdges`, `wireOrientation`, `addNaturalBound`,
     * `missingSeam`, `smallArea`, `duplicateFaces`, `intersectingWires`,
     * `orientation`, `sameParameter`, `vertexTolerance`, `pcurve`,
     * `coincidentVertices`, `wireframe`, `splitCommonVertex`, `smallFaces`.
     *
     * Returns a JSON string `{ solid, actionsTaken, done, failed, repairs,
     * verified }` (see the `HealFixResult` TypeScript type); `solid` is the
     * healed solid's handle and may differ from the input. Success is
     * committed only after both validators accept the result.
     */
    fixShapeWithConfig(solid: number, config_json: string): any;
    /**
     * Run configured verified healing with entity history.
     * Returns the `fixShapeWithConfig` report plus `op`. Untracked replacements
     * remain unresolved. Batch uses `solid` and the JSON string `configJson`.
     */
    fixShapeWithConfigJournaled(solid: number, config_json: string): string;
    /**
     * Reconstruct a solid from a BREP string.
     *
     * Accepts both STEP format (from `toBREP`) and JSON format (from
     * `toBrepJson`). Auto-detects the format: strings starting with `{`
     * are parsed as JSON, otherwise as STEP.
     *
     * Only single-solid STEP files are supported. Multi-solid files will
     * return only the first solid.
     *
     * # Errors
     *
     * Returns an error if the data is invalid or reconstruction fails. In
     * the JSON format every vertex and edge id must be an integer in the
     * `u32` range, declared once, and every reference (edge endpoints,
     * outer and inner wire edges) must name a declared id; an unreadable
     * inner-wire entry is refused rather than skipped. A refusal restores the
     * live topology; allocated handles stay retired and are never reused.
     */
    fromBREP(data: string): number;
    /**
     * Restore a session from `snapshot()` bytes into a new kernel.
     *
     * The new kernel answers every handle, journal and evolution query as
     * the snapshotted one did, and allocates the same next handles. It has
     * no checkpoints (earlier checkpoint IDs stay stale), prepared drags or
     * warm per-session caches. All or nothing: a refusal builds no kernel.
     * Throws `snapshot:<code>: ...` with code `not_a_snapshot`,
     * `unsupported_format`, `build_mismatch` (written by another build),
     * `corrupt` (truncated, extended, digest mismatch, undecodable),
     * `invalid` (inconsistent topology) or `limit_exceeded`. On any of
     * them, rebuild from the modeling history instead.
     */
    static fromSnapshot(bytes: Uint8Array): RemusKernel;
    /**
     * Fuse (union) two solids into one.
     *
     * Returns a new solid handle (`u32`).
     *
     * Exact-only: when the exact engine cannot handle the pair this returns a
     * typed refusal (category `quality_refused`, `kernelCode`
     * `exact_only_unattainable`) instead of silently handing back a mesh. To
     * accept an approximate result, call `booleanWithQuality` without
     * `exactOnly`; it discloses the quality and deflection it used.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty or non-manifold result.
     */
    fuse(a: number, b: number): number;
    /**
     * Fuse (union) many solids into one in a single call.
     *
     * Faster than a left-fold over `fuse`: overlapping solids are reduced
     * pairwise in a balanced tree while disjoint groups are merged directly
     * without a boolean.
     *
     * Returns a new solid handle (`u32`). Exact-only, like `fuse`: a
     * cluster the exact engine cannot fuse returns the typed
     * `exact_only_unattainable` refusal rather than a mesh.
     *
     * # Errors
     *
     * Returns an error if any solid handle is invalid, the list is empty,
     * or a boolean operation produces an empty or non-manifold result.
     */
    fuseAll(solid_handles: Uint32Array): number;
    /**
     * Fuse two solids and return success or failure as typed data.
     *
     * Additive twin of [`fuse`](Self::fuse); the legacy method keeps its
     * existing return value and thrown-error behavior.
     */
    fuseDetailed(a: number, b: number): SolidOperationDetailedResult;
    /**
     * Fuse two solids with journaled construction history.
     *
     * Returns JSON `{"solid": handle, "op": journalOp}`; feed `op` to
     * `resolveOperationOutput` / `propagateAttributesForOp`.
     */
    fuseJournaled(a: number, b: number): string;
    /**
     * Fuse a list of solids into the regions of their union, with total
     * face lineage and a disposition for every operand.
     *
     * Returns JSON:
     *
     * - `compound`: a Compound of the regions, expandable with
     *   `getCompoundSolids`;
     * - `regions`: one entry per region, ordered by the lowest operand
     *   index contributing a face — `solid`, `operands` (operand indices
     *   with a face in it), `evolution` (`faces`/`edges`/`vertices` as in
     *   `fuseWithEntityEvolution`; no face is unsourced and no edge
     *   unresolved) and `faceOperands`, the operand index of each
     *   `evolution.faces` entry in the same order;
     * - `operands`: one entry per input solid, in input order — `solid`,
     *   `regions` and `disposition`: `preserved` (it can touch no other
     *   operand; its region is the same handle), `contributes` (a result
     *   face descends from it) or `absorbed` (none does, because the others
     *   cover every one of its faces).
     *
     * Exact-only and additive: `fuseAll` is unchanged. Operands that may
     * touch must be all-planar with straight edges. `sheets` and `wires`
     * exist so a mixed-dimensional list has a typed answer; any entry in
     * either refuses with `body_class_operand_unsupported`.
     *
     * # Errors
     *
     * Invalid handles; `body_class_operand_unsupported` for a sheet or
     * wire; and `unsupported_nary_fuse` for a refusal, whose cause is one of
     * `too_few_operands`, `duplicate_operand`, `curved_cluster`,
     * `pair_budget_exceeded`, `classification_unresolved`,
     * `lineage_unresolved`, `non_manifold_contact` or `result_unqualified`.
     * Every refusal leaves the model unchanged.
     *
     * This method throws an `Error` whose message starts with the stable
     * code and names the cause in parentheses, for example
     * `unsupported_nary_fuse: unsupported N-ary fuse (duplicate_operand):
     * operands 0 and 2 are the same solid`. The structured form — `code`,
     * `category` and `details.kernelCode` / `details.reason` — is the
     * `fuseRegions` op of `executeBatchV2`; the legacy `executeBatch`
     * returns the message text only.
     */
    fuseRegions(solids: Uint32Array, sheets?: Uint32Array | null, wires?: Uint32Array | null): string;
    /**
     * Fuse with full construction-derived vertex/edge/face history.
     *
     * Returns JSON `{"solid", "evolution": {"faces", "edges",
     * "vertices"}}`; edge events are `preserved`/`modified` (with
     * `from`), `generated` (with the generating `faceA`/`faceB` when
     * they map), or the honest `unresolved`.
     */
    fuseWithEntityEvolution(a: number, b: number): string;
    /**
     * Fuse (union) two solids and return evolution tracking data.
     *
     * Returns a JSON string: `{"solid": <u32>, "evolution": {...}}`.
     * Exact-only, like `fuse`: a pair the exact engine cannot handle
     * returns the typed `exact_only_unattainable` refusal.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty or non-manifold result.
     */
    fuseWithEvolution(a: number, b: number): any;
    /**
     * Fuse (union) two solids with post-processing options.
     *
     * `unifyFaces` (default `true`) merges adjacent result faces that lie
     * on the same underlying surface, which keeps face counts low across
     * chained booleans (e.g. 2871 → ~106 faces on sequential curved-surface
     * booleans). Pass `false` to keep the raw fragment layout.
     *
     * Exact-only, like `fuse`: a pair the exact engine cannot handle
     * returns the typed `exact_only_unattainable` refusal.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty or non-manifold result.
     */
    fuseWithOptions(a: number, b: number, unify_faces?: boolean | null): number;
    /**
     * Add an arc defined by a center point and start/end points on the arc.
     * The radius is implicit (`dist(center, start)`); an internal constraint
     * keeps start and end equidistant from the center. Returns an arc handle.
     */
    gcsAddArc(sketch: number, center: number, start: number, end: number): number;
    /**
     * Add a circle with a center point and radius (the radius is a solver
     * parameter). Returns a circle handle.
     */
    gcsAddCircle(sketch: number, center: number, radius: number): number;
    /**
     * Add a constraint from a JSON object string and return a constraint
     * handle usable with [`gcs_remove_constraint`](Self::gcs_remove_constraint).
     *
     * All 35 constraint types are supported. Entity fields are `u32`
     * handles from the `gcsAdd*` calls. Types and fields:
     * `coincident{a,b}`, `distance{a,b,value}`,
     * `pointLineDistance{point,line,value}`, `fixX{point,value}`,
     * `fixY{point,value}`, `horizontal{line}`, `vertical{line}`,
     * `angle{l1,l2,value}`, `perpendicular{l1,l2}`, `parallel{l1,l2}`,
     * `pointOnCircle{point,circle}`, `pointOnArc{point,arc}`,
     * `tangentLineArc{line,arc,point}`, `tangentArcArc{arc1,arc2,point}`,
     * `equalRadiusArcArc{arc1,arc2}`, `equalRadiusArcCircle{arc,circle}`,
     * `arcLength{arc,value}`, `concentricArcArc{arc1,arc2}`,
     * `concentricArcCircle{arc,circle}`, `circleRadius{circle,value}`,
     * `equalRadiusCircleCircle{circle1,circle2}`, `equalLength{l1,l2}`,
     * `midpoint{point,line}`, `symmetric{a,b,axis}`,
     * `tangentLineCircle{line,circle}`, `symmetricAboutPoint{a,b,center}`,
     * `pointOnEllipse{point,ellipse}`,
     * `concentricEllipseEllipse{ellipse1,ellipse2}`,
     * `concentricEllipseCircle{ellipse,circle}`,
     * `concentricEllipseArc{ellipse,arc}`,
     * `tangentLineEllipse{line,ellipse,point}`,
     * `ellipseAxisA{ellipse,value}`, `ellipseAxisB{ellipse,value}`,
     * `ellipseAngle{ellipse,value}`, `equalEllipseRadii{ellipse1,ellipse2}`.
     *
     * `circleRadius` takes a **radius**, not a diameter, and requires a
     * positive finite value. There is no first-class point-lock constraint:
     * compose one from `fixX` + `fixY` on the same point.
     */
    gcsAddConstraint(sketch: number, json: string): number;
    /**
     * Add a full ellipse with a center point, two semiaxes, and an
     * orientation. `a` and `b` must be positive and finite; `angle` is the
     * counter-clockwise rotation in radians from `+x` to the `a`-axis.
     * Unlike arcs, a full ellipse has no endpoints and installs no internal
     * constraint. Returns an ellipse handle.
     */
    gcsAddEllipse(sketch: number, center: number, a: number, b: number, angle: number): number;
    /**
     * Add a complete construction-linked native circle in the parallel sketch
     * plane. Both the center and radius are driven read-only inputs; returned
     * handles can be used by ordinary GCS constraints. Partial/oblique curves
     * and nonunique construction identity refuse atomically.
     */
    gcsAddExternalCircle(sketch: number, reference: string): ExternalCircleHandles;
    /**
     * Add a complete construction-linked native ellipse in the parallel sketch
     * plane. Both the center and three scalar parameters are driven read-only inputs; returned
     * handles can be used by ordinary GCS constraints. Partial/oblique curves
     * and nonunique construction identity refuse atomically.
     */
    gcsAddExternalEllipse(sketch: number, reference: string): ExternalEllipseHandles;
    /**
     * Add a fixed external line whose returned handles can be constrained to.
     */
    gcsAddExternalLine(sketch: number, reference: string, start_ref: string, end_ref: string): ExternalLineHandles;
    /**
     * Add a line through two existing points. Returns a line handle.
     */
    gcsAddLine(sketch: number, p1: number, p2: number): number;
    /**
     * Add a point at `(x, y)`. `fixed` points are not moved by the solver.
     * Returns a point handle.
     */
    gcsAddPoint(sketch: number, x: number, y: number, fixed: boolean): number;
    /**
     * Attach an existing GCS sketch to one construction-resolved planar face.
     * Frame axes must be unit and perpendicular; this slice supports parallel
     * plane moves. The reference uses the existing versioned JSON codec.
     */
    gcsAttachToFace(sketch: number, reference: string, frame: SketchFrame): LinkedSketchResolution;
    /**
     * Current radius of a circle.
     */
    gcsCircleRadius(sketch: number, circle: number): number;
    /**
     * Degrees-of-freedom analysis via QR rank detection. Returns a JSON
     * string `{ dof, rank, numParams, numEquations }` (see the
     * `GcsDofResult` TypeScript type).
     */
    gcsDof(sketch: number): any;
    /**
     * Current ellipse parameters as `[cx, cy, a, b, angle]` (angle in
     * radians, stored as given — see the `gcsAddEllipse` contract).
     */
    gcsEllipseParams(sketch: number, ellipse: number): Float64Array;
    /**
     * Create a new typed GCS sketch. Returns a sketch handle.
     *
     * This is the successor to the legacy `sketch*` API: the constraint
     * system persists across calls, entities are typed handles, all 35
     * constraint types are available, and constraints can be removed.
     */
    gcsNew(): number;
    /**
     * Current position of a point as `[x, y]`.
     */
    gcsPointPosition(sketch: number, point: number): Float64Array;
    /**
     * Remove a constraint by handle. The handle becomes stale; the solver
     * no longer enforces the constraint.
     */
    gcsRemoveConstraint(sketch: number, constraint: number): void;
    /**
     * Atomically refresh every external input; a failed rebind preserves all
     * previous coordinates. Solve and detailed solve refresh automatically.
     */
    gcsResolveRefs(sketch: number): LinkedSketchResolution;
    /**
     * Move an ellipse's center to `(x, y)` and set its semiaxes and
     * orientation without solving (e.g. while dragging). `a` and `b` must
     * be positive and finite; `angle` is finite radians.
     */
    gcsSetEllipse(sketch: number, ellipse: number, x: number, y: number, a: number, b: number, angle: number): void;
    /**
     * Move a point to `(x, y)` without solving (e.g. while dragging).
     */
    gcsSetPoint(sketch: number, point: number, x: number, y: number): void;
    /**
     * Solve the constraint system in place with the DogLeg trust-region
     * solver. Returns a JSON string
     * `{ converged, iterations, maxResidual }` (see the `GcsSolveResult`
     * TypeScript type). Read solved geometry back with
     * [`gcs_point_position`](Self::gcs_point_position),
     * [`gcs_circle_radius`](Self::gcs_circle_radius), and
     * [`gcs_ellipse_params`](Self::gcs_ellipse_params).
     */
    gcsSolve(sketch: number, max_iterations: number, tolerance: number): any;
    /**
     * Solve and report what the attempt actually established, transactionally.
     *
     * Additive to [`gcs_solve`](Self::gcs_solve), whose behaviour is
     * unchanged. Two differences matter:
     *
     * - **Transactional.** A solve that fails to reach `tolerance` is rolled
     *   back: the pre-solver free points and radii are restored and `rolledBack`
     *   is set. Linked external inputs refresh first; a successful refresh
     *   remains current even when the solve does not converge. The rollback
     *   baseline and `publishedMaxResidual` use those refreshed fixed inputs.
     *   A thrown refresh or solver error restores the entire pre-call sketch.
     *   `gcsSolve` still publishes whatever iterate it stopped on.
     * - **Measured.** Returns convergence, iteration count, residuals, DOF,
     *   rank, parameter and equation counts, a per-constraint residual keyed
     *   by the `gcsAddConstraint` handle, and an overall classification.
     *
     * The classification is one of `solved`, `underConstrained`, `redundant`,
     * or `unsatisfied`. `unsatisfied` reports only that the solver did not
     * converge — it does **not** single out a conflicting constraint, and a
     * large per-constraint residual is evidence, not proof, of where the
     * conflict lies. Kernel-internal arc constraints are excluded from
     * `constraintResiduals` and summarised by `internalMaxResidual`.
     *
     * Returns a JSON string (see the `GcsSolveDiagnostics` TypeScript type).
     */
    gcsSolveDetailed(sketch: number, max_iterations: number, tolerance: number): any;
    /**
     * Get the analytic surface parameters of a face.
     *
     * Returns a JSON string with surface-type-specific parameters.
     */
    getAnalyticSurfaceParams(face: number): string;
    /**
     * Return the exact tangency-connected constant-radius blend region.
     *
     * The JSON result is `{ "faces": number[], "radius": number }`, with
     * faces sorted by deterministic arena handle. Cylinder, torus and spherical
     * corner faces of the same rolling-ball radius are grouped together.
     *
     * # Errors
     *
     * Returns a typed refusal when `face` is not a proven analytic blend
     * region of `solid`.
     */
    getBlendRegion(solid: number, face: number): string;
    /**
     * Get the solid handles within a compound.
     *
     * Returns an array of solid handles (`u32[]`).
     *
     * # Errors
     *
     * Returns an error if the compound handle is invalid.
     */
    getCompoundSolids(compound: number): Uint32Array;
    /**
     * Get the parameter domain of an edge curve.
     *
     * Returns `[t_start, t_end]`.
     * For line edges: `[0.0, length]`.
     * For NURBS edges: knot domain.
     */
    getEdgeCurveParameters(edge: number): Float64Array;
    /**
     * Get the curve type of an edge.
     *
     * Returns `"LINE"`, `"BSPLINE_CURVE"`, `"CIRCLE"`, or `"ELLIPSE"`.
     *
     * For NURBS curves that exactly represent analytic curves, this
     * returns the underlying analytic type (e.g. `"CIRCLE"` for a
     * rational NURBS circle).
     */
    getEdgeCurveType(edge: number): string;
    /**
     * Build an edge's NURBS curve data for JS consumption.
     *
     * Returns `null` for line edges, or a JSON string with
     * `{degree, knots, controlPoints, weights}` for NURBS edges.
     */
    getEdgeNurbsData(edge: number): any;
    /**
     * The parameter span the edge ACTUALLY covers on its stored curve.
     *
     * Returns `[t_start, t_end]` — a stored trim verbatim, a closed edge as
     * one full period anchored at its start vertex, and an open edge via the
     * endpoint-trimmed convention. This differs from
     * [`getEdgeCurveParameters`](Self::get_edge_curve_parameters), which
     * reports the raw curve domain (`[0, TAU]` for every circle): a circle
     * edge's endpoints subtend TWO arcs, and only this span says which one
     * the edge is — reconstructing it from endpoints alone flips
     * intentional major arcs. Evaluate points on the span with
     * [`evaluateEdgeCurve`](Self::evaluate_edge_curve); for NURBS sub-spans
     * prefer [`sampleEdge`](Self::sample_edge_polyline), which also handles
     * closed-curve wrapping.
     *
     * # Errors
     *
     * Returns an error if the edge handle is invalid.
     */
    getEdgeParamSpan(edge: number): Float64Array;
    /**
     * Get the vertex *handles* (not positions) of an edge.
     *
     * Returns `[start_vertex_handle, end_vertex_handle]`.
     *
     * # Errors
     *
     * Returns an error if the edge handle is invalid.
     */
    getEdgeVertexHandles(edge: number): Uint32Array;
    /**
     * Get the vertex positions of an edge.
     *
     * Returns `[start_x, start_y, start_z, end_x, end_y, end_z]`.
     *
     * # Errors
     *
     * Returns an error if the edge handle is invalid.
     */
    getEdgeVertices(edge: number): Float64Array;
    /**
     * Get entity counts of a solid: `[faces, edges, vertices]`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    getEntityCounts(solid: number): Uint32Array;
    /**
     * Principal curvatures at `(u, v)` on a face's surface.
     *
     * Returns a JSON string `{ k1, k2, gaussian, mean, d1, d2 }` (see the
     * `FaceCurvatureResult` TypeScript type). Curvatures are sorted
     * `k1 >= k2` and signed positive for convex-outward relative to the
     * face's effective outward normal; flipping the face orientation flips
     * `k1`, `k2`, and `mean`, while `gaussian` is orientation-independent.
     * `d1`/`d2` are the unit principal directions matching `(k1, k2)`, or
     * `null` at umbilic points (sphere, plane, near-umbilic NURBS regions)
     * where every tangent direction is principal.
     *
     * `(u, v)` are parameters of the underlying surface, not restricted to
     * the face's trimmed region. For a plane face the report is identically
     * zero and the directions are `null`.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid or curvature is
     * undefined at `(u, v)`: a cone at or below its apex, a torus parallel
     * that degenerates (self-intersecting configurations only), a
     * non-finite parameter, or a NURBS point where the parametrization
     * collapses (e.g. a sphere pole).
     */
    getFaceCurvature(face: number, u: number, v: number): any;
    /**
     * Signed local surface-carrier draft in radians, as a JSON string
     * `{angleRadians,outwardNormal}`. `(u,v)` does not test trimmed membership.
     * Negative draft is not a global undercut or accessibility verdict.
     *
     * # Errors
     * Refuses invalid handles, pull directions, parameters and undefined normals.
     */
    getFaceDraftAngle(face: number, u: number, v: number, pull_x: number, pull_y: number, pull_z: number): string;
    /**
     * Get the edge handles of a face.
     *
     * Returns an array of edge handles (`u32[]`).
     */
    getFaceEdges(face: number): Uint32Array;
    /**
     * Minimum radius of curvature over a face (`1 / max(|k1|, |k2|)` across
     * the face's trimmed domain), orientation-independent.
     *
     * Exact for the five analytic surface types; a coarse-grid-plus-
     * refinement approximation for NURBS. A plane face has no curvature and
     * returns `Infinity`; a cone face reaching its apex returns `0`.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid or the face boundary
     * cannot be projected onto its surface.
     */
    getFaceMinRadius(face: number): number;
    /**
     * A face's semantic name, or null.
     */
    getFaceName(face: number): string | undefined;
    /**
     * Get the outward face normal of a planar face.
     *
     * Returns `[nx, ny, nz]`, oriented by the face's `reversed` flag —
     * boolean and blend assembly routinely emit reversed faces, and the raw
     * plane normal points inward on those.
     *
     * # Errors
     *
     * Returns an error if the face is invalid or NURBS.
     */
    getFaceNormal(face: number): Float64Array;
    /**
     * Get the outer wire handle of a face.
     *
     * Returns a wire handle (`u32`).
     */
    getFaceOuterWire(face: number): number;
    /**
     * Get the vertex handles of a face.
     *
     * Returns an array of vertex handles (`u32[]`).
     */
    getFaceVertices(face: number): Uint32Array;
    /**
     * Get all wires of a face (outer wire first, then inner/hole wires).
     *
     * # Errors
     * Returns an error if the face handle is invalid.
     */
    getFaceWires(face: number): Uint32Array;
    /**
     * Read-only canonical NURBS data for the curve underlying an edge.
     *
     * Analytic curves (line, circle, ellipse) are converted to their exact
     * NURBS form. Returns a JSON string with `degree`, `controlPoints`,
     * `weights`, the flat `knots` vector, compressed `distinctKnots` /
     * `multiplicities`, `rational`, `closed` / `periodic`, and `domain`.
     */
    getNurbsCurveData(edge: number): string;
    /**
     * Read-only canonical NURBS data for the surface underlying a face.
     *
     * Analytic surfaces are converted to NURBS (planes/cylinders exact;
     * cones/spheres/tori via the exact rational forms). Returns a JSON
     * string with `degreeU`/`degreeV`, the row-major `controlPoints` grid,
     * the matching `weights` grid, flat `knotsU`/`knotsV`, compressed
     * distinct-knots/multiplicities per direction, `rational`,
     * `periodicU`/`periodicV`, and `domainU`/`domainV`.
     */
    getNurbsSurfaceData(face: number): string;
    /**
     * Type-gated read-only B-Spline/NURBS surface data for a face.
     *
     * Unlike `getNurbsSurfaceData`, this never converts analytic surfaces:
     * faces backed by a plane, cylinder, cone, sphere, or torus return the
     * JSON literal `null`. Only intrinsically free-form (B-Spline/NURBS) faces
     * yield a record with `degreeU`/`degreeV`, `nbPolesU`/`nbPolesV`, the
     * row-major `poles` grid (u-major, v-minor) with the matching `weights`
     * grid, distinct `knotsU`/`knotsV` paired with `multiplicitiesU`/
     * `multiplicitiesV`, `isPeriodicU`/`isPeriodicV`, and `isRational`.
     */
    getNurbsSurfaceDataParity(face: number): string;
    /**
     * Find opposing parallel planar face pairs with projected overlap.
     *
     * Returns JSON records containing both face handles, pair distance,
     * overlap and face areas, the outward normal of `faceA`, and conservative
     * blend-border flags.
     *
     * # Errors
     *
     * Returns an error if the solid handle or its topology is invalid, or
     * the shared native face, topology, sampling, or work budget is exceeded.
     */
    getOpposingPlanarFacePairs(solid: number): string;
    /**
     * JSON array of `{face,angleRadians,outwardNormal}` for every outer/cavity
     * planar face in explorer order. A curved face refuses the whole report.
     * This read-only query does not change topology, handles or checkpoints.
     *
     * # Errors
     * Refuses invalid handles/pull directions, undefined normals and curved faces.
     */
    getPlanarSolidDraft(solid: number, pull_x: number, pull_y: number, pull_z: number): string;
    /**
     * Get the orientation of a shape.
     *
     * Returns `"forward"` for all faces (remus faces don't have an
     * independent orientation flag; the normal direction is canonical).
     */
    getShapeOrientation(_id: number): string;
    /**
     * Get the face handles of a shell.
     *
     * Returns an array of face handles (`u32[]`).
     *
     * # Errors
     *
     * Returns an error if the shell handle is invalid.
     */
    getShellFaces(shell: number): Uint32Array;
    /**
     * Get all edge handles of a solid.
     *
     * Returns an array of unique edge handles (`u32[]`).
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    getSolidEdges(solid: number): Uint32Array;
    /**
     * Get all face handles of a solid.
     *
     * Returns an array of face handles (`u32[]`).
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    getSolidFaces(solid: number): Uint32Array;
    /**
     * Get all shell handles of a solid.
     *
     * Returns the outer shell first, followed by any inner void shells
     * (cavities produced by `shell`/hollow operations or boolean cuts).
     * A simple solid such as a box reports exactly one shell.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    getSolidShells(solid: number): Uint32Array;
    /**
     * Get the manifold edges across which the solid's boundary is smooth (G1).
     *
     * An edge between two distinct faces is listed when their normals align
     * along it: a visible topology boundary with no sharp dihedral to blend.
     * Uses the same native continuity test as blend selection normalization,
     * without convexity meshing.
     *
     * A self-owned edge (a face's own seam, the same face on both sides) is
     * listed when the face is G1 across it
     * ([`self_seam_is_g1`](remus_operations::query::self_seam_is_g1)): a
     * cylinder's or torus's seam, or a closed NURBS face whose two domain
     * ends meet tangentially, such as the side of an in-place helical sweep
     * of a circle. A closed NURBS face that meets itself at an angle is a
     * crease and is not listed.
     */
    getSolidSmoothEdges(solid: number): Uint32Array;
    /**
     * Get all vertex handles of a solid.
     *
     * Returns an array of unique vertex handles (`u32[]`).
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    getSolidVertices(solid: number): Uint32Array;
    /**
     * Get the UV parameter domain of a face's surface.
     *
     * Returns `[u_min, u_max, v_min, v_max]`.
     */
    getSurfaceDomain(face: number): Float64Array;
    /**
     * Get the surface type of a face.
     *
     * Returns one of: `"plane"`, `"cylinder"`, `"cone"`, `"sphere"`,
     * `"torus"`, `"bspline"`.
     *
     * For NURBS surfaces that exactly represent analytic shapes, this
     * returns the underlying analytic type (e.g. `"sphere"` for a NURBS
     * sphere patch).
     */
    getSurfaceType(face: number): string;
    /**
     * Get the position of a vertex.
     *
     * Returns `[x, y, z]`.
     *
     * # Errors
     *
     * Returns an error if the vertex handle is invalid.
     */
    getVertexPosition(vertex: number): Float64Array;
    /**
     * Get the edge handles of a wire in wire traversal order.
     *
     * Returns one entry per use in stored order (`u32[]`). When edge handles
     * are distinct, consecutive entries connect head-to-tail in their
     * `isEdgeForwardInWire` directions, and the last closes back on the
     * first on a closed wire. A seam edge used twice appears twice
     * (cylinder lateral). Its per-use directions cannot be recovered from
     * `isEdgeForwardInWire`, which reports only the first use.
     *
     * # Errors
     *
     * Returns an error if the wire handle is invalid.
     */
    getWireEdges(wire: number): Uint32Array;
    /**
     * Create a 2D grid pattern of a solid.
     *
     * Produces `count_x × count_y` copies arranged in a rectangular grid.
     */
    gridPattern(solid: number, dir_x_x: number, dir_x_y: number, dir_x_z: number, dir_y_x: number, dir_y_y: number, dir_y_z: number, spacing_x: number, spacing_y: number, count_x: number, count_y: number): number;
    /**
     * Grid pattern journaled as one construction-derived F/E/V evolution
     * entry (kind `grid_pattern`). Returns JSON `{"compound", "op"}`.
     * Directions are independently normalized and must be nonparallel.
     * Members are row-major (X changes first), including the original first.
     * Counts must be positive integers, each and their product at most 10000.
     */
    gridPatternJournaled(solid: number, dxx: number, dxy: number, dxz: number, dyx: number, dyy: number, dyz: number, spacing_x: number, spacing_y: number, count_x: number, count_y: number): string;
    /**
     * Guided (two-rail) sweep: sweep `face` along a spine, orienting the
     * profile so its up-vector tracks an auxiliary spine.
     *
     * The spine and auxiliary spine are each passed as raw NURBS data
     * (`degree`, `knots`, flat `control_points`, `weights`). Their original
     * native domains must match exactly; both curves are sampled at the same
     * normalized progress across that domain. Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error for a non-finite or malformed curve, a non-planar
     * profile, or a degenerate path.
     */
    guidedSweep(face: number, spine_degree: number, spine_knots: Float64Array, spine_control_points: Float64Array, spine_weights: Float64Array, aux_degree: number, aux_knots: Float64Array, aux_control_points: Float64Array, aux_weights: Float64Array): number;
    /**
     * Names of the built-in healing pipeline operators accepted by
     * [`run_heal_pipeline`](Self::run_heal_pipeline).
     */
    healPipelineSteps(): string[];
    /**
     * Heal a solid topology.
     *
     * Returns the number of issues fixed.
     */
    healSolid(solid: number): number;
    /**
     * Heal a solid and return exact repair categories plus a verified-valid
     * postcondition. Invalid or unverifiable results are rolled back and
     * returned as typed errors.
     */
    healSolidDetailed(solid: number): any;
    /**
     * Create a helical sweep of a profile face.
     *
     * Sweeps the profile along a helix defined by axis, radius, pitch,
     * and number of turns. Used for generating thread geometry.
     *
     * # Errors
     *
     * Returns an error if parameters are invalid or the sweep fails.
     */
    helicalSweep(profile: number, axis_origin_x: number, axis_origin_y: number, axis_origin_z: number, axis_dir_x: number, axis_dir_y: number, axis_dir_z: number, radius: number, pitch: number, turns: number): number;
    /**
     * Sweep a planar profile face by a screw motion about an axis line,
     * starting where the profile sits (no radius: the coil radius is the
     * profile's distance from the axis).
     *
     * The side faces are exact rational NURBS in the profile direction and
     * exactly round about the axis; only the axial rise along each rational
     * arc span is approximated, within `1e-6·|pitch|`. A positive `pitch`
     * climbs along the axis direction, a negative one against it.
     *
     * # Errors
     *
     * Returns an error for non-finite inputs, a zero axis or pitch,
     * non-positive or too many turns, a non-planar profile, a profile that
     * touches, straddles or encircles the axis, or coils that would overlap.
     */
    helicalSweepInPlace(profile: number, axis_origin_x: number, axis_origin_y: number, axis_origin_z: number, axis_dir_x: number, axis_dir_y: number, axis_dir_z: number, pitch: number, turns: number): number;
    /**
     * Imprints one solid's intersection edges onto another without removing
     * material. Returns JSON `{"solid", "op"}` for the new target and its
     * construction-derived journal entry.
     */
    imprint(target: number, tool: number): string;
    /**
     * Partition one planar convex solid face with a strictly interior convex
     * 3--16 point ring. `points` is flat world `[x,y,z,...]` data.
     * Returns JSON `{solid,innerFace,surroundFace,op}`. Both patches retain
     * the original plane and material, with exact construction lineage.
     */
    imprintPlanarPolygon(solid: number, face: number, points: Float64Array): string;
    /**
     * Compute the uniform-density inertia tensor about the center of mass.
     *
     * Returns the symmetric 3x3 matrix in row-major order, expressed in the
     * kernel's global axes. Density is `1`; with the canonical millimetre
     * length unit, each component has units of `mm^5`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid, integration fails, or
     * the solid has effectively zero volume.
     */
    inertiaTensor(solid: number): Float64Array;
    /**
     * Interpolate a NURBS curve through points and create an edge.
     *
     * Uses chord-length parameterization with the given degree.
     * Returns an edge handle (`u32`).
     */
    interpolatePoints(coords: Float64Array, degree: number): number;
    /**
     * Interpolate a grid of points into a NURBS surface.
     *
     * `coords` is a flat array `[x,y,z, ...]` of `rows * cols` points.
     * Returns a face handle.
     */
    interpolateSurface(coords: Float64Array, rows: number, cols: number, degree_u: number, degree_v: number): number;
    /**
     * Intersect two solids, keeping only their common volume.
     *
     * Returns a new solid handle (`u32`).
     *
     * Exact-only: when the exact engine cannot handle the pair this returns a
     * typed refusal (category `quality_refused`, `kernelCode`
     * `exact_only_unattainable`) instead of silently handing back a mesh. To
     * accept an approximate result, call `booleanWithQuality` without
     * `exactOnly`; it discloses the quality and deflection it used.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty result.
     */
    intersect(a: number, b: number): number;
    /**
     * Intersect two solids and return success or failure as typed data.
     *
     * Additive twin of [`intersect_solids`](Self::intersect_solids); the
     * legacy method keeps its existing return value and thrown-error
     * behavior.
     */
    intersectDetailed(a: number, b: number): SolidOperationDetailedResult;
    /**
     * Intersect two solids with journaled construction history.
     */
    intersectJournaled(a: number, b: number): string;
    /**
     * Compute the boolean intersection of two 2D polygons.
     *
     * Both polygons are flat arrays `[x,y, x,y, ...]`.
     * Returns a flat array of the intersection polygon coordinates,
     * or an empty array if they don't intersect.
     *
     * Uses the Sutherland-Hodgman algorithm (convex clipper); either
     * polygon may wind either way.
     */
    intersectPolygons2d(coords_a: Float64Array, coords_b: Float64Array): Float64Array;
    /**
     * Intersect with full entity history; see `fuseWithEntityEvolution`.
     */
    intersectWithEntityEvolution(a: number, b: number): string;
    /**
     * Intersect two solids and return evolution tracking data.
     *
     * Returns a JSON string: `{"solid": <u32>, "evolution": {...}}`.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty result.
     */
    intersectWithEvolution(a: number, b: number): any;
    /**
     * Intersect two solids with post-processing options.
     *
     * See [`fuse_with_options`](Self::fuse_with_options) for the
     * `unifyFaces` semantics.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid or the operation
     * produces an empty or non-manifold result.
     */
    intersectWithOptions(a: number, b: number, unify_faces?: boolean | null): number;
    /**
     * Check if an edge is forward-oriented in a given wire.
     *
     * Returns `true` if the edge is forward in the wire, `false` if reversed.
     * Reports the FIRST use of `edge` in the wire: an edge used twice in one
     * wire (a seam edge on a cylinder lateral, forward then reversed) reads
     * as its first use for both occurrences, so the second use is ambiguous
     * through this query. Planar faces have no seams.
     */
    isEdgeForwardInWire(edge: number, wire: number): boolean;
    /**
     * Check whether a wire is closed (last edge connects back to first).
     */
    isWireClosed(wire: number): boolean;
    /**
     * Journals an explicit barrier over every entity of `solid` for an
     * operation without evolution records. Returns the journal op id.
     */
    journalBarrier(kind: string, solid: number): number;
    /**
     * A read-only summary of the evolution journal: JSON array of
     * `{"op", "kind", "type", "detail"}` where `type` is `evolution`
     * (detail: origin, event count), `barrier` (detail: affected
     * count), or `globalBarrier`.
     */
    journalSummary(): string;
    /**
     * Lift a 2D curve onto a 3D plane, producing an edge.
     *
     * `curve_type`: 0 = Line, 1 = Circle, 2 = Ellipse, 3 = NURBS.
     * `curve_params` layout varies by type (see docs).
     * The plane is defined by an origin, x-axis, and normal.
     * `t_start`/`t_end` specify the parameter range on the 2D curve.
     *
     * Returns an edge handle (`u32`).
     */
    liftCurve2dToPlane(curve_type: number, curve_params: Float64Array, origin_x: number, origin_y: number, origin_z: number, x_axis_x: number, x_axis_y: number, x_axis_z: number, normal_x: number, normal_y: number, normal_z: number, t_start: number, t_end: number): number;
    /**
     * Create a linear pattern of a solid.
     *
     * Returns a compound handle containing all copies.
     *
     * # Errors
     *
     * Returns an error if inputs are invalid.
     */
    linearPattern(solid: number, dx: number, dy: number, dz: number, spacing: number, count: number): number;
    /**
     * Linear pattern journaled as one evolution entry (kind
     * `linear_pattern`). Returns JSON `{"compound", "op"}`.
     */
    linearPatternJournaled(solid: number, dx: number, dy: number, dz: number, spacing: number, count: number): string;
    /**
     * Loft two or more profile faces into a solid.
     *
     * Takes an array of face handles. Returns a solid handle (`u32`). Where
     * each outline starts and which way it runs make no difference, and
     * profiles may have different numbers of vertices: each keeps all of its
     * own. `loftWithOptions` takes connections to turn a loft on purpose.
     *
     * # Errors
     *
     * Returns an error if fewer than 2 faces are given or the result is not
     * a valid solid.
     */
    loft(faces: Uint32Array): number;
    /**
     * Loft profiles with smooth NURBS interpolation.
     *
     * Like `loft()`, but produces smooth NURBS side surfaces for 3+
     * profiles instead of piecewise-planar quads. The surfaces
     * interpolate through all intermediate profiles with C1+ continuity.
     * Profiles are joined as `loft()` joins them.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if fewer than 2 profiles are given or surface fitting
     * fails.
     */
    loftSmooth(faces: Uint32Array): number;
    /**
     * Loft profiles with options for start/end points and ruled mode.
     *
     * `options` is a JSON string with optional fields:
     * - `startPoint: [x, y, z]` — apex point before first profile
     * - `endPoint: [x, y, z]` — apex point after last profile
     * - `ruled: bool` — true for ruled (linear) surfaces (default), false for smooth
     * - `connections: [[x, y, z], …]` — one vertex per section where its
     *   correspondence starts: vertex k of each section connects to vertex k
     *   of the next, counted from there. Not combined with an apex point; a
     *   point that is not a section vertex is refused.
     * - `guide: {degree, knots, controlPoints: [[x, y, z], …], weights?}` — a
     *   clamped NURBS curve (rational allowed) through one corner of every
     *   straight-edged section, first to last, that the loft follows
     *   exactly; that corner is the section's connection start. `ruled`
     *   (default true) varies the sections' offsets from the guide linearly
     *   between sections, `false` smoothly. Not combined with `connections`
     *   or an apex point; curved sections and unequal corner counts are
     *   refused as unsupported.
     */
    loftWithOptions(faces: Uint32Array, options: string): number;
    /**
     * Build a straight bevel gear from a JSON specification, as typed data
     * (see the module docs for the fields).
     *
     * Never throws on a refusal: the envelope's `status` is `"error"` with
     * a `gear:<reason>` code and the session unchanged.
     */
    makeBevelGearDetailed(spec: string): SolidOperationDetailedResult;
    /**
     * Create a box solid with one corner at the origin and the opposite
     * corner at `(dx, dy, dz)`.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any dimension is non-positive or non-finite.
     */
    makeBox(dx: number, dy: number, dz: number): number;
    /**
     * Create a circular polygon approximation on the XY plane.
     *
     * The circle is centered at the origin with the given `radius`,
     * approximated by `segments` straight edges.
     * Returns a face handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if fewer than 3 segments are specified.
     */
    makeCircle(radius: number, segments: number): number;
    /**
     * Create a circular arc edge between two points.
     *
     * The arc lies on a circle with the given center, normal axis, and
     * radius derived from `|start − center|`. The arc goes from start
     * to end counter-clockwise when viewed along the normal.
     *
     * Returns an edge handle (`u32`).
     */
    makeCircleArc3d(start_x: number, start_y: number, start_z: number, end_x: number, end_y: number, end_z: number, center_x: number, center_y: number, center_z: number, axis_x: number, axis_y: number, axis_z: number): number;
    /**
     * Create a closed circular edge with true `Circle` curve geometry.
     *
     * Unlike `makeCircle` (which returns a polygon face approximation),
     * this creates a single closed edge with an [`EdgeCurve::Circle`]
     * backing curve and parameter domain `[0, 2π]`. The start and end
     * vertex are shared at the seam point `circle.evaluate(0.0)`.
     *
     * Returns an edge handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any coordinate is NaN/infinite, `radius` is
     * non-positive, or the normal vector is zero.
     */
    makeCircleEdge(cx: number, cy: number, cz: number, nx: number, ny: number, nz: number, radius: number): number;
    /**
     * Create a closed circular edge with a caller-supplied reference x-direction.
     *
     * Like [`makeCircleEdge`](Self::make_circle_edge), but `ref_dir = (rx, ry, rz)`
     * is projected onto the plane perpendicular to the normal to fix the
     * circle's `u_axis` — which controls the seam vertex position at
     * `circle.evaluate(0.0)`. Use when downstream code (PCurve computation,
     * extrusion frame) depends on a specific seam placement.
     *
     * `ref_dir` must be non-zero (rejected at this boundary) and ideally
     * not parallel to the normal — `Frame3::from_normal_and_ref` falls
     * back to an arbitrary perpendicular when the projection of `ref_dir`
     * onto the plane is degenerate, defeating the purpose of this call.
     *
     * Returns an edge handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any coordinate is NaN/infinite, `radius` is
     * non-positive, or the normal vector or `ref_dir` is zero.
     */
    makeCircleEdgeWithRef(cx: number, cy: number, cz: number, nx: number, ny: number, nz: number, radius: number, rx: number, ry: number, rz: number): number;
    /**
     * Create a circular face on the XY plane (using NURBS arcs).
     *
     * Returns a face handle.
     */
    makeCircleFace(radius: number, segments: number): number;
    /**
     * Create a compound from multiple solid handles.
     *
     * Returns a compound handle (stored as `u32`).
     */
    makeCompound(solid_handles: Uint32Array): number;
    /**
     * Create a cone or frustum solid centered at the origin, axis along +Z.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if height is non-positive or both radii are zero.
     */
    makeCone(bottom_radius: number, top_radius: number, height: number): number;
    /**
     * Create a cylinder solid centered at the origin, axis along +Z.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if radius or height is non-positive.
     */
    makeCylinder(radius: number, height: number): number;
    /**
     * Create a trimmed elliptical arc edge.
     *
     * The ellipse is defined by `center`, `axis` (plane normal), the
     * `ref` major-axis direction, and `semi_major`/`semi_minor`. The
     * `start`/`end` points trim it to the CCW arc between them (they must
     * lie on the ellipse). Produces an `EdgeCurve::Ellipse` edge — not a
     * NURBS approximation — so it reports CIRCLE/ELLIPSE-class geometry.
     *
     * Returns an edge handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any coordinate is NaN/infinite, a semi-axis is
     * non-positive, `semi_minor` exceeds `semi_major`, or `axis`/`ref` is
     * a zero vector, or an endpoint does not lie on the ellipse.
     */
    makeEllipseArc3d(start_x: number, start_y: number, start_z: number, end_x: number, end_y: number, end_z: number, center_x: number, center_y: number, center_z: number, axis_x: number, axis_y: number, axis_z: number, ref_x: number, ref_y: number, ref_z: number, semi_major: number, semi_minor: number): number;
    /**
     * Create a closed elliptical edge with true `Ellipse` curve geometry.
     *
     * Creates a single closed edge with an [`EdgeCurve::Ellipse`] backing
     * curve and parameter domain `[0, 2π]`. The start and end vertex are
     * shared at the seam point `ellipse.evaluate(0.0)`.
     *
     * Returns an edge handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any coordinate is NaN/infinite, either
     * semi-axis is non-positive, `semi_minor` exceeds `semi_major`, or
     * the normal vector is zero.
     */
    makeEllipseEdge(cx: number, cy: number, cz: number, nx: number, ny: number, nz: number, semi_major: number, semi_minor: number): number;
    /**
     * Create a closed elliptical edge with a caller-supplied reference major-axis.
     *
     * Like [`makeEllipseEdge`](Self::make_ellipse_edge), but `ref_dir = (rx, ry, rz)`
     * is projected onto the plane perpendicular to the normal to fix the
     * ellipse's major-axis direction (`u_axis`, carrying `semi_major`).
     * Use this when the caller has an intended major-axis orientation —
     * otherwise the default-frame variant chooses an arbitrary
     * perpendicular, which can cause adapters to fall back to NURBS
     * approximations to preserve their requested orientation.
     *
     * `ref_dir` must be non-zero (rejected at this boundary) and ideally
     * not parallel to the normal — `Frame3::from_normal_and_ref` falls
     * back to an arbitrary perpendicular when the projection of `ref_dir`
     * onto the plane is degenerate, defeating the purpose of this call.
     *
     * Returns an edge handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any coordinate is NaN/infinite, either
     * semi-axis is non-positive, `semi_minor` exceeds `semi_major`, or
     * the normal vector or `ref_dir` is zero.
     */
    makeEllipseEdgeWithRef(cx: number, cy: number, cz: number, nx: number, ny: number, nz: number, semi_major: number, semi_minor: number, rx: number, ry: number, rz: number): number;
    /**
     * Create an ellipsoid solid centered at the origin.
     *
     * Built by creating a unit sphere and scaling it by `(rx, ry, rz)`.
     *
     * # Errors
     *
     * Returns an error if any radius is non-positive.
     */
    makeEllipsoid(rx: number, ry: number, rz: number): number;
    /**
     * Build a double-enveloping (Hindley) worm from a JSON specification,
     * as typed data (see the module docs for the fields).
     *
     * Never throws on a refusal: the envelope's `status` is `"error"` with
     * a `gear:<reason>` code and the session unchanged.
     */
    makeEnvelopingWormDetailed(spec: string): SolidOperationDetailedResult;
    /**
     * Build the wheel a double-enveloping (Hindley) worm drives from a JSON
     * specification, as typed data (see the module docs for the fields).
     *
     * Never throws on a refusal: the envelope's `status` is `"error"` with
     * a `gear:<reason>` code and the session unchanged.
     */
    makeEnvelopingWormWheelDetailed(spec: string): SolidOperationDetailedResult;
    /**
     * Create a face from a wire.
     *
     * Samples the wire's edges and attaches a planar surface only if the
     * geometry lies within tolerance of a single plane; otherwise a
     * non-planar surface is attached, so `getSurfaceType` never reports
     * `"plane"` for a non-coplanar wire.
     *
     * Returns a face handle (`u32`).
     */
    makeFaceFromWire(wire: number): number;
    /**
     * Create a planar face from an outer wire and zero or more hole wires
     * in one call.
     *
     * Equivalent to `makePlanarFaceFromWire` followed by `addHolesToFace`,
     * but it builds a single face instead of two and runs the same hole
     * validation once. The outer wire must be planar; each hole wire must
     * be a closed loop lying on that plane, inside the outer wire, and
     * disjoint from the other holes (see
     * [`holed_face`](crate::holed_face)). Hole winding is not
     * constrained.
     *
     * Returns a face handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if a handle is invalid, the outer wire is not
     * planar, or a hole wire fails validation.
     */
    makeFaceFromWires(outer_wire: number, inner_wire_handles: Uint32Array): number;
    /**
     * Build an involute spur gear, internal gear or rack from a JSON
     * specification, as typed data (see the module docs for the fields).
     *
     * Never throws on a refusal: the envelope's `status` is `"error"` with
     * a `gear:<reason>` code and the session unchanged.
     */
    makeGearDetailed(spec: string): SolidOperationDetailedResult;
    /**
     * Create a straight-line edge between two points.
     *
     * Returns an edge handle (`u32`).
     */
    makeLineEdge(x1: number, y1: number, z1: number, x2: number, y2: number, z2: number): number;
    /**
     * Create a NURBS curve edge.
     *
     * Returns an edge handle (`u32`).
     */
    makeNurbsEdge(start_x: number, start_y: number, start_z: number, end_x: number, end_y: number, end_z: number, degree: number, knots: Float64Array, control_points: Float64Array, weights: Float64Array): number;
    /**
     * Serializes "the `index`-th `kind` output of journal operation
     * `op`" as a portable reference string (versioned JSON, opaque).
     */
    makeOperationOutputRef(op: number, kind: string, index: number): string;
    /**
     * Create a strictly planar face from a wire.
     *
     * Fails with a "wire is not planar" error if the wire's geometry does
     * not lie within tolerance of a single plane. Use this for planar-only
     * construction intent (probing whether a wire is planar).
     *
     * Returns a face handle (`u32`).
     */
    makePlanarFaceFromWire(wire: number): number;
    /**
     * Create a polygonal face from flat coordinate triples `[x,y,z, ...]`.
     *
     * Requires at least 3 points (9 `f64` values).
     * Returns a face handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if `coords` length is not a multiple of 3,
     * fewer than 3 points are provided, or the face normal is degenerate.
     */
    makePolygon(coords: Float64Array): number;
    /**
     * Create a closed polygon wire from flat coordinates.
     *
     * Returns a wire handle.
     */
    makePolygonWire(coords: Float64Array): number;
    /**
     * Create a rectangular face on the XY plane centered at the origin.
     *
     * Returns a face handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if `width` or `height` is non-positive, NaN,
     * or infinite, or if the face geometry cannot be constructed.
     */
    makeRectangle(width: number, height: number): number;
    /**
     * Create a regular polygon wire on the XY plane.
     *
     * Returns a wire handle.
     */
    makeRegularPolygonWire(radius: number, n_sides: number): number;
    /**
     * Create and validate a first-class sheet body from face handles.
     *
     * Free boundary edges are retained and reported by `validateSheetBody`.
     * The call rolls back if the faces do not form a valid connected sheet.
     *
     * Returns a shell-backed sheet-body handle (`u32`).
     */
    makeSheetBody(face_handles: Uint32Array): number;
    /**
     * Create a solid from a set of faces by sewing them together.
     *
     * Alias for `sewFaces` with a default tolerance. This is the equivalent
     * of sewing faces into a closed shell and building a solid.
     */
    makeSolid(face_handles: Uint32Array): number;
    /**
     * Create a sphere solid centered at the origin.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if radius is non-positive or segments < 4.
     */
    makeSphere(radius: number, segments: number): number;
    /**
     * Create a circular arc edge defined by start point, tangent direction
     * at start, and end point.
     *
     * If the tangent is parallel to the start→end chord (collinear), falls
     * back to a straight line edge.
     *
     * Returns an edge handle (`u32`).
     */
    makeTangentArc3d(start_x: number, start_y: number, start_z: number, tangent_x: number, tangent_y: number, tangent_z: number, end_x: number, end_y: number, end_z: number): number;
    /**
     * Create a torus solid centered at the origin in the XY plane.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if radii are non-positive or minor >= major.
     */
    makeTorus(major_radius: number, minor_radius: number, segments: number): number;
    /**
     * Create a vertex at the given position.
     *
     * Returns a vertex handle (`u32`).
     */
    makeVertex(x: number, y: number, z: number): number;
    /**
     * Create a closed wire from an ordered array of edge handles.
     *
     * Returns a wire handle (`u32`).
     */
    makeWire(edge_handles: Uint32Array, closed: boolean): number;
    /**
     * Build a cylindrical involute (ZI) worm from a JSON specification, as
     * typed data (see the module docs for the fields).
     *
     * Never throws on a refusal: the envelope's `status` is `"error"` with
     * a `gear:<reason>` code and the session unchanged.
     */
    makeWormDetailed(spec: string): SolidOperationDetailedResult;
    /**
     * Build the helical wheel that meshes with a worm from a JSON
     * specification, as typed data (see the module docs for the fields).
     *
     * Never throws on a refusal: the envelope's `status` is `"error"` with
     * a `gear:<reason>` code and the session unchanged.
     */
    makeWormWheelDetailed(spec: string): SolidOperationDetailedResult;
    /**
     * Compute the full mass properties of a solid (unit density).
     *
     * Returns a JSON string containing
     * `{ volume, centerOfMass, inertia, principalMoments, principalAxes }`
     * (see the `MassPropertiesResult` TypeScript type). The inertia tensor
     * `[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]` is taken about the center of mass in
     * the global axis directions; `principalAxes` is row-major, one unit
     * vector per ascending principal moment. For just the 3x3 matrix, see
     * [`inertia_tensor`](Self::inertia_tensor).
     *
     * Integration runs on the exact face geometry (analytic and NURBS
     * surfaces, no tessellation), so there is no deflection parameter.
     *
     * # Numerical controls (optional)
     *
     * Omitting all three reproduces the historical call exactly
     * (`gaussOrder = 8`, `adaptiveEps = 1e-6`, `maxDepth = 8`).
     *
     * * `adaptiveEps` — positive finite relative tolerance of the
     *   coarse-versus-refined quadrature estimator, applied to every area,
     *   volume and moment component per initial patch.
     * * `maxDepth` — integer `0..=32`: refinement levels beyond the initial
     *   patches. Larger values are rejected, not clamped.
     * * `gaussOrder` — integer `1..=20`: the Gauss rule per quadrature cell.
     *
     * Untrimmed analytic patches always refine. Trimmed curved faces, NURBS
     * faces and torus tube bands keep the historical fixed rule while
     * `adaptiveEps` and `maxDepth` are both at their defaults and refine with
     * any other pair; passing the default values explicitly is the same as
     * omitting them. Refinement converges the quadrature over the face's
     * resolved domain; it does not reduce the chord error of a sampled trim
     * outline. Exact and sampled planar faces integrate in closed form.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid, a control is out of
     * range, the requested tolerance cannot be met within `maxDepth` or the
     * per-face work budget (never an unconverged result), integration
     * fails, or the solid has zero volume.
     */
    massProperties(solid: number, adaptive_eps?: number | null, max_depth?: number | null, gauss_order?: number | null): any;
    /**
     * Measure curvature of an edge curve at parameter `t`.
     *
     * Returns `[curvature, tangent_x, tangent_y, tangent_z, normal_x, normal_y, normal_z]`.
     * Curvature is 1/radius. For lines, curvature is 0.
     */
    measureCurvatureAtEdge(edge: number, t: number): Float64Array;
    /**
     * Measure principal curvatures at (u, v) on a face surface.
     *
     * Returns `[k1, k2, d1x, d1y, d1z, d2x, d2y, d2z]` where k1/k2 are
     * principal curvatures and d1/d2 are the corresponding direction vectors.
     */
    measureCurvatureAtSurface(face: number, u: number, v: number): Float64Array;
    /**
     * Exact measurement reuse counters and independent area storage bounds,
     * as camelCase JSON. Existing volume memo bounds are included separately.
     *
     * # Errors
     * Returns an error when the diagnostic cannot be serialized.
     */
    measurementReuseStats(): string;
    /**
     * Merge coincident vertices in a solid.
     *
     * Returns the number of vertices merged.
     */
    mergeCoincidentVertices(solid: number, tolerance: number): number;
    /**
     * Perform a mesh boolean on raw triangle data.
     *
     * Returns a `JsMesh` with the result.
     */
    meshBoolean(positions_a: Float64Array, indices_a: Uint32Array, positions_b: Float64Array, indices_b: Uint32Array, op: string, tolerance: number): JsMesh;
    /**
     * Sample edges of a solid into polylines for wireframe rendering.
     *
     * Returns a `JsEdgeLines` containing flattened positions and per-edge
     * offset indices. The `deflection` parameter controls sampling density.
     *
     * Smooth edges (between faces on the same underlying surface) are
     * automatically filtered out to reduce wireframe clutter. These edges
     * arise from boolean face-splitting and don't represent visible creases.
     */
    meshEdges(solid: number, deflection: number, angular_tolerance?: number | null): JsEdgeLines;
    /**
     * Sample ALL edges of a solid (no smooth-edge filtering).
     *
     * Same as `meshEdges` but includes edges between co-surface faces.
     * Useful for debugging topology.
     */
    meshEdgesAll(solid: number, deflection: number, angular_tolerance?: number | null): JsEdgeLines;
    /**
     * Tessellate a solid and report position-welded mesh quality metrics.
     *
     * Returns a JSON string containing
     * `{ triangleCount, boundaryEdges, nonManifoldEdges, eulerCharacteristic, isWatertight }`
     * (see the `MeshQualityResult` TypeScript type). Vertices are welded on a
     * 1 µm grid before counting, so position-duplicate vertices cannot mask
     * a leak. Pass the same optional angular tolerance used for rendering or
     * export so the quality report describes that exact tessellation.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or tessellation fails.
     */
    meshQuality(solid: number, deflection: number, angular_tolerance?: number | null): any;
    /**
     * Bounded, module-local mesh reuse counters and storage estimate as
     * JSON, or `null` when disabled. Contains no geometry or arena handles.
     * The estimate is separate from checkpoint bytes and is not RSS.
     *
     * # Errors
     * Returns an error if the diagnostic cannot be serialized.
     */
    meshReuseStats(): string;
    /**
     * Convex Minkowski sum of two solids (`A ⊕ B`).
     *
     * Returns the convex hull of all pairwise vertex sums — exact for convex
     * polytopes (boxes, or a tessellated-sphere rolling tool), a convex
     * over-approximation otherwise. Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if either handle is invalid, either solid is empty, or
     * the summed points are degenerate so no hull can be built.
     */
    minkowskiSum(solid_a: number, solid_b: number): number;
    /**
     * Mirror a solid across a plane.
     *
     * Returns a new solid handle.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or the normal is zero.
     */
    mirror(solid: number, px: number, py: number, pz: number, nx: number, ny: number, nz: number): number;
    /**
     * Move a supported face selection through exact neighbor re-limitation.
     *
     * The qualified domain includes coherent planar groups, holed planar
     * supports with incident analytic fillet bands, bore walls and full-turn
     * boss walls (moved radially along their outward normal), and one planar
     * face moved until it is flush with the face it reaches, which then
     * become one. Returns a new solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any handle is invalid, the faces cannot move as a
     * coherent group, or the edit does not produce a valid solid.
     */
    moveFaces(solid: number, faces: Uint32Array, distance: number): number;
    /**
     * Move selected faces and return an exact result or a typed refusal.
     *
     * Additive twin of [`moveFaces`](Self::move_faces_binding), with the same
     * supported geometry and work limits. Distances are relative to `solid`
     * and `faces`; a drag should keep those source handles fixed. Replace
     * the displayed preview only on `status: "ok"`. A refusal returns no
     * solid and preserves both the source and earlier successful previews,
     * so the caller can retain its last valid frame and try another distance.
     */
    moveFacesDetailed(solid: number, faces: Uint32Array, distance: number): SolidOperationDetailedResult;
    /**
     * [`moveFacesDetailed`](Self::move_faces_detailed) with caller options.
     *
     * `options` is a JSON object. `ambiguousRim` (`"refuse"`, the default,
     * `"chamfer"` or `"draft"`) says how to read a sloped band on a planar
     * cap's rim that could be a chamfer or a draft and has no journal
     * history to tell which (an imported body, or one edited without the
     * journal): `moveFacesDetailed` refuses such a move with
     * `details.kernelCode: "ambiguous_rim_chamfer"`, naming the band's
     * `face`, `wall`, `cap` and cap `edge` and its `capSetback` and
     * `wallSetback`. `"chamfer"` carries the band with the face; `"draft"`
     * re-limits it against the moved face. A band the journal records is
     * read by its record for all three choices. `details` echoes
     * the `ambiguousRim` used. An unknown key or value is an
     * `invalid_argument` refusal.
     * For saved moves from before rim-band recognition, `"legacyReplay"`
     * uses the original planar move and riding-chamfer rules.
     */
    moveFacesDetailedWithOptions(solid: number, faces: Uint32Array, distance: number, options: string): SolidOperationDetailedResult;
    /**
     * Move faces with construction history.
     *
     * Planar re-limitation and coaxial bore and boss moves include edge and vertex
     * history. Blend moves retain copy-derived history or a complete, unique
     * boundary correspondence anchored on construction face identities.
     * Ambiguous reconstructed boundaries retain faces-only history.
     * Returns JSON `{"solid", "op"}`.
     */
    moveFacesJournaled(solid: number, faces: Uint32Array, distance: number): string;
    /**
     * Journaled face move with explicit sampled-cap permission and quality.
     *
     * Omitting `cornerStations` retains exact-only behavior. JSON includes
     * `solid`, `op`, `quality` and approximation details when used.
     */
    moveFacesJournaledWithQuality(solid: number, faces: Uint32Array, distance: number, corner_stations?: number | null): string;
    /**
     * Move several planar faces together, each along its own outward
     * normal, and return the new solid handle.
     *
     * `distances` holds one signed distance for every face, or one per
     * face. Faces may lie on different parallel planes, have different or
     * opposite normals, and share edges; every edge and vertex is rebuilt
     * once from its final supports, keeping the source topology.
     *
     * # Errors
     *
     * Returns an error for an invalid handle, an empty selection or one of
     * more than 64 faces, a distance list of the wrong length, a zero or
     * non-finite distance, or a move that collapses, inverts or splits a
     * face (the error names the face). A refusal leaves the topology
     * unchanged.
     */
    moveFacesMulti(solid: number, faces: Uint32Array, distances: Float64Array): number;
    /**
     * Move several planar faces together, each along its own outward
     * normal, and return an exact result or a typed refusal.
     *
     * Additive twin of [`moveFacesMulti`](Self::move_faces_multi_binding).
     * `details` carries `quality: "exact"`, the `distances` and the total
     * `faceEvolution`. A refusal (`topology_change` naming the face that
     * collapses or folds) returns no solid and leaves the topology as it
     * was.
     */
    moveFacesMultiDetailed(solid: number, faces: Uint32Array, distances: Float64Array): SolidOperationDetailedResult;
    /**
     * [`moveFacesMultiDetailed`](Self::move_faces_multi_detailed) with
     * caller options: the JSON object `moveFacesDetailedWithOptions` takes.
     * A multi-face move only re-limits the faces it does not move, so
     * `ambiguousRim: "draft"` lets it proceed over a history-free rim band,
     * while a band read as a chamfer (`"chamfer"`, or its journal history)
     * refuses as `unsupported`.
     */
    moveFacesMultiDetailedWithOptions(solid: number, faces: Uint32Array, distances: Float64Array, options: string): SolidOperationDetailedResult;
    /**
     * `moveFacesMulti` journaled as one `move_faces` entry with exact face,
     * edge and vertex history. Returns JSON `{"solid", "op"}`.
     *
     * # Errors
     *
     * As `moveFacesMulti`; a refusal restores topology and history.
     */
    moveFacesMultiJournaled(solid: number, faces: Uint32Array, distances: Float64Array): string;
    /**
     * `moveFaces` of a prepared selection: moves it `distance` from the
     * prepared source and returns the new solid handle.
     *
     * The result and every refusal are those of `moveFaces` for the same
     * source, faces and distance; distances are source-relative, as in
     * `moveFaces`.
     *
     * # Errors
     *
     * Returns an error for an unknown or released handle, a non-finite
     * distance, a source that changed since preparation (prepare again), or
     * any `moveFaces` refusal. A refusal leaves the topology unchanged.
     */
    moveFacesPrepared(prepared: number, distance: number): number;
    /**
     * `moveFacesJournaled` of a prepared selection.
     *
     * Returns the same JSON `{"solid", "op"}` and records the same
     * `move_faces` evolution entry as `moveFacesJournaled` for the same
     * source, faces and distance.
     *
     * # Errors
     *
     * As `moveFacesPrepared`; a refusal restores topology and history.
     */
    moveFacesPreparedJournaled(prepared: number, distance: number): string;
    /**
     * Prepared journaled face move with explicit sampled-cap permission.
     *
     * JSON includes `solid`, `op`, and disclosed construction quality.
     *
     * # Errors
     * Refuses invalid budgets, stale preparations or unsupported geometry
     * atomically, as the unprepared quality-aware method does.
     */
    moveFacesPreparedJournaledWithQuality(prepared: number, distance: number, corner_stations?: number | null): string;
    /**
     * Move faces with explicit permission for sampled cap-corner reconstruction.
     *
     * Omitting `cornerStations` preserves exact-only behavior. Supplying a
     * 16..=2048 station budget permits a validated approximate cap join;
     * `details.quality` and `details.cornerStations` disclose its construction.
     */
    moveFacesWithQualityDetailed(solid: number, faces: Uint32Array, distance: number, corner_stations?: number | null): SolidOperationDetailedResult;
    /**
     * Sweep through multiple section profiles along a spine, lofting the
     * rotation-minimizing-frame-placed profiles.
     *
     * `face_handles` and `params` are parallel arrays: each planar profile and
     * its parameter in `[0, 1]` along the spine (given as raw NURBS data).
     * `ruled` selects ruled (planar bands) vs smooth (NURBS) lofted sides.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error for fewer than two sections, mismatched array lengths, a
     * non-finite or out-of-range value, a non-planar profile, or loft failure.
     */
    multiSectionSweep(face_handles: Uint32Array, params: Float64Array, spine_degree: number, spine_knots: Float64Array, spine_control_points: Float64Array, spine_weights: Float64Array, ruled: boolean): number;
    /**
     * Mutually trim two transversal planar sheets by their oriented sides.
     *
     * Returns `[trimmedA, trimmedB]` in input order.
     */
    mutualTrimSheets(sheet_a: number, sheet_b: number, keep_a_positive: boolean, keep_b_positive: boolean): Uint32Array;
    /**
     * Create a new, empty kernel.
     */
    constructor();
    /**
     * Offset every face of a solid and return exact, disclosed-approximate,
     * or refused results as typed data.
     *
     * Additive twin of [`offsetSolid`](Self::offset_solid), on the same
     * engine. Analytic faces offset exactly. A NURBS input face would be
     * offset by a sampled refit, so a result reports `quality:
     * "approximate"` and lists those input faces under `sampledFaces`; with
     * `exactOnly: true` the call refuses before touching topology
     * (`quality_refused` / `exact_only_unattainable`). The offset
     * intersector does not yet join a NURBS face to any neighbour, so a
     * permissive NURBS offset currently ends in that engine's own refusal.
     */
    offsetDetailed(solid: number, distance: number, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * Offset a face by a distance along its surface normal.
     *
     * Returns the new offset face handle.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid or the operation fails.
     */
    offsetFace(face: number, distance: number, samples: number): number;
    /**
     * Offset a face with disclosed result quality.
     *
     * The plain [`offsetFace`](Self::offset_face) binding carries a
     * caller-chosen `samples` discretization knob that contradicts the
     * exact-kernel contract. This binding takes an explicit opt-in to
     * approximation instead — `approximation_samples` is a grid resolution
     * (a positive integer within the public work budget), or
     * omitted/`null` for the exact-only policy under which a NURBS face
     * fails with a typed `unsupported` refusal — and reports whether the
     * sampled NURBS refit ran (`quality: "approximate"`, with the count),
     * mirroring [`booleanWithQuality`](Self::boolean_with_quality).
     *
     * # Errors
     *
     * Returns an error if a handle is invalid, the distance is not finite,
     * the sample count is present but out of budget, or (under the
     * exact-only policy) the face has no exact offset.
     */
    offsetFaceWithQuality(face: number, distance: number, approximation_samples?: number | null): FaceOffsetQualityResult;
    /**
     * V2 offset journaled as one construction-derived face, edge and vertex
     * evolution entry (kind `offset`).
     *
     * Returns JSON `{"solid", "op", "evolution"}`. `evolution` lists every
     * result face, edge and vertex as `modified`, `merged`, `generated` or
     * `unresolved` (with `candidates` and a typed `reason`, such as
     * `ambiguous_incidence` for a torus seam), plus a `completeness` report
     * (`accounted`, `resolved`, and per-kind `omitted`/`phantom`/`unresolved`
     * lists) checked against the actual result.
     */
    offsetJournaled(solid: number, distance: number): string;
    /**
     * Offset a 2D polygon by a signed distance.
     *
     * `coords` is a flat array `[x,y, x,y, ...]` of 2D points.
     * Returns a flat array of offset polygon coordinates in the input's
     * winding, or an empty array when the offset collapses the polygon.
     * When the offset splits it or encloses a hole, only the outer boundary
     * of the largest piece is returned.
     */
    offsetPolygon2d(coords: Float64Array, distance: number, tolerance: number): Float64Array;
    /**
     * Offset (shell) a solid by a distance.
     *
     * Returns a new solid handle.
     *
     * # Errors
     *
     * Returns an error if the distance is zero or the solid is invalid.
     */
    offsetSolid(solid: number, distance: number): number;
    /**
     * Offset all faces of a solid outward or inward (V2 pipeline).
     *
     * Uses the new `remus-offset` engine with intersection-based joints.
     *
     * # Errors
     *
     * Returns an error if the distance is not finite or the solid is invalid.
     */
    offsetSolidV2(solid: number, distance: number): number;
    /**
     * Offset a wire on a planar face.
     *
     * Returns a new wire handle.
     */
    offsetWire(face: number, distance: number): number;
    /**
     * Offset a planar wire directly by a distance with a specific join type.
     *
     * Builds a planar face from the wire internally, then offsets it with
     * the requested corner join. This is the wire-based counterpart to
     * [`offset_wire_with_join_type`](Self::offset_wire_with_join_type),
     * which requires a face handle. Consumers that only hold a wire (such
     * as 2D sketch offsets) can route a join type through this entry point
     * without first constructing a face.
     *
     * `join_type` must be one of `"intersection"`, `"arc"`, or `"chamfer"`.
     * Returns a new wire handle.
     *
     * # Errors
     *
     * Returns an error if the wire handle is invalid, the wire is not
     * planar, the join type string is unrecognized, or the offset
     * operation fails.
     */
    offsetWire2DWithJoin(wire: number, distance: number, join_type: string): number;
    /**
     * Offset a wire on a planar face with a specific join type.
     *
     * `join_type` must be one of `"intersection"`, `"arc"`, or `"chamfer"`.
     * Returns a new wire handle.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid, the join type string
     * is unrecognized, or the offset operation fails.
     */
    offsetWireWithJoinType(face: number, distance: number, join_type: string): number;
    /**
     * Pipe sweep: sweep a profile along a NURBS path (no guide).
     *
     * Returns a solid handle.
     *
     * # Errors
     *
     * Returns an error if the face or path is invalid.
     */
    pipe(face: number, path_degree: number, path_knots: Float64Array, path_control_points: Float64Array, path_weights: Float64Array): number;
    /**
     * Test if a 2D point is inside a closed polygon.
     *
     * `polygon_coords` is a flat array `[x,y, x,y, ...]`.
     * Returns `true` if the point is inside the polygon (winding number test).
     */
    pointInPolygon2d(polygon_coords: Float64Array, px: number, py: number): boolean;
    /**
     * Compute minimum distance from a point to an edge.
     *
     * Returns `[distance, closest_x, closest_y, closest_z]`.
     *
     * # Errors
     *
     * Returns an error if the edge handle is invalid.
     */
    pointToEdgeDistance(px: number, py: number, pz: number, edge: number): Float64Array;
    /**
     * Compute minimum distance from a point to a face.
     *
     * Returns `[distance, closest_x, closest_y, closest_z]`.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid.
     */
    pointToFaceDistance(px: number, py: number, pz: number, face: number): Float64Array;
    /**
     * Compute minimum distance from a point to a solid.
     *
     * Returns `[distance, closest_x, closest_y, closest_z]`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    pointToSolidDistance(px: number, py: number, pz: number, solid: number): Float64Array;
    /**
     * Boolean of two 2D polygons: `"union"`, `"intersection"`, or
     * `"difference"` (`A \ B`).
     *
     * Encoding, winding, and tolerance semantics are identical to
     * [`polygonUnion2d`](Self::polygon_union_2d).
     */
    polygonBoolean2d(coords_a: Float64Array, coords_b: Float64Array, operation: string, tolerance?: number | null): any;
    /**
     * Union two 2D polygons with the robust arrangement-based engine.
     *
     * Both polygons are flat arrays `[x,y, x,y, ...]`; either winding is
     * accepted (orientation is normalized internally). `tolerance` is an
     * absolute linear tolerance in the polygons' own units; pass `null`
     * or `undefined` for the kernel default (1e-7).
     *
     * Returns a JSON string
     * `{"outer": [[x,y,...], ...], "holes": [[x,y,...], ...]}`
     * (the `PolygonBoolean2dResult` TypeScript type). Outer loops are
     * counter-clockwise, hole loops clockwise, and each loop is implicitly
     * closed. A disjoint union yields several `outer` loops; a union that
     * encloses a void yields a `holes` entry — unlike
     * [`intersectPolygons2d`](Self::intersect_polygons_2d), which is a
     * convex-only Sutherland–Hodgman clipper returning a single loop.
     *
     * Both result lists are empty when the operation produces no geometry.
     */
    polygonUnion2d(coords_a: Float64Array, coords_b: Float64Array, tolerance?: number | null): any;
    /**
     * Test if two 2D polygons intersect (overlap).
     *
     * Both polygons are flat arrays `[x,y, x,y, ...]`.
     * Returns `true` if any vertex of one polygon is inside the other
     * or if any edges cross.
     */
    polygonsIntersect2d(coords_a: Float64Array, coords_b: Float64Array): boolean;
    /**
     * Prepare repeated moves of `faces` of `solid` for an interactive drag.
     *
     * Reads, once, everything a face move takes from the source rather than
     * from the distance. Returns an opaque handle for `moveFacesPrepared`
     * and `moveFacesPreparedJournaled`; release it with
     * `releasePreparedMove` when the drag ends. Preparing edits nothing.
     *
     * # Errors
     *
     * Returns an error for an invalid handle, a selection over the
     * `moveFaces` work limits, or when 16 prepared moves are already live.
     */
    prepareMoveFaces(solid: number, faces: Uint32Array): number;
    /**
     * Prepare repeated multi-face moves for an interactive drag.
     *
     * `moveFacesPrepared(handle, distance)` and
     * `moveFacesPreparedJournaled(handle, distance)` then return what
     * `moveFacesMulti` and `moveFacesMultiJournaled` return with face `i`
     * moved `weights[i] × distance` (omit `weights` for all ones), and
     * refuse once the source changed since preparation. Release with
     * `releasePreparedMove`. Preparing edits nothing.
     *
     * # Errors
     *
     * Returns an error for an invalid handle, weights that are not finite
     * or not one per face, a selection over the work limits, or when 16
     * prepared moves are already live.
     */
    prepareMoveFacesMulti(solid: number, faces: Uint32Array, weights?: Float64Array | null): number;
    /**
     * [`prepareMoveFaces`](Self::prepare_move_faces) with caller options:
     * every move of the returned handle runs under them. `options` is the
     * JSON object `moveFacesDetailedWithOptions` takes.
     *
     * # Errors
     *
     * As `prepareMoveFaces`, and for an unknown option or value.
     */
    prepareMoveFacesWithOptions(solid: number, faces: Uint32Array, options: string): number;
    /**
     * Prepare live radius edits of the blend band containing `face`
     * (`resizeBlend` through its blend group) for an interactive drag.
     *
     * `expected_radius` is the band's current radius, as `resizeBlend`
     * takes it. Returns an opaque handle for `previewPreparedGroupEdit`,
     * `commitPreparedGroupEdit` and `commitPreparedGroupEditJournaled`;
     * release it with `releasePreparedGroupEdit` when the drag ends.
     * Preparing edits nothing.
     *
     * # Errors
     *
     * A code-prefixed refusal: `blend-radius-mismatch` for a wrong witness,
     * `blend-cluster-not-prepared` when the band is not a member of a
     * recognized blend group that removes to sharp (use `resizeBlend`), or
     * an invalid handle; also when 16 prepared group edits are live.
     */
    prepareResizeBlend(solid: number, face: number, expected_radius: number): number;
    /**
     * Prepare live radius edits of the cylindrical support `face` (a boss
     * wall resized through the blend group it carries, as
     * `resizeCylindricalFace` does) for an interactive drag.
     *
     * # Errors
     *
     * As `prepareResizeBlend`; `blend-cluster-not-prepared` when the wall
     * carries no recognized blend group that removes to sharp (use
     * `resizeCylindricalFace`).
     */
    prepareResizeCylindricalFace(solid: number, face: number): number;
    /**
     * One preview frame of a prepared group edit at `value` (the band's new
     * radius, or the wall's new radius): returns the frame's solid handle.
     *
     * The geometry is the group route's for `value`, built with
     * display-only blends and accepted on a closed shell and strict
     * validation. Values are source-relative: restore the drag's checkpoint
     * before each frame, as for `moveFacesPrepared`. Keep a value with
     * `commitPreparedGroupEdit` or `commitPreparedGroupEditJournaled`.
     *
     * # Errors
     *
     * A code-prefixed refusal (the codes `resizeBlend` uses), an unknown or
     * released handle, a non-finite value, or a source that changed since
     * preparation (`invalid input: prepared group edit is stale`; prepare
     * again). A refusal leaves the topology unchanged.
     */
    previewPreparedGroupEdit(prepared: number, value: number): number;
    /**
     * Project one edge along a direction onto a face's trimmed region.
     * Returns the §8 typed ProjectedCurves object. Refusals throw with the
     * stable `project-curve:<code>` prefix; omitted options use defaults.
     */
    projectCurveOntoFace(edge: number, dir_x: number, dir_y: number, dir_z: number, face: number, options?: ProjectCurveOptions | null): ProjectedCurves;
    /**
     * Project edges onto the unbounded plane of a typed SketchFrame object.
     * Returns the §8 PlaneCurve2d object array without changing topology.
     */
    projectCurvesOntoSketchPlane(edges: Uint32Array, dir_x: number, dir_y: number, dir_z: number, frame: SketchFrame): PlaneCurve2d[];
    /**
     * Project edges along a direction onto a solid's first-hit faces.
     * Returns the §8 typed SolidProjection object, atomically over sources.
     */
    projectCurvesOntoSolid(edges: Uint32Array, dir_x: number, dir_y: number, dir_z: number, solid: number, options?: ProjectCurveOptions | null): SolidProjection;
    /**
     * Project a solid's edges onto a view plane with hidden-line removal.
     *
     * Viewed along `dir` (orthographic) through `origin`, with in-plane x-axis
     * `x_axis`. Returns a JSON string `{"visible": [[x,y,…]], "hidden": [[…]]}`
     * — flat 2D polylines in view coordinates. `hidden_lines = false` drops the
     * hidden set. Visibility is sampled along the edges using solid and
     * cylindrical-wall occlusion tests.
     *
     * # Errors
     *
     * Returns an error for an invalid handle, a non-positive `deflection`, or a
     * degenerate `dir`/`x_axis`.
     */
    projectEdges(solid: number, origin_x: number, origin_y: number, origin_z: number, dir_x: number, dir_y: number, dir_z: number, x_axis_x: number, x_axis_y: number, x_axis_z: number, hidden_lines: boolean, deflection: number): any;
    /**
     * Project a 3D point onto a face's untrimmed surface: in closed form on
     * planes, cylinders, cones, spheres and tori, by Newton iteration from a
     * grid seed on NURBS.
     *
     * Returns `[u, v, px, py, pz, distance]`.
     */
    projectPointOnSurface(face: number, px: number, py: number, pz: number): Float64Array;
    /**
     * Project the silhouettes of a solid's curved faces onto a view plane
     * with hidden-line removal: the outline a drawing shows at the side of a
     * cylinder, cone, sphere or torus, which no edge carries.
     *
     * The view arguments and `hidden_lines` match `projectEdges`, and the two
     * results together make the outline drawing. Returns a JSON string
     * `{"visible": [[x,y,…]], "hidden": [[…]], "unsupported": [{"face": id,
     * "surface": tag}], "approximate": [id]}`: cylinder, cone, sphere and
     * torus outlines are exact curves clipped to the face; NURBS outlines
     * are traced on a grid of the face's parameters with every vertex on
     * the silhouette, and every NURBS face but a certified flat one is
     * listed in `approximate`, even where no contour was found.
     * `unsupported` is empty today: every surface type is handled.
     *
     * # Errors
     *
     * Returns an error for an invalid handle, a non-finite argument, a
     * non-positive `deflection`, a degenerate `dir`/`x_axis`, or sampling
     * over the projection work limit.
     */
    projectSilhouettes(solid: number, origin_x: number, origin_y: number, origin_z: number, dir_x: number, dir_y: number, dir_z: number, x_axis_x: number, x_axis_y: number, x_axis_z: number, hidden_lines: boolean, deflection: number): any;
    /**
     * Propagates face attributes across one journaled operation.
     *
     * Returns JSON `{"carried", "unresolvedOutputs", "mergeConflicts",
     * "refusedInferred"}`.
     */
    propagateAttributesForOp(op: number, allow_inferred: boolean): string;
    /**
     * Move a planar face of a solid along its outward normal.
     *
     * A positive `distance` adds material, a negative one removes it.
     * Returns a new solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if the handles are invalid, the face is not planar or
     * not part of the solid, or the edit does not produce a valid solid.
     */
    pushPullFace(solid: number, face: number, distance: number): number;
    /**
     * Recognize geometric features in a solid.
     *
     * Returns a JSON string describing the recognized features.
     */
    recognizeFeatures(solid: number, deflection: number): string;
    /**
     * Release a prepared group edit. Returns whether `prepared` was live.
     */
    releasePreparedGroupEdit(prepared: number): boolean;
    /**
     * Release a prepared move. Returns whether `prepared` was live.
     */
    releasePreparedMove(prepared: number): boolean;
    /**
     * Remove selected blend regions atomically with complete construction history.
     *
     * Returns JSON `{"solid", "op"}`. Seeds expand to recognized blend regions;
     * unsupported reconstruction or ambiguous history refuses without mutation.
     * Batch arguments are `solid` and the face-handle array `seeds`.
     */
    removeBlendsJournaled(solid: number, seeds: Uint32Array): string;
    /**
     * Remove degenerate (zero-length) edges from a solid.
     *
     * Returns the number of edges removed.
     */
    removeDegenerateEdges(solid: number, tolerance: number): number;
    /**
     * Remove all holes from a face, returning a new face with only the outer wire.
     */
    removeHolesFromFace(face: number): number;
    /**
     * Validate, heal, and re-validate a solid in one pass.
     *
     * Returns the number of remaining validation errors after repair.
     * A return value of 0 means the solid is valid after repair.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    repairSolid(solid: number): number;
    /**
     * Validate, heal, and re-validate a solid with exact repair disclosure.
     * Success always means both independent validators accepted the result.
     */
    repairSolidDetailed(solid: number): any;
    /**
     * Replace a support surface with exact face, edge, and vertex history.
     *
     * `replacement` is JSON: `{type:"plane", normal:[x,y,z], d}` or
     * `{type:"cylinder", origin:[x,y,z], axis:[x,y,z], radius}`. Plane
     * coefficients represent `normal dot point = d`; cylinder replacements
     * retain the source parameter reference direction. Unknown fields refuse.
     * Returns JSON `{"solid", "op"}`. Batch calls pass the replacement object
     * directly as `args.replacement`.
     */
    replaceSurfaceJournaled(solid: number, face: number, replacement: string): string;
    /**
     * Resize or remove an exact constant-radius analytic blend band.
     *
     * `face` is only a seed: the kernel re-derives the complete band, its
     * supports, and its current radius. `expected_radius` must match that
     * exact measurement. `new_radius == 0` restores the sharp support
     * intersection; positive values rebuild the band. Returns a new solid
     * handle (`u32`).
     *
     * # Errors
     *
     * Returns a stable-code-prefixed refusal if the band is ambiguous,
     * freeform, stale, unsupported, or cannot be rebuilt exactly. Failure is
     * transactional and leaves all pre-existing handles valid.
     */
    resizeBlend(solid: number, face: number, expected_radius: number, new_radius: number): number;
    /**
     * Resize one cylindrical blend between planar supports with total history.
     *
     * Returns JSON `{"solid", "op", "route"}`. Zero removes the band with
     * explicit merges and deletions; ambiguous correspondence refuses
     * atomically. `route` is `"local"` when the band was rebuilt in place and
     * `"group"` when its blend group was removed, edited and rebuilt.
     * Batch arguments use `expectedRadius` and `newRadius`.
     */
    resizeBlendJournaled(solid: number, face: number, expected_radius: number, new_radius: number): string;
    /**
     * [`Self::resize_blend_binding`] with versioned face evolution.
     *
     * The payload uses the existing [`FaceEvolutionPayloadV1`] schema. New
     * band faces are `generated` from both recovered support faces; removed
     * input band faces are `deleted`.
     *
     * # Errors
     *
     * Returns the same stable-code-prefixed refusals as `resizeBlend`, or a
     * payload validation error if the construction record is incomplete.
     */
    resizeBlendWithEvolution(solid: number, face: number, expected_radius: number, new_radius: number): FaceEvolutionPayloadV1;
    /**
     * Change the radius of a cylindrical face of a solid.
     *
     * Handles both bores and bosses. Returns a new solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if the handles are invalid, the face is not
     * cylindrical or not part of the solid, `new_radius` is not positive, or
     * the edit does not produce a valid solid.
     */
    resizeCylindricalFace(solid: number, face: number, new_radius: number): number;
    /**
     * Change the radius of a cylindrical face and return an exact or
     * disclosed-approximate result or a typed refusal.
     *
     * Additive twin of [`resizeCylindricalFace`](Self::resize_cylindrical_face_binding)
     * on the same engine path, which is unchanged. A refusal never throws
     * and leaves the topology as it was. A configuration outside the
     * qualified move-face/replace-surface cells refuses with category
     * `unsupported` and code `unsupported_move_face`; `details.reason` is
     * `partial_reversed_wall` (a partial inward wall, such as a blind bore
     * segment), `unsupported_neighbor` (the wall borders a face the move
     * cannot re-intersect: `details.neighborSurfaceType` names its surface
     * type and `details.neighborFace` its handle) or a more specific cause, and
     * `details.surfaceType` is the selected face's surface type.
     *
     * A full-turn wall whose seam with a sphere carries a rolling-ball
     * fillet takes the fillet along: the band is removed to the exact sharp
     * seam, the wall is resized, and the measured ball radius is rolled back
     * onto the new seam in one transaction. `details.reblend` then holds
     * `radius`, `sourceBand` (the input band handles) and, for a freeform
     * band, `sourceDeviation`/`resultDeviation` (each band's measured
     * distance from its rolling-ball envelope, model units). An exact
     * (torus) band is rebuilt exactly or refused. A freeform (NURBS) band
     * has no exact form; it is rebuilt at the same approximate quality only
     * with `allowApproximate: true`, and the result reports
     * `quality: "approximate"` with `approximateFaces`. Without the
     * permission such a wall refuses with category `quality_refused`
     * (`exact_only_unattainable`, `details.reason:
     * "approximate_reblend_not_permitted"`).
     *
     * A wall resized through the blend group it supports (the group is
     * removed to sharp, the sharp wall resized, the group re-filleted) that
     * cannot reach the diameter refuses with `details.kernelCode:
     * "cylinder-diameter-unbuildable"` and `details.requestedDiameter`.
     * `details.reason` names the step: `wall_meets_face` when the sharp-wall
     * step refused (see `details.refusalKind` for the evidence), or
     * `group_reblend_failed` when the group's blends do not re-fillet on the
     * resized body, which can hold at every diameter.
     */
    resizeCylindricalFaceDetailed(solid: number, face: number, radius: number, allow_approximate?: boolean | null): SolidOperationDetailedResult;
    /**
     * Resize a cylindrical wall and record its construction history.
     *
     * Returns JSON `{"solid", "op", "route"}`. Qualified bore and
     * quarter-wall replacements retain all boundary identities. Boss edits
     * track cap subdivisions and their removal; ambiguous boundaries remain
     * unresolved. `route` is `"local"` when the wall was rebuilt in place and
     * `"group"` when its blend group was removed, the sharp wall resized and
     * the group rebuilt: a group edit journals construction history when
     * its records name every rebuilt member, and inferred history otherwise.
     * Batch calls pass the new radius as `args.radius`.
     */
    resizeCylindricalFaceJournaled(solid: number, face: number, radius: number): string;
    /**
     * Resolves "the `index`-th `kind` output of journal operation `op`"
     * against the current model. Returns the resolution JSON (`status`
     * plus status-specific fields); severed references are data, not
     * errors.
     */
    resolveOperationOutput(op: number, kind: string, index: number): string;
    /**
     * Resolves a serialized reference against the current model.
     * Returns the resolution JSON; severed references are data, not
     * errors.
     */
    resolveRef(reference: string): string;
    /**
     * Resolves a serialized reference and reads the bound faces'
     * attributes: JSON array of `{"kind", "handle", "name"}`. Errors on
     * non-binding resolutions (`ref_*` diagnostics) — an attribute is
     * never read through a dangling, severed, or ambiguous reference.
     */
    resolveRefFaceAttributes(reference: string): string;
    /**
     * Restore the kernel to a previously saved checkpoint.
     *
     * All state created after the checkpoint is discarded. The checkpoint
     * itself (and any earlier checkpoints) remain valid for future restores.
     * Checkpoints created after this one are discarded.
     *
     * Restoring never grows the model: every checkpoint is an ancestor of the
     * current state, so the restored topology is a subset of it. Undo is
     * therefore always available, no matter how large the model has grown or
     * how many operations the kernel instance has run.
     *
     * # Errors
     *
     * Returns an error if `checkpoint_id` does not refer to a valid checkpoint.
     * This is the only failure mode.
     */
    restore(checkpoint_id: number): void;
    /**
     * Reverse the orientation of a face or edge.
     *
     * For faces: creates a new face with negated plane normal.
     * For edges: creates a new edge with swapped start/end vertices.
     * Returns the handle of the new reversed shape.
     *
     * # Errors
     *
     * Returns an error if the handle is neither a valid face nor edge.
     */
    reverseShape(id: number): number;
    /**
     * Revolve a planar face around an axis to create a solid of revolution.
     *
     * The axis is defined by an origin point `(ox, oy, oz)` and a direction
     * `(dx, dy, dz)`. The angle is in degrees and must be in (0, 360].
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if any input is non-finite, the face handle is
     * invalid, or the revolve operation fails.
     */
    revolve(face: number, ox: number, oy: number, oz: number, dx: number, dy: number, dz: number, angle_degrees: number): number;
    /**
     * Revolve a planar face around an axis, as typed data.
     *
     * Additive twin of [`revolve`](Self::revolve_face): the same validation
     * order (finite `ox`, `oy`, `oz`, `dx`, `dy`, `dz`, `angle_degrees`,
     * then the `(0, 360]` range check, then the face handle), the same
     * degrees-to-radians conversion, and the same engine for exact-supported
     * profiles. Curved profiles needing line chords refuse with
     * `exact_only_unattainable`; the legacy method is unchanged. Success has
     * `details.quality: "exact"`.
     */
    revolveDetailed(face: number, ox: number, oy: number, oz: number, dx: number, dy: number, dz: number, angle_degrees: number): SolidOperationDetailedResult;
    /**
     * Full-turn analytic radial-profile revolution with complete construction
     * history. Angles are degrees, as in `revolve`.
     *
     * Returns JSON `{"solid", "op", "evolution"}`. Faces and circular rims
     * are generated from the profile face; reused profile seams and vertices
     * are modified into themselves. Completeness is checked against every
     * result entity. Only planar hole-free straight-edge radial profiles have
     * qualified history; other profiles and partial turns refuse atomically.
     */
    revolveJournaled(face: number, origin_x: number, origin_y: number, origin_z: number, axis_x: number, axis_y: number, axis_z: number, angle_degrees: number): string;
    /**
     * `revolve` with options, as a JSON object; every key is optional and
     * an unknown key or value is refused (an older kernel never ignores an
     * option it cannot build):
     *
     * - `axisCorners`: what a turn of less than 360 degrees makes of a
     *   profile corner on the axis. `"perRing"` (default) is what `revolve`
     *   builds: one vertex per ring, joined by arcs of no length, with
     *   bands of no area along a profile edge on the axis. `"shared"` keeps
     *   each such corner one vertex, and each edge along the axis one edge
     *   that the two end caps share. The solid is the same; its faces,
     *   edges and vertices are not, so a caller that finds them again by
     *   what they measure keeps one choice for the life of a feature. With
     *   `"shared"` a conical wall whose profile edge starts on the axis also
     *   faces out; `"perRing"` can leave it turned inside out, as `revolve`
     *   does, and the solid then measures wrong.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * As `revolve`; an options text that is not a JSON object, or that gives
     * a key twice. The message starts with the code `executeBatchV2` gives
     * (its `kernelCode` where it has one), as `invalid_argument: `. The
     * session is left unchanged.
     */
    revolveWithOptions(face: number, ox: number, oy: number, oz: number, dx: number, dy: number, dz: number, angle_degrees: number, options: string): number;
    /**
     * Rotate a solid (in place) by `degrees` about the line through
     * `(pivotX, pivotY, pivotZ)` along `(axisX, axisY, axisZ)`, by the
     * right-hand rule.
     *
     * The kernel builds the rotation, so it is exact: every analytic face
     * keeps its exact carrier, and quarter turns about a coordinate axis are
     * exact bit for bit. Prefer this to `transformSolid` with a hand-written
     * matrix, whose rounded `cos`/`sin` reads as a slight stretch.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid, the axis has zero
     * length, or any value is not finite.
     */
    rotateSolid(solid: number, axis_x: number, axis_y: number, axis_z: number, degrees: number, pivot_x: number, pivot_y: number, pivot_z: number): void;
    /**
     * Run a custom sequence of healing operators on a solid.
     *
     * `steps` names built-in operators, executed in order: `fix_shape`,
     * `unify_same_domain`, `direct_faces`, `same_parameter`,
     * `merge_vertices`, `drop_small_edges`, `drop_small_faces`,
     * `remove_internal_wires`, `sew_shells`, `split_common_vertex`,
     * `convert_to_bspline`, `convert_to_elementary`, `fix_wireframe`
     * (see [`heal_pipeline_steps`](Self::heal_pipeline_steps)). An unknown
     * step name fails the whole run before any mutation of later steps.
     *
     * Returns a JSON string `{ solid, steps: [{step, actionsTaken, done,
     * failed, repairs}], verified }` (see the `HealPipelineResult`
     * TypeScript type). Success is committed only after both validators
     * accept the result.
     */
    runHealPipeline(solid: number, steps: string[]): any;
    /**
     * Run verified healing steps with composed entity history.
     * Returns the `runHealPipeline` report plus `op`. Topology and journal
     * changes roll back together on failure. Batch uses `solid` and `steps`.
     */
    runHealPipelineJournaled(solid: number, steps: string[]): string;
    /**
     * Span-true polyline of one edge at the given chordal deflection.
     *
     * Returns flattened `[x, y, z, ...]` samples walking exactly the edge's
     * own parameter span — the same sampler the solid wireframe uses.
     *
     * # Errors
     *
     * Returns an error if the edge handle is invalid, `deflection` is not
     * positive, or the sampling budget is exceeded at this deflection.
     */
    sampleEdge(edge: number, deflection: number): Float64Array;
    /**
     * Section a solid with a plane, returning cross-section face handles.
     *
     * Returns an array of face handles (`u32[]`).
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or the plane doesn't
     * intersect the solid.
     */
    section(solid: number, px: number, py: number, pz: number, nx: number, ny: number, nz: number): Uint32Array;
    /**
     * Serialize one first-class sheet body into a version 4 arena document.
     *
     * # Errors
     *
     * Returns an error if the shell handle is invalid, is not tagged as a
     * sheet, or serialization fails.
     */
    serializeSheet(sheet: number): Uint8Array;
    /**
     * Serialize several first-class sheet bodies into a version 4 arena document.
     *
     * Shared topology is encoded once with dense local indices. Input order
     * and duplicate handles are preserved as document roots.
     *
     * # Errors
     *
     * Returns an error if any shell handle is invalid, is not tagged as a
     * sheet, or serialization fails.
     */
    serializeSheets(sheets: Uint32Array): Uint8Array;
    /**
     * Serialize a solid's complete in-memory topology sub-arena to bytes.
     *
     * Captures every vertex, edge, wire, face, shell reachable from the
     * solid with byte-exact f64 values (no geometry re-derivation or
     * tolerance normalization). Unlike STEP/IGES export, this preserves the
     * kernel's exact in-memory state — intended for capturing live operands
     * and replaying them in a native Rust harness to reproduce
     * sub-ULP-sensitive boolean behavior.
     *
     * This writer emits a single-root version 3 document. Returns a
     * `Uint8Array` consumable by
     * `remus_io::arena_io::deserialize_solid`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or serialization fails.
     */
    serializeSolid(solid: number): Uint8Array;
    /**
     * Serialize several solids into one version 3 arena document.
     *
     * Shared topology is encoded once with dense local indices. Input order
     * and duplicate handles are preserved as document roots. This format
     * intentionally excludes unrelated kernel session state.
     *
     * # Errors
     *
     * Returns an error if any solid handle is invalid or serialization fails.
     */
    serializeSolids(solids: Uint32Array): Uint8Array;
    /**
     * Serialize one first-class wire body into a version 5 arena document.
     *
     * # Errors
     *
     * Returns an error if the handle is invalid, is not tagged as a wire
     * body, or serialization fails.
     */
    serializeWire(wire: number): Uint8Array;
    /**
     * Serialize first-class wire bodies into a version 5 arena document.
     *
     * Shared topology is encoded once. Root order and duplicate handles are
     * preserved.
     *
     * # Errors
     *
     * Returns an error if any handle is invalid, is not tagged as a wire
     * body, or serialization fails.
     */
    serializeWires(wires: Uint32Array): Uint8Array;
    /**
     * Build fillets and chamfers for display only (off by default).
     *
     * For a live preview that rebuilds a blend on every step of a drag. On
     * a body with curved faces nearly all of a blend's time goes to two
     * postconditions, not to the blend: a fine whole-solid volume
     * measurement and a material check that classifies thousands of sample
     * points. With this on, every blend skips both. The structural checks
     * still run: every named edge is blended, the outer shell is closed and
     * the result carries no validation error the input did not.
     *
     * Face moves and cylinder resizes (`moveFaces*`, prepared moves
     * included, and `resizeCylindricalFace*`) follow the same switch: they
     * keep their analytic refusals (swept-region and clearance bounds,
     * unchanged entity counts) and a closed-shell check, and skip strict
     * validation, their volume oracles and the whole-body mesh closure. A
     * cylinder resize through a blend group re-fillets it as a preview
     * frame does (`previewPreparedGroupEdit`).
     *
     * A result built this way is for display only. Turn the switch off and
     * rebuild before keeping a result: a band those checks would refuse can
     * look plausible on screen.
     *
     * The setting is per thread, like `setStoreLocalCuts`: it applies to
     * every kernel in this module instance (one browser worker), not only
     * to this one.
     */
    setDisplayOnlyBlends(enabled: boolean): void;
    /**
     * Sets (or clears, when `name` is null/empty) a face's semantic
     * name, preserving its other attributes.
     */
    setFaceName(face: number, name?: string | null): void;
    /**
     * Enable or disable exact reusable scalar measurements for this module.
     * Explicit preferences are preserved when another kernel is constructed.
     */
    setMeasurementReuseEnabled(enabled: boolean): void;
    /**
     * Enable or disable this module's exact mesh-stage reuse. Disabling
     * releases its retained entries. New kernels enable the default cache.
     */
    setMeshReuseEnabled(enabled: boolean): void;
    /**
     * Enable bounded module-local timings; disabled by default. This does
     * not change tolerances, cache admission or numerical policy.
     */
    setPerformanceTracing(enabled: boolean): void;
    /**
     * Turn store-local booleans on or off (off by default).
     *
     * When on, a cut, fuse or intersect whose second solid reaches only
     * part of the first (`cut`, `fuse`, `intersectSolids`, their batch ops,
     * and the other booleans that run the plain boolean;
     * evolution-tracking booleans keep the general path) runs the boolean
     * on that part and splices the result back onto the faces it does not
     * touch. The name predates fuse and intersect.
     * On a body with many faces, such as a drilled plate, a boolean costs
     * about a third to two thirds less. The result is the same solid as
     * with the switch off (same faces, edges, vertices and volume), but its
     * faces and entities come out in a different order and numbering.
     *
     * The setting is per thread, like the kernel's content-keyed memos: it
     * applies to every kernel in this module instance (one browser worker),
     * not only to this one. A boolean that does not qualify, or whose
     * result fails the boolean-result gate or is not one connected shell,
     * runs the general path.
     */
    setStoreLocalCuts(enabled: boolean): void;
    /**
     * Sew loose faces into a connected solid.
     *
     * `face_handles` is an array of face handles. Returns a solid handle.
     *
     * # Errors
     *
     * Returns an error if fewer than 2 faces or sewing fails.
     */
    sewFaces(face_handles: Uint32Array, tolerance: number): number;
    /**
     * Get edges shared between two faces.
     *
     * Returns an array of edge handles.
     */
    sharedEdges(face_a: number, face_b: number): Uint32Array;
    /**
     * Compute the area of a first-class sheet body.
     */
    sheetArea(sheet: number, deflection: number): number;
    /**
     * Compute the axis-aligned bounding box of a first-class sheet body.
     *
     * Returns `[min_x, min_y, min_z, max_x, max_y, max_z]`.
     */
    sheetBoundingBox(sheet: number): Float64Array;
    /**
     * Compute the area-weighted center of a first-class sheet body.
     */
    sheetCenterOfArea(sheet: number): Float64Array;
    /**
     * Refuse volume measurement for a sheet with a stable typed diagnostic.
     */
    sheetVolume(sheet: number, deflection: number): number;
    /**
     * Hollow a solid with uniform wall thickness.
     *
     * `open_faces` is an array of face handles to remove (creating openings).
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if thickness is non-positive or the solid is invalid.
     */
    shell(solid: number, thickness: number, open_faces: Uint32Array): number;
    /**
     * Hollow a solid and return exact, disclosed-approximate, or refused
     * results as typed data.
     *
     * Additive twin of [`shell`](Self::shell_solid). Like the legacy method
     * it is exact-only by default: a kept NURBS face is refused with the
     * legacy refusal (`operation_failed` / `internal`, message naming the
     * NURBS face) and the topology rolled back. A positive finite
     * `approximation_spacing` opts into the sampled NURBS inner skin, which
     * is then disclosed as `quality: "approximate"` with the model-unit
     * `deflection` and the `sampledFaces` handles of the input solid.
     */
    shellDetailed(solid: number, thickness: number, open_faces: Uint32Array, approximation_spacing?: number | null): SolidOperationDetailedResult;
    /**
     * Hollow a solid with disclosed inner-skin quality.
     *
     * The plain [`shell`](Self::shell_solid) binding is exact-only: a solid
     * whose kept faces include a NURBS face fails with a typed
     * `unsupported` refusal instead of degrading to a sampled refit. This
     * binding accepts an explicit opt-in to approximation —
     * `approximation_spacing` is a model-unit sample spacing (a positive
     * finite number), or omitted/`null` for the exact-only policy — and
     * reports whether the sampled NURBS path ran (`quality:
     * "approximate"`, with the spacing and the sampled source-face
     * indices).
     *
     * # Errors
     *
     * Returns an error if a handle is invalid, thickness is non-positive,
     * the spacing is present but not finite and positive, or (under the
     * exact-only policy) a kept face has no exact offset.
     */
    shellWithQuality(solid: number, thickness: number, open_faces: Uint32Array, approximation_spacing?: number | null): ShellQualityResult;
    /**
     * Returns simplified curve carrier geometry; the source edge remains unchanged.
     */
    simplifyNurbsCurve(edge: number, options_json: string): string;
    /**
     * Returns simplified surface carrier geometry; trims and topology remain unchanged.
     */
    simplifyNurbsSurface(face: number, options_json: string): string;
    /**
     * Add an arc to a sketch (defined by center, start, end point indices).
     * Returns the arc index.
     */
    sketchAddArc(sketch: number, center_idx: number, start_idx: number, end_idx: number): number;
    /**
     * Add a circle to a sketch.
     *
     * `center_idx` must be a valid point index. Returns the circle index
     * (0-based) for use in circle-referencing constraints.
     */
    sketchAddCircle(sketch: number, center_idx: number, radius: number): number;
    /**
     * Add a constraint to a sketch from a JSON string.
     *
     * Supports all legacy constraint types plus arc-referencing constraints:
     * `tangentLineArc`, `tangentArcArc`, `pointOnArc`, `equalRadiusArcArc`,
     * `arcLength`, `concentricArcArc`.
     */
    sketchAddConstraint(sketch: number, json: string): void;
    /**
     * Add a point to a sketch. Returns the point index.
     */
    sketchAddPoint(sketch: number, x: number, y: number, fixed: boolean): number;
    /**
     * Compute degrees of freedom for a sketch.
     *
     * Returns a JSON string: `{"dof": n, "rank": n, "numParams": n, "numEquations": n}`.
     */
    sketchDof(sketch: number): string;
    /**
     * Create a new empty sketch. Returns a sketch index.
     *
     * **Deprecated:** prefer the typed `gcs*` API (`gcsNew`, `gcsAddPoint`,
     * `gcsAddConstraint`, …), which holds a persistent constraint system,
     * supports all 24 constraint types with explicit line entities, and
     * allows constraint removal. The `sketch*` methods remain for
     * backward compatibility.
     *
     * # Errors
     *
     * Returns an error if the sketch handle namespace is exhausted.
     */
    sketchNew(): number;
    /**
     * Solve the sketch constraints.
     *
     * Returns a JSON string with converged status, iteration count, point
     * positions, and arc definitions.
     */
    sketchSolve(sketch: number, max_iterations: number, tolerance: number): string;
    /**
     * Snapshot the whole session for a later `RemusKernel.fromSnapshot`.
     *
     * Take it after a successful rebuild. The bytes carry the topology
     * verbatim (retired handles included), the attributes, the whole
     * journal and the handle counters, stamped with this build's identity
     * (`RemusKernel.snapshotBuildId()`) and a content digest
     * (`RemusKernel.snapshotDigest(bytes)`). Checkpoints, prepared drags
     * and caches are not carried.
     *
     * Read-only. Throws `snapshot:poisoned` on a poisoned kernel,
     * `snapshot:transient_state` while an assembly, legacy sketch or GCS
     * sketch is live, and `snapshot:limit_exceeded` past the import limits
     * (256 MiB of bytes or of decoded pcurve copies, 3,000,000 arena slots)
     * that `fromSnapshot` would refuse.
     */
    snapshot(): Uint8Array;
    /**
     * The build identity this kernel stamps into snapshots and requires
     * of the snapshots it restores.
     */
    static snapshotBuildId(): string;
    /**
     * The verified 128-bit content digest of snapshot bytes, as 32 hex
     * characters, from any build. Store it beside the bytes to detect
     * storage corruption before loading them.
     */
    static snapshotDigest(bytes: Uint8Array): string;
    /**
     * Classify every edge of a solid in one pass.
     *
     * Returns a JSON string array of `{ edge, relation, dihedralAngle }`
     * rows (see `EdgeRelationRow`). Same verdicts and angles as
     * [`edgeConvexity`](Self::edge_convexity), but adjacency is built once
     * — this is the call the consumer must use for whole-solid scans. The
     * optional `probe` override applies to every edge; omit it for the
     * per-edge `0.05 * local_scale` default. Unknown edges report
     * `relation: "unknown"` with a `null` angle, never a guess.
     *
     * # Errors
     *
     * Returns an error for a foreign or deleted solid handle, an invalid
     * probe, or a topology or classification failure.
     */
    solidEdgeRelations(solid: number, probe?: number | null): any;
    /**
     * Batch the edges needed by a selected feature proof. Classification
     * still uses the entire solid and the ordinary per-edge default probe.
     *
     * # Errors
     * Refuses duplicate, foreign/deleted edges, invalid probes and query errors.
     */
    solidEdgeRelationsSubset(solid: number, edges: Uint32Array, probe?: number | null): string;
    /**
     * Create a solid from a shell.
     *
     * Returns a solid handle (`u32`).
     */
    solidFromShell(shell: number): number;
    /**
     * Compute minimum distance between two solids.
     *
     * Returns `[distance, point_a_x, point_a_y, point_a_z, point_b_x, point_b_y, point_b_z]`.
     *
     * # Errors
     *
     * Returns an error if either solid handle is invalid.
     */
    solidToSolidDistance(a: number, b: number): Float64Array;
    /**
     * Global maximum distance and witnesses as `[distance, ax, ay, az, bx, by, bz]`.
     *
     * Supports straight-edged planar polyhedra and complete native spheres,
     * including certified affine NURBS planar faces and mixed pairs.
     * All cavity boundaries are qualified; unsupported
     * geometry returns a typed refusal. This query changes no session state.
     * Inputs require valid BReps with closed shells and simple, nested trim loops.
     *
     * # Errors
     * Returns an error for invalid handles/boundaries, unsupported geometry,
     * unresolved arithmetic or exhausted bounded work.
     */
    solidToSolidMaximumDistance(a: number, b: number): Float64Array;
    /**
     * Split a solid into two halves along a plane.
     *
     * Returns `[positive_solid_handle, negative_solid_handle]`. Cuts across
     * curved edges, non-planar faces or a face's holes are built by the exact
     * half-space booleans; the halves are exact either way.
     *
     * # Errors
     *
     * Returns an error if the plane doesn't cross the solid's interior, or
     * if neither the planar trimmer nor the exact booleans can build the
     * halves (for example a cavity shell, or an elliptical section).
     */
    split(solid: number, px: number, py: number, pz: number, nx: number, ny: number, nz: number): Uint32Array;
    /**
     * Split a solid into cells using a first-class sheet body.
     *
     * Returns a compound handle whose solids are in deterministic cell order.
     * The qualified exact subset is currently one cylindrical sheet face.
     *
     * # Errors
     *
     * Returns a typed unsupported error for other sheet configurations and
     * rolls back if intersection, cell validation, or volume conservation
     * fails.
     */
    splitBySheet(solid: number, sheet: number): number;
    /**
     * Whether store-local booleans are on (see `setStoreLocalCuts`).
     */
    storeLocalCutsEnabled(): boolean;
    /**
     * Compute the total surface area of a solid.
     *
     * Analytic curved faces and exact planar boundaries integrate their
     * exact geometry, so the result is deflection-independent on those
     * paths; `deflection` only controls the NURBS-face tessellation and
     * the sampled planar fallback.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or tessellation fails.
     */
    surfaceArea(solid: number, deflection: number): number;
    /**
     * Returns reduced U carrier geometry and a certified bound as a JSON envelope.
     */
    surfaceKnotRemoveU(face: number, knot: number, options_json: string): string;
    /**
     * Returns reduced V carrier geometry and a certified bound as a JSON envelope.
     */
    surfaceKnotRemoveV(face: number, knot: number, options_json: string): string;
    /**
     * Sweep a planar face along a NURBS curve path to create a solid.
     *
     * The path is specified as flat arrays for JS interop:
     * - `path_degree` — polynomial degree of the path curve
     * - `path_knots` — knot vector
     * - `path_control_points` — flat `[x,y,z, ...]` control point coordinates
     * - `path_weights` — per-control-point weights
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid, the NURBS arrays have
     * inconsistent lengths, or the sweep operation fails.
     */
    sweep(face: number, path_degree: number, path_knots: Float64Array, path_control_points: Float64Array, path_weights: Float64Array): number;
    /**
     * Sweep a face along a path defined by a chain of edges.
     *
     * Collects points from the edges, fits an interpolating NURBS curve,
     * then sweeps the profile along that curve.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if fewer than 2 edges or the fit fails.
     */
    sweepAlongEdges(face: number, edge_handles: Uint32Array): number;
    /**
     * Sweep a planar face exactly along a chain of line and circular-arc
     * edges, tangent-continuous except at corners between two straight runs,
     * which are mitred.
     *
     * The profile stays where it is and is carried by the path's rigid
     * motions (a line translates it, an arc turns it about the arc's axis),
     * starting from the chain end nearer the profile's plane. Every face is
     * an exact plane, cylinder, cone, torus or rational NURBS surface;
     * nothing is sampled. A closed chain builds a capless ring.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error for an empty or broken chain, a path edge that is not
     * a line or circular arc, a corner next to an arc, a corner within about
     * 0.1° of turning straight back, a non-planar profile, a profile the
     * motion does not cross transversally (it touches an arc's axis or lies
     * along the path), a run too short for its mitres, or a swept body that
     * could meet itself. The session is left unchanged.
     */
    sweepExact(face: number, edge_handles: Uint32Array): number;
    /**
     * `sweepExact` with options, as a JSON object; every key is optional
     * and an unknown key is refused (an older kernel never ignores an
     * option it cannot build):
     *
     * - `twist`: total turn of the profile about the path, in radians,
     *   right-handed about the direction of travel (default `0`);
     * - `endScale`: scale of the profile at the far end, about the point
     *   where the path crosses it (default `1`);
     * - `orientation`: `"normal"` (default) turns the profile with the path,
     *   `"parallel"` translates it along the path unturned, exactly along
     *   any path curve and through corners;
     * - `corner`: `"mitre"` (default) or `"round"` with `cornerRadius`, the
     *   radius of the arc tangent to both runs that replaces each corner;
     * - `position`: where on the path the profile stands, `"auto"`,
     *   `"intersection"`, `"closestPoint"` or `"closestEndpoint"`; from a
     *   point inside the path the sweep runs both ways. Absent starts from
     *   the path end nearer the profile's plane.
     *
     * Both are linear in the distance travelled, and need a straight path
     * with the profile square to it. With neither set this is `sweepExact`.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * As `sweepExact`; a malformed options object; a non-finite twist or a
     * non-positive end scale; a twist or scale along a path that bends or
     * closes, or with a profile not square to the path; a profile curve the
     * construction cannot carry. The session is left unchanged.
     */
    sweepExactWithOptions(face: number, edge_handles: Uint32Array, options: string): number;
    /**
     * Sweep a face along a path with smooth NURBS side surfaces.
     *
     * Like `sweep()`, but produces a single NURBS surface per edge strip
     * instead of multiple flat quads, giving smooth geometry that
     * tessellates to arbitrary quality.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if the face or path is invalid, or surface fitting fails.
     */
    sweepSmooth(face: number, path_degree: number, path_knots: Float64Array, path_control_points: Float64Array, path_weights: Float64Array): number;
    /**
     * Sweep a closed planar first-class wire profile along an edge path.
     *
     * The input wire remains an independent body. Open and non-planar wire
     * profiles are refused until sheet-result sweep assembly is qualified.
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error if either handle is invalid, the profile is not a
     * qualified wire body, or the sweep operation fails.
     */
    sweepWire(profile: number, path_edge: number): number;
    /**
     * Sweep a face along a NURBS path with advanced options.
     *
     * `contact_mode`: "rmf" (default), "fixed", or "constantNormal:x,y,z"
     * `scale_values`: flat `[t0,s0,t1,s1,...]` pairs for piecewise-linear scale law.
     * The law is evaluated at normalized path progress in `[0,1]`, independently
     * of the NURBS path's native parameter domain.
     * Parameters must be finite and strictly increasing, their adjacent spans
     * finite, and scales finite and positive. Empty pairs select unit scale.
     * Qualified linear tapers use XY straight-edge profiles, including holes,
     * +Z straight paths and fixed contact. Intermediate law breakpoints must
     * coincide with section rings. General initial roll/profile placement
     * remains unqualified.
     * `corner_mode`: "smooth" (default), "miter", or "round:&lt;radius&gt;"
     *   (e.g. `"round:2.5"` — rounding a corner needs a radius).
     * Returns a solid handle.
     */
    sweepWithOptions(profile: number, path_edge: number, contact_mode: string, scale_values: Float64Array, segments: number, corner_mode: string): number;
    /**
     * Tessellate an edge curve into polyline segments.
     *
     * For line edges, returns just start and end points.
     * For NURBS edges, samples at `num_points` along the curve.
     *
     * Returns flattened `[x, y, z, x, y, z, ...]` array.
     */
    tessellateEdge(edge: number, num_points: number): Float64Array;
    /**
     * Tessellate a single face into a triangle mesh.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid or tessellation fails.
     */
    tessellateFace(face: number, deflection: number, angular_tolerance?: number | null): JsMesh;
    /**
     * Tessellate a first-class sheet body into an open triangle mesh.
     *
     * Free boundary edges are expected and remain present in the result.
     */
    tessellateSheet(sheet: number, deflection: number, angular_tolerance?: number | null): JsMesh;
    /**
     * Tessellate all faces of a solid into a single merged triangle mesh.
     *
     * Includes both the outer shell and any inner shells (voids).
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or tessellation fails.
     */
    tessellateSolid(solid: number, deflection: number, angular_tolerance?: number | null): JsMesh;
    /**
     * Tessellate a solid with per-face triangle grouping.
     *
     * Returns a JSON string containing `{ positions, normals, indices, faceOffsets }`.
     * `faceOffsets` is an array where `faceOffsets[i]` is the start index into
     * `indices` for face `i`, and the last element is `indices.length`.
     *
     * Uses the watertight shared-edge-pool tessellation: adjacent faces share
     * identical boundary vertices, so the exported mesh has no T-junctions
     * regardless of how the solid was constructed (booleans included).
     */
    tessellateSolidGrouped(solid: number, deflection: number, angular_tolerance?: number | null): any;
    /**
     * Tessellate a solid with per-face grouping, returned as packed binary
     * buffers ([`JsGroupedMesh`]) instead of a JSON string.
     *
     * Identical geometry to [`tessellate_solid_grouped`](Self::tessellate_solid_grouped),
     * but the mesh crosses the WASM boundary as `Float32Array`/`Uint32Array`
     * bulk copies rather than a (potentially multi-megabyte) JSON string that
     * the caller must `JSON.parse` and re-pack — far cheaper for large meshes.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or tessellation fails.
     */
    tessellateSolidGroupedBinary(solid: number, deflection: number, angular_tolerance?: number | null): JsGroupedMesh;
    /**
     * Face-grouped display mesh for consumers generating their own normals.
     *
     * Positions, indices and face offsets use the full grouped-mesh contract.
     * The returned normals array is empty.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or tessellation fails.
     */
    tessellateSolidGroupedPositions(solid: number, deflection: number, angular_tolerance?: number | null): JsGroupedMesh;
    /**
     * Tessellate a solid and include per-vertex UV coordinates.
     *
     * Returns a JSON string containing `{ positions, normals, indices, uvs }`.
     * `uvs` is a flat array of `[u0, v0, u1, v1, ...]` values, two per vertex.
     * For analytic and NURBS surfaces, these are the parametric (u, v) values.
     * For planar faces, UVs are computed by projection onto the face plane.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or tessellation fails.
     */
    tessellateSolidUV(solid: number, deflection: number, angular_tolerance?: number | null): any;
    /**
     * Thicken a face into a solid by offsetting it by the given distance.
     *
     * Grows the face along its own outward normal (the surface normal,
     * negated on a reversed face) by `thickness`: positive values grow
     * outward, negative inward. A planar face extrudes; a cylinder, cone,
     * sphere or torus face becomes the shell between it and its exact
     * offset.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid, thickness is zero or
     * not finite, or the face has no exact offset (a curved NURBS face, a
     * boundary edge other than a ruling or a circle whose offset is a
     * circle, or an offset that collapses the surface).
     */
    thicken(face: number, thickness: number): number;
    /**
     * Export a solid as a BREP string (STEP format).
     *
     * Returns a STEP-formatted string containing the solid's B-Rep data.
     * Use `fromBREP` to reconstruct the solid from this string.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    toBREP(solid: number): any;
    /**
     * Export a solid as a JSON-encoded BREP representation.
     *
     * Returns a JSON string with vertices, edges (with curve parameters and
     * authoritative trims), and faces (with surface parameters). This is a
     * remus-specific format that preserves all analytic geometry types.
     */
    toBrepJson(solid: number): any;
    /**
     * Transform a solid and return the exact, disclosed-approximate, or
     * refused result as typed data.
     *
     * Additive twin of [`transformSolid`](Self::transform_solid_binding):
     * the same engine, matrix contract (16 row-major values), and
     * validation order, with the legacy method's void return and thrown
     * errors unchanged. On success `value` is the (same) solid handle and
     * `details` carries `quality`, `determinant`, `orientationReversed`,
     * `similarity`, `carrierChanges`, `edgeChanges`, `fittedFaces`, and
     * `controlPoints`. With `exactOnly: true` a fitted-sphere need is
     * rolled back and refused (`quality_refused` /
     * `exact_only_unattainable`), naming the refused faces.
     */
    transformDetailed(solid: number, matrix: Float64Array, exact_only?: boolean | null): SolidOperationDetailedResult;
    /**
     * Apply a 4×4 affine transform to a face (in place).
     *
     * Transforms all vertices, edge curves, and the face surface geometry.
     * The `matrix` must contain exactly 16 values in row-major order.
     *
     * # Errors
     *
     * Returns an error if the face handle is invalid, the matrix doesn't
     * have 16 elements, or the matrix is singular.
     */
    transformFace(face: number, matrix: Float64Array): void;
    /**
     * Apply a 4×4 affine transform to a solid (in place).
     *
     * The `matrix` must contain exactly 16 values in row-major order.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid, the matrix doesn't
     * have 16 elements, or the matrix is singular.
     */
    transformSolid(solid: number, matrix: Float64Array): void;
    /**
     * Apply a 4×4 affine transform to a wire (in place).
     *
     * The `matrix` must contain exactly 16 values in row-major order.
     *
     * # Errors
     *
     * Returns an error if the wire handle is invalid, the matrix doesn't
     * have 16 elements, or the matrix is singular.
     */
    transformWire(wire: number, matrix: Float64Array): void;
    /**
     * Move a solid (in place) by `(dx, dy, dz)`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or an offset is not
     * finite.
     */
    translateSolid(solid: number, dx: number, dy: number, dz: number): void;
    /**
     * Trim one planar sheet by one oriented side of another planar sheet.
     */
    trimSheetBySheet(target: number, tool: number, keep_positive: boolean): number;
    /**
     * Trim a first-class sheet body by a solid and retain one classified side.
     *
     * `keep_inside = true` retains sheet patches inside the solid; `false`
     * retains the outside remainder. Returns a new sheet-body shell handle.
     *
     * # Errors
     *
     * Returns a typed unsupported error for empty, coincident, or empty-result
     * configurations, and rolls back if the retained sheet fails validation.
     */
    trimSheetBySolid(sheet: number, solid: number, keep_inside: boolean): number;
    /**
     * Unify adjacent faces that lie on the same geometric surface.
     *
     * Merges co-surface face fragments (produced by boolean operations)
     * back into single faces, reducing face count and improving topology.
     * Returns the number of faces removed.
     */
    unifyFaces(solid: number): number;
    /**
     * `unifyFaces` that also reports the strict validations it performs.
     *
     * Same merge, acceptance rule and tolerances as `unifyFaces`. Returns a
     * JSON string of `UnifyFacesDetailedResult`: `facesMerged`,
     * `inputErrors` (strict error count before), `resultErrors` (strict
     * error count of the solid the caller now holds) and `reverted`. A
     * caller that would otherwise validate the raw and the unified solid
     * again can read both verdicts here instead.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or topology lookups
     * fail.
     */
    unifyFacesChecked(solid: number): any;
    /**
     * Merge co-surface faces only if the candidate passes strict validation.
     * Returns the number of faces removed, or zero for a declined merge.
     */
    unifyFacesIfStrict(solid: number): number;
    /**
     * Untrim a NURBS face by fitting a new surface to the trimmed region.
     *
     * Returns a new face handle.
     */
    untrimFace(face: number, samples_per_curve: number, interior_samples: number): number;
    /**
     * Validate a first-class sheet body and return every diagnostic.
     *
     * The JSON payload is `{ errorCount, warningCount, issues }`. An open
     * boundary contributes warnings, not errors.
     */
    validateSheetBody(sheet: number): any;
    /**
     * Validate a solid, returning the number of errors found.
     *
     * Returns 0 if the solid is valid.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    validateSolid(solid: number): number;
    /**
     * Validate a solid and return every diagnostic.
     *
     * Returns a JSON string containing
     * `{ errorCount, warningCount, issues: [{ severity, description }] }`
     * (see the `ValidationReportResult` TypeScript type). Diagnostics come
     * from the same operations validator used by [`validate_solid`](Self::validate_solid).
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or validation fails.
     */
    validateSolidDetailed(solid: number): any;
    /**
     * Validate a solid with configurable tolerance scaling and return every
     * diagnostic.
     *
     * `tolerance_scale` has the same meaning as in
     * [`validate_solid_with_options`](Self::validate_solid_with_options).
     * Returns a JSON string containing
     * `{ errorCount, warningCount, issues: [{ severity, description }] }`.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or validation fails.
     */
    validateSolidDetailedWithOptions(solid: number, tolerance_scale: number): any;
    /**
     * Validate a solid with relaxed checks suitable for assembled geometry.
     *
     * Operations like boolean, fillet, and shell produce geometrically
     * correct shapes that may not have fully manifold topology (faces
     * from different operations may not share edges). This validation
     * skips Euler characteristic, boundary edge, non-manifold edge, and
     * shell connectivity checks.
     *
     * Returns 0 if the solid passes all structural checks.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    validateSolidRelaxed(solid: number): number;
    /**
     * Validate a solid with configurable tolerance scaling.
     *
     * `tolerance_scale` multiplies geometric tolerances used for the
     * face-normal and face-area checks. Use `10.0` to reduce false
     * positives on NURBS faces from fillet/shell operations.
     *
     * Returns 0 if the solid is valid.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid.
     */
    validateSolidWithOptions(solid: number, tolerance_scale: number): number;
    /**
     * Compute the volume of a solid.
     *
     * Exact analytic and Gauss-quadrature paths run first, so the result
     * is deflection-independent on those paths; `deflection` only controls
     * the tessellation fallback. A body with a face the per-face routes
     * mis-measure (a quadric wall trimmed by a NURBS curve, such as a
     * countersink cut through a wall) is measured on its closed whole-solid
     * mesh; if that mesh comes out open, the exact Gauss integral is
     * returned instead, never the per-face estimate.
     *
     * # Errors
     *
     * Returns an error if the solid handle is invalid or tessellation fails,
     * and refuses (`solid_volume: unsupported configuration: …`) when such a
     * body's mesh is open and one of its faces is outside the exact
     * integrator as well.
     */
    volume(solid: number, deflection: number): number;
    /**
     * Weld shells and faces into a single solid by sewing.
     *
     * Accepts an array of face handles from potentially different shells.
     * Sews all faces together into a single solid.
     */
    weldShellsAndFaces(face_handles: Uint32Array, tolerance: number): number;
    /**
     * Compute the total arc-length of a wire.
     */
    wireLength(wire: number): number;
    /**
     * Wrap a planar face onto a cone, preserving arc length, as the solid
     * between normal offsets `inner` and `outer` from the cone (negative is
     * inside it).
     *
     * The cone has its apex at `(apex_*)`, axis `(axis_*)` into the cone
     * and remus half-angle `half_angle` (from the radial plane to a
     * generator). The face lies in a plane parallel to the axis and is read
     * in the cone's development: arc length runs along `axis × normal`,
     * length along the generator along the axis, from `(origin_*)` on the
     * axis, whose circle is the profile's zero; angle zero is at
     * `(ref_*)`. Inner and outer faces are exact cones; walls are exact
     * ruled surfaces between certified fits of the wrapped edges.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error for a degenerate cone or offset range, an origin
     * not beyond the apex, a face not parallel to the axis, a profile that
     * reaches the apex or spans a full turn, an offset past an apex, or a
     * profile curve that is not a line, circle, ellipse or non-rational
     * spline. The session is left unchanged.
     */
    wrapProfileOnCone(face: number, apex_x: number, apex_y: number, apex_z: number, axis_x: number, axis_y: number, axis_z: number, ref_x: number, ref_y: number, ref_z: number, origin_x: number, origin_y: number, origin_z: number, half_angle: number, inner: number, outer: number): number;
    /**
     * Wrap a planar face onto a cylinder, preserving arc length, as the
     * solid between `inner` and `outer` radii.
     *
     * The face lies in a plane parallel to the axis through
     * `(origin_*)` along `(axis_*)`; arc length runs along
     * `axis × normal` (the face's own direction across the axis), from
     * `origin`'s foot, and lands round the axis from the angle of
     * `(ref_*)`, measured at `radius`.
     * Inner and outer faces are exact cylinders, walls along or across the
     * axis exact planes; other walls are exact ruled surfaces between
     * certified fits of the wrapped edges.
     *
     * Returns a solid handle (`u32`).
     *
     * # Errors
     *
     * Returns an error for a degenerate frame or radius range, a face not
     * parallel to the axis, a profile spanning a full turn, or a profile
     * curve that is not a line, circle, ellipse or non-rational spline. The
     * session is left unchanged.
     */
    wrapProfileOnCylinder(face: number, origin_x: number, origin_y: number, origin_z: number, axis_x: number, axis_y: number, axis_z: number, ref_x: number, ref_y: number, ref_z: number, radius: number, inner: number, outer: number): number;
}

/**
 * Clears the stored panic message so later reads reflect only new panics.
 */
export function clearLastPanicMessage(): void;

/**
 * Decode and validate a serialized version-1 face-evolution payload.
 *
 * This is intended for persisted or transported payloads. It rejects unknown
 * fields, unsupported versions, incomplete source/result coverage, handles
 * outside the declared domains, duplicate pairs, and contradictory claims.
 *
 * # Errors
 *
 * Returns an error if `json` is malformed or violates the version-1 contract.
 */
export function decodeEvolutionPayload(json: string): FaceEvolutionPayloadV1;

/**
 * Returns a non-sensitive marker when any kernel in this module panicked, or
 * `undefined` if none has occurred.
 *
 * After a panic the kernel object is unusable (every method throws
 * "recursive use of an object"); this free function remains callable and
 * avoids exposing one kernel's diagnostics to another kernel instance.
 */
export function lastPanicMessage(): string | undefined;

/**
 * Route remus's Rust `log::*` calls to JavaScript `console.{log, warn,
 * error}`. Without this every `log::warn!` in the engine is silently
 * dropped under wasm-pack.
 *
 * `level` is one of `"off"`, `"error"`, `"warn"`, `"info"`, `"debug"`,
 * `"trace"` (case-insensitive). Default is `"off"` (no log calls reach
 * the console). Idempotent — call as often as you like to change the
 * filter.
 *
 * Throws a JS Error if `level` is not one of the recognised values so a
 * typo surfaces immediately instead of producing the same observable
 * behaviour as never calling `setLogLevel` at all.
 *
 * Recommended: call once at app start with `"warn"` to surface boolean /
 * validation diagnostics without flooding the console.
 */
export function setLogLevel(level: string): void;
/** @deprecated Renamed to `RemusKernel`; this alias will be removed. */
export declare const BrepKernel: typeof RemusKernel;
/** @deprecated Renamed to `RemusKernel`; this alias will be removed. */
export type BrepKernel = RemusKernel;
