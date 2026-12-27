#!/usr/bin/env node
/**
 * Smoke test for the remus WASM packages: the kernel (`remus-wasm`) and the
 * file-format translators (`remus-wasm-io`). Verifies that both load and
 * that bodies cross between them as exact arena documents.
 *
 * Usage: node scripts/test-wasm-smoke.mjs
 * For a kernel built with --no-simd, set REMUS_TEST_SCALAR_PACKAGE=1.
 */

import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { runSingleEdgeChamferPackaged } from './chamfer-rounded-edge-packaged.mjs';
import { runB6SectionSplitPackaged } from './b6-section-split-packaged.mjs';
import { runCircularPatternPackaged } from './circular-pattern-packaged.mjs';
import { runGridPatternPackaged } from './grid-pattern-packaged.mjs';
import { runRevolveHistoryPackaged } from './revolve-history-packaged.mjs';
import { runPlanarImprintPackaged } from './planar-imprint-packaged.mjs';
import { runProjectCurvePackaged } from './project-curve-packaged.mjs';
import { runCylindricalOcclusionPackaged } from './cylindrical-occlusion-packaged.mjs';
import { runKernelCorrectnessPackaged } from './kernel-correctness-packaged.mjs';
import { runNextKernelCorrectnessPackaged } from './kernel-correctness-next-packaged.mjs';
import { runMaximumDistancePackaged } from './maximum-distance-packaged.mjs';
import { runDraftAnalysisPackaged } from './draft-analysis-packaged.mjs';
import { runFeatureModelPackaged } from './feature-model-packaged.mjs';
import { runWasmParserReferencesPackaged } from './wasm-parser-refs-packaged.mjs';
import { runVariableFilletInputPackaged } from './variable-fillet-input-packaged.mjs';
import { runVariableFilletBoundariesPackaged } from './variable-fillet-boundaries-packaged.mjs';
import { runFaceMoveQualityPackaged } from './face-move-quality-packaged.mjs';
import { runTaperedHollowSweepPackaged } from './tapered-hollow-sweep-packaged.mjs';
import { runOpseqF5Packaged } from './opseq-f5-packaged.mjs';
import { runOpseqF6Packaged } from './opseq-f6-packaged.mjs';
import { runOpseqOffsetWallPackaged } from './opseq-offset-wall-packaged.mjs';
import { runOpseqOffsetRefusalPackaged } from './opseq-offset-refusal-packaged.mjs';
import { runOpseqOffsetCollapsePackaged } from './opseq-offset-collapse-packaged.mjs';
import { runOpseqF10Packaged } from './opseq-f10-packaged.mjs';
import { runSphereCylinderClosedSectionPackaged } from './sphere-cylinder-closed-section-packaged.mjs';
import { runOpseqTorusSphereFusePackaged } from './opseq-torus-sphere-fuse-packaged.mjs';
import { runOpseqSphereTorusIntersectPackaged } from './opseq-sphere-torus-intersect-packaged.mjs';
import { runOpseqF13Packaged } from './opseq-f13-packaged.mjs';
import { runWasmRayTorusPackaged } from './wasm-ray-torus-packaged.mjs';
import { runSecurityResourceRegressions } from './security-resource-packaged.mjs';
import { runBrepImportPackaged } from './brep-import-packaged.mjs';
import { runPackageQueueWitness } from './queue-contracts-packaged.mjs';
import { runPointedConeCutPackaged } from './pointed-cone-cut-packaged.mjs';
import { runTruckNurbsReusePackaged } from './truck-nurbs-reuse-packaged.mjs';
import { runWasmRayNurbsPackaged } from './wasm-ray-nurbs-packaged.mjs';
import { runOpseqF3Packaged } from './opseq-f3-packaged.mjs';
import { runOpseqF17Packaged } from './opseq-f17-packaged.mjs';
import { runOpseqSphereCapPackaged } from './opseq-sphere-cap-packaged.mjs';
import { runOpseqTorusPropertiesPackaged } from './opseq-torus-properties-packaged.mjs';
import { runDocumentCopyPackaged } from './document-copy-packaged.mjs';
import { runBoundedTabRolloverPackaged } from './bounded-tab-rollover-packaged.mjs';
import { runPackagedPreviewWorkContract } from './perf/face-drag-session/packaged_contract.cjs';
import { runLinkedSketchPackaged } from './linked-sketch-packaged.mjs';
import { runRotationalFaceEditsPackaged } from './rotational-face-edits-packaged.mjs';
import { runFusedArithmeticPackaged } from './fused-arithmetic-packaged.cjs';
import { suiteParts } from './packaged-suite-parts.mjs';
import {
  runOpenZcadAnalyticFlangeBooleanRegression,
  runOpenZcadCylindricalFaceResizeRegression,
  runOpenZcadGeckoEditRegression,
  runPartialCylinderResizeRegression,
  runDirectEditHistoryRegression,
  runSurfaceReplacementHistoryRegression,
  runCylindricalRadiusHistoryRegression,
  runBlendResizeHistoryRegression,
  runDraftHistoryRegression,
  runDefeatureHistoryRegression,
  runHealingHistoryRegression,
  runUnifyHistoryRegression,
  runSewingHistoryRegression,
  runInnerWireHistoryRegression,
  runSplitVertexRefusalRegression,
  runWideSphereCapRegression,
  runSphereCylinderWallRegression,
  runOffsetConeSphereRegression,
  runOffsetSphereCylinderRegression,
  runOffsetTorusSphereRegression,
  runTorusNotchRegression,
  runTangencyBandRegression,
  runBooleanScaleRegression,
  runAnisotropicBooleanRegression,
  runZeroAreaMeshExportRegression,
  runFuseRegionsRegression,
} from './openzcad-wasm-consumer-regressions.mjs';

const __dirname = dirname(fileURLToPath(import.meta.url));
const projectRoot = resolve(__dirname, '..');

// Use createRequire to load the CJS node entry from an ESM context.
// The node entry uses CommonJS (exports.X = ...) and is renamed to .cjs
// so Node treats it correctly even with "type": "module" in package.json.
const require = createRequire(import.meta.url);
const {
  RemusKernel,
  OperationCancellationToken,
  decodeEvolutionPayload,
} = require(resolve(projectRoot, 'crates/wasm/pkg/remus_wasm_node.cjs'));
const { RemusIo } = require(resolve(projectRoot, 'crates/wasm-io/pkg/remus_wasm_io_node.cjs'));

// CI splits the suites below across jobs; see packaged-suite-parts.mjs.
const part = suiteParts();

part(() => runFusedArithmeticPackaged(resolve(projectRoot, 'crates/wasm/pkg/remus_wasm_node.cjs')));
part(() => runSecurityResourceRegressions({ RemusKernel, RemusIo }));
part(() => runSingleEdgeChamferPackaged({ RemusKernel }));
part(() => runBrepImportPackaged({ RemusKernel, RemusIo }));
part(() => runPackageQueueWitness({ RemusKernel, RemusIo }));
part(() => runPointedConeCutPackaged({ RemusKernel }));
part(() => runTruckNurbsReusePackaged({ RemusKernel }));
part(() => runWasmRayNurbsPackaged({ RemusKernel }));
part(() => runWasmParserReferencesPackaged({ RemusKernel }));
part(() => runVariableFilletInputPackaged({ RemusKernel }));
part(() => runVariableFilletBoundariesPackaged({ RemusKernel }));
part(() => runFaceMoveQualityPackaged({ RemusKernel }));
part(() => runTaperedHollowSweepPackaged({ RemusKernel }));
part(() => runOpseqF3Packaged({ RemusKernel }));
part(() => runOpseqF17Packaged({ RemusKernel }));
part(() => runOpseqSphereCapPackaged({ RemusKernel }));
part(() => runOpseqTorusPropertiesPackaged({ RemusKernel }));
part(() => runDocumentCopyPackaged({ RemusKernel, RemusIo }));
part(() => runBoundedTabRolloverPackaged({ RemusKernel, decodeEvolutionPayload }));
part(() => runPackagedPreviewWorkContract({
  kernelPackage: resolve(projectRoot, 'crates/wasm/pkg'),
  ioPackage: resolve(projectRoot, 'crates/wasm-io/pkg'),
}));

const DEFLECTION = 0.1;

// The translator module never sees kernel handles: exports take the bytes of
// `serializeSolids`, imports return bytes for `deserializeSolids`.
const io = new RemusIo();
const bodies = (kernel, ...solids) => kernel.serializeSolids(Uint32Array.from(solids));

// Import a translated closed tetrahedron without normals, using an accessor
// subrange and bracket/brace characters in a legal JSON name. Translation
// exposes winding corruption that a tetrahedron at the origin can hide.
{
  const points = [[10, 20, 30], [11, 20, 30], [10, 21, 30], [10, 20, 31]];
  const corners = [0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3];
  const bin = new Uint8Array(156);
  const floats = new DataView(bin.buffer);
  corners.flatMap((index) => points[index]).forEach((value, index) => {
    floats.setFloat32(12 + index * 4, value, true);
  });
  const json = new TextEncoder().encode(JSON.stringify({
    asset: { version: '2.0' },
    meshes: [{ primitives: [{ attributes: { POSITION: 0 } }] }],
    accessors: [{ bufferView: 0, componentType: 5126, count: 12, type: 'VEC3', byteOffset: 12, name: 'points ] }' }],
    bufferViews: [{ buffer: 0, byteLength: bin.length }],
    buffers: [{ byteLength: bin.length }],
  }));
  const jsonLength = Math.ceil(json.length / 4) * 4;
  const glb = new Uint8Array(28 + jsonLength + bin.length);
  const header = new DataView(glb.buffer);
  [0x46546c67, 2, glb.length, jsonLength, 0x4e4f534a].forEach((value, index) => header.setUint32(index * 4, value, true));
  glb.fill(32, 20, 20 + jsonLength);
  glb.set(json, 20);
  header.setUint32(20 + jsonLength, bin.length, true);
  header.setUint32(24 + jsonLength, 0x004e4942, true);
  glb.set(bin, 28 + jsonLength);
  const kernel = new RemusKernel();
  try {
    const solids = kernel.deserializeSolids(io.importGlb(glb));
    assert.equal(solids.length, 1);
    assert.ok(Math.abs(kernel.volume(solids[0], DEFLECTION) - 1 / 6) < 1e-10,
      'GLB import must preserve a translated tetrahedron volume');
  } finally { kernel.free(); }
  console.log('ok - GLB subrange, JSON strings and omitted normals preserve volume');
}

const assertCompleteEvolution = (payload, label) => {
  assert.equal(payload.schemaVersion, 1, `${label}: schema version`);
  const source = new Set(payload.source.faces);
  const result = new Set(payload.result.faces);
  const accountedSources = new Set([
    ...payload.evolution.modified.map((claim) => claim.source),
    ...payload.evolution.deleted,
    ...payload.evolution.unresolvedSources,
  ]);
  const accountedResults = new Set([
    ...payload.evolution.modified.flatMap((claim) => claim.results),
    ...payload.evolution.generated.flatMap((claim) => claim.results),
    ...payload.evolution.unresolvedResults.map((claim) => claim.result),
  ]);
  assert.deepEqual(accountedSources, source, `${label}: source coverage`);
  assert.deepEqual(accountedResults, result, `${label}: result coverage`);
};

// Legacy constraints must be refused before storage, including when circles
// select the GCS conversion path. The same session must remain usable.
{
  const kernel = new RemusKernel();
  try {
    for (const circle of [false, true]) {
      const sketch = kernel.sketchNew();
      const point = kernel.sketchAddPoint(sketch, 0, 0, true);
      if (circle) kernel.sketchAddCircle(sketch, point, 1);
      for (const constraint of [
        { type: 'fixX', point: 9, value: 0 },
        { type: 'distance', p1: 0, p2: 9, value: 1 },
        { type: 'horizontal', p1: 0, p2: 9 },
      ]) {
        assert.throws(() => kernel.sketchAddConstraint(sketch, JSON.stringify(constraint)),
          (error) => !(error instanceof WebAssembly.RuntimeError),
          'invalid point reference must be a regular error, never a WASM trap');
      }
      assert.doesNotThrow(() => kernel.sketchSolve(sketch, 10, 1e-7));
      assert.doesNotThrow(() => kernel.sketchDof(sketch));
    }
  } finally { kernel.free(); }
  console.log('ok - legacy sketch refuses invalid references without trapping');
}

// 1. Kernel creation
const kernel = new RemusKernel();
console.log('ok - RemusKernel created');
assert.equal(typeof kernel.exportStep, 'undefined', 'translators must not ship in the kernel');
assert.equal(typeof kernel.serializeSolids, 'function', 'arena codec must ship in the kernel');
console.log('ok - RemusIo created; kernel module carries the arena codec only');

// Pattern previews need only the chosen solid. Check the shipped JS binding
// against the full unification report on the same unfused face boundaries.
{
  const k = new RemusKernel();
  try {
    const a = k.makeBox(10, 10, 10);
    assert.equal(k.unifyFacesIfStrict(a), 0);
    const b = k.copyAndTransformSolid(a, new Float64Array([
      1, 0, 0, 5, 0, 1, 0, 5, 0, 0, 1, 0, 0, 0, 0, 1,
    ]));
    const merged = k.fuseAll(Uint32Array.of(a, b));
    const [checked] = k.deserializeSolids(k.serializeSolids(Uint32Array.of(merged)));
    const report = JSON.parse(k.unifyFacesChecked(checked));
    assert.equal(report.resultErrors, 0);
    assert.ok(report.facesMerged > 0);
    assert.equal(k.unifyFacesIfStrict(merged), report.facesMerged);
    assert.deepEqual(k.serializeSolids(Uint32Array.of(merged)), k.serializeSolids(Uint32Array.of(checked)));
  } finally {
    k.free();
  }
  console.log('ok - strict face merge matches the checked solid');
}

// M04 exact sweep options: a circle along a straight line, scaled and turned,
// is the exact cone frustum; an unknown option is refused, never ignored.
{
  const k = new RemusKernel();
  try {
    const face = k.makeFaceFromWire(
      k.makeWire(Uint32Array.of(k.makeCircleEdge(0, 0, 0, 1, 0, 0, 2)), true),
    );
    const path = Uint32Array.of(k.makeLineEdge(0, 0, 0, 10, 0, 0));
    const solid = k.sweepExactWithOptions(face, path, JSON.stringify({ twist: 0.5, endScale: 1.5 }));
    const frustum = (Math.PI * 4 * 10 * (1 + 1.5 + 2.25)) / 3;
    const volume = k.volume(solid, DEFLECTION);
    assert.ok(Math.abs(volume - frustum) / frustum < 1e-6, `${volume} vs ${frustum}`);
    assert.throws(
      () => k.sweepExactWithOptions(face, path, JSON.stringify({ posture: 'parallel' })),
      /unknown option/,
    );
  } finally {
    k.free();
  }
  console.log('ok - exact sweep options scale and turn the profile');
}

// Revolve options: a cone sector whose profile stands on the axis keeps one
// vertex per corner there only when the caller asks. `revolve` keeps one per
// ring, as saved projects find its faces by their vertices.
{
  const k = new RemusKernel();
  try {
    const face = k.makePlanarFaceFromWire(k.makeWire(Uint32Array.of(
      k.makeLineEdge(0, 0, 0, 6, 0, 0),
      k.makeLineEdge(6, 0, 0, 0, 0, 8),
      k.makeLineEdge(0, 0, 8, 0, 0, 0),
    ), true));
    const counts = (solid) => [
      k.getSolidFaces(solid).length, k.getSolidEdges(solid).length, k.getSolidVertices(solid).length,
    ];
    const kept = k.revolve(face, 0, 0, 0, 0, 0, 1, 180);
    const shared = k.revolveWithOptions(face, 0, 0, 0, 0, 0, 1, 180, '{"axisCorners":"shared"}');
    assert.deepEqual(counts(kept), [8, 15, 9]);
    assert.deepEqual(counts(shared), [6, 9, 5]);
    for (const solid of [kept, shared]) {
      const half = (Math.PI * 36 * 8) / 6;
      const volume = k.volume(solid, DEFLECTION);
      assert.ok(Math.abs(volume - half) / half < 1e-9, `${volume} vs ${half}`);
    }
    assert.throws(
      () => k.revolveWithOptions(face, 0, 0, 0, 0, 0, 1, 180, '{"axisCorner":"shared"}'),
      /^Error: invalid_argument: .*unknown option/,
    );
    assert.throws(
      () => k.revolveWithOptions(
        face, 0, 0, 0, 0, 0, 1, 180, '{"axisCorners":"unknown","axisCorners":"shared"}',
      ),
      /^Error: invalid_argument: .*given twice/,
    );
  } finally {
    k.free();
  }
  console.log('ok - revolve options choose the corners on the axis');
}

// M04 loft guide: two equal squares whose corner (-1, -1) follows the parabola
// x = -1 + 6u(1 - u), z = 10u. Every slice is the square translated, so the
// exact volume is 2 * 2 * 10 = 40; a guide that misses a section is refused.
{
  const k = new RemusKernel();
  try {
    const square = (z) => k.makePlanarFaceFromWire(
      k.makePolygonWire(new Float64Array([-1, -1, z, 1, -1, z, 1, 1, z, -1, 1, z])),
    );
    const faces = Uint32Array.of(square(0), square(10));
    const guide = {
      degree: 2,
      knots: [0, 0, 0, 1, 1, 1],
      controlPoints: [[-1, -1, 0], [2, -1, 5], [-1, -1, 10]],
    };
    const solid = k.loftWithOptions(faces, JSON.stringify({ ruled: false, guide }));
    assert.equal(k.validateSolid(solid), 0);
    const volume = k.volume(solid, 0.005);
    assert.ok(Math.abs(volume - 40) / 40 < 1e-3, `${volume} vs 40`);
    const misses = { ...guide, controlPoints: [[-1, -1, 0], [2, -1, 5], [0, 0, 10]] };
    assert.throws(
      () => k.loftWithOptions(faces, JSON.stringify({ guide: misses })),
      /does not pass through a corner of section 1/,
    );
  } finally {
    k.free();
  }
  console.log('ok - a loft follows its guide curve exactly');
}

// A concentric sphere leaves the outside band across the torus's v seam.
// This failed in the shipped WASM even on builds where native tests passed.
{
  const k = new RemusKernel();
  try {
    const torus = k.makeTorus(10, 2, 32);
    const ball = k.makeSphere(10, 32);
    const cut = k.cut(torus, ball);
    const common = k.intersect(torus, ball);
    assert.equal(k.validateSolid(cut), 0);
    assert.equal(k.getSolidFaces(cut).length, 3);
    assert.equal(k.classifyPoint(cut, 11, 0, 0, 1e-7), 'inside');
    assert.equal(k.classifyPoint(cut, 9, 0, 0, 1e-7), 'outside');
    const total = k.volume(cut, 0.02) + k.volume(common, 0.02);
    assert.ok(Math.abs(total - 80 * Math.PI ** 2) < 1e-6, `torus partition volume ${total}`);
  } finally {
    k.free();
  }
}

// A full radius-8 sphere fits inside this radius-10 finite cylinder even
// though corners of the sphere's enclosing box do not. Protect the emitted
// artifact's whole-carrier support certificate and the enclosed cavity.
{
  const cavityKernel = new RemusKernel();
  const cylinder = cavityKernel.makeCylinder(10, 20);
  const sphere = cavityKernel.makeSphere(8, 32);
  cavityKernel.transformSolid(sphere, new Float64Array([
    1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 10, 0, 0, 0, 1,
  ]));
  const operandBytes = bodies(cavityKernel, cylinder, sphere);
  const journal = cavityKernel.journalSummary();
  const cavity = cavityKernel.cut(cylinder, sphere);
  const expectedVolume = Math.PI * (10 ** 2 * 20 - 4 * 8 ** 3 / 3);
  const measured = JSON.parse(cavityKernel.massProperties(cavity, 1e-10, 12, 8));
  assert.ok(Math.abs(measured.volume - expectedVolume) < expectedVolume * 1e-8);
  assert.equal(JSON.parse(cavityKernel.validateSolidDetailed(cavity)).errorCount, 0);
  assert.equal(cavityKernel.getSolidFaces(cavity).length, 5);
  for (const [x, y, z, expected] of [
    [0, 0, 10, 'outside'], [9, 0, 10, 'inside'],
    [0, 0, 1, 'inside'], [0, 0, 19, 'inside'], [11, 0, 10, 'outside'],
  ]) {
    assert.equal(cavityKernel.classifyPoint(cavity, x, y, z, 1e-7), expected);
  }
  assert.deepEqual(bodies(cavityKernel, cylinder, sphere), operandBytes);
  assert.equal(cavityKernel.journalSummary(), journal);
  // The routes that keep construction history build the same cavity and leave
  // the operands alone. Only the journaled one adds to the journal, which is
  // part of a body's document.
  const withoutJournal = (...solids) => {
    const document = JSON.parse(new TextDecoder().decode(bodies(cavityKernel, ...solids)));
    delete document.journal;
    return document;
  };
  const [operands, plain] = [withoutJournal(cylinder, sphere), withoutJournal(cavity)];
  for (const op of ['cutWithEntityEvolution', 'cutJournaled']) {
    const { solid } = JSON.parse(cavityKernel[op](cylinder, sphere));
    assert.equal(JSON.parse(cavityKernel.validateSolidDetailed(solid)).errorCount, 0, op);
    assert.equal(cavityKernel.getSolidFaces(solid).length, 5, op);
    const { volume } = JSON.parse(cavityKernel.massProperties(solid, 1e-10, 12, 8));
    assert.ok(Math.abs(volume - expectedVolume) < expectedVolume * 1e-8, `${op}: ${volume}`);
    assert.equal(cavityKernel.classifyPoint(solid, 0, 0, 10, 1e-7), 'outside', op);
    assert.deepEqual(withoutJournal(cylinder, sphere), operands, op);
    assert.deepEqual(withoutJournal(cavity), plain, op);
    const entries = JSON.parse(cavityKernel.journalSummary()).length - JSON.parse(journal).length;
    assert.equal(entries, op === 'cutJournaled' ? 1 : 0, op);
  }
  console.log('ok - complete sphere/cylinder cut preserves cavity, material, operands and journal');
}

// A large shared translation must preserve the spherical cavity, rather
// than merely returning a valid-looking cylinder that contains its centre.
for (const translation of [1e13, -1e13]) {
  const cavityKernel = new RemusKernel();
  const cylinder = cavityKernel.makeCylinder(10, 20);
  const sphere = cavityKernel.makeSphere(8, 32);
  for (const [solid, z] of [[cylinder, translation], [sphere, translation + 10]]) {
    cavityKernel.transformSolid(solid, new Float64Array([
      1, 0, 0, translation, 0, 1, 0, -translation,
      0, 0, 1, z, 0, 0, 0, 1,
    ]));
  }
  const operandBytes = bodies(cavityKernel, cylinder, sphere);
  const journal = cavityKernel.journalSummary();
  const cavity = cavityKernel.cut(cylinder, sphere);
  assert.equal(cavityKernel.getSolidFaces(cavity).length, 5);
  assert.equal(JSON.parse(cavityKernel.validateSolidDetailed(cavity)).errorCount, 0);
  const expected = Math.PI * (2000 - 4 * 512 / 3);
  const measured = JSON.parse(cavityKernel.massProperties(cavity, 1e-3, 8, 5));
  // Existing far-coordinate quadrature has about 2.7e-5 relative rounding
  // error for this true cavity; ordinary-coordinate checks remain at 1e-8.
  assert.ok(Math.abs(measured.volume - expected) < expected * 1e-4);
  for (const [x, z, expectedClass] of [
    [0, 10, 'outside'], [9, 10, 'inside'], [0, 1, 'inside'],
    [0, 19, 'inside'], [11, 10, 'outside'],
  ]) {
    assert.equal(cavityKernel.classifyPoint(cavity, translation + x, -translation, translation + z, 1e-7), expectedClass);
  }
  assert.deepEqual(bodies(cavityKernel, cylinder, sphere), operandBytes);
  assert.equal(cavityKernel.journalSummary(), journal);
}
console.log('ok - far translated sphere/cylinder cuts retain true cavities');

// A ball tangent to the lower cap has no strict enclosure certificate, but
// the established exact Fuse pipeline still returns the complete cylinder.
for (const swapped of [false, true]) {
  for (const batch of [false, true]) {
    const contactKernel = new RemusKernel();
    const cylinder = contactKernel.makeCylinder(10, 20);
    const sphere = contactKernel.makeSphere(8, 32);
    contactKernel.transformSolid(sphere, new Float64Array([
      1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 8, 0, 0, 0, 1,
    ]));
    const operandBytes = bodies(contactKernel, cylinder, sphere);
    const journal = contactKernel.journalSummary();
    const [a, b] = swapped ? [sphere, cylinder] : [cylinder, sphere];
    let union;
    if (batch) {
      const response = JSON.parse(contactKernel.executeBatchV2(JSON.stringify([
        { op: 'fuse', args: { solidA: a, solidB: b } },
      ])));
      assert.equal(typeof response[0].ok, 'number');
      union = response[0].ok;
    } else {
      union = contactKernel.fuse(a, b);
    }
    assert.equal(contactKernel.getSolidFaces(union).length, 3);
    assert.equal(JSON.parse(contactKernel.validateSolidDetailed(union)).errorCount, 0);
    const expected = 2000 * Math.PI;
    const props = JSON.parse(contactKernel.massProperties(union, 1e-10, 12, 8));
    assert.ok(Math.abs(props.volume - expected) < expected * 1e-8);
    for (const [x, z, expectedClass] of [
      [0, 8, 'inside'], [9, 8, 'inside'], [0, 19, 'inside'],
      [0, -1, 'outside'], [11, 8, 'outside'],
    ]) {
      assert.equal(contactKernel.classifyPoint(union, x, 0, z, 1e-7), expectedClass);
    }
    assert.deepEqual(bodies(contactKernel, cylinder, sphere), operandBytes);
    assert.equal(contactKernel.journalSummary(), journal);
  }
}
console.log('ok - axial sphere/cylinder contact preserves direct and batch exact union');

// Stable batch-v2 errors are additive: successful envelopes match v1, while
// v1 keeps its string error and v2 exposes the same text plus code/details.
{
  const input = JSON.stringify([
    { op: 'makeBox', args: { width: 2, height: 3, depth: 4 } },
    { op: 'volume', args: { solid: 0, deflection: 0.1 } },
    { op: 'volume', args: { solid: 99, deflection: 0.1 } },
  ]);
  const legacy = JSON.parse(new RemusKernel().executeBatch(input));
  const v2 = JSON.parse(new RemusKernel().executeBatchV2(input));
  assert.deepEqual(v2.slice(0, 2), legacy.slice(0, 2));
  assert.equal(typeof legacy[2].error, 'string');
  assert.equal(v2[2].error.code, 'invalid_handle');
  assert.equal(v2[2].error.message, legacy[2].error);
  assert.deepEqual(v2[2].error.details, {
    entity: 'solid',
    index: 99,
    operation: 'volume',
    operationIndex: 2,
  });
  console.log('ok - executeBatchV2 stable error envelope');
}

// 2. Make a box
const boxId = kernel.makeBox(10, 20, 30);
assert.equal(typeof boxId, 'number', 'makeBox should return a number handle');
console.log(`ok - makeBox(10, 20, 30) -> handle ${boxId}`);

{
  const k = new RemusKernel();
  const cylinder = k.makeCylinder(1, 2);
  const measured = k.pointToSolidDistance(1, 0, 5, cylinder);
  assert.ok(Math.abs(measured[0] - 3) < 1e-7, `trimmed cylinder: ${measured}`);
  assert.ok(Math.abs(measured[3] - 2) < 1e-7, `closest point: ${measured}`);
  for (const batch of [false, true]) {
    const input = k.makeBox(1, 1, 1);
    const fused = batch
      ? JSON.parse(k.executeBatch(JSON.stringify([{ op: 'fuseAll', args: { solids: [input] } }])))[0].ok
      : k.fuseAll(Uint32Array.of(input));
    assert.equal(typeof fused, 'number');
    k.deleteSolid(input);
    assert.ok(Math.abs(k.volume(fused, DEFLECTION) - 1) < 1e-7);
  }
  k.free();
  console.log('ok - trimmed distance and fuseAll input lifecycle');
}

// JS-controlled work counts must fail before they reach allocation or topology
// construction. This input was previously accepted and created 10,001 edges.
assert.throws(
  () => kernel.makeCircle(1, 10_001),
  /segments must be at most 10000/,
  'makeCircle must reject oversized topology work',
);
assert.equal(typeof kernel.makeCircle(1, 64), 'number');
assert.throws(
  () => kernel.makeSphere(1, 10_001),
  /segments must be at most 10000/,
  'makeSphere must reject oversized topology work',
);
const workCountBatch = JSON.parse(
  kernel.executeBatch(
    JSON.stringify([
      { op: 'makeSphere', args: { radius: 1, segments: 10_001 } },
      { op: 'makeSphere', args: { radius: 1, segments: 64 } },
    ]),
  ),
);
assert.match(workCountBatch[0].error, /segments must be at most 10000/);
assert.equal(typeof workCountBatch[1].ok, 'number');
console.log('ok - oversized WASM work counts fail closed in direct and batch APIs');

// All SSI work budgets are optional additions to the quality-disclosing
// boolean contract. Analytic operands do not enter SSI, so zero budgets must
// preserve the exact result while each malformed positional argument refuses
// before touching the input topology.
{
  const budgetKernel = new RemusKernel();
  const a = budgetKernel.makeBox(2, 2, 2);
  const b = budgetKernel.makeBox(1, 1, 1);
  const bounded = budgetKernel.booleanWithQuality(
    'fuse',
    a,
    b,
    true,
    0,
    0,
    0,
    0,
    0,
    0,
  );
  assert.equal(bounded.quality, 'exact');
  assert.equal(budgetKernel.volume(bounded.solid, DEFLECTION), 8);
  const cancellable = budgetKernel.booleanWithCancellation(
    'fuse',
    a,
    b,
    new OperationCancellationToken(),
    true,
    0,
    0,
    0,
    0,
    0,
    0,
  );
  assert.equal(cancellable.status, 'completed');
  assert.equal(cancellable.result.quality, 'exact');

  const fieldIndexes = new Map([
    ['newton_iterations', 4],
    ['subdivision_depth', 5],
    ['march_steps', 6],
    ['queue_size', 7],
    ['segments', 8],
    ['branches_per_direction', 9],
  ]);
  for (const [field, index] of fieldIndexes) {
    const args = ['fuse', a, b, true];
    args[index] = -1;
    assert.throws(
      () => budgetKernel.booleanWithQuality(...args),
      new RegExp(field),
      `${field} must reject before geometry work`,
    );
    assert.equal(budgetKernel.volume(a, DEFLECTION), 8);
  }
  console.log('ok - direct SSI budget controls are additive and fail closed');
}

// Batch deflection validation must reject every value rejected by the matching
// direct binding. JSON.stringify serializes NaN and Infinity as null, which the
// batch API must reject rather than silently replacing with its default.
{
  const deflectionOperations = [
    {
      name: 'volume',
      direct: (deflection) => kernel.volume(boxId, deflection),
      args: { solid: boxId },
    },
    {
      name: 'surfaceArea',
      direct: (deflection) => kernel.surfaceArea(boxId, deflection),
      args: { solid: boxId },
    },
    {
      name: 'centerOfMass',
      direct: (deflection) => kernel.centerOfMass(boxId, deflection),
      args: { solid: boxId },
    },
    {
      name: 'meshQuality',
      direct: (deflection) => kernel.meshQuality(boxId, deflection),
      args: { solid: boxId },
    },
    {
      name: 'projectEdges',
      direct: (deflection) =>
        kernel.projectEdges(boxId, 0, 0, 0, 0, 0, 1, 1, 0, 0, true, deflection),
      args: {
        solid: boxId,
        originX: 0,
        originY: 0,
        originZ: 0,
        dirX: 0,
        dirY: 0,
        dirZ: 1,
        xAxisX: 1,
        xAxisY: 0,
        xAxisZ: 0,
        hiddenLines: true,
      },
    },
    {
      name: 'projectSilhouettes',
      direct: (deflection) =>
        kernel.projectSilhouettes(boxId, 0, 0, 0, 0, 0, 1, 1, 0, 0, true, deflection),
      args: {
        solid: boxId,
        originX: 0,
        originY: 0,
        originZ: 0,
        dirX: 0,
        dirY: 0,
        dirZ: 1,
        xAxisX: 1,
        xAxisY: 0,
        xAxisZ: 0,
        hiddenLines: true,
      },
    },
  ];

  for (const deflection of [NaN, Infinity, 0, -0.1]) {
    for (const operation of deflectionOperations) {
      assert.throws(
        () => operation.direct(deflection),
        undefined,
        `${operation.name} direct binding must reject deflection ${deflection}`,
      );
      const [batchResult] = JSON.parse(
        kernel.executeBatch(
          JSON.stringify([
            {
              op: operation.name,
              args: { ...operation.args, deflection },
            },
          ]),
        ),
      );
      assert.equal(
        typeof batchResult.error,
        'string',
        `${operation.name} batch binding must reject deflection ${deflection}`,
      );
    }
  }
  console.log('ok - direct/batch deflection validation parity');
}

// 3. Volume check
const vol = kernel.volume(boxId, DEFLECTION);
assert.ok(Math.abs(vol - 6000) < 1e-6, `volume=${vol}, expected ~6000`);
console.log(`ok - volume = ${vol}`);

const planarPairs = JSON.parse(kernel.getOpposingPlanarFacePairs(boxId));
assert.deepEqual(
  planarPairs.map((pair) => pair.distance).sort((a, b) => a - b),
  [10, 20, 30],
);
const widthPair = planarPairs.find((pair) => pair.distance === 10);
assert.ok(widthPair, 'expected a 10-unit box face pair');
assert.equal(widthPair.overlapArea, 600);
const movedBox = kernel.moveFaces(boxId, new Uint32Array([widthPair.faceA]), 2);
assert.ok(Math.abs(kernel.volume(movedBox, DEFLECTION) - 7200) < 1e-6);
const [batchPairs] = JSON.parse(
  kernel.executeBatch(
    JSON.stringify([{ op: 'getOpposingPlanarFacePairs', args: { solid: boxId } }]),
  ),
);
assert.equal(batchPairs.ok.length, 3);
console.log('ok - opposing planar pairs and moveFaces direct edit');

// Direct body-edit transaction coverage. The native moveFaces/extrude
// implementations own rollback; the WASM bindings must not add another full
// topology snapshot around them. Exercise a refused edit, then prove the
// source and its checkpoint remain usable. The
// successful paths also prove exact volume and source-handle preservation.
{
  const editKernel = new RemusKernel();
  const source = editKernel.makeBox(10, 10, 10);
  const sourceFace = Array.from(editKernel.getSolidFaces(source)).find((face) => {
    if (editKernel.getSurfaceType(face) !== 'plane') return false;
    const normal = editKernel.getFaceNormal(face);
    return Math.abs(normal[2] - 1) < 1e-6;
  });
  assert.ok(sourceFace !== undefined, 'body-edit transaction fixture needs a +Z face');
  const checkpoint = editKernel.checkpoint();
  const sourceVolume = editKernel.volume(source, DEFLECTION);
  const sourceBytes = editKernel.serializeSolids(Uint32Array.of(source));
  const assertSourceUnchanged = (label) => {
    assert.deepEqual(
      Array.from(editKernel.serializeSolids(Uint32Array.of(source))),
      Array.from(sourceBytes),
      `${label}: source arena document changed`,
    );
  };

  // This distance collapses the source body. The direct WASM call must
  // preserve the source regardless of which native guard refuses the move.
  assert.throws(
    () => editKernel.moveFaces(source, new Uint32Array([sourceFace]), -10),
    'a collapsing move must fail without changing the source',
  );
  assert.ok(Math.abs(editKernel.volume(source, DEFLECTION) - sourceVolume) < 1e-6);
  assertSourceUnchanged('failed move');
  assert.equal(editKernel.checkpointCount(), 1);
  editKernel.restore(checkpoint);
  assert.ok(Math.abs(editKernel.volume(source, DEFLECTION) - sourceVolume) < 1e-6);
  assertSourceUnchanged('checkpoint restore');

  const moved = editKernel.moveFaces(source, new Uint32Array([sourceFace]), 2);
  assert.ok(Math.abs(editKernel.volume(moved, DEFLECTION) - 1200) < 1e-6);
  assert.ok(Math.abs(editKernel.volume(source, DEFLECTION) - sourceVolume) < 1e-6);
  assertSourceUnchanged('successful move');

  const extruded = editKernel.extrude(sourceFace, 0, 0, 1, 5);
  assert.ok(Math.abs(editKernel.volume(extruded, DEFLECTION) - 500) < 1e-6);
  assert.ok(Math.abs(editKernel.volume(source, DEFLECTION) - sourceVolume) < 1e-6);
  assertSourceUnchanged('successful extrude');

  // Keep the direct extrude error contract covered as well. This invalid
  // distance is rejected before geometry work, while the native transaction
  // remains the owner of every later extrusion rollback.
  assert.throws(() => editKernel.extrude(sourceFace, 0, 0, 1, 0));
  assertSourceUnchanged('failed extrude input');

  editKernel.restore(checkpoint);
  assert.ok(Math.abs(editKernel.volume(source, DEFLECTION) - sourceVolume) < 1e-6);
  assertSourceUnchanged('final checkpoint restore');
  assert.throws(() => editKernel.volume(moved, DEFLECTION));
  assert.throws(() => editKernel.volume(extruded, DEFLECTION));
  editKernel.free();
  console.log('ok - direct body-edit rollback, checkpoint, exact volume, and source preservation');
}

// Detailed validation must preserve every operations-layer diagnostic while
// leaving the existing numeric validator unchanged.
const validation = JSON.parse(kernel.validateSolidDetailed(boxId));
assert.equal(validation.errorCount, kernel.validateSolid(boxId));
assert.equal(
  validation.issues.length,
  validation.errorCount + validation.warningCount,
  'detailed validation should return every counted issue',
);
for (const issue of validation.issues) {
  assert.ok(
    issue.severity === 'error' || issue.severity === 'warning',
    `unexpected validation severity ${issue.severity}`,
  );
  assert.equal(typeof issue.description, 'string');
}
const validationWithOptions = JSON.parse(kernel.validateSolidDetailedWithOptions(boxId, 10));
assert.equal(validationWithOptions.errorCount, kernel.validateSolidWithOptions(boxId, 10));
console.log(
  `ok - detailed validation: ${validation.errorCount} errors, ` +
    `${validation.warningCount} warnings`,
);

// 4. Tessellation
const mesh = kernel.tessellateSolid(boxId, DEFLECTION);
assert.ok(mesh.positions.length > 0, 'mesh should have positions');
assert.ok(mesh.indices.length > 0, 'mesh should have indices');
assert.equal(mesh.positions.length % 3, 0, 'positions should be a multiple of 3');
assert.equal(mesh.indices.length % 3, 0, 'indices should be a multiple of 3');
console.log(
  `ok - tessellation: ${mesh.positions.length / 3} verts, ${mesh.indices.length / 3} tris`,
);

// A concave repeated-notch silhouette must be covered exactly once. The old
// planar fallback used a vertex-0 fan, which produced a closed-looking mesh
// whose triangles overlapped the notches and rendered as large visual spikes.
{
  const comb = [
    [87.5, -4], [2.5, -4], [2.5, 6], [4, 6], [4, 27.5], [7, 27.5],
    [7, 6], [15, 6], [15, 27.5], [18, 27.5], [18, 6], [26, 6],
    [26, 27.5], [29, 27.5], [29, 6], [37, 6], [37, 27.5], [40, 27.5],
    [40, 6], [48, 6], [48, 27.5], [51, 27.5], [51, 6], [59, 6],
    [59, 27.5], [62, 27.5], [62, 6], [70, 6], [70, 27.5], [76, 27.5],
    [76, 6], [81, 6], [81, 27.5], [84, 27.5], [84, 17], [87.5, 17],
  ];
  const face = kernel.makePolygon(Float64Array.from(comb.flatMap(([x, y]) => [x, y, 0])));
  const combMesh = kernel.tessellateFace(face, DEFLECTION);
  try {
    let unsignedArea = 0;
    let winding = 0;
    for (let index = 0; index < combMesh.indices.length; index += 3) {
      const [a, b, c] = Array.from(combMesh.indices.slice(index, index + 3), (vertex) => [
        combMesh.positions[vertex * 3],
        combMesh.positions[vertex * 3 + 1],
      ]);
      const signedArea = ((b[0] - a[0]) * (c[1] - a[1]) -
        (b[1] - a[1]) * (c[0] - a[0])) / 2;
      assert.notEqual(signedArea, 0, 'comb tessellation must not contain degenerate triangles');
      if (winding === 0) winding = Math.sign(signedArea);
      assert.equal(Math.sign(signedArea), winding, 'comb triangles must have consistent winding');
      unsignedArea += Math.abs(signedArea);
    }
    assert.equal(combMesh.indices.length, (comb.length - 2) * 3);
    assert.ok(Math.abs(unsignedArea - 1469) < 1e-9, `comb mesh area=${unsignedArea}`);
  } finally {
    combMesh.free();
  }
  console.log('ok - concave planar comb tessellates without overlap');
}

// 5. Mass properties
const props = JSON.parse(kernel.massProperties(boxId));
assert.ok(
  Math.abs(props.volume - 6000) < 1e-6,
  `massProperties.volume=${props.volume}, expected ~6000`,
);
// 10x20x30 box about its CoM: Ixx = m/12 * (20^2 + 30^2) = 650000.
assert.ok(Math.abs(props.inertia[0] - 650000) < 1e-3, `Ixx=${props.inertia[0]}, expected ~650000`);
assert.equal(props.principalAxes.length, 9, 'principalAxes should have 9 entries');
console.log(`ok - massProperties: volume=${props.volume}, Ixx=${props.inertia[0]}`);

// 6. Mesh quality
const quality = JSON.parse(kernel.meshQuality(boxId, DEFLECTION));
assert.ok(quality.triangleCount > 0, 'box mesh should contain triangles');
assert.equal(quality.boundaryEdges, 0, 'box mesh should have no boundary edges');
assert.equal(quality.isWatertight, true, 'box mesh should be watertight');
console.log(`ok - meshQuality: watertight, euler=${quality.eulerCharacteristic}`);

// 7. STL export through the translator module
{
  const stl = io.exportStl(bodies(kernel, boxId), DEFLECTION);
  assert.ok(stl.length > 0, 'STL export should not be empty');
  console.log(`ok - STL export: ${stl.length} bytes`);
}

// 8. PLY round trip through the translator module
{
  const ply = io.exportPly(bodies(kernel, boxId), DEFLECTION);
  const [reimported] = kernel.deserializeSolids(io.importPly(ply));
  const vol2 = kernel.volume(reimported, DEFLECTION);
  assert.ok(Math.abs(vol2 - 6000) < 60, `PLY round-trip volume=${vol2}`);
  console.log(`ok - PLY round trip: volume=${vol2}`);
}

// Successful STEP imports expose bounded, edge-local healing without changing
// the legacy handles-only import contract.
{
  const reportKernel = new RemusKernel();
  const step = readFileSync(
    resolve(projectRoot, 'crates/io/tests/data/shapr_untrimmed_nurbs_domain.step'),
  );
  const imported = io.importStepWithReport(step);
  const report = JSON.parse(imported.report);
  assert.equal(report.solidCount, 1);
  assert.equal(reportKernel.deserializeSolids(imported.solids).length, 1);
  assert.equal(report.diagnostics.length, 2);
  for (const diagnostic of report.diagnostics) {
    assert.equal(diagnostic.code, 'step_untrimmed_nurbs_domain_recovered');
    assert.equal(diagnostic.category, 'tolerance_violation');
    assert.ok(diagnostic.details.edgeCurveEntity > 0);
    // These off-carrier vertices project near, not exactly onto, 0.1/0.9.
    // Independently evaluate the fixture's cubic Bezier in XY (the two
    // diagnosed edges differ only in constant Z), and verify the reported
    // residual against the actual source vertices. Nominal parameters alone
    // do not certify the recovered trim after endpoint projection.
    const endpointResidual = (t, point) => {
      assert.ok(Number.isFinite(t) && t > 0 && t < 1);
      const u = 1 - t;
      const x = 6 * u * u * t + 3 * u * t * t + 3 * t * t * t;
      const y = -3 * u * u * t + 6 * u * t * t + 3 * t * t * t;
      return Math.hypot(x - point[0], y - point[1]);
    };
    const measuredResidual = Math.max(
      endpointResidual(diagnostic.details.startParameter, [0.5160005, -0.1860005]),
      endpointResidual(diagnostic.details.endParameter, [2.4839995, 2.6460005]),
    );
    assert.ok(
      Math.abs(measuredResidual - diagnostic.details.endpointResidualMm) < 1e-12,
      'reported recovery residual must match the source curve and vertices',
    );
    assert.ok(diagnostic.details.endpointResidualMm > 1e-7);
    assert.ok(diagnostic.details.endpointResidualMm <= 1e-6);
    assert.equal(
      diagnostic.details.storedEdgeToleranceMm,
      diagnostic.details.endpointResidualMm,
    );
    assert.ok(Math.abs(diagnostic.details.recoveryToleranceCapMm - 1e-6) < 1e-18);
  }
  console.log('ok - STEP bounded-healing report');
}

// 9. Direct face editing: push/pull a planar face.
{
  const block = kernel.makeBox(10, 10, 10);
  const faces = Array.from(kernel.getSolidFaces(block));
  let topFace = null;
  for (const f of faces) {
    if (kernel.getSurfaceType(f) !== 'plane') continue;
    const n = kernel.getFaceNormal(f);
    if (Math.abs(n[2] - 1) < 1e-6) {
      topFace = f;
      break;
    }
  }
  assert.ok(topFace !== null, 'expected a +Z planar face on the box');
  const pulled = kernel.pushPullFace(block, topFace, 5);
  const pulledVol = kernel.volume(pulled, DEFLECTION);
  assert.ok(Math.abs(pulledVol - 1500) < 1, `pushPullFace volume=${pulledVol}, expected ~1500`);
  console.log(`ok - pushPullFace(+5) -> volume ${pulledVol}`);
}

// 10. Direct face editing: resize a cylindrical bore.
{
  const block = kernel.makeBox(40, 40, 10);
  const drill = kernel.copyAndTransformSolid(
    kernel.makeCylinder(3, 10),
    [1, 0, 0, 20, 0, 1, 0, 20, 0, 0, 1, 0, 0, 0, 0, 1],
  );
  const drilled = kernel.cut(block, drill);
  const bore = Array.from(kernel.getSolidFaces(drilled)).find(
    (f) => kernel.getSurfaceType(f) === 'cylinder',
  );
  assert.ok(bore !== undefined, 'expected a cylindrical bore face');
  const widened = kernel.resizeCylindricalFace(drilled, bore, 5);
  const widenedVol = kernel.volume(widened, DEFLECTION);
  const expected = 40 * 40 * 10 - Math.PI * 25 * 10;
  assert.ok(
    Math.abs(widenedVol - expected) < 5,
    `resizeCylindricalFace volume=${widenedVol}, expected ~${expected}`,
  );
  console.log(`ok - resizeCylindricalFace(5) -> volume ${widenedVol}`);

  const step = io.exportStep(bodies(kernel, widened));
  assert.ok(step.length > 0, 'STEP export of the resized bore should not be empty');
  console.log(`ok - resized bore STEP export: ${step.length} bytes`);

  // The O4.7 twin runs the same engine: an exact envelope with the same
  // volume, and refusals as typed data with the input left as it was.
  const detailed = kernel.resizeCylindricalFaceDetailed(drilled, bore, 5);
  assert.equal(detailed.status, 'ok', JSON.stringify(detailed));
  assert.equal(detailed.details.quality, 'exact');
  assert.ok(Math.abs(kernel.volume(detailed.value, DEFLECTION) - widenedVol) < 1e-9);
  console.log('ok - resizeCylindricalFaceDetailed(5): exact, legacy volume');

  // Sphere-rimmed walls (the OpenZCAD r 73.5 sphere with an r 6 boss or
  // blind bore) resize both ways, matching a body built at the new radius.
  const translate = (x, y, z) => [1, 0, 0, x, 0, 1, 0, y, 0, 0, 1, z, 0, 0, 0, 1];
  const sphereBody = (combine, radius) => {
    const sphere = kernel.copyAndTransformSolid(kernel.makeSphere(73.5, 16), translate(25.5, -1.5, 0));
    const cylinder = kernel.copyAndTransformSolid(
      kernel.makeCylinder(radius, 64.1),
      translate(35.5, 3.5, 58),
    );
    const body = combine(sphere, cylinder);
    const wall = Array.from(kernel.getSolidFaces(body)).find(
      (f) => kernel.getSurfaceType(f) === 'cylinder',
    );
    return { body, wall };
  };
  for (const [label, combine] of [
    ['boss', (s, c) => kernel.fuse(s, c)],
    ['blind bore', (s, c) => kernel.cut(s, c)],
  ]) {
    for (const radius of [5, 7]) {
      const { body, wall } = sphereBody(combine, 6);
      const faces = Array.from(kernel.getSolidFaces(body));
      const resized = kernel.resizeCylindricalFaceDetailed(body, wall, radius);
      assert.equal(resized.status, 'ok', `${label} r${radius}: ${JSON.stringify(resized)}`);
      assert.equal(resized.details.quality, 'exact');
      assert.deepEqual(Array.from(kernel.getSolidFaces(body)), faces, `${label}: input changed`);
      const direct = sphereBody(combine, radius).body;
      const got = kernel.volume(resized.value, 0.002);
      const want = kernel.volume(direct, 0.002);
      assert.ok(Math.abs(got - want) <= 2e-5 * want, `${label} r${radius}: ${got} vs ${want}`);
      const legacy = kernel.resizeCylindricalFace(body, wall, radius);
      assert.ok(Math.abs(kernel.volume(legacy, 0.002) - got) < 1e-6, `${label}: legacy parity`);
      console.log(`ok - resizeCylindricalFaceDetailed ${label} r${radius}: volume ${got}`);
    }
  }

  // The boss with an r 2 seam fillet (a sampled NURBS band): the resize
  // refuses as a quality decision without permission and, with
  // allowApproximate, rebuilds the band at the source quality, disclosed.
  {
    const { body, wall: sharpWall } = sphereBody((s, c) => kernel.fuse(s, c), 6);
    const faces = Array.from(kernel.getSolidFaces(body));
    const sphereEdges = new Set(
      faces
        .filter((f) => kernel.getSurfaceType(f) === 'sphere')
        .flatMap((f) => Array.from(kernel.getFaceEdges(f))),
    );
    const seam = Array.from(kernel.getFaceEdges(sharpWall)).filter((e) => sphereEdges.has(e));
    assert.ok(seam.length > 0, 'boss/sphere seam edges');
    const filleted = kernel.fillet(body, seam, 2);
    const wall = Array.from(kernel.getSolidFaces(filleted)).find(
      (f) => kernel.getSurfaceType(f) === 'cylinder',
    );
    const refused = kernel.resizeCylindricalFaceDetailed(filleted, wall, 7);
    assert.equal(refused.status, 'error', JSON.stringify(refused));
    assert.equal(refused.category, 'quality_refused');
    assert.equal(refused.details.reason, 'approximate_reblend_not_permitted');
    const resized = kernel.resizeCylindricalFaceDetailed(filleted, wall, 7, true);
    assert.equal(resized.status, 'ok', JSON.stringify(resized));
    assert.equal(resized.details.quality, 'approximate');
    assert.equal(resized.details.approximateFaces.length, 1);
    assert.ok(Math.abs(resized.details.reblend.radius - 2) < 1e-6, JSON.stringify(resized.details));
    const sharp = kernel.volume(sphereBody((s, c) => kernel.fuse(s, c), 7).body, 0.002);
    const fill = kernel.volume(resized.value, 0.002) - sharp;
    assert.ok(fill > 0 && fill < 150, `reblended band fill ${fill}`);
    assert.deepEqual(Array.from(kernel.getSolidFaces(body)), faces, 'reblend: input changed');
    console.log(`ok - resizeCylindricalFaceDetailed reblended seam fillet: band fill ${fill}`);
  }

  // A partial inward wall (a plate corner notched by a cylinder) keeps its
  // typed refusal as data, with the input left as it was.
  {
    const notched = kernel.cut(kernel.makeBox(40, 40, 10), kernel.makeCylinder(10, 10));
    const wall = Array.from(kernel.getSolidFaces(notched)).find(
      (f) => kernel.getSurfaceType(f) === 'cylinder',
    );
    const faces = Array.from(kernel.getSolidFaces(notched));
    const refused = kernel.resizeCylindricalFaceDetailed(notched, wall, 12);
    assert.equal(refused.status, 'error', JSON.stringify(refused));
    assert.equal(refused.value, null);
    assert.equal(refused.code, 'unsupported_move_face');
    assert.equal(refused.category, 'unsupported');
    assert.equal(refused.details.reason, 'partial_reversed_wall');
    assert.equal(refused.details.surfaceType, 'cylinder');
    assert.equal(refused.details.neighborSurfaceType, undefined);
    assert.deepEqual(Array.from(kernel.getSolidFaces(notched)), faces, 'notch: input changed');
    assert.throws(() => kernel.resizeCylindricalFace(notched, wall, 12), /move-face does not support/);
    console.log('ok - resizeCylindricalFaceDetailed notch: typed partial_reversed_wall refusal');
  }
}

// 11. Analytic preservation through an OpenZCAD-shaped flange boolean.
part(() => runOpenZcadAnalyticFlangeBooleanRegression({ RemusKernel }));

// 12. Versioned fillet/chamfer evolution contract on the shipped package.
//
// Run the ordinary and evolution entry points in fresh kernels so their arena
// allocation is identical, then compare serialized B-Reps byte-for-byte. This
// pins the requirement that provenance does not change exact geometry,
// topology post-processing, tolerances, or engine selection.
for (const operation of ['fillet', 'chamfer']) {
  const plainKernel = new RemusKernel();
  const plainSource = plainKernel.makeBox(10, 10, 10);
  const plainEdge = plainKernel.getSolidEdges(plainSource)[0];
  const plainResult = plainKernel[operation](plainSource, Uint32Array.of(plainEdge), 1);

  const evolutionKernel = new RemusKernel();
  const evolutionSource = evolutionKernel.makeBox(10, 10, 10);
  const evolutionEdge = evolutionKernel.getSolidEdges(evolutionSource)[0];
  const method = `${operation}WithEvolution`;
  const payload = evolutionKernel[method](evolutionSource, Uint32Array.of(evolutionEdge), 1);

  assert.equal(typeof payload, 'object', `${method} must return a typed object`);
  assert.equal(payload.source.solid, evolutionSource, `${method}: source solid`);
  assert.equal(payload.result.solid >= 0, true, `${method}: result solid`);
  assert.equal(payload.evolution.provenance, 'construction', `${method}: box provenance`);
  assert.equal(payload.evolution.unresolvedSources.length, 0, `${method}: sources`);
  assert.equal(payload.evolution.unresolvedResults.length, 0, `${method}: results`);
  assert.ok(payload.evolution.generated.length > 0, `${method}: generated face`);
  assertCompleteEvolution(payload, method);

  const decoded = decodeEvolutionPayload(JSON.stringify(payload));
  assert.deepEqual(decoded, payload, `${method}: decoder round trip`);
  assert.deepEqual(
    evolutionKernel.serializeSolid(payload.result.solid),
    plainKernel.serializeSolid(plainResult),
    `${method}: evolution path changed the exact serialized B-Rep`,
  );

  const generatedFaces = new Set(payload.evolution.generated.flatMap((claim) => claim.results));
  const generatedSurfaceTypes = [...generatedFaces].map((face) =>
    evolutionKernel.getSurfaceType(face),
  );
  if (operation === 'fillet') {
    assert.ok(
      generatedSurfaceTypes.includes('cylinder'),
      `${method}: generated blend face must remain analytic`,
    );
  } else {
    assert.ok(
      generatedSurfaceTypes.every((surface) => surface === 'plane'),
      `${method}: generated bevel faces must remain planar`,
    );
  }

  const quality = JSON.parse(evolutionKernel.meshQuality(payload.result.solid, DEFLECTION));
  assert.equal(quality.isWatertight, true, `${method}: watertight mesh`);
  assert.ok(
    evolutionKernel.volume(payload.result.solid, DEFLECTION) > 0,
    `${method}: positive volume`,
  );
  const step = io.exportStep(bodies(evolutionKernel, payload.result.solid));
  assert.ok(step.length > 0, `${method}: STEP export`);
  console.log(`ok - ${method}: typed, complete, exact-geometry parity`);
}

// Offset face, edge and vertex identity is construction-derived and reaches
// both public WASM routes as a real journal evolution entry, never a barrier
// (B18). Every result entity is attributed or typed unresolved.
{
  const directKernel = new RemusKernel();
  const source = directKernel.makeBox(2, 2, 2);
  const direct = JSON.parse(directKernel.offsetJournaled(source, 0.5));
  assert.ok(Math.abs(directKernel.volume(direct.solid, DEFLECTION) - 27) < 1e-9);
  const directEntry = JSON.parse(directKernel.journalSummary()).at(-1);
  assert.deepEqual(
    {
      kind: directEntry.kind,
      type: directEntry.type,
      origin: directEntry.detail.origin,
      events: directEntry.detail.events,
    },
    { kind: 'offset', type: 'evolution', origin: 'construction', events: 6 + 12 + 8 },
  );
  assert.equal(direct.evolution.completeness.resolved, true);
  assert.deepEqual(
    [direct.evolution.faces.length, direct.evolution.edges.length, direct.evolution.vertices.length],
    [6, 12, 8],
  );

  const batchKernel = new RemusKernel();
  const batch = JSON.parse(
    batchKernel.executeBatch(
      JSON.stringify([
        { op: 'makeBox', args: { width: 2, height: 2, depth: 2 } },
        { op: 'offsetJournaled', args: { solid: 0, distance: 0.5 } },
        { op: 'journalSummary', args: {} },
      ]),
    ),
  );
  assert.deepEqual(batch[1].ok, direct);
  assert.equal(batch[2].ok.at(-1).kind, 'offset');
  assert.equal(batch[2].ok.at(-1).type, 'evolution');
  assert.equal(batch[2].ok.at(-1).detail.events, 6 + 12 + 8);

  // A torus's two seams share one incidence: typed unresolved, never guessed,
  // and identical through the direct binding and executeBatchV2.
  const torusKernel = new RemusKernel();
  const torus = torusKernel.makeTorus(3, 1, 16);
  const seams = Array.from(torusKernel.getSolidEdges(torus));
  const torusDirect = JSON.parse(torusKernel.offsetJournaled(torus, 0.3));
  assert.equal(torusDirect.evolution.completeness.accounted, true);
  assert.equal(torusDirect.evolution.completeness.resolved, false);
  assert.equal(torusDirect.evolution.edges.length, 2);
  for (const edge of torusDirect.evolution.edges) {
    assert.equal(edge.event, 'unresolved');
    assert.equal(edge.reason, 'ambiguous_incidence');
    assert.deepEqual(edge.candidates, seams);
  }
  const torusBatch = JSON.parse(
    new RemusKernel().executeBatchV2(
      JSON.stringify([
        { op: 'makeTorus', args: { majorRadius: 3, minorRadius: 1, segments: 16 } },
        { op: 'offsetJournaled', args: { solid: 0, distance: 0.3 } },
      ]),
    ),
  );
  assert.deepEqual(torusBatch[1].ok, torusDirect);
  console.log('ok - offsetJournaled direct/batch face, edge and vertex evolution');
}

// O4.7 boolean twins: fuseDetailed, cutDetailed and intersectDetailed
// return the typed envelope (never throw on a refusal), carry the same
// code as the legacy op's executeBatchV2 error, and roll a refusal back.
// There is deliberately no same-named batch op: the batch contract is the
// legacy op, and the witnesses below pin direct/batch code parity through
// it (the Rust contract tests pin the same equality natively).
{
  const k = new RemusKernel();
  const a = k.makeBox(2, 2, 2);
  const b = k.makeBox(1, 1, 1);
  for (const [label, call, legacyOp, expectedVolume] of [
    ['fuseDetailed', (kk, x, y) => kk.fuseDetailed(x, y), 'fuse', 8],
    ['cutDetailed', (kk, x, y) => kk.cutDetailed(x, y), 'cut', 7],
    ['intersectDetailed', (kk, x, y) => kk.intersectDetailed(x, y), 'intersect', 1],
  ]) {
    const result = call(k, a, b);
    assert.equal(result.status, 'ok', `${label}: ${JSON.stringify(result)}`);
    assert.equal(result.code, null);
    assert.equal(result.category, null);
    assert.deepEqual(result.details, {});
    assert.ok(Math.abs(k.volume(result.value, DEFLECTION) - expectedVolume) < 1e-9);

    const batchKernel = new RemusKernel();
    const batch = JSON.parse(
      batchKernel.executeBatchV2(
        JSON.stringify([
          { op: 'makeBox', args: { width: 2, height: 2, depth: 2 } },
          { op: 'makeBox', args: { width: 1, height: 1, depth: 1 } },
          { op: legacyOp, args: { solidA: 0, solidB: 1 } },
          { op: 'volume', args: { solid: 2, deflection: DEFLECTION } },
        ]),
      ),
    );
    assert.ok(typeof batch[2].ok === 'number', `${label} batch: ${JSON.stringify(batch)}`);
    assert.ok(Math.abs(batch[3].ok - expectedVolume) < 1e-9);
    console.log(`ok - ${label}: exact, disclosed, direct/batch parity`);
  }

  const before = k.volume(a, DEFLECTION);
  for (const [label, legacyOp] of [
    ['fuseDetailed', 'fuse'],
    ['cutDetailed', 'cut'],
    ['intersectDetailed', 'intersect'],
  ]) {
    const refused =
      label === 'fuseDetailed'
        ? k.fuseDetailed(a, 0xffffffff)
        : label === 'cutDetailed'
          ? k.cutDetailed(0xffffffff, b)
          : k.intersectDetailed(a, 0xffffffff);
    assert.equal(refused.status, 'error');
    assert.equal(refused.code, 'invalid_handle');
    assert.equal(refused.category, 'invalid_input');
    assert.equal(refused.value, null);
    assert.ok(typeof refused.details.message === 'string');

    const batch = JSON.parse(
      k.executeBatchV2(
        JSON.stringify([
          {
            op: legacyOp,
            args:
              label === 'cutDetailed'
                ? { solidA: 0xffffffff, solidB: b }
                : { solidA: a, solidB: 0xffffffff },
          },
        ]),
      ),
    );
    const batchCode = batch[0].error.details.kernelCode ?? batch[0].error.code;
    assert.equal(refused.code, batchCode, `${label}: direct/batch code parity`);
    assert.equal(refused.category, batch[0].error.category);
  }
  assert.ok(Math.abs(k.volume(a, DEFLECTION) - before) < 1e-9);

  const selfCut = k.cutDetailed(a, a);
  assert.equal(selfCut.status, 'error');
  assert.equal(selfCut.value, null);
  assert.ok(Math.abs(k.volume(a, DEFLECTION) - before) < 1e-9);
  console.log('ok - boolean twins: typed refusals with rollback');
}

// O4.7 modifier twins: each returns the typed envelope (never throws on a
// refusal), discloses quality, matches the `executeBatchV2` op of the same
// name exactly, and rolls a refusal back.
{
  const twin = (label, direct, batchOp, check) => {
    const directKernel = new RemusKernel();
    const box = directKernel.makeBox(10, 10, 10);
    const edge = directKernel.getSolidEdges(box)[0];
    const face = directKernel.getSolidFaces(box)[0];
    const result = direct(directKernel, box, edge, face);
    assert.equal(result.status, 'ok', `${label}: ${JSON.stringify(result)}`);
    assert.equal(result.code, null);
    assert.equal(result.category, null);
    assert.equal(result.details.quality, 'exact', `${label}: exact analytic input`);
    check(directKernel, result);

    const batchKernel = new RemusKernel();
    const batch = JSON.parse(
      batchKernel.executeBatchV2(
        JSON.stringify([
          { op: 'makeBox', args: { width: 10, height: 10, depth: 10 } },
          { op: batchOp, args: { solid: box, ...batchArgsFor(batchOp, edge, face) } },
        ]),
      ),
    );
    assert.deepEqual(batch[1].ok, result, `${label}: direct/executeBatchV2 parity`);
    console.log(`ok - ${label}: exact, disclosed, direct/batch parity`);
  };
  const batchArgsFor = (op, edge, face) =>
    ({
      filletDetailed: { edges: [edge], radius: 1 },
      chamferDetailed: { edges: [edge], distance: 1 },
      shellDetailed: { thickness: 1, faces: [face] },
      offsetDetailed: { distance: 1 },
      filletV2Detailed: { edges: [edge], radius: 1 },
      chamferV2Detailed: { edges: [edge], d1: 1, d2: 2 },
      chamferDistanceAngleDetailed: { edges: [edge], distance: 1, angle: 0.5 },
    })[op];

  twin(
    'filletDetailed',
    (k, box, edge) => k.filletDetailed(box, Uint32Array.of(edge), 1),
    'filletDetailed',
    (k, r) => {
      assert.equal(r.details.engine, 'rollingBall');
      const expected = 1000 - (1 - Math.PI / 4) * 10;
      assert.ok(Math.abs(k.volume(r.value, DEFLECTION) - expected) < 1e-6);
    },
  );
  twin(
    'chamferDetailed',
    (k, box, edge) => k.chamferDetailed(box, Uint32Array.of(edge), 1),
    'chamferDetailed',
    (k, r) => {
      assert.equal(r.details.engine, 'planarBevel');
      assert.ok(Math.abs(k.volume(r.value, DEFLECTION) - 995) < 1e-6);
    },
  );
  twin(
    'shellDetailed',
    (k, box, _edge, face) => k.shellDetailed(box, 1, Uint32Array.of(face)),
    'shellDetailed',
    (k, r) => assert.ok(Math.abs(k.volume(r.value, DEFLECTION) - (1000 - 8 * 8 * 9)) < 1e-6),
  );
  twin(
    'offsetDetailed',
    (k, box) => k.offsetDetailed(box, 1),
    'offsetDetailed',
    (k, r) => assert.ok(Math.abs(k.volume(r.value, DEFLECTION) - 1728) < 1e-6),
  );

  twin(
    'filletV2Detailed',
    (k, box, edge) => k.filletV2Detailed(box, Uint32Array.of(edge), 1),
    'filletV2Detailed',
    (k, r) => {
      assert.equal(r.details.engine, 'rollingBall');
      const expected = 1000 - (1 - Math.PI / 4) * 10;
      assert.ok(Math.abs(k.volume(r.value, DEFLECTION) - expected) < 1e-6);
    },
  );
  twin(
    'chamferV2Detailed',
    (k, box, edge) => k.chamferV2Detailed(box, Uint32Array.of(edge), 1, 2),
    'chamferV2Detailed',
    (k, r) => {
      assert.equal(r.details.engine, 'planarBevel');
      assert.ok(Math.abs(k.volume(r.value, DEFLECTION) - 990) < 1e-6);
    },
  );
  twin(
    'chamferDistanceAngleDetailed',
    (k, box, edge) => k.chamferDistanceAngleDetailed(box, Uint32Array.of(edge), 1, 0.5),
    'chamferDistanceAngleDetailed',
    (k, r) => {
      assert.equal(r.details.engine, 'planarBevel');
      const expected = 1000 - 0.5 * Math.tan(0.5) * 10;
      assert.ok(Math.abs(k.volume(r.value, DEFLECTION) - expected) < 1e-6);
    },
  );

  // The variable engine's wall on a box edge is its exact rolling ball (a
  // straight spine between two planes): reported exact, accepted under
  // exactOnly, and the same through the batch op.
  {
    const k = new RemusKernel();
    const box = k.makeBox(10, 10, 10);
    const edge = k.getSolidEdges(box)[0];
    const spec = [{ edge, law: 'constant', start: 1, end: 1 }];
    const before = k.volume(box, DEFLECTION);
    const exactOnly = k.filletVariableDetailed(box, JSON.stringify(spec), true);
    assert.equal(exactOnly.status, 'ok', JSON.stringify(exactOnly));
    assert.equal(exactOnly.details.quality, 'exact');
    assert.equal(exactOnly.details.engine, undefined);
    assert.ok(!exactOnly.details.approximateFaces?.length, JSON.stringify(exactOnly.details));
    const exact = 1000 - (1 - Math.PI / 4) * 10;
    assert.ok(Math.abs(JSON.parse(k.massProperties(exactOnly.value)).volume - exact) < 1e-6);
    assert.ok(Math.abs(k.volume(box, DEFLECTION) - before) < 1e-9);
    const malformed = k.filletVariableDetailed(box, '{not json', false);
    assert.equal(malformed.status, 'error');
    assert.equal(malformed.code, 'invalid_argument');
    assert.equal(malformed.details.operation, 'filletVariable');

    const disclosedKernel = new RemusKernel();
    const disclosedBox = disclosedKernel.makeBox(10, 10, 10);
    const disclosed = disclosedKernel.filletVariableDetailed(disclosedBox, JSON.stringify(spec));
    assert.equal(disclosed.status, 'ok', JSON.stringify(disclosed));
    assert.equal(disclosed.details.quality, 'exact');

    const batchKernel = new RemusKernel();
    const batch = JSON.parse(
      batchKernel.executeBatchV2(
        JSON.stringify([
          { op: 'makeBox', args: { width: 10, height: 10, depth: 10 } },
          { op: 'filletVariableDetailed', args: { solid: box, specs: spec, exactOnly: true } },
        ]),
      ),
    );
    assert.deepEqual(batch[1].ok, exactOnly);
    console.log('ok - filletVariableDetailed: exact rolling-ball wall, exact-only acceptance, batch parity');
  }

  // Refusals are data with the kernel code, and leave the model untouched.
  const refusalKernel = new RemusKernel();
  const box = refusalKernel.makeBox(10, 10, 10);
  const edge = refusalKernel.getSolidEdges(box)[0];
  const before = refusalKernel.volume(box, DEFLECTION);
  const badRadius = refusalKernel.filletDetailed(box, Uint32Array.of(edge), 0);
  assert.equal(badRadius.status, 'error');
  assert.equal(badRadius.code, 'invalid_argument');
  assert.equal(badRadius.category, 'invalid_input');
  assert.equal(badRadius.value, null);
  assert.equal(badRadius.details.operation, 'fillet');
  const converted = JSON.parse(
    refusalKernel.executeBatchV2(JSON.stringify([{ op: 'convertToBspline', args: { solid: box } }])),
  );
  assert.ok(converted[0].ok, `convertToBspline: ${JSON.stringify(converted)}`);
  const exactOnly = refusalKernel.offsetDetailed(box, 1, true);
  assert.equal(exactOnly.status, 'error');
  assert.equal(exactOnly.code, 'exact_only_unattainable');
  assert.equal(exactOnly.category, 'quality_refused');
  assert.equal(exactOnly.details.sampledFaces.length, 6);
  assert.ok(Math.abs(refusalKernel.volume(box, DEFLECTION) - before) < 1e-6);
  console.log('ok - modifier twins: typed refusals with rollback');
}

// O4.7 construction twins: extrudeDetailed and revolveDetailed are
// exact-only additive twins with direct/batch parity, pinned volumes, and
// rollback on refusal. The revolve cases also pin the degrees-to-radians
// conversion (180 degrees succeeds with exactly half the full volume; 0
// and above-360 degrees refuse).
{
  const k = new RemusKernel();
  const face = k.makeRectangle(2, 3);
  const extruded = k.extrudeDetailed(face, 0, 0, 1, 5);
  assert.equal(extruded.status, 'ok');
  assert.equal(extruded.details.quality, 'exact');
  assert.ok(Math.abs(k.volume(extruded.value, DEFLECTION) - 30) < 1e-6);

  const batchKernel = new RemusKernel();
  assert.equal(batchKernel.makeRectangle(2, 3), face);
  const batch = JSON.parse(
    batchKernel.executeBatchV2(
      JSON.stringify([
        { op: 'extrudeDetailed', args: { face, dx: 0, dy: 0, dz: 1, distance: 5 } },
      ]),
    ),
  );
  assert.deepEqual(batch[0].ok, extruded);
  const malformed = JSON.parse(batchKernel.executeBatchV2(JSON.stringify([
    { op: 'extrudeDetailed', args: { face, dx: 'oops' } },
  ])));
  assert.equal(malformed[0].error.code, 'invalid_argument');
  assert.equal(malformed[0].ok, undefined);
  const legacyBatchKernel = new RemusKernel();
  assert.equal(legacyBatchKernel.makeRectangle(2, 3), face);
  const legacyBatch = JSON.parse(
    legacyBatchKernel.executeBatch(
      JSON.stringify([
        { op: 'extrudeDetailed', args: { face, dx: 0, dy: 0, dz: 1, distance: 5 } },
      ]),
    ),
  );
  assert.deepEqual(legacyBatch[0].ok, extruded);

  const legacyKernel = new RemusKernel();
  assert.equal(legacyKernel.makeRectangle(2, 3), face);
  const legacy = JSON.parse(
    legacyKernel.executeBatchV2(
      JSON.stringify([{ op: 'extrude', args: { face, dx: 0, dy: 0, dz: 1, distance: 5 } }]),
    ),
  );
  assert.equal(legacy[0].ok, extruded.value);

  const badDistance = k.extrudeDetailed(face, 0, 0, 1, 0);
  assert.equal(badDistance.status, 'error');
  assert.equal(badDistance.code, 'invalid_argument');
  assert.equal(badDistance.value, null);
  const stale = k.extrudeDetailed(0xffffffff, 0, 0, 1, 1);
  assert.equal(stale.status, 'error');
  assert.equal(stale.code, 'invalid_handle');
  assert.ok(Math.abs(k.volume(extruded.value, DEFLECTION) - 30) < 1e-6);
  const again = k.extrudeDetailed(face, 0, 0, 1, 1);
  assert.equal(again.status, 'ok');
  assert.ok(Math.abs(k.volume(again.value, DEFLECTION) - 6) < 1e-6);
  console.log('ok - extrudeDetailed: exact, disclosed, direct/batch parity, refusals with rollback');
}

{
  const rect = [0, 0, 0, 2, 0, 0, 2, 5, 0, 0, 5, 0];
  const full = Math.PI * 2 * 2 * 5;
  const k = new RemusKernel();
  const face = k.makePolygon(Float64Array.from(rect));
  const revolved = k.revolveDetailed(face, 0, 0, 0, 0, 1, 0, 360);
  assert.equal(revolved.status, 'ok');
  assert.equal(revolved.details.quality, 'exact');
  assert.ok(Math.abs(k.volume(revolved.value, DEFLECTION) - full) / full < 1e-6);

  const batchKernel = new RemusKernel();
  assert.equal(batchKernel.makePolygon(Float64Array.from(rect)), face);
  const batch = JSON.parse(
    batchKernel.executeBatchV2(
      JSON.stringify([
        {
          op: 'revolveDetailed',
          args: { face, originX: 0, originY: 0, originZ: 0, axisX: 0, axisY: 1, axisZ: 0, angle: 360 },
        },
      ]),
    ),
  );
  assert.deepEqual(batch[0].ok, revolved);
  const malformed = JSON.parse(batchKernel.executeBatchV2(JSON.stringify([
    { op: 'revolveDetailed', args: { face, angle: 360, axisX: 'oops' } },
  ])));
  assert.equal(malformed[0].error.code, 'invalid_argument');
  assert.equal(malformed[0].ok, undefined);

  // 180 degrees is exactly half the full cylinder: the native operation
  // received pi radians, not 180 radians.
  const half = k.revolveDetailed(face, 0, 0, 0, 0, 1, 0, 180);
  assert.equal(half.status, 'ok');
  assert.ok(Math.abs(k.volume(half.value, 1e-4) - full * 0.5) / full < 1e-3);

  const zero = k.revolveDetailed(face, 0, 0, 0, 0, 1, 0, 0);
  assert.equal(zero.status, 'error');
  assert.equal(zero.code, 'invalid_argument');
  assert.equal(zero.value, null);
  assert.ok(Math.abs(k.volume(revolved.value, DEFLECTION) - full) / full < 1e-6);
  console.log('ok - revolveDetailed: exact, disclosed, direct/batch parity, degrees pinned');
}

{
  const k = new RemusKernel();
  const edge = k.makeNurbsEdge(
    0, 0, 0, 0, 0, 0, 2,
    Float64Array.from([0, 0, 0, 1, 2, 3, 4, 4, 4]),
    Float64Array.from([0, 0, 0, 2, 0, 0, 3, 1, 0, 2, 3, 0, 0, 2, 0, 0, 0, 0]),
    Float64Array.from([1, 1, 1, 1, 1, 1]),
  );
  const face = k.makePlanarFaceFromWire(k.makeWire(Uint32Array.of(edge), true));
  const extrude = k.extrudeDetailed(face, 0, 0, 1, 2);
  assert.equal(extrude.code, 'exact_only_unattainable');
  assert.equal(extrude.category, 'quality_refused');
  const batch = JSON.parse(k.executeBatchV2(JSON.stringify([
    { op: 'extrudeDetailed', args: { face, dz: 1, distance: 2 } },
    { op: 'revolveDetailed', args: { face, axisY: 1, angle: 360 } },
  ])));
  assert.equal(batch[0].ok.code, 'exact_only_unattainable');
  assert.equal(batch[1].ok.code, 'exact_only_unattainable');
  console.log('ok - construction twins refuse closed spline chord approximation');
}

{
  const k = new RemusKernel();
  const spline = k.makeNurbsEdge(
    2, 0, 0, 2, 2, 0, 2,
    Float64Array.from([0, 0, 0, 1, 1, 1]),
    Float64Array.from([2, 0, 0, 3, 1, 0, 2, 2, 0]),
    Float64Array.from([1, 1, 1]),
  );
  const edges = Uint32Array.from([
    spline,
    k.makeLineEdge(2, 2, 0, 0, 2, 0),
    k.makeLineEdge(0, 2, 0, 0, 0, 0),
    k.makeLineEdge(0, 0, 0, 2, 0, 0),
  ]);
  const face = k.makePlanarFaceFromWire(k.makeWire(edges, true));
  const direct = k.revolveDetailed(face, 0, 0, 0, 0, 1, 0, 360);
  assert.equal(direct.code, 'exact_only_unattainable');
  const batch = JSON.parse(k.executeBatchV2(JSON.stringify([
    { op: 'revolveDetailed', args: { face, axisY: 1, angle: 360 } },
  ])));
  assert.equal(batch[0].ok.code, direct.code);
  console.log('ok - revolveDetailed refuses open spline chord approximation');
}

{
  const k = new RemusKernel();
  const arc = k.makeCircleArc3d(10, 0, -3, 10, 0, 3, 10, 0, 0, 0, -1, 0);
  const diameter = k.makeLineEdge(10, 0, 3, 10, 0, -3);
  const face = k.makePlanarFaceFromWire(k.makeWire(Uint32Array.of(arc, diameter), true));
  const full = k.revolveDetailed(face, 0, 0, 0, 0, 0, 1, 360);
  assert.equal(full.status, 'ok');
  assert.equal(full.details.quality, 'exact');
  const partial = k.revolveDetailed(face, 0, 0, 0, 0, 0, 1, 180);
  assert.equal(partial.code, 'exact_only_unattainable');
  console.log('ok - revolveDetailed admits analytic full-turn arc and refuses chorded partial');
}

{
  const k = new RemusKernel();
  const circle = k.makeCircleEdge(10, 0, 0, 0, 0, 1, 1);
  const face = k.makePlanarFaceFromWire(k.makeWire(Uint32Array.of(circle), true));
  const direct = k.revolveDetailed(face, 0, 0, 10, 0, 1, 0, 360);
  assert.equal(direct.code, 'exact_only_unattainable');
  const batch = JSON.parse(k.executeBatchV2(JSON.stringify([
    { op: 'revolveDetailed', args: { face, originZ: 10, axisY: 1, angle: 360 } },
  ])));
  assert.deepEqual(batch[0].ok, direct);
  console.log('ok - revolveDetailed refuses offset-axis circle as non-toroidal');
}

// A stored/transported payload is untrusted input: malformed versions,
// incomplete coverage and contradictory result claims must fail closed.
{
  const source = kernel.makeBox(10, 10, 10);
  const edge = kernel.getSolidEdges(source)[0];
  const payload = kernel.filletWithEvolution(source, Uint32Array.of(edge), 1);

  const badVersion = structuredClone(payload);
  badVersion.schemaVersion = 2;
  assert.throws(
    () => decodeEvolutionPayload(JSON.stringify(badVersion)),
    /unsupported face evolution schema version/,
  );

  const contradictory = structuredClone(payload);
  contradictory.evolution.generated[0].results = [contradictory.evolution.modified[0].results[0]];
  assert.throws(
    () => decodeEvolutionPayload(JSON.stringify(contradictory)),
    /contradictory claims/,
  );

  const failureKernel = new RemusKernel();
  const failureSource = failureKernel.makeBox(10, 10, 10);
  const failureEdge = failureKernel.getSolidEdges(failureSource)[0];
  const before = failureKernel.volume(failureSource, DEFLECTION);
  assert.throws(
    () => failureKernel.filletWithEvolution(failureSource, Uint32Array.of(failureEdge), 0),
    /radius|fillet|blend/i,
  );
  assert.ok(
    Math.abs(failureKernel.volume(failureSource, DEFLECTION) - before) < 1e-9,
    'failed evolution fillet must leave the input unchanged',
  );
  console.log('ok - evolution decoder and degenerate-operation rejection');
}

// Explicit blend-group removal is atomic through both shipped entry points.
{
  const results = [];
  for (const batch of [false, true]) {
    const groupKernel = new RemusKernel();
    try {
      const source = groupKernel.makeBox(10, 10, 10);
      const edge = groupKernel.getSolidEdges(source)[0];
      const rounded = groupKernel.filletWithEvolution(source, Uint32Array.of(edge), 1);
      const solid = rounded.result.solid;
      const seed = rounded.evolution.generated[0].results[0];
      const before = groupKernel.journalSummary();
      assert.throws(() => groupKernel.removeBlendsJournaled(solid, new Uint32Array()), /seed/i);
      assert.equal(groupKernel.journalSummary(), before);
      const result = batch
        ? JSON.parse(groupKernel.executeBatchV2(JSON.stringify([
          { op: 'removeBlendsJournaled', args: { solid, seeds: [seed, seed] } },
        ])))[0].ok
        : JSON.parse(groupKernel.removeBlendsJournaled(solid, Uint32Array.of(seed, seed)));
      assert.ok(result && Number.isInteger(result.solid));
      assert.ok(Math.abs(groupKernel.volume(result.solid, DEFLECTION) - 1000) < 1e-6);
      assert.equal(groupKernel.getSolidFaces(result.solid).length, 6);
      assert.equal(JSON.parse(groupKernel.validateSolidDetailed(result.solid)).errorCount, 0);
      results.push(result);
    } finally {
      groupKernel.free();
    }
  }
  assert.deepEqual(results[0], results[1]);
  console.log('ok - atomic blend-group direct/batch removal and rollback');
}

// 13. Generic periodic STEP bounds must import as an exact analytic band, and
// an ambiguous band must fail transactionally through the shipped JS binding.
{
  const stepPath = resolve(
    projectRoot,
    'crates/io/tests/data/mambo_b12_period_winding_torus.step',
  );
  const step = readFileSync(stepPath);
  const periodicKernel = new RemusKernel();
  const imported = Array.from(periodicKernel.deserializeSolids(io.importStep(step)));
  assert.equal(imported.length, 1, 'MAMBO B12 STEP must contain one solid');
  const solid = imported[0];
  const exactVolume = 1.25 * Math.PI ** 2;
  assert.ok(Math.abs(periodicKernel.volume(solid, 0.01) - exactVolume) < 1e-9);
  const quality = JSON.parse(periodicKernel.meshQuality(solid, 0.01));
  assert.equal(quality.boundaryEdges, 0);
  assert.equal(quality.nonManifoldEdges, 0);
  assert.equal(quality.isWatertight, true);

  const roundTrip = io.exportStep(bodies(periodicKernel, solid));
  const roundKernel = new RemusKernel();
  const [roundSolid] = Array.from(roundKernel.deserializeSolids(io.importStep(roundTrip)));
  assert.ok(Math.abs(roundKernel.volume(roundSolid, 0.01) - exactVolume) < 1e-9);

  const source = step.toString('utf8');
  const malformed = source.replace(
    "#46=ADVANCED_FACE('',(#50,#51),#52,.T.);",
    "#46=ADVANCED_FACE('',(#50,#50),#52,.T.);",
  );
  assert.notEqual(malformed, source, 'periodic refusal fixture rewrite must apply');
  assert.throws(
    () => io.importStep(Buffer.from(malformed)),
    /the two circles must wind the same periodic axis in opposite directions/,
  );
  console.log('ok - periodic STEP band import, round trip, and typed refusal');
}

// 14. CAx-IF STEP validation properties through the translator module.
{
  const sourceKernel = new RemusKernel();
  const sourceSolid = sourceKernel.makeBox(2, 3, 4);
  const stepBytes = io.exportStepWithOptions(
    bodies(sourceKernel, sourceSolid),
    JSON.stringify({ validationProperties: true }),
  );
  const step = Buffer.from(stepBytes).toString('utf8');
  assert.match(
    step,
    /CAx-IF Rec\.Pracs\.---Geometric and Assembly Validation Properties---4\.6---2023-04-21/,
  );

  const directKernel = new RemusKernel();
  const validated = io.importStepWithValidation(stepBytes, undefined, undefined, undefined);
  const direct = JSON.parse(validated.report);
  assert.equal(direct.solidCount, 1);
  assert.equal(directKernel.deserializeSolids(validated.solids).length, 1);
  assert.equal(direct.diagnostics.length, 0);
  assert.equal(direct.validation.length, 1);
  assert.equal(direct.validation[0].diagnostics.length, 0);
  assert.ok(Math.abs(direct.validation[0].declared.volume - 24) < 1e-9);
  assert.ok(Math.abs(direct.validation[0].recomputed.surfaceArea - 52) < 1e-9);

  const volumeMarker = "'volume measure', VOLUME_MEASURE(";
  const firstVolume = step.indexOf(volumeMarker);
  const geometryVolume = step.indexOf(volumeMarker, firstVolume + volumeMarker.length);
  assert.ok(geometryVolume >= 0, 'geometry-level volume property');
  const volumeStart = geometryVolume + volumeMarker.length;
  const volumeEnd = step.indexOf(')', volumeStart);
  const deviating = `${step.slice(0, volumeStart)}2.4144E1${step.slice(volumeEnd)}`;
  const deviation = JSON.parse(
    io.importStepWithValidation(Buffer.from(deviating), undefined, undefined, undefined).report,
  );
  assert.equal(
    deviation.validation[0].diagnostics[0].code,
    'step_validation_volume_deviation',
  );
  assert.equal(deviation.validation[0].diagnostics[0].category, 'tolerance_violation');

  const areaMarker = "'surface area measure', AREA_MEASURE(";
  const firstArea = step.indexOf(areaMarker);
  const geometryArea = step.indexOf(areaMarker, firstArea + areaMarker.length);
  assert.ok(geometryArea >= 0, 'geometry-level area property');
  const malformed = `${step.slice(0, geometryArea)}'surface area measure', VOLUME_MEASURE(${step.slice(geometryArea + areaMarker.length)}`;
  assert.throws(
    () =>
      io.importStepWithValidation(Buffer.from(malformed), undefined, undefined, undefined),
    /step_validation_invalid_measure/,
  );

  // The kernel module no longer registers the translator batch ops.
  const batch = JSON.parse(
    new RemusKernel().executeBatchV2(
      JSON.stringify([
        { op: 'makeBox', args: { width: 1, height: 2, depth: 3 } },
        { op: 'importStepWithValidation', args: { data: malformed } },
        { op: 'volume', args: { solid: 0, deflection: 0.01 } },
      ]),
    ),
  );
  assert.equal(batch[1].error.code, 'unknown_operation');
  assert.ok(Math.abs(batch[2].ok - 6) < 1e-9);
  console.log('ok - CAx-IF STEP validation properties: translator direct, diagnostics, refusal');
}

// 15. The real Shapr3D hammer-holder contract from the connected-blend work.
// Its radius-3 regions border imported NURBS support geometry, so a nontrivial
// resize is an exact refusal today. The public direct/batch query must agree,
// and the refusal must not silently damage the imported body.
{
  const hammerKernel = new RemusKernel();
  const step = readFileSync(
    resolve(projectRoot, 'crates/io/tests/data/shapr3d_hammer_holder.step'),
  );
  const imported = Array.from(hammerKernel.deserializeSolids(io.importStep(step)));
  assert.equal(imported.length, 1, 'hammer holder STEP must contain one solid');
  const solid = imported[0];
  const faces = Array.from(hammerKernel.getSolidFaces(solid));
  const params = new Map(
    faces.map((face) => [face, JSON.parse(hammerKernel.getAnalyticSurfaceParams(face))]),
  );
  const radiusThreeCylinders = faces.filter((face) => {
    const surface = params.get(face);
    return surface.type === 'cylinder' && Math.abs(surface.radius - 3) < 1e-9;
  });
  assert.equal(radiusThreeCylinders.length, 32);
  assert.equal(faces.filter((face) => params.get(face).type === 'torus').length, 14);

  const seed = radiusThreeCylinders[0];
  assert.throws(
    () => hammerKernel.getBlendRegion(solid, seed),
    /blend band touches a freeform face/,
  );

  const [batchRegion] = JSON.parse(
    hammerKernel.executeBatch(
      JSON.stringify([{ op: 'getBlendRegion', args: { solid, face: seed } }]),
    ),
  );
  assert.match(batchRegion.error, /blend band touches a freeform face/);

  const beforeCounts = Array.from(hammerKernel.getEntityCounts(solid));
  assert.deepEqual(beforeCounts, [160, 386, 238]);
  assert.throws(() => hammerKernel.resizeBlend(solid, seed, 3, 2), /band-touches-freeform/);

  assert.deepEqual(Array.from(hammerKernel.getEntityCounts(solid)), beforeCounts);
  // Same pin as HAMMER_HOLDER_VOLUME in crates/io/tests/resize_blend_step.rs:
  // the volume is read off the body's qualified face integrals, not its mesh;
  // retain the 0.01 tolerance.
  assert.ok(Math.abs(hammerKernel.volume(solid, 0.01) - 50_245.219_468_635_71) <= 0.01);
  const strict = JSON.parse(hammerKernel.validateSolidDetailed(solid));
  assert.equal(strict.errorCount, 0, 'refused edit must preserve strict topology');
  assert.equal(strict.warningCount, 0, 'refused edit must preserve warning-free topology');
  const quality = JSON.parse(hammerKernel.meshQuality(solid, 0.1));
  assert.equal(quality.boundaryEdges, 0);
  assert.equal(quality.nonManifoldEdges, 0);
  assert.equal(quality.isWatertight, true);
  assert.deepEqual(
    faces.map((face) => params.get(face).type).sort(),
    Array.from(hammerKernel.getSolidFaces(solid))
      .map((face) => JSON.parse(hammerKernel.getAnalyticSurfaceParams(face)).type)
      .sort(),
    'refused edit must preserve the face census',
  );
  console.log('ok - real Shapr3D connected-blend refusal is exact and transactional');
}

// The opening experiment's first cut and intersection preserve mounting-hole
// rims, planar winding and complementary NURBS lettering branches. The full
// 46 -> 50 mm reconstruction remains a separate acceptance gate.
{
  const kernel = new RemusKernel();
  const step = readFileSync(resolve(projectRoot, 'crates/io/tests/data/shapr3d_hammer_holder.step'));
  const [source] = Array.from(kernel.deserializeSolids(io.importStep(step)));
  const sourceBytes = kernel.serializeSolids(new Uint32Array([source]));
  const mask = kernel.makeBox(29, 53, 70);
  kernel.transformSolid(mask, new Float64Array([1, 0, 0, -18, 0, 1, 0, -10, 0, 0, 1, 0, 0, 0, 0, 1]));
  const result = kernel.booleanWithQuality('cut', source, mask, true);
  assert.equal(result.quality, 'exact');
  assert.deepEqual(kernel.serializeSolids(new Uint32Array([source])), sourceBytes);
  const assertCut = (solid) => {
    const strict = JSON.parse(kernel.validateSolidDetailed(solid));
    assert.equal(strict.errorCount, 0);
    const quality = JSON.parse(kernel.meshQuality(solid, 0.05, 0.1));
    assert.equal(quality.boundaryEdges, 0);
    assert.equal(quality.nonManifoldEdges, 0);
    assert.equal(quality.isWatertight, true);
    const bores = Array.from(kernel.getSolidFaces(solid))
      .map((face) => JSON.parse(kernel.getAnalyticSurfaceParams(face)))
      .filter((surface) => surface.type === 'cylinder' && Math.abs(surface.radius - 2.5) < 1e-7);
    assert.equal(bores.length, 2);
  };
  assertCut(result.solid);
  const exported = io.exportStep(kernel.serializeSolids(new Uint32Array([result.solid])));
  const imported = Array.from(kernel.deserializeSolids(io.importStep(exported)));
  assert.equal(imported.length, 1);
  assertCut(imported[0]);
  const common = kernel.booleanWithQuality('intersect', source, mask, true);
  assert.equal(common.quality, 'exact');
  assert.deepEqual(kernel.serializeSolids(new Uint32Array([source])), sourceBytes);
  const commonStep = io.exportStep(kernel.serializeSolids(new Uint32Array([common.solid])));
  const [restoredCommon] = Array.from(kernel.deserializeSolids(io.importStep(commonStep)));
  for (const solid of [common.solid, restoredCommon]) {
    assert.equal(Array.from(kernel.getSolidFaces(solid)).length, 101,
      'both complementary lettering branches and the enclosed planar faces must survive');
    assert.equal(JSON.parse(kernel.validateSolidDetailed(solid)).errorCount, 0);
    const mesh = JSON.parse(kernel.meshQuality(solid, 0.05, 0.1));
    assert.equal(mesh.boundaryEdges, 0);
    assert.equal(mesh.nonManifoldEdges, 0);
    assert.equal(mesh.isWatertight, true);
  }
  const [shifted] = Array.from(kernel.deserializeSolids(sourceBytes));
  kernel.transformSolid(shifted, new Float64Array([1, 0, 0, -2, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]));
  const shiftedCommon = kernel.booleanWithQuality('intersect', common.solid, shifted, true);
  assert.equal(shiftedCommon.quality, 'exact');
  assert.deepEqual(kernel.serializeSolids(new Uint32Array([source])), sourceBytes);
  const shiftedStep = io.exportStep(kernel.serializeSolids(new Uint32Array([shiftedCommon.solid])));
  const [restoredShifted] = Array.from(kernel.deserializeSolids(io.importStep(shiftedStep)));
  for (const solid of [shiftedCommon.solid, restoredShifted]) {
    assert.equal(Array.from(kernel.getSolidFaces(solid)).length, 104);
    assert.equal(JSON.parse(kernel.validateSolidDetailed(solid)).errorCount, 0);
    const mesh = JSON.parse(kernel.meshQuality(solid, 0.05, 0.1));
    assert.equal(mesh.boundaryEdges, 0);
    assert.equal(mesh.nonManifoldEdges, 0);
    assert.equal(mesh.isWatertight, true);
  }
  const shiftedVolume = kernel.volume(shiftedCommon.solid, 0.01);
  assert.ok(shiftedVolume > 0 && shiftedVolume < kernel.volume(common.solid, 0.01));
  assert.ok(Math.abs(kernel.volume(restoredShifted, 0.01) - shiftedVolume) < shiftedVolume * 1e-6);
  const fused = kernel.booleanWithQuality('fuse', result.solid, shiftedCommon.solid, true);
  assert.equal(fused.quality, 'exact');
  assert.deepEqual(kernel.serializeSolids(new Uint32Array([source])), sourceBytes);
  const fusedStep = io.exportStep(kernel.serializeSolids(new Uint32Array([fused.solid])));
  const [restoredFuse] = Array.from(kernel.deserializeSolids(io.importStep(fusedStep)));
  for (const solid of [fused.solid, restoredFuse]) {
    assert.equal(Array.from(kernel.getSolidFaces(solid)).length, 177);
    assertCut(solid);
  }
  const fusedVolume = kernel.volume(fused.solid, 0.01);
  assert.ok(Math.abs(fusedVolume - kernel.volume(result.solid, 0.01) - shiftedVolume) < fusedVolume * 1e-5);
  assert.ok(Math.abs(kernel.volume(restoredFuse, 0.01) - fusedVolume) < fusedVolume * 1e-6);
  const rightMask = kernel.makeBox(29, 53, 70);
  kernel.transformSolid(rightMask, new Float64Array([1, 0, 0, 11, 0, 1, 0, -10, 0, 0, 1, 0, 0, 0, 0, 1]));
  const rightCut = kernel.booleanWithQuality('cut', fused.solid, rightMask, true);
  assert.equal(rightCut.quality, 'exact');
  assert.deepEqual(kernel.serializeSolids(new Uint32Array([source])), sourceBytes);
  const rightStep = io.exportStep(kernel.serializeSolids(new Uint32Array([rightCut.solid])));
  const restoredRight = Array.from(kernel.deserializeSolids(io.importStep(rightStep)));
  assert.equal(restoredRight.length, 1);
  for (const solid of [rightCut.solid, restoredRight[0]]) {
    assert.equal(Array.from(kernel.getSolidFaces(solid)).length, 162);
    assertCut(solid);
  }
  const rightVolume = kernel.volume(rightCut.solid, 0.01);
  assert.ok(rightVolume > 0 && rightVolume < fusedVolume);
  assert.ok(Math.abs(kernel.volume(restoredRight[0], 0.01) - rightVolume) < rightVolume * 1e-6);
  const rightInside = kernel.booleanWithQuality('intersect', fused.solid, rightMask, true);
  assert.equal(rightInside.quality, 'exact');
  assert.equal(Array.from(kernel.getSolidFaces(rightInside.solid)).length, 33);
  assert.equal(JSON.parse(kernel.validateSolidDetailed(rightInside.solid)).errorCount, 0);
  const [shiftedRight] = Array.from(kernel.deserializeSolids(sourceBytes));
  kernel.transformSolid(shiftedRight, new Float64Array([1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]));
  const rightCommon = kernel.booleanWithQuality('intersect', rightInside.solid, shiftedRight, true);
  assert.equal(rightCommon.quality, 'exact');
  assert.equal(Array.from(kernel.getSolidFaces(rightCommon.solid)).length, 36);
  assert.equal(JSON.parse(kernel.validateSolidDetailed(rightCommon.solid)).errorCount, 0);
  const completed = kernel.booleanWithQuality('fuse', rightCut.solid, rightCommon.solid, true);
  assert.equal(completed.quality, 'exact');
  const completedStep = io.exportStep(kernel.serializeSolids(new Uint32Array([completed.solid])));
  const restoredCompleted = Array.from(kernel.deserializeSolids(io.importStep(completedStep)));
  assert.equal(restoredCompleted.length, 1);
  for (const solid of [completed.solid, restoredCompleted[0]]) {
    assert.equal(Array.from(kernel.getSolidFaces(solid)).length, 194);
    assertCut(solid);
  }
  const completedVolume = kernel.volume(completed.solid, 0.01);
  assert.ok(completedVolume > 0 && completedVolume < fusedVolume);
  assert.ok(Math.abs(completedVolume - rightVolume - kernel.volume(rightCommon.solid, 0.01)) < completedVolume * 1e-5);
  assert.ok(Math.abs(kernel.volume(restoredCompleted[0], 0.01) - completedVolume) < completedVolume * 1e-6);
  assert.deepEqual(kernel.serializeSolids(new Uint32Array([source])), sourceBytes);
  console.log('ok - hammer opening replay completes with exact topology, preserved bores and STEP round trip');
}

// 15. OpenZCAD mounting-bracket cylindrical-face resize and STEP round trip.
part(() => runOpenZcadCylindricalFaceResizeRegression({ RemusKernel, decodeEvolutionPayload, RemusIo }));
part(() => runOpenZcadGeckoEditRegression({ RemusKernel, RemusIo }));

part(() => runWideSphereCapRegression({ RemusKernel, RemusIo }));
part(() => runSphereCylinderWallRegression({ RemusKernel, RemusIo }));
part(() => runOffsetConeSphereRegression({ RemusKernel }));
part(() => runOffsetSphereCylinderRegression({ RemusKernel }));

part(() => runOffsetTorusSphereRegression({ RemusKernel }));
part(() => runTorusNotchRegression({ RemusKernel }));
part(() => runTangencyBandRegression({ RemusKernel }));
part(() => runPartialCylinderResizeRegression({ RemusKernel, RemusIo }));
part(() => runDirectEditHistoryRegression({ RemusKernel, RemusIo }));
part(() => runSurfaceReplacementHistoryRegression({ RemusKernel, RemusIo }));
part(() => runCylindricalRadiusHistoryRegression({ RemusKernel, RemusIo }));
part(() => runRotationalFaceEditsPackaged({ RemusKernel, RemusIo }));
part(() => runBlendResizeHistoryRegression({ RemusKernel, RemusIo }));
part(() => runDraftHistoryRegression({ RemusKernel, RemusIo }));
part(() => runDefeatureHistoryRegression({ RemusKernel, RemusIo }));
part(() => runHealingHistoryRegression({ RemusKernel, RemusIo }));
part(() => runUnifyHistoryRegression({ RemusKernel }));
part(() => runSewingHistoryRegression({ RemusKernel }));
part(() => runInnerWireHistoryRegression({ RemusKernel }));
part(() => runSplitVertexRefusalRegression({ RemusKernel }));
part(() => runBooleanScaleRegression({ RemusKernel }));
part(() => runAnisotropicBooleanRegression({ RemusKernel }));
part(() => runZeroAreaMeshExportRegression({ RemusKernel, RemusIo }));
part(() => runFuseRegionsRegression({ RemusKernel }));

// 16. B6 plane-section/split packaged-runtime witnesses (actual WASM execution,
// not native contract tests): ordinary/coincident/empty sections, cavity and
// through-hole hole counts, degenerate InvalidInput, split halves with
// volume-sum/material oracles, and typed refusals with session preservation.
part(() => runB6SectionSplitPackaged({ RemusKernel }));

// 17. Journaled circular-pattern packaged-runtime witnesses (actual WASM
// execution, not native contract tests): origin count-2 and offset count-3
// copies through direct, batch v1 and batch v2 with rotated-vertex,
// volume/census, original-versus-generated, journal, and typed-refusal
// oracles plus session preservation.
part(() => runCircularPatternPackaged({ RemusKernel }));
part(() => runGridPatternPackaged({ RemusKernel }));
part(() => runRevolveHistoryPackaged({ RemusKernel }));
part(() => runPlanarImprintPackaged({ RemusKernel }));
part(() => runProjectCurvePackaged({ RemusKernel }));
part(() => runCylindricalOcclusionPackaged({ RemusKernel }));
part(() => runNextKernelCorrectnessPackaged({ RemusKernel }));
part(() => runMaximumDistancePackaged({ RemusKernel }));
part(() => runDraftAnalysisPackaged({ RemusKernel }));
part(() => runFeatureModelPackaged({ RemusKernel, RemusIo }));

part(() => runKernelCorrectnessPackaged({ RemusKernel }));
part(() => runOpseqF5Packaged({ RemusKernel }));
part(() => runOpseqF6Packaged({ RemusKernel }));
part(() => runOpseqOffsetWallPackaged({ RemusKernel }));
part(() => runOpseqOffsetRefusalPackaged({ RemusKernel }));
part(() => runOpseqOffsetCollapsePackaged({ RemusKernel }));
part(() => runOpseqF10Packaged({ RemusKernel }));
part(() => runSphereCylinderClosedSectionPackaged({ RemusKernel, RemusIo }));
part(() => runOpseqTorusSphereFusePackaged({ RemusKernel }));
part(() => runOpseqSphereTorusIntersectPackaged({ RemusKernel }));
part(() => runOpseqF13Packaged({ RemusKernel }));

part(() => runWasmRayTorusPackaged({ RemusKernel }));

part(() => runLinkedSketchPackaged({ RemusKernel }));

console.log('\nAll smoke tests passed');
part.summary();
