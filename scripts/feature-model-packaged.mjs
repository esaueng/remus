/**
 * Imported feature editing through the packaged kernel: `featureAt`,
 * `deleteFaces` and `editFeature`, direct and through both batch envelopes.
 *
 * A 100 × 60 × 20 block with a radius-5 through hole at (30, 30): the
 * hole is read, deleted back to the block and resized, and every route
 * returns the same result, journals one entry and leaves the session as it
 * was on a refusal.
 */
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

const routes = ['direct', 'executeBatch', 'executeBatchV2'];
const DEFLECTION = 0.01;
const BLOCK = 100 * 60 * 20;
const near = (a, b, what) => assert.ok(Math.abs(a - b) <= 1e-6 * Math.max(1, Math.abs(b)), `${what}: ${a} != ${b}`);

function holed(k) {
  const block = k.makeBox(100, 60, 20);
  const drill = k.makeCylinder(5, 22);
  k.translateSolid(drill, 30, 30, -1);
  const solid = k.cut(block, drill);
  const wall = Array.from(k.getSolidFaces(solid)).find(
    (face) => JSON.parse(k.featureAt(solid, face)).kind === 'through_hole',
  );
  assert.ok(wall !== undefined, 'no face reads as the through hole');
  return { solid, wall };
}

function batch(k, route, op, args) {
  return JSON.parse(k[route](JSON.stringify([{ op, args }])))[0];
}

function call(k, route, op, args) {
  if (route === 'direct') {
    if (op === 'featureAt') return JSON.parse(k.featureAt(args.solid, args.face));
    if (op === 'deleteFaces') {
      return JSON.parse(k.deleteFaces(args.solid, Uint32Array.from(args.faces), args.options === undefined ? undefined : JSON.stringify(args.options)));
    }
    const { solid, ...spec } = args;
    return JSON.parse(k.editFeature(solid, JSON.stringify(spec)));
  }
  const row = batch(k, route, op, args);
  assert.ok(Object.hasOwn(row, 'ok'), JSON.stringify(row));
  return row.ok;
}

function refuse(k, route, op, args, code) {
  if (route === 'direct') {
    assert.throws(() => call(k, route, op, args), (error) => {
      assert.ok(!(error instanceof WebAssembly.RuntimeError));
      assert.ok(error.message.startsWith(`${code}:`), error.message);
      return true;
    });
    return;
  }
  const row = batch(k, route, op, args);
  assert.ok(Object.hasOwn(row, 'error'), JSON.stringify(row));
  if (route === 'executeBatch') assert.equal(typeof row.error, 'string');
  else assert.equal(row.error.details.kernelCode, code, JSON.stringify(row.error));
}

const state = (k, solid) => ({
  geometry: Array.from(k.serializeSolids(Uint32Array.from([solid]))),
  journal: k.journalSummary(),
});

// Two fitted bands meet at the tips of the branch. Selecting either
// must authorize only the complete, rechecked band and disclose its bound.
function fittedTee(RemusKernel, RemusIo) {
  const k = new RemusKernel();
  const io = new RemusIo();
  try {
    const step = readFileSync(new URL('../crates/io/tests/data/pipe-tee-10-mm-fillet.step', import.meta.url));
    const [solid] = k.deserializeSolids(io.importStep(step));
    const faces = [...k.getSolidFaces(solid)];
    const sourceVolume = k.volume(solid, DEFLECTION);
    const bands = faces.filter((face) => k.getSurfaceType(face) === 'bspline');
    assert.equal(bands.length, 2);
    const [face] = bands;
    const before = state(k, solid);
    const reading = call(k, 'direct', 'featureAt', { solid, face });
    assert.equal(reading.kind, 'fillet');
    assert.deepEqual(new Set(reading.faces), new Set(bands));
    assert.equal(reading.quality.kind, 'approximate');
    assert.equal(reading.quality.tier, 'approximate');
    const radius = reading.parameters.find((p) => p.name === 'radius');
    assert.equal(radius.editable, true);
    assert.ok(Math.abs(radius.value - 10) <= reading.quality.maxDeviation);
    assert.ok(reading.quality.maxDeviation <= 0.1);
    assert.equal(reading.deletable, true);

    // The exact-only legacy binding cannot return an approximation label.
    assert.throws(() => k.resizeBlend(solid, face, 10, 8), (e) =>
      e instanceof Error && e.message.startsWith('blend-band-not-analytic:'));
    const edit = { kind: 'set_parameter', parameter: 'radius', value: 8 };
    const stale = { kind: 'fillet', parameters: [{ name: 'radius', value: 7 }] };
    refuse(k, 'direct', 'editFeature', { solid, face, expect: stale, edit }, 'feature:stale');
    assert.deepEqual(state(k, solid), before);

    const resized = call(k, 'direct', 'editFeature', { solid, face, expect: reading.expect, edit });
    assert.equal(resized.route, 'resize_blend');
    assert.equal(resized.quality.kind, 'approximate');
    assert.equal(k.validateSolid(resized.solid), 0);
    // Fresh native R8 twin in feature_model_step::reads_and_resizes_the_r10_pipe_tee_fixture.
    near(k.volume(resized.solid, DEFLECTION), 34281.381326, 'R8 tee');
    const deleted = call(k, 'direct', 'editFeature', {
      solid, face: bands[1], expect: reading.expect, edit: { kind: 'delete' },
    });
    assert.equal(deleted.route, 'delete_faces');
    assert.equal(k.validateSolid(deleted.solid), 0);
    const union = (r) => 150 * Math.PI * r ** 2 - 8 * r ** 3 / 3;
    near(k.volume(deleted.solid, DEFLECTION), union(15) - union(12), 'sharp tee');
    // Successful edits extend the source's serialized journal lineage.
    // Compare the original geometry and reading independently of that history.
    assert.deepEqual([...k.getSolidFaces(solid)], faces);
    assert.equal(k.volume(solid, DEFLECTION), sourceVolume);
    assert.deepEqual(call(k, 'direct', 'featureAt', { solid, face }), reading);
    const journal = JSON.parse(k.journalSummary());
    assert.equal(journal.length, JSON.parse(before.journal).length + 2);
    assert.deepEqual(journal.slice(-2).map((entry) => entry.kind), ['edit_feature', 'edit_feature']);

    // #2826 also affected the sharp tee returned after deleting the fillet.
    const merged = JSON.parse(k.unifyFacesChecked(deleted.solid));
    assert.equal(merged.inputErrors, 0);
    assert.equal(merged.resultErrors, 0);
    assert.equal(merged.reverted, false);
    assert.ok(merged.facesMerged > 0);
    assert.equal(k.validateSolid(deleted.solid), 0);
    near(k.volume(deleted.solid, DEFLECTION), union(15) - union(12), 'unified sharp tee');
  } finally {
    io.free();
    k.free();
  }
}

export function runFeatureModelPackaged({ RemusKernel, RemusIo }) {
  fittedTee(RemusKernel, RemusIo);
  const results = { featureAt: [], deleteFaces: [], editFeature: [] };
  for (const route of routes) {
    const k = new RemusKernel();
    try {
      const { solid, wall } = holed(k);
      const reading = call(k, route, 'featureAt', { solid, face: wall });
      assert.equal(reading.kind, 'through_hole');
      assert.equal(reading.seed, wall);
      assert.equal(reading.deletable, true);
      assert.deepEqual(reading.quality, { kind: 'exact' });
      near(reading.parameters.find((p) => p.name === 'radius').value, 5, 'radius');
      near(reading.volume, Math.PI * 25 * 20, 'hole volume');
      results.featureAt.push(reading);

      // Refusals leave the session as it was.
      const before = state(k, solid);
      refuse(k, route, 'deleteFaces', { solid, faces: [] }, 'delete_faces:invalid_selection');
      const stale = { kind: 'through_hole', parameters: [{ name: 'radius', value: 6 }] };
      refuse(k, route, 'editFeature', { solid, face: wall, expect: stale, edit: { kind: 'delete' } }, 'feature:stale');
      refuse(k, route, 'editFeature', {
        solid, face: wall, expect: reading.expect, edit: { kind: 'copy', translation: [75, 0, 0] },
      }, 'feature:collision');
      assert.deepEqual(state(k, solid), before);

      const entries = JSON.parse(k.journalSummary()).length;
      const deleted = call(k, route, 'deleteFaces', { solid, faces: [wall] });
      assert.equal(deleted.route, 'closure');
      assert.deepEqual(deleted.witness, { kind: 'agreed' });
      near(k.volume(deleted.solid, DEFLECTION), BLOCK, 'deleted');
      const resized = call(k, route, 'editFeature', {
        solid, face: wall, expect: reading.expect,
        edit: { kind: 'set_parameter', parameter: 'radius', value: 7 },
      });
      assert.equal(resized.route, 'resize_cylindrical_face');
      near(k.volume(resized.solid, DEFLECTION), BLOCK - Math.PI * 49 * 20, 'resized');
      const journal = JSON.parse(k.journalSummary());
      assert.equal(journal.length, entries + 2);
      assert.equal(journal.at(-2).kind, 'delete_faces');
      assert.equal(journal.at(-1).kind, 'edit_feature');
      results.deleteFaces.push(deleted);
      results.editFeature.push(resized);
    } finally {
      k.free();
    }
  }
  for (const [op, rows] of Object.entries(results)) {
    assert.deepEqual(rows[1], rows[0], `${op}: executeBatch differs from direct`);
    assert.deepEqual(rows[2], rows[0], `${op}: executeBatchV2 differs from direct`);
  }
  console.log('ok - featureAt/deleteFaces/editFeature direct and batch parity, journal and rollback');
}
