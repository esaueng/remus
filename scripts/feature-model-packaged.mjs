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

export function runFeatureModelPackaged({ RemusKernel }) {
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
