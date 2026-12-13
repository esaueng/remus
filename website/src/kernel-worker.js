// Runs the Remus WebAssembly kernel off the main thread. The kernel package
// is copied from crates/wasm/pkg at build time; it targets bundlers, so the
// module is instantiated here by hand with the package's own JS glue.

import { buildPart, measurePart, constrain, closedFormVolume, KernelRefusal } from './part.js';
import { displayMesh } from './mesh-prep.js';

let bindings = null;

async function boot(base, total) {
  const t0 = performance.now();
  const glue = await import(new URL('remus_wasm_bg.js', base).href);
  const response = await fetch(new URL('remus_wasm_bg.wasm', base).href);
  if (!response.ok) throw new Error(`kernel download failed: HTTP ${response.status}`);
  // Read the body ourselves to report progress. The stream yields decoded
  // bytes, so the uncompressed size from the build is the right total.
  let bytes;
  if (response.body && total > 0) {
    const reader = response.body.getReader();
    let buf = new Uint8Array(total);
    let received = 0;
    let last = 0;
    for (;;) {
      const { done, value } = await reader.read();
      if (done) break;
      if (received + value.length > buf.length) {
        const grown = new Uint8Array(Math.max(buf.length * 2, received + value.length));
        grown.set(buf.subarray(0, received));
        buf = grown;
      }
      buf.set(value, received);
      received += value.length;
      const now = performance.now();
      if (now - last > 80) {
        last = now;
        self.postMessage({ type: 'progress', phase: 'download', received, total });
      }
    }
    bytes = buf.subarray(0, received);
    self.postMessage({ type: 'progress', phase: 'download', received, total });
  } else {
    bytes = new Uint8Array(await response.arrayBuffer());
  }
  self.postMessage({ type: 'progress', phase: 'compile' });
  const { instance } = await WebAssembly.instantiate(bytes, { './remus_wasm_bg.js': glue });
  glue.__wbg_set_wasm(instance.exports);
  instance.exports.__wbindgen_start();
  bindings = glue;
  return performance.now() - t0;
}

function build(params) {
  const kernel = new bindings.RemusKernel();
  try {
    const t0 = performance.now();
    const { solid, steps } = buildPart(kernel, params);
    const t1 = performance.now();
    const measured = measurePart(kernel, solid);
    const t2 = performance.now();
    const mesh = displayMesh(kernel, solid);
    const t3 = performance.now();
    return {
      mesh,
      stats: {
        ...measured,
        expected: closedFormVolume(params),
        steps,
        modelMs: t1 - t0,
        measureMs: t2 - t1,
        meshMs: t3 - t2,
        triangles: mesh.triangles,
      },
    };
  } finally {
    kernel.free();
  }
}

function runBatch(json) {
  const kernel = new bindings.RemusKernel();
  try {
    const t0 = performance.now();
    const text = kernel.executeBatchV2(json);
    return { text, ms: performance.now() - t0 };
  } finally {
    kernel.free();
  }
}

function describe(err) {
  if (err instanceof KernelRefusal) {
    return { step: err.step, code: err.code, category: err.category, message: err.message };
  }
  let message = err instanceof Error ? err.message : String(err);
  try {
    const panic = bindings?.lastPanicMessage?.();
    if (panic) message = `${message} (${panic})`;
  } catch {
    // The instance may be unusable after a trap; keep the original message.
  }
  return { step: null, code: 'error', category: 'internal', message };
}

self.onmessage = async ({ data }) => {
  const { type, id } = data;
  try {
    if (type === 'init') {
      const ms = await boot(data.base, Number(data.total) || 0);
      self.postMessage({ type: 'ready', ms });
    } else if (type === 'build') {
      const { params } = constrain(data.params);
      const { mesh, stats } = build(params);
      const transfer = [mesh.positions.buffer, mesh.normals.buffer, mesh.kinds.buffer, mesh.edges.buffer];
      self.postMessage({ type: 'built', id, params, mesh, stats }, transfer);
    } else if (type === 'batch') {
      self.postMessage({ type: 'batch-result', id, ...runBatch(data.json) });
    }
  } catch (err) {
    self.postMessage({ type: type === 'init' ? 'fatal' : 'failed', id, error: describe(err) });
  }
};
