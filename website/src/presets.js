// Fixed examples of structured CAD operations. The build runs each plan
// with the kernel and records the result for comparison with live runs.
//
// Handles are arena indices in a fresh kernel, assigned in creation order.
// Batch `makeBox` takes `width`, `height` and `depth` along x, y and z.

const at = (x, y, z) => [1, 0, 0, x, 0, 1, 0, y, 0, 0, 1, z, 0, 0, 0, 1];

export const PRESETS = [
  {
    id: 'plate',
    title: 'Plate with a bore',
    prompt: 'A 60 × 40 × 12 mm plate with a Ø16 mm hole through the middle. Check it and tell me the volume.',
    ops: [
      { op: 'makeBox', args: { width: 60, height: 40, depth: 12 } },
      { op: 'transform', args: { solid: 0, matrix: at(-30, -20, 0) } },
      { op: 'makeCylinder', args: { radius: 8, height: 14 } },
      { op: 'transform', args: { solid: 1, matrix: at(0, 0, -1) } },
      { op: 'cut', args: { solidA: 0, solidB: 1 } },
      { op: 'validateSolid', args: { solid: 2 } },
      { op: 'volume', args: { solid: 2, deflection: 0.05 } },
      { op: 'boundingBox', args: { solid: 2 } },
    ],
  },
  {
    id: 'boss',
    title: 'Boss on a base',
    prompt: 'Stand a Ø20 mm boss, 15 mm tall, on the centre of a 50 × 50 × 8 mm base plate. Report volume and size.',
    ops: [
      { op: 'makeBox', args: { width: 50, height: 50, depth: 8 } },
      { op: 'transform', args: { solid: 0, matrix: at(-25, -25, 0) } },
      { op: 'makeCylinder', args: { radius: 10, height: 19 } },
      { op: 'transform', args: { solid: 1, matrix: at(0, 0, 4) } },
      { op: 'fuse', args: { solidA: 0, solidB: 1 } },
      { op: 'validateSolid', args: { solid: 2 } },
      { op: 'volume', args: { solid: 2, deflection: 0.05 } },
      { op: 'boundingBox', args: { solid: 2 } },
    ],
  },
  {
    id: 'notch',
    title: 'Corner notch (README)',
    prompt: 'Cut a radius-5 quarter-round notch through one corner of a 30 × 20 × 10 mm block. What volume is left?',
    ops: [
      { op: 'makeBox', args: { width: 30, height: 20, depth: 10 } },
      { op: 'makeCylinder', args: { radius: 5, height: 15 } },
      { op: 'cut', args: { solidA: 0, solidB: 1 } },
      { op: 'volume', args: { solid: 2, deflection: 0.1 } },
    ],
  },
  {
    id: 'mistake',
    title: 'A plan with a mistake',
    prompt: 'Drill a Ø6 mm hole through a 40 × 40 × 5 mm plate.',
    note: 'This plan has a sign error in the radius. The kernel refuses it with a typed error, and the cut that depends on it fails with the missing handle. A tool layer can hand both errors back to the model to repair the plan.',
    ops: [
      { op: 'makeBox', args: { width: 40, height: 40, depth: 5 } },
      { op: 'makeCylinder', args: { radius: -3, height: 7 } },
      { op: 'cut', args: { solidA: 0, solidB: 1 } },
      { op: 'volume', args: { solid: 2, deflection: 0.05 } },
    ],
  },
];

/** Pretty-print a plan: one operation per line, readable in a textarea. */
export function formatOps(ops) {
  return '[\n' + ops.map((o) => '  ' + JSON.stringify(o)).join(',\n') + '\n]';
}

/** Pretty-print a batch result string: one entry per line. */
export function formatResult(text) {
  try {
    const arr = JSON.parse(text);
    if (!Array.isArray(arr)) return text;
    return '[\n' + arr.map((r) => '  ' + JSON.stringify(roundDeep(r))).join(',\n') + '\n]';
  } catch {
    return text;
  }
}

function roundDeep(v) {
  if (typeof v === 'number') return Number.isInteger(v) ? v : Number(v.toFixed(6));
  if (Array.isArray(v)) return v.map(roundDeep);
  if (v && typeof v === 'object') return Object.fromEntries(Object.entries(v).map(([k, x]) => [k, roundDeep(x)]));
  return v;
}
