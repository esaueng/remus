// The demo part: a flanged bearing block built with the Remus kernel API.
//
// This one module runs in three places, so what the page shows is what the
// kernel ran: in the browser worker (live parameters), in the build script
// (the baked fallback mesh and the hero drawing), and in `npm run check`.

/** Parameter limits in millimetres. */
export const LIMITS = {
  width: { min: 40, max: 140, step: 1, label: 'Width' },
  depth: { min: 30, max: 100, step: 1, label: 'Depth' },
  thickness: { min: 4, max: 24, step: 0.5, label: 'Plate thickness' },
  corner: { min: 0, max: 20, step: 0.5, label: 'Corner radius' },
  boss: { min: 12, max: 90, step: 1, label: 'Boss diameter' },
  bossHeight: { min: 2, max: 40, step: 1, label: 'Boss height' },
  bore: { min: 4, max: 70, step: 0.5, label: 'Bore diameter' },
  bolt: { min: 0, max: 12, step: 0.5, label: 'Bolt hole diameter' },
};

export const DEFAULTS = {
  width: 84,
  depth: 56,
  thickness: 10,
  corner: 8,
  boss: 34,
  bossHeight: 14,
  bore: 18,
  bolt: 6.5,
};

const round = (v, step) => Math.round(v / step) * step;

/** Wall left between neighbouring features, mm. */
const WEB = 2;

/**
 * Clamp a parameter set into the region where the part is one valid solid
 * and the closed-form volume below holds. Returns the clamped values and a
 * note for every value that had to move.
 */
export function constrain(input) {
  const p = { ...DEFAULTS };
  for (const [key, lim] of Object.entries(LIMITS)) {
    const raw = Number(input?.[key]);
    p[key] = Number.isFinite(raw) ? round(Math.min(lim.max, Math.max(lim.min, raw)), lim.step) : DEFAULTS[key];
  }
  const notes = [];
  const shrink = (key, max, why) => {
    const lim = LIMITS[key];
    const value = Math.max(lim.min, Math.floor(max / lim.step) * lim.step);
    if (p[key] > value + 1e-9) {
      p[key] = value;
      notes.push({ key, text: `${lim.label} limited to ${fmt(value)} mm ${why}.` });
    }
  };
  const minSide = Math.min(p.width, p.depth);
  shrink('corner', minSide / 2 - WEB, 'to keep a straight edge on each side');
  // Leave a rim around the boss so the fuse never has four tangent contacts.
  shrink('boss', minSide - 2 * WEB, 'to leave a rim on the plate');
  shrink('bore', p.boss - 2 * WEB, 'to leave a wall in the boss');
  if (p.bolt > 0) {
    // The centres are inset from opposite sides. Keep a web between holes
    // on the shorter axis even when the inset grows with the diameter.
    // Solve 2 * max(corner, 1.25 * diameter, 5) + diameter + WEB <= minSide.
    const available = minSide - WEB;
    shrink('bolt', Math.min(available - 2 * Math.max(p.corner, 5), available / 3.5),
      'to leave material between neighbouring holes');
    const inset = boltInset(p);
    // Bolt holes stay on the plate and clear of the boss and the corner round.
    const fromCentre = Math.hypot(p.width / 2 - inset, p.depth / 2 - inset);
    shrink('bolt', 2 * (fromCentre - p.boss / 2 - WEB), 'to clear the boss');
    shrink('bolt', 2 * (inset - WEB), 'to stay inside the plate');
    if (p.bolt < 2) {
      p.bolt = 0;
      notes.push({ key: 'bolt', text: 'Bolt holes removed: no room between the boss and the plate edge.' });
    }
  }
  return { params: p, notes };
}

/** Distance of each bolt-hole centre from the two plate edges it sits by. */
export function boltInset(p) {
  return Math.max(p.corner, p.bolt * 1.25, 5);
}

/** Volume from first principles, for comparison with the kernel's measurement. */
export function closedFormVolume(p) {
  const { width: W, depth: D, thickness: T, corner: R } = p;
  const plate = W * D * T - 4 * (R * R - (Math.PI * R * R) / 4) * T;
  const boss = Math.PI * (p.boss / 2) ** 2 * p.bossHeight;
  const bore = Math.PI * (p.bore / 2) ** 2 * (T + p.bossHeight);
  const bolts = p.bolt > 0 ? 4 * Math.PI * (p.bolt / 2) ** 2 * T : 0;
  return plate + boss - bore - bolts;
}

export const fmt = (v, digits = 2) => {
  const s = Number(v).toFixed(digits);
  return s.includes('.') ? s.replace(/\.?0+$/, '') : s;
};

const translation = (x, y, z) =>
  Float64Array.of(1, 0, 0, x, 0, 1, 0, y, 0, 0, 1, z, 0, 0, 0, 1);

/** Thrown when the kernel refuses a step: carries the typed result. */
export class KernelRefusal extends Error {
  constructor(step, result) {
    const detail = result?.details?.message ?? result?.code ?? 'refused';
    super(`${step}: ${detail}`);
    this.step = step;
    this.code = result?.code ?? 'error';
    this.category = result?.category ?? 'internal';
  }
}

function accept(step, result) {
  if (result.status !== 'ok') throw new KernelRefusal(step, result);
  return result.value;
}

/** Vertical edges of a box: line edges whose ends differ only in z. */
function verticalEdges(kernel, solid) {
  return [...kernel.getSolidEdges(solid)].filter((edge) => {
    if (kernel.getEdgeCurveType(edge) !== 'LINE') return false;
    const a = kernel.evaluateEdgeCurve(edge, 0);
    const b = kernel.evaluateEdgeCurve(edge, 1);
    return Math.abs(a[0] - b[0]) < 1e-9 && Math.abs(a[1] - b[1]) < 1e-9;
  });
}

/**
 * Build the part in `kernel` (a RemusKernel). Returns the solid handle and
 * the wall time of each modeling step.
 */
export function buildPart(kernel, params, clock = () => performance.now()) {
  const p = params;
  const steps = [];
  const time = (label, run) => {
    const t0 = clock();
    const out = run();
    steps.push({ label, ms: clock() - t0 });
    return out;
  };

  let solid = time('makeBox', () => {
    const box = kernel.makeBox(p.width, p.depth, p.thickness);
    kernel.transformSolid(box, translation(-p.width / 2, -p.depth / 2, 0));
    return box;
  });

  if (p.corner > 0) {
    solid = time('filletDetailed', () =>
      accept('fillet', kernel.filletDetailed(solid, Uint32Array.from(verticalEdges(kernel, solid)), p.corner)),
    );
  }

  solid = time('fuseDetailed', () => {
    const boss = kernel.makeCylinder(p.boss / 2, p.bossHeight + p.thickness / 2);
    kernel.transformSolid(boss, translation(0, 0, p.thickness / 2));
    return accept('boss', kernel.fuseDetailed(solid, boss));
  });

  solid = time('cutDetailed', () => {
    const bore = kernel.makeCylinder(p.bore / 2, p.thickness + p.bossHeight + 2);
    kernel.transformSolid(bore, translation(0, 0, -1));
    return accept('bore', kernel.cutDetailed(solid, bore));
  });

  if (p.bolt > 0) {
    const inset = boltInset(p);
    solid = time('cutDetailed × 4', () => {
      let s = solid;
      for (const [sx, sy] of [[-1, -1], [1, -1], [-1, 1], [1, 1]]) {
        const hole = kernel.makeCylinder(p.bolt / 2, p.thickness + 2);
        kernel.transformSolid(hole, translation(sx * (p.width / 2 - inset), sy * (p.depth / 2 - inset), -1));
        s = accept('bolt hole', kernel.cutDetailed(s, hole));
      }
      return s;
    });
  }
  return { solid, steps };
}

/** Measure a built solid: the numbers the demo reports. */
export function measurePart(kernel, solid, deflection = 0.05) {
  const faces = [...kernel.getSolidFaces(solid)].map((f) => kernel.getSurfaceType(f));
  const census = {};
  for (const kind of faces) census[kind] = (census[kind] ?? 0) + 1;
  return {
    volume: kernel.volume(solid, deflection),
    area: kernel.surfaceArea(solid, deflection),
    validationErrors: kernel.validateSolid(solid),
    bbox: Array.from(kernel.boundingBox(solid)),
    faceKinds: faces,
    census,
  };
}

/** The JavaScript a reader would write to build the same part. */
export function codeFor(p) {
  const n = (v) => fmt(v, 3);
  const inset = boltInset(p);
  const lines = [
    "import { RemusKernel } from 'remus-wasm';",
    '',
    'const at = (x, y, z) => Float64Array.of(1, 0, 0, x, 0, 1, 0, y, 0, 0, 1, z, 0, 0, 0, 1);',
    'const ok = (r) => { if (r.status !== \'ok\') throw new Error(r.code); return r.value; };',
    'const k = new RemusKernel();',
    '',
    `let part = k.makeBox(${n(p.width)}, ${n(p.depth)}, ${n(p.thickness)});`,
    `k.transformSolid(part, at(${n(-p.width / 2)}, ${n(-p.depth / 2)}, 0));`,
  ];
  if (p.corner > 0) {
    lines.push(
      '',
      '// Round the four vertical edges.',
      'const vertical = [...k.getSolidEdges(part)].filter((e) => {',
      "  if (k.getEdgeCurveType(e) !== 'LINE') return false;",
      '  const [ax, ay] = k.evaluateEdgeCurve(e, 0), [bx, by] = k.evaluateEdgeCurve(e, 1);',
      '  return Math.abs(ax - bx) < 1e-9 && Math.abs(ay - by) < 1e-9;',
      '});',
      `part = ok(k.filletDetailed(part, Uint32Array.from(vertical), ${n(p.corner)}));`,
    );
  }
  lines.push(
    '',
    `const boss = k.makeCylinder(${n(p.boss / 2)}, ${n(p.bossHeight + p.thickness / 2)});`,
    `k.transformSolid(boss, at(0, 0, ${n(p.thickness / 2)}));`,
    'part = ok(k.fuseDetailed(part, boss));',
    '',
    `const bore = k.makeCylinder(${n(p.bore / 2)}, ${n(p.thickness + p.bossHeight + 2)});`,
    'k.transformSolid(bore, at(0, 0, -1));',
    'part = ok(k.cutDetailed(part, bore));',
  );
  if (p.bolt > 0) {
    const x = n(p.width / 2 - inset);
    const y = n(p.depth / 2 - inset);
    lines.push(
      '',
      `for (const [x, y] of [[-${x}, -${y}], [${x}, -${y}], [-${x}, ${y}], [${x}, ${y}]]) {`,
      `  const hole = k.makeCylinder(${n(p.bolt / 2)}, ${n(p.thickness + 2)});`,
      '  k.transformSolid(hole, at(x, y, -1));',
      '  part = ok(k.cutDetailed(part, hole));',
      '}',
    );
  }
  lines.push(
    '',
    "console.log(k.volume(part, 0.05).toFixed(2), 'mm³');",
    "console.log(k.validateSolid(part), 'validation errors');",
  );
  return lines.join('\n');
}
