// Build remuskernel.com into website/dist: a self-contained static site.
//
// Reads the committed kernel package (crates/wasm/pkg), runs the demo part,
// the drawing and every AI preset through the real kernel in Node, pulls the
// install snippets straight from the README, and writes HTML, assets and the
// versioned kernel files. No dependencies beyond Node itself.

import { createHash } from 'node:crypto';
import { execFileSync } from 'node:child_process';
import { cpSync, existsSync, mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { gzipSync } from 'node:zlib';

import { DEFAULTS, buildPart, closedFormVolume, codeFor, constrain, fmt, measurePart } from '../src/part.js';
import { displayMesh, packMesh } from '../src/mesh-prep.js';
import { PRESETS, formatOps, formatResult } from '../src/presets.js';
import { illustration } from './illustration.mjs';
import { drawSheet } from './drawing.mjs';
import { WORDMARK, appIconSvg, brandSymbols, faviconSvg, markGeometry } from './brand.mjs';

const SITE = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const REPO = resolve(SITE, '..');
const SRC = join(SITE, 'src');
const DIST = join(SITE, 'dist');
const PKG = join(REPO, 'crates/wasm/pkg');
const IO_PKG = join(REPO, 'crates/wasm-io/pkg');
const SITE_URL = 'https://remuskernel.com';
const REPO_URL = 'https://github.com/esaueng/remus';

const fail = (msg) => {
  console.error(`build: ${msg}`);
  process.exit(1);
};
const log = (msg) => console.log(`build: ${msg}`);
const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');

// ---- kernel package --------------------------------------------------------

for (const f of ['package.json', 'remus_wasm_bg.js', 'remus_wasm_bg.wasm', 'remus_wasm_node.cjs', 'LICENSE-APACHE', 'NOTICE']) {
  if (!existsSync(join(PKG, f))) fail(`missing ${join(PKG, f)}; run from a Remus checkout with the committed package`);
}
const pkg = JSON.parse(readFileSync(join(PKG, 'package.json'), 'utf8'));
const VERSION = pkg.version;
const wasm = readFileSync(join(PKG, 'remus_wasm_bg.wasm'));
const wasmGzip = gzipSync(wasm).length;
const require = createRequire(import.meta.url);
const { RemusKernel } = require(join(PKG, 'remus_wasm_node.cjs'));
log(`kernel remus-wasm ${VERSION}, ${(wasm.length / 1e6).toFixed(1)} MB raw, ${(wasmGzip / 1e6).toFixed(1)} MB gzip`);

// ---- README snippets ---------------------------------------------------------

const readme = readFileSync(join(REPO, 'README.md'), 'utf8');
const start = readme.indexOf('## Getting Started');
const end = readme.indexOf('\n## ', start + 5);
if (start < 0 || end < 0) fail('README has no "Getting Started" section');
const getting = readme.slice(start, end);
const blocks = [...getting.matchAll(/```(\w+)\n([\s\S]*?)```/g)].map((m) => ({ lang: m[1], code: m[2].replace(/\n$/, '') }));
const first = (lang) => blocks.find((b) => b.lang === lang)?.code ?? fail(`README Getting Started has no ${lang} block`);
const snippets = { toml: first('toml'), rust: first('rust'), sh: first('sh'), js: first('js') };
const rev = snippets.toml.match(/rev = "([0-9a-f]{40})"/)?.[1] ?? fail('README Cargo snippet has no pinned rev');
// Package refreshes can advance the live demo independently of the Git
// revision that the installation examples were written and tested against.
const snapshot = getting.match(/\[(\d+\.\d+\.\d+) Git snapshot\]\(([^)]+)\)/);
if (snapshot?.[2] !== `${REPO_URL}/commit/${rev}`) fail('README snapshot link must match the Cargo revision');
const installVersion = snapshot[1];
if (!snippets.sh.includes(rev)) fail('README shell snippet pins a different revision than the Cargo snippet');
const crateReadme = readFileSync(join(REPO, 'crates/remus/README.md'), 'utf8');
if (!crateReadme.includes(`**${installVersion}** Git snapshot`)) fail('Git snapshot versions differ between READMEs');
if (!crateReadme.includes(snippets.toml)) fail('crates/remus/README.md Git dependency differs from README.md');

// ---- the demo part, measured and drawn ------------------------------------------

const { params } = constrain(DEFAULTS);
const k = new RemusKernel();
const { solid } = buildPart(k, params);
const measured = measurePart(k, solid);
const expected = closedFormVolume(params);
if (measured.validationErrors !== 0) fail(`demo part has ${measured.validationErrors} validation errors`);
if (Math.abs(measured.volume - expected) > 1e-6 * expected) fail(`demo volume ${measured.volume} != closed form ${expected}`);
const mesh = displayMesh(k, solid);

// The kernel section's diagram quotes what this part does on export: its
// cylindrical faces stay cylinders in STEP, and the viewer gets a mesh.
if (!existsSync(join(IO_PKG, 'remus_wasm_io_node.cjs'))) fail(`missing ${IO_PKG}/remus_wasm_io_node.cjs`);
const { RemusIo } = require(join(IO_PKG, 'remus_wasm_io_node.cjs'));
const io = new RemusIo();
const stepText = new TextDecoder().decode(io.exportStep(k.serializeSolids(Uint32Array.of(solid))));
io.free();
const stepCylinders = (stepText.match(/CYLINDRICAL_SURFACE\s*\(/g) ?? []).length;
const cylinderFaces = measured.census.cylinder ?? 0;
if (cylinderFaces === 0 || stepCylinders !== cylinderFaces) {
  fail(`STEP export wrote ${stepCylinders} CYLINDRICAL_SURFACE entities for ${cylinderFaces} cylindrical faces`);
}
if (/B_SPLINE_SURFACE/.test(stepText)) fail('STEP export of the demo part wrote a B-spline surface');
// Quote one real entity from the file, the bore if its radius is there.
const cylEntities = [...stepText.matchAll(/#\d+\s*=\s*CYLINDRICAL_SURFACE\s*\([^;]*\)/g)].map((m) => m[0].replace(/\s+/g, ' '));
const stepSample = cylEntities.find((e) => Number(e.match(/,\s*([-+0-9.Ee]+)\s*\)$/)?.[1]) === params.bore / 2) ?? cylEntities[0];
if (!stepSample) fail('no CYLINDRICAL_SURFACE entity to quote');
log(`STEP export: ${stepCylinders} CYLINDRICAL_SURFACE, ${mesh.triangles} display triangles`);
const census = Object.entries(measured.census)
  .map(([kind, n]) => `${n} ${kind}`)
  .join(' · ');
const t0 = performance.now();
const { hero, isoOnly } = drawSheet(k, solid, params, {
  version: VERSION,
  volume: fmt(measured.volume, 2),
  expected: fmt(expected, 2),
  errors: measured.validationErrors,
  census,
});
k.free();
log(`drawing projected in ${((performance.now() - t0) / 1000).toFixed(1)} s, ${(hero.length / 1024).toFixed(0)} KiB`);

// ---- AI presets: run every plan through the kernel ---------------------------------

const recorded = {};
for (const preset of PRESETS) {
  const kk = new RemusKernel();
  recorded[preset.id] = kk.executeBatchV2(JSON.stringify(preset.ops));
  kk.free();
  const out = JSON.parse(recorded[preset.id]);
  const errors = out.filter((r) => 'error' in r).length;
  if (preset.id !== 'mistake' && errors) fail(`preset ${preset.id} failed: ${recorded[preset.id]}`);
  if (preset.id === 'mistake' && errors === 0) fail('the mistake preset no longer fails');
}
const notch = JSON.parse(recorded.notch).at(-1).ok;
if (notch.toFixed(2) !== '5803.65') fail(`README notch preset gave ${notch}, README says 5803.65`);

// Example tool definition: every operation it lists must exist in the batch API.
const TOOL_OPS = ['makeBox', 'makeCylinder', 'makeCone', 'makeSphere', 'makeTorus', 'transform', 'fuse', 'cut', 'intersect', 'solidEdges', 'fillet', 'chamfer', 'validateSolid', 'volume', 'surfaceArea', 'centerOfMass', 'boundingBox'];
{
  const kk = new RemusKernel();
  const res = JSON.parse(kk.executeBatchV2(JSON.stringify(TOOL_OPS.map((op) => ({ op, args: {} })))));
  kk.free();
  const unknown = TOOL_OPS.filter((op, i) => res[i]?.error?.code === 'unknown_operation');
  if (unknown.length) fail(`tool definition lists unknown batch operations: ${unknown.join(', ')}`);
}
const toolSchema = JSON.stringify(
  {
    name: 'run_cad_plan',
    description:
      'Run a sequence of Remus kernel operations. Units are millimetres and radians. Handles are integers assigned in creation order, starting at 0. Returns one entry per operation: {"ok": value} or {"error": {code, category, message, details}}.',
    input_schema: {
      type: 'object',
      required: ['operations'],
      properties: {
        operations: {
          type: 'array',
          maxItems: 200,
          items: {
            type: 'object',
            required: ['op', 'args'],
            properties: { op: { type: 'string', enum: TOOL_OPS }, args: { type: 'object' } },
          },
        },
      },
    },
  },
  null,
  2,
);

// ---- assets -------------------------------------------------------------------------

const ASSET_FILES = ['main.js', 'viewer.js', 'part.js', 'mesh-prep.js', 'presets.js', 'kernel-worker.js', 'styles.css'];
const bakedJson = JSON.stringify(packMesh(mesh));
const hash = createHash('sha256');
for (const f of ASSET_FILES) hash.update(readFileSync(join(SRC, f)));
hash.update(bakedJson).update(isoOnly).update(VERSION);
const assetDir = `assets/${hash.digest('hex').slice(0, 10)}`;
const kernelDir = `kernel/${VERSION}`;

rmSync(DIST, { recursive: true, force: true });
mkdirSync(join(DIST, assetDir), { recursive: true });
mkdirSync(join(DIST, kernelDir), { recursive: true });
for (const f of ASSET_FILES) cpSync(join(SRC, f), join(DIST, assetDir, f));
writeFileSync(join(DIST, assetDir, 'part-default.json'), bakedJson);
writeFileSync(join(DIST, assetDir, 'part-iso.svg'), isoOnly);
for (const f of ['remus_wasm_bg.js', 'remus_wasm_bg.wasm', 'LICENSE-APACHE', 'NOTICE']) {
  cpSync(join(PKG, f), join(DIST, kernelDir, f));
}

// ---- page -----------------------------------------------------------------------------

let sourceRev = process.env.WORKERS_CI_COMMIT_SHA || process.env.CF_PAGES_COMMIT_SHA || '';
if (!sourceRev) {
  try {
    sourceRev = execFileSync('git', ['rev-parse', 'HEAD'], { cwd: REPO, encoding: 'utf8' }).trim();
  } catch {
    sourceRev = 'unknown';
  }
}

const presetTabs = PRESETS.map(
  (p, i) =>
    `<button type="button" role="tab" id="preset-tab-${p.id}" data-preset="${p.id}" aria-controls="preset-panel" aria-selected="${i === 0}"${i === 0 ? '' : ' tabindex="-1"'}>${esc(p.title)}</button>`,
).join('');

const siteData = {
  version: VERSION,
  kernelBase: `/${kernelDir}/`,
  wasmBytes: wasm.length,
  wasmMb: (wasm.length / 1e6).toFixed(1),
  bakedMesh: `/${assetDir}/part-default.json`,
  baked: { census: measured.census },
  recorded,
};

const mb = (n) => (n / 1e6).toFixed(1);
const group = (v) => Number(v).toLocaleString('en-US', { minimumFractionDigits: 2, maximumFractionDigits: 2 }).replace(/,/g, ' ');
const mark = markGeometry();
const NF = { x: 70, y: 70, s: 2.6 };
const values = {
  BRAND_SYMBOLS: brandSymbols(),
  WORDMARK_VIEWBOX: `0 ${WORDMARK.top} ${WORDMARK.width} ${WORDMARK.bottom - WORDMARK.top}`,
  MARK_SHOULDER: mark.shoulder,
  NF_CX: String(+(NF.x + NF.s * mark.disc.cx).toFixed(2)),
  NF_CY: String(+(NF.y + NF.s * mark.disc.cy).toFixed(2)),
  NF_R: String(+(NF.s * mark.disc.r).toFixed(2)),
  STEP_CYLINDERS: String(stepCylinders),
  CYLINDER_FACES: String(cylinderFaces),
  STEP_SAMPLE: esc(stepSample),
  MESH_TRIANGLES: mesh.triangles.toLocaleString('en-US').replace(/,/g, ' '),
  SITE_URL,
  REPO_URL,
  ASSETS: `/${assetDir}`,
  VERSION: esc(VERSION),
  INSTALL_VERSION: installVersion,
  REV: rev,
  SOURCE_REV: esc(sourceRev.slice(0, 12)),
  HERO_SVG: hero,
  PART_ART: illustration(params),
  WASM_MB: mb(wasm.length),
  WASM_GZ_MB: mb(wasmGzip),
  BAKED_VOLUME: group(measured.volume),
  BAKED_EXPECTED: group(expected),
  BAKED_AREA: group(measured.area),
  BAKED_VALID: String(measured.validationErrors),
  BAKED_BBOX: [3, 4, 5].map((i) => Number((measured.bbox[i] - measured.bbox[i - 3]).toFixed(2))).join(' × '),
  PART_CODE: esc(codeFor(params)),
  PRESET_TABS: presetTabs,
  FIRST_PRESET: PRESETS[0].id,
  FIRST_PROMPT: esc(PRESETS[0].prompt),
  FIRST_PLAN: esc(formatOps(PRESETS[0].ops)),
  FIRST_NOTE: esc(PRESETS[0].note ?? ''),
  FIRST_RESULT: esc(formatResult(recorded[PRESETS[0].id])),
  TOOL_SCHEMA: esc(toolSchema),
  SNIPPET_TOML: esc(snippets.toml),
  SNIPPET_RUST: esc(snippets.rust),
  SNIPPET_SH: esc(snippets.sh),
  SNIPPET_JS: esc(snippets.js),
  SITE_DATA: JSON.stringify(siteData).replace(/</g, '\\u003c'),
};

function render(template) {
  const out = template.replace(/\{\{([A-Z_]+)\}\}/g, (m, key) => {
    if (!(key in values)) fail(`template placeholder ${m} has no value`);
    return values[key];
  });
  return out;
}

writeFileSync(join(DIST, 'index.html'), render(readFileSync(join(SRC, 'index.html'), 'utf8')));
writeFileSync(join(DIST, '404.html'), render(readFileSync(join(SRC, '404.html'), 'utf8')));
writeFileSync(join(DIST, 'favicon.svg'), faviconSvg());
writeFileSync(join(DIST, 'icon.svg'), appIconSvg());
// Raster icons for platforms without SVG support, rendered from the same
// geometry by scripts/render-images.cjs and committed.
for (const f of ['apple-touch-icon.png', 'og.png']) cpSync(join(SRC, f), join(DIST, f));
writeFileSync(join(DIST, 'robots.txt'), `User-agent: *\nAllow: /\n\nSitemap: ${SITE_URL}/sitemap.xml\n`);
writeFileSync(
  join(DIST, 'sitemap.xml'),
  `<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n  <url><loc>${SITE_URL}/</loc></url>\n</urlset>\n`,
);
writeFileSync(join(DIST, '_headers'), readFileSync(join(SRC, '_headers'), 'utf8'));

log(`wrote ${DIST} (assets ${assetDir}, kernel ${kernelDir})`);
