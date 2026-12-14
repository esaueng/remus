// Check a built website/dist and the code the site shows.
//
// 1. dist is self-contained: every local href/src resolves, nothing loads
//    from another origin, ids are unique, no template placeholder is left.
// 2. The README's JavaScript example runs against the committed packages
//    (Node builds of remus-wasm and remus-wasm-io) and prints 5803.65 mm³.
// 3. The demo's generated code, run as written, builds parts whose volume
//    matches the closed form and that validate cleanly.

import { existsSync, readFileSync, readdirSync, statSync } from 'node:fs';
import { createRequire } from 'node:module';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

import { DEFAULTS, LIMITS, closedFormVolume, codeFor, constrain } from '../src/part.js';

const SITE = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const REPO = resolve(SITE, '..');
const DIST = join(SITE, 'dist');
const require = createRequire(import.meta.url);

let failures = 0;
const ok = (msg) => console.log(`  ok   ${msg}`);
const bad = (msg) => {
  failures += 1;
  console.log(`  FAIL ${msg}`);
};
const expect = (cond, msg) => (cond ? ok(msg) : bad(msg));

// ---- 1. dist ---------------------------------------------------------------

console.log('dist');
if (!existsSync(join(DIST, 'index.html'))) {
  console.error('check: dist/index.html missing; run npm run build first');
  process.exit(1);
}

const walk = (dir) =>
  readdirSync(dir).flatMap((name) => {
    const p = join(dir, name);
    return statSync(p).isDirectory() ? walk(p) : [p];
  });
const files = walk(DIST);
const pages = files.filter((f) => f.endsWith('.html'));
const texts = files.filter((f) => /\.(html|css|js|svg|json|txt|xml)$/.test(f) && !f.includes('/kernel/'));

for (const page of pages) {
  const rel = page.slice(DIST.length);
  const html = readFileSync(page, 'utf8');
  expect(!/\{\{[A-Z0-9_]+\}\}/.test(html), `${rel}: no unfilled placeholders`);

  const ids = [...html.matchAll(/\sid="([^"]+)"/g)].map((m) => m[1]);
  const dupes = ids.filter((id, i) => ids.indexOf(id) !== i);
  expect(dupes.length === 0, `${rel}: ${ids.length} ids, unique${dupes.length ? ` (dupes: ${dupes.join(', ')})` : ''}`);

  const anchors = new Set(ids);
  const refs = [...html.matchAll(/\s(?:href|src)="([^"]+)"/g)].map((m) => m[1]);
  const broken = [];
  for (const ref of refs) {
    if (/^(https?:|mailto:|data:)/.test(ref)) continue;
    if (ref.startsWith('#')) {
      if (ref.length > 1 && !anchors.has(ref.slice(1)) && !html.includes(`id="${ref.slice(1)}"`)) broken.push(ref);
      continue;
    }
    const path = ref.split(/[?#]/)[0];
    const target = path === '/' ? join(DIST, 'index.html') : join(DIST, path);
    if (!existsSync(target)) broken.push(ref);
  }
  expect(broken.length === 0, `${rel}: ${refs.length} links and sources resolve${broken.length ? ` (broken: ${broken.join(', ')})` : ''}`);

  const loads = [...html.matchAll(/<(script|link|img|iframe|source|video|audio)\b[^>]*\s(?:src|href)="(https?:[^"]+)"/g)];
  const remote = loads.filter((m) => !(m[1] === 'link' && /rel="canonical"/.test(m[0])));
  expect(remote.length === 0, `${rel}: no resources from other origins${remote.length ? ` (${remote.map((m) => m[2]).join(', ')})` : ''}`);
}

for (const file of texts) {
  const rel = file.slice(DIST.length);
  const text = readFileSync(file, 'utf8');
  const fonts = /fonts\.(googleapis|gstatic)\.com|@import\s+url\(\s*['"]?https?:|url\(\s*['"]?https?:/.test(text);
  if (fonts) bad(`${rel}: loads a remote font or stylesheet`);
  const tracking = /google-analytics|googletagmanager|plausible|segment\.io|hotjar|sendBeacon/.test(text);
  if (tracking) bad(`${rel}: contains tracking`);
}
ok(`${texts.length} text assets: no remote fonts, stylesheets or tracking`);

const kernelDirs = readdirSync(join(DIST, 'kernel'));
expect(kernelDirs.length === 1, `one kernel version shipped (${kernelDirs.join(', ')})`);
for (const f of ['remus_wasm_bg.js', 'remus_wasm_bg.wasm', 'LICENSE-APACHE', 'NOTICE']) {
  expect(existsSync(join(DIST, 'kernel', kernelDirs[0], f)), `kernel/${kernelDirs[0]}/${f} present`);
}
const wasmBytes = statSync(join(DIST, 'kernel', kernelDirs[0], 'remus_wasm_bg.wasm')).size;
expect(wasmBytes < 25 * 1024 * 1024, `wasm ${(wasmBytes / 1048576).toFixed(1)} MiB, under the 25 MiB static-asset limit`);

// ---- brand -------------------------------------------------------------------

console.log('brand');
const brandColors = ['#07121F', '#3DE3C1', '#8092FF'];
const favicon = readFileSync(join(DIST, 'favicon.svg'), 'utf8');
expect(brandColors.every((c) => favicon.includes(c)), 'favicon.svg draws the mark in midnight, mint and iris');
for (const f of ['apple-touch-icon.png', 'og.png']) {
  const png = readFileSync(join(DIST, f));
  expect(png.subarray(1, 4).toString() === 'PNG', `${f} is a PNG`);
}
const ogSize = readFileSync(join(DIST, 'og.png'));
expect(ogSize.readUInt32BE(16) === 1200 && ogSize.readUInt32BE(20) === 630, 'og.png is 1200 × 630');
for (const page of pages) {
  const rel = page.slice(DIST.length);
  const text = readFileSync(page, 'utf8');
  expect(/<symbol id="mark"/.test(text) && /<symbol id="wordmark"/.test(text) && /<use href="#wordmark"\/>/.test(text),
    `${rel}: carries the mark and wordmark`);
}
const css = readFileSync(join(DIST, readdirSync(join(DIST, 'assets'))
  .map((d) => join('assets', d, 'styles.css')).find((f) => existsSync(join(DIST, f)))), 'utf8');
for (const c of ['#07121f', '#3de3c1', '#8092ff', '#faf9f0']) expect(css.toLowerCase().includes(c), `styles define ${c}`);
const stale = ['#c84111', '#ed501d', '#eb501a', '#a8330f'].filter((c) => texts.some((f) => readFileSync(f, 'utf8').toLowerCase().includes(c)));
expect(stale.length === 0, `no colours from the previous identity${stale.length ? ` (${stale.join(', ')})` : ''}`);
const home = readFileSync(join(DIST, 'index.html'), 'utf8');
expect(/(\d+) written as <code>CYLINDRICAL_SURFACE<\/code>/.test(home) && /#\d+ = CYLINDRICAL_SURFACE\(/.test(home),
  'exactness diagram quotes the STEP export');

// ---- 2. README JavaScript example ------------------------------------------

console.log('README example');
const { RemusKernel } = require(join(REPO, 'crates/wasm/pkg/remus_wasm_node.cjs'));
const { RemusIo } = require(join(REPO, 'crates/wasm-io/pkg/remus_wasm_io_node.cjs'));

const readme = readFileSync(join(REPO, 'README.md'), 'utf8');
const getting = readme.slice(readme.indexOf('## Getting Started'));
const html = readFileSync(join(DIST, 'index.html'), 'utf8');
const demoVersion = require(join(REPO, 'crates/wasm/pkg/package.json')).version;
const pin = getting.match(/\[([^\]]+) Git snapshot\]\(([^)]+)\)/);
expect(pin && html.includes(`href="${pin[2]}">${pin[1]} Git snapshot</a>`) &&
  html.includes(`until your registry lists ${pin[1]},`), 'install guide uses the documented snapshot and link');
expect(html.includes(`<dt>Demo kernel</dt><dd>${demoVersion}</dd>`) &&
  html.includes(`"kernelBase":"/kernel/${demoVersion}/"`) &&
  kernelDirs[0] === demoVersion, 'demo uses the bundled kernel version');
const jsExample = getting.match(/```js\n([\s\S]*?)```/)?.[1];
if (!jsExample) {
  bad('README Getting Started has a js block');
} else {
  const body = jsExample.replace(/^import .*$/gm, '');
  const logged = [];
  const fakeConsole = { log: (...args) => logged.push(args.join(' ')) };
  try {
    new Function('RemusKernel', 'RemusIo', 'console', body)(RemusKernel, RemusIo, fakeConsole);
    const line = logged.join('\n');
    const m = line.match(/^([\d.]+) mm³ (\d+) STEP bytes$/);
    expect(m && m[1] === '5803.65', `prints 5803.65 mm³ (${line})`);
    expect(m && Number(m[2]) > 1000, 'exports a STEP file');
    const site = readFileSync(join(DIST, 'index.html'), 'utf8');
    expect(site.includes('5803.65'), 'the site quotes the same volume');
  } catch (e) {
    bad(`README example threw: ${e.message}`);
  }
}

// ---- 3. demo code, run as shown --------------------------------------------

console.log('demo code');
const cases = [
  ['defaults', DEFAULTS],
  ['square plate with a full-width boss', { width: 40, depth: 40, boss: 40, corner: 18, bolt: 0 }],
  ['coincident hole centres', { ...DEFAULTS, depth: 30, bolt: 12 }],
  ['tangent holes', { ...DEFAULTS, depth: 42, bolt: 12 }],
  ['width limited by corner radius', { ...DEFAULTS, width: 40, depth: 90, corner: 18, bolt: 12 }],
  ['sharp corners, no bolts', { ...DEFAULTS, corner: 0, bolt: 0 }],
  ['small', { width: LIMITS.width.min, depth: LIMITS.depth.min, thickness: LIMITS.thickness.min, corner: 2, boss: 14, bossHeight: 2, bore: 4, bolt: 3 }],
  ['large', { width: LIMITS.width.max, depth: LIMITS.depth.max, thickness: LIMITS.thickness.max, corner: LIMITS.corner.max, boss: 80, bossHeight: LIMITS.bossHeight.max, bore: 60, bolt: LIMITS.bolt.max }],
  ['clamped request', { ...DEFAULTS, bore: 200, boss: 10, corner: 99 }],
];
for (const [name, raw] of cases) {
  const { params } = constrain(raw);
  const body = codeFor(params).replace(/^import .*$/gm, '');
  const logged = [];
  try {
    const t0 = performance.now();
    new Function('RemusKernel', 'console', body)(RemusKernel, { log: (...a) => logged.push(a) });
    const ms = performance.now() - t0;
    const volume = Number(logged[0][0]);
    const errors = logged[1][0];
    const expected = closedFormVolume(params);
    const rel = Math.abs(volume - expected) / expected;
    expect(rel < 1e-3 && (errors === 0 || errors === '0' || (Array.isArray(errors) && errors.length === 0)),
      `${name}: ${volume.toFixed(2)} mm³ vs closed form ${expected.toFixed(2)}, validation ${JSON.stringify(errors)}, ${ms.toFixed(0)} ms`);
  } catch (e) {
    bad(`${name}: generated code threw: ${e.message}`);
  }
}

console.log(failures ? `check: ${failures} failure(s)` : 'check: all passed');
process.exit(failures ? 1 : 0);
