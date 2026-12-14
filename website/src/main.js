document.documentElement.classList.add('js');
import { createViewer } from './viewer.js';
import { LIMITS, DEFAULTS, constrain, codeFor } from './part.js';
import { unpackMesh, KIND_CODES } from './mesh-prep.js';
import { PRESETS, formatOps, formatResult } from './presets.js';

const data = JSON.parse(document.getElementById('site-data')?.textContent ?? '{}');
const $ = (id) => document.getElementById(id);

// ---- formatting ---------------------------------------------------------------

const group = (v, digits) =>
  Number(v)
    .toLocaleString('en-US', { minimumFractionDigits: digits, maximumFractionDigits: digits })
    .replace(/,/g, ' ');

// ---- copy buttons -------------------------------------------------------------

async function copyText(text) {
  try {
    await navigator.clipboard.writeText(text);
    return true;
  } catch {
    const ta = document.createElement('textarea');
    ta.value = text;
    ta.setAttribute('readonly', '');
    ta.className = 'sr-only';
    document.body.append(ta);
    ta.select();
    const ok = document.execCommand?.('copy') ?? false;
    ta.remove();
    return ok;
  }
}

document.addEventListener('click', async (e) => {
  const btn = e.target.closest?.('[data-copy-target]');
  if (!btn) return;
  const target = $(btn.dataset.copyTarget);
  if (!target) return;
  const ok = await copyText('value' in target ? target.value : target.textContent);
  const label = btn.textContent;
  btn.textContent = ok ? 'Copied' : 'Press ⌘C';
  btn.classList.toggle('is-done', ok);
  setTimeout(() => {
    btn.textContent = label;
    btn.classList.remove('is-done');
  }, 1600);
});

// ---- hero drawing ---------------------------------------------------------------

const toggleHidden = $('toggle-hidden');
const views = document.querySelectorAll('.art-switch button');
for (const view of views) {
  view.addEventListener('click', () => {
    for (const button of views) {
      button.setAttribute('aria-pressed', String(button === view));
      $(button.getAttribute('aria-controls')).hidden = button !== view;
    }
    toggleHidden.hidden = $('sheet').hidden;
  });
}
toggleHidden?.addEventListener('click', () => {
  const on = toggleHidden.getAttribute('aria-pressed') !== 'true';
  toggleHidden.setAttribute('aria-pressed', String(on));
  document.querySelector('#sheet .drawing')?.classList.toggle('no-hidden', !on);
});

// ---- tabs (WAI-ARIA tabs pattern, automatic activation) -------------------------

function tabs(list, onSelect) {
  const items = [...list.querySelectorAll('[role="tab"]')];
  const select = (tab, focus) => {
    for (const t of items) {
      const on = t === tab;
      t.setAttribute('aria-selected', String(on));
      t.tabIndex = on ? 0 : -1;
    }
    if (focus) tab.focus();
    onSelect(tab);
  };
  list.addEventListener('click', (e) => {
    const tab = e.target.closest('[role="tab"]');
    if (tab) select(tab, false);
  });
  list.addEventListener('keydown', (e) => {
    const i = items.indexOf(document.activeElement);
    if (i < 0) return;
    const next = { ArrowRight: i + 1, ArrowLeft: i - 1, Home: 0, End: items.length - 1 }[e.key];
    if (next === undefined) return;
    e.preventDefault();
    select(items[(next + items.length) % items.length], true);
  });
}

const installTabs = $('install-tabs');
if (installTabs) {
  tabs(installTabs, (tab) => {
    for (const t of installTabs.querySelectorAll('[role="tab"]')) {
      $(t.getAttribute('aria-controls')).hidden = t !== tab;
    }
  });
}

// ---- kernel client --------------------------------------------------------------

class KernelClient {
  constructor() {
    this.worker = null;
    this.ready = null;
    this.pending = new Map();
    this.nextId = 1;
    this.onProgress = null;
  }

  load() {
    if (this.ready) return this.ready;
    this.ready = new Promise((resolve, reject) => {
      let worker;
      try {
        worker = new Worker(new URL('./kernel-worker.js', import.meta.url), { type: 'module' });
      } catch (err) {
        reject(err);
        return;
      }
      this.worker = worker;
      worker.onmessage = ({ data: msg }) => {
        if (msg.type === 'progress') this.onProgress?.(msg);
        else if (msg.type === 'ready') resolve(msg);
        else if (msg.type === 'fatal') reject(new Error(msg.error.message));
        else {
          const p = this.pending.get(msg.id);
          if (!p) return;
          this.pending.delete(msg.id);
          if (msg.type === 'failed') p.reject(Object.assign(new Error(msg.error.message), msg.error));
          else p.resolve(msg);
        }
      };
      worker.onerror = (e) => {
        e.preventDefault?.();
        const err = new Error(e.message || 'The kernel worker stopped.');
        reject(err);
        for (const p of this.pending.values()) p.reject(err);
        this.pending.clear();
      };
      const base = new URL(data.kernelBase, location.href).href;
      worker.postMessage({ type: 'init', base, total: data.wasmBytes });
    });
    this.ready.catch(() => {
      this.worker?.terminate();
      this.worker = null;
      this.ready = null;
    });
    return this.ready;
  }

  call(message) {
    const id = this.nextId++;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.worker.postMessage({ ...message, id });
    });
  }
}

const kernel = new KernelClient();

// ---- demo ------------------------------------------------------------------------

// Match the viewer's face colours: steel planes, iris cylinders.
const KIND_SWATCH = { plane: '#dbe2e6', cylinder: '#8092ff' };
const OTHER_SWATCH = '#9edbcc';

const demo = {
  params: { ...DEFAULTS },
  live: false,
  building: false,
  queued: false,
  highlight: null,
  viewer: null,
};

const status = $('demo-status');
const setStatus = (text, error = false) => {
  if (!status) return;
  status.textContent = text;
  status.classList.toggle('is-error', error);
};

function renderParamRows() {
  const rows = $('param-rows');
  if (!rows) return;
  for (const [key, lim] of Object.entries(LIMITS)) {
    const row = document.createElement('div');
    row.className = 'param';
    const id = `p-${key}`;
    row.innerHTML = `<label for="${id}">${lim.label}</label>
<span class="param-num"><input type="number" id="${id}-n" inputmode="decimal" aria-label="${lim.label} in millimetres" min="${lim.min}" max="${lim.max}" step="${lim.step}"><span aria-hidden="true">mm</span></span>
<input type="range" id="${id}" min="${lim.min}" max="${lim.max}" step="${lim.step}" aria-valuetext="">`;
    rows.append(row);
    const range = row.querySelector('input[type="range"]');
    const num = row.querySelector('input[type="number"]');
    range.addEventListener('input', () => {
      setParam(key, Number(range.value), { fromRange: true });
    });
    num.addEventListener('change', () => {
      if (num.value === '' || !Number.isFinite(Number(num.value))) {
        num.value = demo.params[key];
        return;
      }
      setParam(key, Number(num.value));
      num.value = demo.params[key];
    });
    num.addEventListener('blur', () => {
      num.value = demo.params[key];
    });
  }
  syncInputs();
}

function syncInputs() {
  for (const [key, lim] of Object.entries(LIMITS)) {
    const range = $(`p-${key}`);
    const num = $(`p-${key}-n`);
    if (!range) continue;
    const v = demo.params[key];
    range.value = v;
    if (document.activeElement !== num) num.value = v;
    range.setAttribute('aria-valuetext', `${v} millimetres`);
    range.style.setProperty('--fill', `${((v - lim.min) / (lim.max - lim.min)) * 100}%`);
  }
  const code = $('part-code');
  if (code) code.textContent = codeFor(demo.params);
}

function setParam(key, value, { fromRange = false } = {}) {
  demo.params = { ...demo.params, [key]: value };
  const num = $(`p-${key}-n`);
  if (fromRange && num) num.value = value;
  const { params, notes } = constrain(demo.params);
  const list = $('clamp-notes');
  if (list) list.replaceChildren(...notes.map((n) => Object.assign(document.createElement('li'), { textContent: n.text })));
  demo.params = params;
  syncInputs();
  if (demo.live) requestBuild();
}

function requestBuild() {
  if (demo.building) {
    demo.queued = true;
    return;
  }
  demo.building = true;
  demo.queued = false;
  const params = { ...demo.params };
  setStatus('Rebuilding…');
  kernel
    .call({ type: 'build', params })
    .then((msg) => {
      showResult(msg.mesh, msg.stats, true);
      setStatus('');
    })
    .catch((err) => {
      const where = err.step ? `${err.step} — ` : '';
      setStatus(`Kernel refused: ${where}${err.code ?? 'error'} (${err.category ?? 'internal'}). ${err.message}`, true);
    })
    .finally(() => {
      demo.building = false;
      if (demo.queued) requestBuild();
    });
}

function displayPart(mesh) {
  if (!demo.viewer) return;
  demo.viewer.setMesh(mesh);
  $('viewport').hidden = false;
  $('viewport-fallback').hidden = true;
}

function showResult(mesh, stats, live) {
  displayPart(mesh);
  $('m-volume').textContent = group(stats.volume, 2);
  $('m-expected').textContent = group(stats.expected, 2);
  const rel = Math.abs(stats.volume - stats.expected) / Math.max(1, Math.abs(stats.expected));
  $('m-volume').classList.toggle('is-match', rel < 1e-9);
  $('m-area').textContent = group(stats.area, 2);
  $('m-valid').textContent = String(stats.validationErrors);
  $('m-bbox').textContent = bboxText(stats.bbox);
  renderCensus(stats.census);
  if (live) {
    const steps = stats.steps.map((s) => `${s.label} ${s.ms.toFixed(1)}`).join(' · ');
    $('m-timing').textContent = `In this browser, ms: ${steps} · measure ${stats.measureMs.toFixed(1)} · mesh ${stats.meshMs.toFixed(1)} · ${stats.triangles} triangles`;
  }
}

function bboxText(b) {
  return [b[3] - b[0], b[4] - b[1], b[5] - b[2]].map((v) => Number(v.toFixed(2))).join(' × ');
}

function renderCensus(census) {
  const box = $('m-census');
  if (!box) return;
  const buttons = Object.entries(census)
    .sort((a, b) => (KIND_CODES[a[0]] ?? 9) - (KIND_CODES[b[0]] ?? 9))
    .map(([kind, count]) => {
      const b = document.createElement('button');
      b.type = 'button';
      const code = KIND_CODES[kind] ?? 2;
      b.textContent = `${count} ${kind}`;
      b.style.setProperty('--swatch', KIND_SWATCH[kind] ?? OTHER_SWATCH);
      b.setAttribute('aria-pressed', String(demo.highlight === code));
      b.addEventListener('click', () => {
        demo.highlight = demo.highlight === code ? null : code;
        demo.viewer?.setHighlight(demo.highlight);
        for (const other of box.querySelectorAll('button')) other.setAttribute('aria-pressed', 'false');
        b.setAttribute('aria-pressed', String(demo.highlight === code));
      });
      return b;
    });
  box.replaceChildren(...buttons);
}

function syncViewButtons(state) {
  for (const b of document.querySelectorAll('#view-buttons [data-view]')) {
    b.setAttribute('aria-pressed', String(b.dataset.view === state.view));
  }
  $('xray')?.setAttribute('aria-pressed', String(state.xray));
}

async function loadKernel(trigger) {
  const btn = $('load-kernel');
  const bar = $('load-bar');
  const progress = $('load-progress');
  if (btn) btn.disabled = true;
  if (trigger && trigger !== btn) trigger.disabled = true;
  progress.hidden = false;
  progress.classList.add('is-indeterminate');
  kernel.onProgress = ({ phase, received, total }) => {
    if (phase === 'download' && total) {
      progress.classList.remove('is-indeterminate');
      bar.style.width = `${Math.min(100, (received / total) * 100).toFixed(1)}%`;
      setStatus(`Downloading the kernel: ${(received / 1e6).toFixed(1)} of ${(total / 1e6).toFixed(1)} MB`);
    } else if (phase === 'compile') {
      progress.classList.add('is-indeterminate');
      setStatus('Compiling the WebAssembly module…');
    }
  };
  setStatus('Starting the kernel worker…');
  try {
    const { ms } = await kernel.load();
    if (demo.live) return true;
    demo.live = true;
    $('loader').classList.add('is-done');
    $('params-set').disabled = false;
    $('params-note').hidden = true;
    const badge = $('viewport-badge');
    badge.textContent = demo.viewer ? `Live · remus-wasm ${data.version}` : 'Default drawing · live measurements';
    badge.classList.add('is-live');
    setStatus(`Kernel ready in ${(ms / 1000).toFixed(1)} s.`);
    document.dispatchEvent(new Event('kernel-ready'));
    requestBuild();
    return true;
  } catch (err) {
    setStatus(`The kernel could not start in this browser: ${err.message}`, true);
    if (btn) btn.disabled = false;
    progress.hidden = true;
    return false;
  } finally {
    if (trigger && trigger !== btn) trigger.disabled = false;
  }
}

async function initDemo() {
  renderParamRows();
  renderCensus(data.baked?.census ?? {});
  const canvas = $('viewport');
  const fallback = $('viewport-fallback');
  let viewer = null;
  try {
    viewer = canvas ? createViewer(canvas, { onChange: syncViewButtons }) : null;
  } catch {
    viewer = null;
  }
  demo.viewer = viewer;
  $('load-kernel')?.addEventListener('click', () => loadKernel());
  if (!viewer) {
    canvas?.setAttribute('hidden', '');
    fallback.hidden = false;
    for (const b of document.querySelectorAll('.stage-bar button')) b.disabled = true;
    $('viewport-help').textContent = 'This browser has no WebGL 2, so the view is the build-time drawing. Measurements below still come from the kernel.';
    return;
  }

  for (const b of document.querySelectorAll('#view-buttons [data-view]')) {
    b.addEventListener('click', () => viewer?.setView(b.dataset.view));
  }
  $('xray')?.addEventListener('click', () => viewer?.setXray(!viewer.state.xray));
  try {
    const res = await fetch(data.bakedMesh);
    if (!res.ok) return;
    const preview = await res.json();
    if (!demo.live) displayPart(unpackMesh(preview));
  } catch {
    // The drawing is visible by default. A late failure must leave a live view intact.
  }
}

initDemo();

// ---- AI presets -------------------------------------------------------------------

const presetTabs = $('preset-tabs');
if (presetTabs) {
  let current = PRESETS[0];
  const plan = $('plan');
  const result = $('plan-result');
  const label = $('result-label');
  const panel = $('preset-panel');
  // Edits, reset and tab changes invalidate an in-flight run, even if the
  // visitor later switches back to a plan with identical text.
  let revision = 0;
  plan.addEventListener('input', () => {
    revision++;
    label.textContent = 'Edited plan';
    result.textContent = 'Run this plan to see its result.';
  });
  const show = (preset) => {
    revision++;
    current = preset;
    $('preset-prompt').textContent = preset.prompt;
    $('preset-note').textContent = preset.note ?? '';
    plan.value = formatOps(preset.ops);
    result.textContent = formatResult(data.recorded?.[preset.id] ?? '');
    label.textContent = 'Kernel result · recorded at build';
  };
  tabs(presetTabs, (tab) => {
    const preset = PRESETS.find((p) => p.id === tab.dataset.preset);
    panel.setAttribute('aria-labelledby', tab.id);
    if (preset) show(preset);
  });
  $('plan-reset')?.addEventListener('click', () => show(current));
  const run = $('run-plan');
  const idleLabel = run.textContent;
  if (!demo.live) run.textContent = `Load kernel and run (${data.wasmMb} MB)`;
  document.addEventListener('kernel-ready', () => {
    run.textContent = idleLabel;
  });
  run.addEventListener('click', async () => {
    const requested = revision;
    const json = plan.value;
    if (!demo.live) {
      run.textContent = 'Loading kernel…';
      const ok = await loadKernel(run);
      if (!ok) {
        run.textContent = `Load kernel and run (${data.wasmMb} MB)`;
        if (requested === revision) {
          label.textContent = 'Unable to load Remus';
          result.textContent = 'Check your connection and try again.';
        }
        return;
      }
    }
    if (requested !== revision) return;
    run.disabled = true;
    try {
      const msg = await kernel.call({ type: 'batch', json });
      if (requested !== revision) return;
      result.textContent = formatResult(msg.text);
      label.textContent = `Kernel result · run in this browser in ${msg.ms.toFixed(1)} ms`;
    } catch (err) {
      if (requested !== revision) return;
      label.textContent = 'Run failed';
      result.textContent = `The kernel stopped: ${err.message}`;
    } finally {
      run.disabled = false;
    }
  });
}
