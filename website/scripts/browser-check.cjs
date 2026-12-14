// Optional smoke test with Playwright and Chromium. Serve the built files to
// this browser context only, including the deployed content security policy.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const { existsSync, readFileSync } = require('node:fs');
const { join } = require('node:path');

const dist = join(__dirname, '../dist');
const origin = 'https://remus.test';
const csp = readFileSync(join(dist, '_headers'), 'utf8').match(/Content-Security-Policy: (.+)/)[1];

// Small text must reach WCAG AA (4.5:1) against the background it sits on.
const CONTRAST_SELECTORS = [
  '.nav a', '.lede', '.eyebrow', '.spec dt', '.spec dd', '.part-name', '.kicker', '.kicker span', '.section-lede',
  '.btn-primary', '.btn-mint', '.loader-note', '.params-note', '.metric-k', '.metric-u', '.stage-help', '.timing',
  '.viewport-badge', '.card p', '.x-k', '.x-code', '.x-n', '.x-link', '.exact figcaption', '.stack-s', '.stack-link',
  '.stack figcaption', '.notes li', '.zcad-foot', '.honesty', '.loop li span:not(.loop-n)', '.io-label', '.io-note',
  '.prompt', '.ticks li', '.tabs [role=tab]', '.steps p', '.install-side p', '.links li', '.role',
  '.crates b', '.tag', '.status td', '.footer-brand p', '.footer-links a', '.footer-fine', '.copy',
];

function contrastFailures(page, selectors) {
  return page.evaluate((selectors) => {
    const parse = (c) => {
      const m = c.match(/rgba?\(([^)]+)\)/);
      if (!m) return null;
      const [r, g, b, a = 1] = m[1].split(/[ ,/]+/).filter(Boolean).map(Number);
      return [r, g, b, a];
    };
    const over = (top, under) => top.slice(0, 3).map((v, i) => v * top[3] + under[i] * (1 - top[3])).concat(1);
    const background = (el) => {
      const layers = [];
      for (let e = el; e; e = e.parentElement) {
        const bg = parse(getComputedStyle(e).backgroundColor);
        if (bg && bg[3] > 0) {
          layers.push(bg);
          if (bg[3] === 1) break;
        }
      }
      return layers.reduceRight((acc, layer) => over(layer, acc), [255, 255, 255, 1]);
    };
    const lum = (c) => {
      const [r, g, b] = c.slice(0, 3).map((v) => {
        const s = v / 255;
        return s <= 0.03928 ? s / 12.92 : ((s + 0.055) / 1.055) ** 2.4;
      });
      return 0.2126 * r + 0.7152 * g + 0.0722 * b;
    };
    const failures = [];
    for (const sel of selectors) {
      const els = [...document.querySelectorAll(sel)].filter((e) => e.getClientRects().length);
      if (!els.length) failures.push(sel + ': not found');
      for (const el of els) {
        const bg = background(el);
        const fg = over(parse(getComputedStyle(el).color), bg);
        const [a, b] = [lum(fg), lum(bg)].sort((x, y) => y - x);
        const ratio = (a + 0.05) / (b + 0.05);
        if (ratio < 4.5) failures.push(`${sel} "${el.textContent.trim().slice(0, 30)}" ${ratio.toFixed(2)}:1`);
      }
    }
    return failures;
  }, selectors);
}

async function check(browser, width) {
  const page = await browser.newPage({ viewport: { width, height: 900 }, reducedMotion: 'reduce' });
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.setDefaultTimeout(15000);
  let release;
  let releasePreview;
  const preview = new Promise(resolve => { releasePreview = resolve; });
  let wasmRequests = 0;
  const gate = new Promise(resolve => { release = resolve; });
  await page.context().route('**/*', async route => {
    const { origin: host, pathname } = new URL(route.request().url());
    if (host !== origin) {
      errors.push('External request to ' + host);
      return route.abort();
    }
    if (pathname.endsWith('.wasm')) {
      wasmRequests++;
      await gate;
    }
    if (width === 1440 && pathname.endsWith('part-default.json')) await preview;
    const file = join(dist, pathname === '/' ? 'index.html' : pathname);
    return route.fulfill(existsSync(file)
      ? { path: file, headers: { 'Content-Security-Policy': csp } }
      : { status: 404, path: join(dist, '404.html'), headers: { 'Content-Security-Policy': csp } });
  });
  await page.goto(origin, { waitUntil: 'domcontentloaded' });
  await page.waitForSelector('#p-width');
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth), width);
  if (process.env.SCREENSHOTS) {
    await page.screenshot({ path: join(process.env.SCREENSHOTS, 'home-' + width + '.png') });
  }
  // The identity: mark and wordmark drawn in the masthead and footer.
  for (const where of ['.masthead', '.footer']) {
    for (const part of ['.brand-mark', '.brand-word']) {
      const box = await page.locator(`${where} ${part}`).boundingBox();
      assert.ok(box && box.width > 20 && box.height > 15, `${where} ${part} renders`);
    }
  }
  assert.deepEqual(await contrastFailures(page, CONTRAST_SELECTORS), []);
  // Each output comes from the B-Rep, including when the cards stack.
  for (const [card, label] of [['.x-step', 'STEP export'], ['.x-mesh', 'Tessellation']]) {
    const branch = page.locator('.x-branch').filter({ has: page.locator(card) });
    const link = branch.locator('.x-link');
    assert.equal(await link.textContent(), label);
    const a = await link.boundingBox();
    const b = await branch.locator(card).boundingBox();
    if (width <= 760) {
      assert.match(await link.evaluate(el => getComputedStyle(el, '::before').content), /B-Rep →/);
      assert.ok(a.y + a.height <= b.y + 1 && Math.abs(a.x - b.x) < 1, label);
    } else {
      assert.ok(a.x + a.width <= b.x && Math.abs(a.y + a.height / 2 - b.y - b.height / 2) < 1, label);
    }
  }
  const flow = await page.locator('.stack').ariaSnapshot();
  assert.match(flow, /ZCAD sends handles and edits to remus-wasm/);
  assert.match(flow, /kernel returns meshes and measurements to ZCAD/);
  assert.match(flow, /remus-wasm sends exact arena documents to the remus-wasm-io translator/);
  const github = page.locator('.nav-gh');
  await github.hover();
  const inverted = await github.evaluate(link => {
    const body = getComputedStyle(document.body);
    const hover = getComputedStyle(link);
    return hover.color === body.backgroundColor && hover.backgroundColor === body.color;
  });
  assert.ok(inverted, 'GitHub hover should use light text on the dark background');
  const features = page.locator('.features');
  await features.locator('summary').click();
  assert.ok(await features.locator('table').isVisible());
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth), width);
  await features.locator('summary').click();
  const toggle = page.locator('#toggle-hidden');
  const solid = page.locator('#solid-art');
  const sheet = page.locator('#sheet');
  const pickView = name => page.locator('.art-switch').getByRole('button', { name }).click();
  assert.ok(await solid.isVisible());
  assert.ok(await toggle.isHidden());
  await page.locator('.art-switch').getByRole('button', { name: 'Drawing' }).press('Enter');
  await page.keyboard.press('Tab');
  assert.ok(await toggle.evaluate(button => button === document.activeElement), 'Tab after Drawing should focus Hidden lines');
  assert.ok(await solid.isHidden());
  assert.ok(await sheet.isVisible());
  if (process.env.SCREENSHOTS && width === 1440) {
    await page.evaluate(() => window.scrollTo(0, 0));
    await page.screenshot({ path: join(process.env.SCREENSHOTS, 'drawing.png') });
  }
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth), width);
  await toggle.click();
  assert.ok(await sheet.locator('.dw-hidden').first().isHidden());
  await pickView('Solid');
  assert.ok(await toggle.isHidden());
  await pickView('Drawing');
  assert.equal(await toggle.getAttribute('aria-pressed'), 'false');
  await toggle.click();
  assert.ok(await sheet.locator('.dw-hidden path').first().isVisible());
  await pickView('Solid');
  assert.equal(wasmRequests, 0);
  const run = page.locator('#run-plan');
  if (width === 1440) {
    await page.locator('#load-kernel').click();
    assert.ok(await page.locator('#load-kernel').isDisabled());
  }
  await run.click();
  await page.locator('#preset-tab-boss').click();
  const recorded = await page.locator('#plan-result').textContent();
  release();
  await page.waitForSelector('#run-plan:enabled');
  await page.waitForFunction(() => document.querySelector('#m-timing').textContent.includes('browser, ms'));
  assert.match(await page.locator('#result-label').textContent(), /recorded/);
  assert.equal(await page.locator('#plan-result').textContent(), recorded);
  for (const tab of await page.locator('#preset-tabs [role=tab]').all()) {
    await tab.click();
    const expected = await page.locator('#plan-result').textContent();
    await run.click();
    await page.locator('#result-label').filter({ hasText: 'run in this browser' }).waitFor();
    assert.equal(await page.locator('#plan-result').textContent(), expected);
  }
  await page.locator('#plan').fill('[');
  assert.match(await page.locator('#plan-result').textContent(), /Run this plan/);
  await run.click();
  await page.locator('#plan-result').filter({ hasText: 'invalid_json' }).waitFor();
  const volume = await page.locator('#m-volume').textContent();
  await page.locator('#p-width').press('ArrowRight');
  await page.waitForFunction(before => document.getElementById('m-volume').textContent !== before, volume);
  assert.equal(await page.locator('#m-volume').textContent(), await page.locator('#m-expected').textContent());
  assert.equal(await page.locator('#m-valid').textContent(), '0');
  if (width === 1440) {
    const view = page.locator('#viewport');
    await view.waitFor({ state: 'visible' });
    const liveImage = await view.screenshot();
    const loaded = page.waitForResponse(r => r.url().endsWith('part-default.json'));
    releasePreview();
    await (await loaded).finished();
    assert.ok(liveImage.equals(await view.screenshot()), 'late preview replaced live geometry');
  }
  if (process.env.SCREENSHOTS && width === 1440) {
    for (const id of ['demo', 'kernel', 'zcad']) {
      await page.locator('#' + id).evaluate(section => section.scrollIntoView());
      await page.screenshot({ path: join(process.env.SCREENSHOTS, id + '.png') });
    }
  }
  assert.equal(wasmRequests, 1);
  assert.deepEqual(errors, []);
  if (process.env.SCREENSHOTS) {
    await page.evaluate(() => window.scrollTo(0, 0));
    await page.screenshot({ path: join(process.env.SCREENSHOTS, 'full-' + width + '.png'), fullPage: true });
  }

  // The not-found page: branded, readable, no horizontal scroll.
  const missing = await page.goto(origin + '/no-such-part');
  assert.equal(missing.status(), 404);
  assert.match(await page.locator('h1').textContent(), /No such part/);
  assert.ok((await page.locator('.brand-word').boundingBox()).width > 60);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth), width);
  assert.deepEqual(await contrastFailures(page, ['.kicker', '.lede', '.btn-mint', '.btn-ghost', '.nf-label']), []);
  await page.locator('.btn-mint').focus();
  assert.equal(await page.locator('.btn-mint').getAttribute('href'), '/');
  if (process.env.SCREENSHOTS) await page.screenshot({ path: join(process.env.SCREENSHOTS, '404-' + width + '.png') });
  const notFoundErrors = errors.filter(e => !/status of 404/.test(e));
  assert.deepEqual(notFoundErrors, []);
  console.log(width, 'px passed');
  await page.close();
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.CHROME_CHANNEL });
  try {
    for (const width of [1440, 1024, 768, 390, 320]) await check(browser, width);
  } finally {
    await browser.close();
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
