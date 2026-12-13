// Optional smoke test with Playwright and Chromium. Serve the built files to
// this browser context only, including the deployed content security policy.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');

const dist = join(__dirname, '../dist');
const origin = 'https://remus.test';
const csp = readFileSync(join(dist, '_headers'), 'utf8').match(/Content-Security-Policy: (.+)/)[1];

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
    return route.fulfill({
      path: join(dist, pathname === '/' ? 'index.html' : pathname),
      headers: { 'Content-Security-Policy': csp },
    });
  });
  await page.goto(origin, { waitUntil: 'domcontentloaded' });
  await page.waitForSelector('#p-width');
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth), width);
  if (process.env.SCREENSHOTS) {
    await page.screenshot({ path: join(process.env.SCREENSHOTS, 'home-' + width + '.png') });
  }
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
