// Render the raster brand images committed in src/ from the vector sources:
// apple-touch-icon.png (180 × 180) and og.png (1200 × 630, the social card).
// Needs Playwright and its Chromium, like scripts/browser-check.cjs. Run it
// after changing scripts/brand.mjs or scripts/illustration.mjs:
//
//   node scripts/render-images.cjs
const { chromium } = require('playwright');
const { join } = require('node:path');
const { pathToFileURL } = require('node:url');

const SRC = join(__dirname, '../src');

(async () => {
  const brand = await import(pathToFileURL(join(__dirname, 'brand.mjs')).href);
  const { illustration } = await import(pathToFileURL(join(__dirname, 'illustration.mjs')).href);
  const { DEFAULTS, constrain } = await import(pathToFileURL(join(SRC, 'part.js')).href);
  const { COLORS } = brand;

  const card = `<!doctype html><meta charset="utf-8"><style>
    html,body{margin:0}
    body{width:1200px;height:630px;background:${COLORS.chalk};color:${COLORS.midnight};font-family:"Inter",system-ui,sans-serif;position:relative;overflow:hidden}
    .grid{position:absolute;inset:0;background-image:linear-gradient(rgba(7,18,31,.06) 1px,transparent 1px),linear-gradient(90deg,rgba(7,18,31,.06) 1px,transparent 1px);background-size:32px 32px;-webkit-mask-image:radial-gradient(ellipse at 72% 55%,#000 30%,transparent 70%)}
    .logo{position:absolute;left:72px;top:64px;width:250px}.logo svg{display:block;width:100%;height:auto}
    h1{position:absolute;left:72px;top:196px;margin:0;font-size:80px;line-height:.98;letter-spacing:-.048em;font-weight:800;width:560px}
    h1 span{color:${COLORS.mint}}
    p{position:absolute;left:74px;top:470px;margin:0;font:500 17px/1.3 ui-monospace,monospace;color:#33404f;letter-spacing:.01em}
    .art{position:absolute;right:-10px;top:70px;width:700px}
    .art-dims text{font:500 16px ui-monospace,monospace;fill:${COLORS.midnight};stroke:${COLORS.chalk};stroke-width:8px;paint-order:stroke}
    .art-dims{stroke:#46525f}
    .bar{position:absolute;left:0;right:0;bottom:0;height:12px;background:linear-gradient(90deg,${COLORS.mint} 0 50%,${COLORS.iris} 50%)}
  </style><div class="grid"></div>
  <div class="logo">${brand.lockupSvg({ word: COLORS.midnight })}</div>
  <h1>Exact geometry<br>for CAD<span>.</span></h1>
  <p>B-Rep kernel · Rust + WebAssembly · Apache-2.0</p>
  <div class="art">${illustration(constrain(DEFAULTS).params)}</div>
  <div class="bar"></div>`;

  const icon = `<!doctype html><style>html,body{margin:0}svg{display:block;width:180px;height:180px}</style>${brand.appIconSvg()}`;

  const browser = await chromium.launch({ channel: process.env.CHROME_CHANNEL });
  try {
    for (const [html, file, width, height] of [[card, 'og.png', 1200, 630], [icon, 'apple-touch-icon.png', 180, 180]]) {
      const page = await browser.newPage({ viewport: { width, height } });
      await page.setContent(html);
      await page.screenshot({ path: join(SRC, file) });
      await page.close();
      console.log(`wrote src/${file}`);
    }
  } finally {
    await browser.close();
  }
})().catch((error) => { console.error(error); process.exitCode = 1; });
