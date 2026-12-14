# remuskernel.com

The public site for the Remus kernel. A static site with no runtime dependencies.
It is built with Node from this repository's checkout.

```sh
cd website
npm ci          # no packages; installs nothing but checks the lockfile
npm run build   # writes dist/
npm run check   # checks dist/ and runs the code the site shows
```

Requires Node 20 or later, run inside a Remus checkout. The build reads
`../README.md`, `../crates/wasm/pkg` and `../crates/wasm-io/pkg`.

## What the build does

`scripts/build.mjs` runs the real kernel in Node and fails if anything the site
says does not hold:

- builds the demo part (`src/part.js`), checks its volume against the closed
  form and its validation, and bakes its display mesh and the hero drawing
  (`scripts/drawing.mjs`, from `projectEdges` / `projectSilhouettes`);
- exports the demo part to STEP with `remus-wasm-io` and fails unless every
  cylindrical face is written as a `CYLINDRICAL_SURFACE` and none as a
  B-spline; the kernel section's diagram quotes those counts and one entity;
- runs every AI preset (`src/presets.js`) through `executeBatchV2` and records
  the results shown on the page (the README corner notch must give 5803.65);
- copies the install snippets from the README's Getting Started section and
  checks the pinned version and revision against `crates/remus/README.md`.
  The interactive demo uses the checked-in WebAssembly package, which can
  advance independently of that installation example.
- copies the kernel's browser files to `dist/kernel/<version>/`. The worker
  instantiates them from bytes, so the `.wasm` loads only when a visitor asks.

Output: `dist/index.html`, `dist/404.html`, hashed `dist/assets/<hash>/`,
`dist/kernel/<version>/`, `favicon.svg`, `icon.svg`, `apple-touch-icon.png`,
`og.png`, `robots.txt`, `sitemap.xml`, `_headers`. `dist/` is
ignored by git.

The footer's source rev comes from `WORKERS_CI_COMMIT_SHA` or
`CF_PAGES_COMMIT_SHA`, or else from `git rev-parse HEAD`.

## Identity

The mark (a mint shoulder wrapping an iris disc) and the lowercase `remus`
wordmark are drawn in `scripts/brand.mjs` from lines and arcs. The build
inlines them as SVG symbols, writes the favicon from the same geometry (a
heavier small-size cut so the gap survives at 16 px), and uses the palette
midnight `#07121F`, mint `#3DE3C1`, iris `#8092FF` and chalk `#FAF9F0`. Mint
and iris are fills; coloured text uses the deeper `--mint-ink` and
`--iris-ink`, which keep AA contrast on chalk.

`src/apple-touch-icon.png` and `src/og.png` are rendered from the same sources
with Playwright: run `node scripts/render-images.cjs` after changing the mark
or the illustration, and commit the PNGs.

## Previewing

Pages use absolute paths and a module worker, so open `dist/` through any
static file server rather than `file://`.

## Hosting notes

See [deployment instructions](DEPLOY.md) for the Cloudflare Worker.

- Serve `dist/` as static files. The largest file is the kernel's `.wasm`
  (about 16 MB raw, 6 MB gzipped), under the 25 MiB per-file limit of
  Cloudflare static assets.
- `_headers` sets a CSP (`script-src 'self' 'wasm-unsafe-eval'`; WebAssembly
  needs the latter), `nosniff`, and immutable caching for `/assets/*` and
  `/kernel/*`. A host that ignores `_headers` still serves a working site.
- `404.html` is the not-found page.

## Layout

| Path | Role |
|------|------|
| `src/index.html` | Page template (`{{PLACEHOLDERS}}` filled by the build) |
| `src/404.html` | Not-found page |
| `src/styles.css` | All styles; system fonts only |
| `src/apple-touch-icon.png`, `src/og.png` | Raster icon and social card, rendered by `scripts/render-images.cjs` |
| `src/main.js` | Page behaviour: demo, tabs, presets, copy buttons |
| `src/kernel-worker.js` | Loads the kernel in a worker; builds parts and runs batches |
| `src/viewer.js` | WebGL 2 viewer (orthographic, hidden edges, keyboard) |
| `src/part.js` | Demo part: limits, construction, closed form, shown code |
| `src/mesh-prep.js` | Display mesh and edge buffers from the kernel |
| `src/presets.js` | Preset prompts and batch plans |
| `scripts/build.mjs` | Build |
| `scripts/brand.mjs` | Mark, wordmark, favicon and palette as vector geometry |
| `scripts/render-images.cjs` | Renders the committed PNGs (needs Playwright) |
| `scripts/drawing.mjs` | Hero drawing sheet from kernel projections |
| `scripts/illustration.mjs` | Shaded SVG illustration based on the default part dimensions |
| `scripts/check.mjs` | Post-build checks |

## Browser regression checks

With Playwright and its Chromium browser available locally, run
`node scripts/browser-check.cjs` after the build. Set `CHROME_CHANNEL=chrome`
to use installed Chrome. The optional test intercepts requests in an isolated
browser context. It checks desktop and mobile layouts, solid and drawing views, hidden lines,
the expandable feature table, a delayed kernel load
during a preset switch, all four plans, malformed input and a dimension change.
It also checks that the mark and wordmark render in the masthead and footer,
that small text meets 4.5:1 contrast against its background, and that a
missing path returns the branded 404 page. With `SCREENSHOTS=<dir>` it saves
viewport, section and full-page captures at each width.
