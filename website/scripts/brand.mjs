// The Remus identity as vector geometry: the mark (a mint shoulder wrapping
// an iris disc) and the lowercase "remus" wordmark. Every outline is built
// here from lines and circular or elliptic arcs, so the artwork stays exact at
// any size and the build writes the same paths into the page, the favicon and
// the 404 page.

export const COLORS = {
  midnight: '#07121F',
  mint: '#3DE3C1',
  iris: '#8092FF',
  chalk: '#FAF9F0',
};

const n = (v) => {
  const r = Math.round(v * 100) / 100;
  return Object.is(r, -0) ? '0' : String(r);
};

// ---- mark --------------------------------------------------------------------
//
// A 100 × 100 square. The shoulder is an r: a stem and a bar of equal
// thickness, an outer corner of radius 50 and a tighter inner corner, so the
// gap round the disc opens toward the corner as on the identity board. The
// disc meets the right and bottom edges of the square.
//
// `small` is the favicon cut: a thicker shoulder and a smaller disc, so the
// gap still shows at 16 px.

export function markGeometry({ small = false } = {}) {
  const stem = small ? 30 : 28;
  const inner = small ? 26 : 30;
  const r = small ? 29.5 : 33.5;
  const c = 100 - r;
  const shoulder = `M0 100V50A50 50 0 0 1 50 0H100V${stem}H${stem + inner}A${inner} ${inner} 0 0 0 ${stem} ${stem + inner}V100Z`;
  return { shoulder, disc: { cx: c, cy: c, r }, gap: c - r - stem };
}

export function markShapes(opts = {}) {
  const { shoulder, disc } = markGeometry(opts);
  return `<path fill="${COLORS.mint}" d="${shoulder}"/><circle fill="${COLORS.iris}" cx="${disc.cx}" cy="${disc.cy}" r="${disc.r}"/>`;
}

// ---- wordmark ------------------------------------------------------------------
//
// x-height 100 on the baseline y = 100. Vertical strokes are 27 units, the
// horizontal ones thinner (23, 19 in the s) as in a heavy geometric sans.
// Round letters overshoot by 1.5.

const T = 27;
const t = 23;
const O = 1.5;

function glyphR(x) {
  const R = 44.25;
  const w = 62;
  return `M${n(x)} 100V${R}A${R} ${R} 0 0 1 ${n(x + R)} 0H${n(x + w)}V${t}H${n(x + R)}A${R - T} ${R - t} 0 0 0 ${n(x + T)} ${R}V100Z`;
}

const ellipsePoint = (cx, cy, rx, ry, deg) => {
  const a = (deg * Math.PI) / 180;
  return [cx + rx * Math.cos(a), cy + ry * Math.sin(a)];
};

function glyphE(x) {
  const rx = 52;
  const ry = 50 + O;
  const cx = x + rx;
  const cy = 50;
  const irx = rx - T;
  const iry = ry - t;
  const bar = 19;
  const yTop = cy - bar / 2;
  const yBot = cy + bar / 2;
  // Where the bar's edges meet the inner ellipse, and the bar's lower edge
  // meets the outer one on the right.
  const ix = irx * Math.sqrt(1 - ((bar / 2) / iry) ** 2);
  const ox = rx * Math.sqrt(1 - ((bar / 2) / ry) ** 2);
  const term = 33; // the aperture's terminal, degrees below the right-hand horizontal
  const [tox, toy] = ellipsePoint(cx, cy, rx, ry, term);
  const [tix, tiy] = ellipsePoint(cx, cy, irx, iry, term);
  const outer = `M${n(tix)} ${n(tiy)}L${n(tox)} ${n(toy)}A${rx} ${ry} 0 1 1 ${n(cx + ox)} ${n(yBot)}H${n(cx - ix)}A${irx} ${iry} 0 0 0 ${n(tix)} ${n(tiy)}Z`;
  const counter = `M${n(cx - ix)} ${n(yTop)}H${n(cx + ix)}A${irx} ${iry} 0 0 0 ${n(cx - ix)} ${n(yTop)}Z`;
  return outer + counter;
}

function glyphM(x) {
  const w = 150;
  const gap = (w - 3 * T) / 2;
  const s1 = x + T + gap; // middle stem, left edge
  const s2 = x + w - T; // right stem, left edge
  const R = (2 * T + gap) / 2; // arch radius
  const c1 = x + R;
  const c2 = s1 + R;
  const vx = (c1 + c2) / 2;
  const vy = R - Math.sqrt(R * R - (vx - c1) ** 2);
  const irx = R - T;
  const iry = R - t;
  return `M${n(x)} 100V0H${n(c1)}A${n(R)} ${n(R)} 0 0 1 ${n(vx)} ${n(vy)}A${n(R)} ${n(R)} 0 0 1 ${n(c2)} 0A${n(R)} ${n(R)} 0 0 1 ${n(x + w)} ${n(R)}V100H${n(s2)}V${n(R)}A${n(irx)} ${n(iry)} 0 0 0 ${n(s1 + T)} ${n(R)}V100H${n(s1)}V${n(R)}A${n(irx)} ${n(iry)} 0 0 0 ${n(x + T)} ${n(R)}V100Z`;
}

function glyphU(x) {
  const w = 100;
  const R = w / 2;
  return `M${n(x)} 0V${R}A${R} ${R} 0 0 0 ${n(x + R)} 100H${n(x + w)}V0H${n(x + w - T)}V${R}A${R - T} ${R - t} 0 0 1 ${n(x + T)} ${R}V0Z`;
}

function glyphS(x) {
  const ts = 19;
  const Ts = 26;
  const ry = (100 + 2 * O + ts) / 4; // each bowl's outer half-height
  const iry = ry - ts;
  const cx = x + 44;
  const cu = -O + ry;
  const cl = 100 + O - ry;
  const [urx, uirx] = [42, 42 - Ts];
  const [lrx, lirx] = [44, 44 - Ts];
  const a = -36;
  const b = 144;
  const P = (cy, rx, r2, deg) => ellipsePoint(cx, cy, rx, r2, deg).map(n).join(' ');
  return `M${P(cu, uirx, iry, a)}L${P(cu, urx, ry, a)}A${urx} ${n(ry)} 0 1 0 ${n(cx)} ${n(cu + ry)}A${lirx} ${n(iry)} 0 1 1 ${P(cl, lirx, iry, b)}L${P(cl, lrx, ry, b)}A${lrx} ${n(ry)} 0 1 0 ${n(cx)} ${n(cl - ry)}A${uirx} ${n(iry)} 0 1 1 ${P(cu, uirx, iry, a)}Z`;
}

// Advance positions: r, e, m, u, s with optical spacing from the reference.
const LAYOUT = [
  [glyphR, 0],
  [glyphE, 66],
  [glyphM, 179],
  [glyphU, 341],
  [glyphS, 451],
];
export const WORDMARK = { width: 539, top: -O, bottom: 100 + O };

export function wordmarkPath() {
  return LAYOUT.map(([glyph, x]) => glyph(x)).join('');
}

// ---- assemblies ----------------------------------------------------------------

// Symbols for the page's inline sprite: the mark, the small mark and the word.
export function brandSymbols() {
  const top = WORDMARK.top;
  const h = WORDMARK.bottom - top;
  return [
    `<symbol id="mark" viewBox="0 0 100 100">${markShapes()}</symbol>`,
    `<symbol id="wordmark" viewBox="0 ${top} ${WORDMARK.width} ${h}"><path fill="currentColor" fill-rule="evenodd" d="${wordmarkPath()}"/></symbol>`,
  ].join('\n  ');
}

// The horizontal lockup as one standalone SVG: the mark stands on the
// baseline and rises 1.4 x-heights; the word follows half an x-height later.
export function lockupSvg({ word = COLORS.midnight, title = 'remus' } = {}) {
  const s = 1.4;
  const gap = 50;
  const x0 = 100 * s + gap;
  const top = -100 * s + 100;
  const w = x0 + WORDMARK.width;
  const h = WORDMARK.bottom - top;
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 ${n(top)} ${n(w)} ${n(h)}" role="img"><title>${title}</title><g transform="translate(0 ${n(top)}) scale(${s})">${markShapes()}</g><path transform="translate(${n(x0)} 0)" fill="${word}" fill-rule="evenodd" d="${wordmarkPath()}"/></svg>`;
}

// Favicon: the small cut of the mark on a midnight tile, readable on light
// and dark browser chrome alike.
export function faviconSvg() {
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 32 32"><rect width="32" height="32" rx="7" fill="${COLORS.midnight}"/><g transform="translate(6.5 6.5) scale(.19)">${markShapes({ small: true })}</g></svg>\n`;
}

// Square app icon, larger margins for platforms that round the corners.
export function appIconSvg() {
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 180 180"><rect width="180" height="180" fill="${COLORS.midnight}"/><g transform="translate(40 40) scale(1)">${markShapes()}</g></svg>\n`;
}
