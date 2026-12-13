// Build-time engineering drawing of the demo part. Every model line comes
// from the kernel's own hidden-line projection (projectEdges and
// projectSilhouettes); this file only places the views on a sheet and adds
// the frame, centre lines, dimensions and title block.

import { boltInset, fmt } from '../src/part.js';

const SHEET = { w: 840, h: 594 };

function project(kernel, solid, dir, xAxis) {
  const read = (json) => (typeof json === 'string' ? JSON.parse(json) : json);
  const edges = read(kernel.projectEdges(solid, 0, 0, 0, ...dir, ...xAxis, true, 0.02));
  const sil = read(kernel.projectSilhouettes(solid, 0, 0, 0, ...dir, ...xAxis, true, 0.02));
  const toPts = (flat) => {
    const pts = [];
    for (let i = 0; i + 1 < flat.length; i += 2) pts.push([flat[i], flat[i + 1]]);
    return pts;
  };
  return {
    visible: [...edges.visible, ...sil.visible].map(toPts),
    hidden: [...edges.hidden, ...sil.hidden].map(toPts),
  };
}

function simplify(points, eps) {
  if (points.length < 3) return points;
  const [ax, ay] = points[0];
  const [bx, by] = points[points.length - 1];
  const dx = bx - ax;
  const dy = by - ay;
  const len = Math.hypot(dx, dy);
  let worst = 0;
  let at = 0;
  for (let i = 1; i < points.length - 1; i++) {
    const [px, py] = points[i];
    const d = len > 1e-12 ? Math.abs(dy * px - dx * py + bx * ay - by * ax) / len : Math.hypot(px - ax, py - ay);
    if (d > worst) {
      worst = d;
      at = i;
    }
  }
  if (worst <= eps) return [points[0], points[points.length - 1]];
  return [...simplify(points.slice(0, at + 1), eps).slice(0, -1), ...simplify(points.slice(at), eps)];
}

const bounds = (sets) => {
  const b = { x0: Infinity, y0: Infinity, x1: -Infinity, y1: -Infinity };
  for (const set of sets) for (const line of set) for (const [x, y] of line) {
    b.x0 = Math.min(b.x0, x);
    b.y0 = Math.min(b.y0, y);
    b.x1 = Math.max(b.x1, x);
    b.y1 = Math.max(b.y1, y);
  }
  return b;
};

const n2 = (v) => {
  const r = Math.round(v * 100) / 100;
  return Object.is(r, -0) ? '0' : String(r);
};

function pathFor(lines, map) {
  return lines
    .map((line) => {
      const pts = simplify(line.map(map), 0.04);
      return pts.length < 2 ? '' : 'M' + pts.map(([x, y]) => `${n2(x)} ${n2(y)}`).join('L');
    })
    .filter(Boolean);
}

function viewGroup(name, proj, map, extra = '') {
  const hidden = pathFor(proj.hidden, map)
    .map((d) => `<path class="dw-hid" d="${d}"/>`)
    .join('');
  const visible = pathFor(proj.visible, map)
    .map((d) => `<path class="dw-vis" pathLength="1" d="${d}"/>`)
    .join('');
  return `<g class="dw-view" data-view="${name}"><g class="dw-hidden">${hidden}</g>${extra}<g class="dw-visible">${visible}</g></g>`;
}

// ---- annotation helpers (sheet units) -------------------------------------

const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

function arrow(x, y, angle) {
  const l = 7;
  const w = 2.2;
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  const p = (u, v) => `${n2(x + u * c - v * s)} ${n2(y + u * s + v * c)}`;
  return `<path class="dw-arrow" d="M${p(0, 0)}L${p(l, w)}L${p(l, -w)}Z"/>`;
}

function dimH(x1, x2, yRef1, yRef2, yDim, text) {
  const ext = (x, yRef) => {
    const dir = yDim < yRef ? -1 : 1;
    return `<path class="dw-thin" d="M${n2(x)} ${n2(yRef + dir * 3)}V${n2(yDim + dir * 4)}"/>`;
  };
  return `<g class="dw-dim">${ext(x1, yRef1)}${ext(x2, yRef2)}<path class="dw-thin" d="M${n2(x1)} ${n2(yDim)}H${n2(x2)}"/>${arrow(x1, yDim, 0)}${arrow(x2, yDim, Math.PI)}<text class="dw-text" x="${n2((x1 + x2) / 2)}" y="${n2(yDim - 4)}" text-anchor="middle">${esc(text)}</text></g>`;
}

function dimV(y1, y2, xRef1, xRef2, xDim, text) {
  const ext = (y, xRef) => {
    const dir = xDim < xRef ? -1 : 1;
    return `<path class="dw-thin" d="M${n2(xRef + dir * 3)} ${n2(y)}H${n2(xDim + dir * 4)}"/>`;
  };
  const tx = n2(xDim - 4);
  const ty = n2((y1 + y2) / 2);
  return `<g class="dw-dim">${ext(y1, xRef1)}${ext(y2, xRef2)}<path class="dw-thin" d="M${n2(xDim)} ${n2(y1)}V${n2(y2)}"/>${arrow(xDim, y1, Math.PI / 2)}${arrow(xDim, y2, -Math.PI / 2)}<text class="dw-text" x="${tx}" y="${ty}" text-anchor="middle" transform="rotate(-90 ${tx} ${ty})">${esc(text)}</text></g>`;
}

function leader(x, y, angle, len, shelf, text, anchor = 'start') {
  const ex = x + Math.cos(angle) * len;
  const ey = y + Math.sin(angle) * len;
  const sx = ex + shelf;
  const tx = anchor === 'start' ? sx + 3 : sx - 3;
  return `<g class="dw-dim">${arrow(x, y, angle)}<path class="dw-thin" d="M${n2(x)} ${n2(y)}L${n2(ex)} ${n2(ey)}H${n2(sx)}"/><text class="dw-text" x="${n2(tx)}" y="${n2(ey + 3.2)}" text-anchor="${anchor}">${esc(text)}</text></g>`;
}

function centreCross(x, y, r) {
  return `<path class="dw-centre" d="M${n2(x - r)} ${n2(y)}H${n2(x + r)}M${n2(x)} ${n2(y - r)}V${n2(y + r)}"/>`;
}

function frame() {
  const { w, h } = SHEET;
  const m = 14;
  const parts = [
    `<rect class="dw-sheet" x="0" y="0" width="${w}" height="${h}"/>`,
    `<rect class="dw-frame-outer" x="${m}" y="${m}" width="${w - 2 * m}" height="${h - 2 * m}"/>`,
    `<rect class="dw-frame" x="24" y="24" width="${w - 48}" height="${h - 48}"/>`,
  ];
  const cols = 8;
  const rows = 6;
  for (let i = 0; i <= cols; i++) {
    const x = 24 + ((w - 48) * i) / cols;
    if (i > 0 && i < cols) parts.push(`<path class="dw-thin" d="M${n2(x)} ${m}V24M${n2(x)} ${h - 24}V${h - m}"/>`);
    if (i < cols) {
      const cx = 24 + ((w - 48) * (i + 0.5)) / cols;
      parts.push(`<text class="dw-zone" x="${n2(cx)}" y="21.5" text-anchor="middle">${i + 1}</text>`);
      parts.push(`<text class="dw-zone" x="${n2(cx)}" y="${h - 16.5}" text-anchor="middle">${i + 1}</text>`);
    }
  }
  for (let j = 0; j <= rows; j++) {
    const y = 24 + ((h - 48) * j) / rows;
    if (j > 0 && j < rows) parts.push(`<path class="dw-thin" d="M${m} ${n2(y)}H24M${w - 24} ${n2(y)}H${w - m}"/>`);
    if (j < rows) {
      const cy = 24 + ((h - 48) * (j + 0.5)) / rows + 2.5;
      const letter = 'ABCDEF'[j];
      parts.push(`<text class="dw-zone" x="19" y="${n2(cy)}" text-anchor="middle">${letter}</text>`);
      parts.push(`<text class="dw-zone" x="${w - 19}" y="${n2(cy)}" text-anchor="middle">${letter}</text>`);
    }
  }
  // Centring marks.
  parts.push(
    `<path class="dw-mark" d="M${w / 2} ${m}V34M${w / 2} ${h - m}V${h - 34}M${m} ${h / 2}H34M${w - m} ${h / 2}H${w - 34}"/>`,
  );
  return parts.join('');
}

function titleBlock(info) {
  const x = 500;
  const y = 474;
  const w = 316;
  const h = 96;
  const cell = (cx, cy, cw, ch, label, value, cls = '') =>
    `<rect class="dw-cell" x="${cx}" y="${cy}" width="${cw}" height="${ch}"/><text class="dw-label" x="${cx + 4}" y="${cy + 8.5}">${esc(label)}</text><text class="dw-value ${cls}" x="${cx + 4}" y="${cy + ch - 6}">${esc(value)}</text>`;
  // Third-angle projection symbol.
  const sx = x + 244;
  const sy = y + 78;
  const symbol = `<g class="dw-symbol"><path class="dw-vis-static" d="M${sx} ${sy - 7}L${sx + 18} ${sy - 11}V${sy + 11}L${sx} ${sy + 7}Z"/><circle class="dw-vis-static" cx="${sx + 34}" cy="${sy}" r="11"/><circle class="dw-vis-static" cx="${sx + 34}" cy="${sy}" r="6"/><path class="dw-centre" d="M${sx - 4} ${sy}H${sx + 49}"/></g>`;
  return `<g class="dw-title">
${cell(x, y, w, 30, 'TITLE', 'BEARING BLOCK — DEMO PART', 'dw-value-lg')}
${cell(x, y + 30, 120, 22, 'MODELED WITH', `remus-wasm ${info.version}`)}
${cell(x + 120, y + 30, 106, 22, 'UNITS', 'mm · radians')}
${cell(x + 226, y + 30, 90, 22, 'SHEET', '1 / 1')}
${cell(x, y + 52, 120, 22, 'VOLUME (MEASURED)', `${info.volume} mm³`)}
${cell(x + 120, y + 52, 106, 22, 'VALIDATION', `${info.errors} errors`)}
${cell(x, y + 74, 226, 22, 'FACES', info.census)}
<rect class="dw-cell" x="${x + 226}" y="${y + 52}" width="90" height="44"/><text class="dw-label" x="${x + 230}" y="${y + 60.5}">PROJECTION</text>${symbol}
</g>`;
}

/**
 * Draw the sheet. Returns the hero SVG and a standalone isometric SVG used
 * as the demo's no-WebGL fallback.
 */
export function drawSheet(kernel, solid, params, info) {
  const p = params;
  const top = project(kernel, solid, [0, 0, -1], [1, 0, 0]);
  const front = project(kernel, solid, [0, 1, 0], [1, 0, 0]);
  const isoDir = [-1, 1, -0.82];
  const iso = project(kernel, solid, isoDir, [1, 1, 0]);

  // Orthographic views share one scale so projection lines align.
  const height = p.thickness + p.bossHeight;
  const s = Math.min(300 / p.width, 200 / p.depth, 120 / height);
  const ox = 220;
  const topY = 160;
  const frontY = 400;
  const mapTop = ([u, v]) => [ox + s * u, topY - s * v];
  const mapFront = ([u, v]) => [ox + s * u, frontY - s * (v - height / 2)];

  const ib = bounds([iso.visible, iso.hidden]);
  const isoBox = { x0: 452, y0: 56, x1: 800, y1: 452 };
  const si = Math.min((isoBox.x1 - isoBox.x0) / (ib.x1 - ib.x0), (isoBox.y1 - isoBox.y0) / (ib.y1 - ib.y0)) * 0.9;
  const icx = (isoBox.x0 + isoBox.x1) / 2;
  const icy = (isoBox.y0 + isoBox.y1) / 2;
  const mapIso = ([u, v]) => [icx + si * (u - (ib.x0 + ib.x1) / 2), icy - si * (v - (ib.y0 + ib.y1) / 2)];

  const W = p.width * s;
  const D = p.depth * s;
  const inset = boltInset(p);
  const holes = p.bolt > 0
    ? [[-1, -1], [1, -1], [-1, 1], [1, 1]].map(([a, b]) => mapTop([a * (p.width / 2 - inset), b * (p.depth / 2 - inset)]))
    : [];

  // Centre lines for the top view.
  const reach = Math.max(W, D) / 2 + 12;
  const topCentres = [
    `<path class="dw-centre" d="M${n2(ox - W / 2 - 10)} ${topY}H${n2(ox + W / 2 + 10)}M${ox} ${n2(topY - D / 2 - 10)}V${n2(topY + D / 2 + 10)}"/>`,
    ...holes.map(([x, y]) => centreCross(x, y, (p.bolt * s) / 2 + 5)),
  ].join('');
  const frontCentres = `<path class="dw-centre" d="M${ox} ${n2(frontY - (height * s) / 2 - 10)}V${n2(frontY + (height * s) / 2 + 10)}"/>`;
  void reach;

  // Dimensions.
  const dims = [];
  const topEdge = topY - D / 2;
  const leftEdge = ox - W / 2;
  dims.push(dimH(leftEdge, ox + W / 2, topEdge, topEdge, topEdge - 18, fmt(p.width)));
  dims.push(dimV(topY - D / 2, topY + D / 2, leftEdge, leftEdge, leftEdge - 18, fmt(p.depth)));
  const boreR = (p.bore / 2) * s;
  const bossR = (p.boss / 2) * s;
  // Bore callout runs right, out between the bolt holes, to the gap beside the view.
  const a1 = -0.3;
  const reachX = ox + W / 2 + 14;
  const len1 = (reachX - (ox + Math.cos(a1) * boreR)) / Math.cos(a1);
  dims.push(leader(ox + Math.cos(a1) * boreR, topY + Math.sin(a1) * boreR, a1, len1, 8, `Ø${fmt(p.bore)} THRU`));
  const a2 = (-3 * Math.PI) / 4;
  dims.push(leader(ox + Math.cos(a2) * bossR, topY + Math.sin(a2) * bossR, a2, 30, -16, `Ø${fmt(p.boss)}`, 'end'));
  if (holes.length) {
    const [hx, hy] = holes[1];
    const r = (p.bolt / 2) * s;
    const a = Math.PI / 4;
    dims.push(leader(hx + Math.cos(a) * r, hy + Math.sin(a) * r, a, 22, 14, `4× Ø${fmt(p.bolt)} THRU`));
  }
  if (p.corner > 0) {
    const R = p.corner * s;
    const cx = ox + W / 2 - R;
    const cy = topY - D / 2 + R;
    const a = -Math.PI / 4;
    dims.push(
      `<g class="dw-dim"><path class="dw-thin" d="M${n2(cx)} ${n2(cy)}L${n2(cx + Math.cos(a) * (R + 18))} ${n2(cy + Math.sin(a) * (R + 18))}"/>${arrow(cx + Math.cos(a) * R, cy + Math.sin(a) * R, a + Math.PI)}<text class="dw-text" x="${n2(cx + Math.cos(a) * (R + 20) + 2)}" y="${n2(cy + Math.sin(a) * (R + 20))}">R${fmt(p.corner)}</text></g>`,
    );
  }
  const frontRight = ox + W / 2;
  const fTop = frontY - (height * s) / 2;
  const fBottom = frontY + (height * s) / 2;
  const plateTop = fBottom - p.thickness * s;
  dims.push(dimV(plateTop, fBottom, frontRight, frontRight, frontRight + 18, fmt(p.thickness)));
  dims.push(dimV(fTop, fBottom, ox + bossR, frontRight, frontRight + 40, fmt(height)));

  const label = (x, y, text) => `<text class="dw-viewlabel" x="${n2(x)}" y="${n2(y)}" text-anchor="middle">${esc(text)}</text>`;

  const notes = `<g class="dw-notes"><text class="dw-label" x="40" y="500">NOTES</text>
<text class="dw-note" x="40" y="514">1. Model lines are the kernel's hidden-line projection (projectEdges,</text>
<text class="dw-note" x="52" y="525">projectSilhouettes). Hidden lines dashed.</text>
<text class="dw-note" x="40" y="539">2. Measured volume ${esc(info.volume)} mm³; closed form ${esc(info.expected)} mm³.</text>
<text class="dw-note" x="40" y="553">3. Generated when this site was built. Not for manufacture.</text></g>`;

  const body = [
    frame(),
    viewGroup('top', top, mapTop, topCentres),
    viewGroup('front', front, mapFront, frontCentres),
    viewGroup('iso', iso, mapIso),
    `<g class="dw-dims">${dims.join('')}</g>`,
    label(ox, topY + D / 2 + 26, 'TOP'),
    label(ox, fBottom + 20, 'FRONT'),
    label(icx, isoBox.y1 + 6, 'ISOMETRIC'),
    notes,
    titleBlock(info),
  ].join('');

  const hero = `<svg class="drawing" viewBox="0 0 ${SHEET.w} ${SHEET.h}" role="img" aria-labelledby="drawing-title drawing-desc" xmlns="http://www.w3.org/2000/svg"><title id="drawing-title">Engineering drawing of the demo bearing block</title><desc id="drawing-desc">Top, front and isometric views of a ${fmt(p.width)} by ${fmt(p.depth)} millimetre plate with rounded corners, a ${fmt(p.boss)} millimetre boss, a ${fmt(p.bore)} millimetre through-bore and four bolt holes. The model lines were computed by the Remus kernel's hidden-line projection when the site was built.</desc>${body}</svg>`;

  const isoOnly = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="${isoBox.x0 - 10} ${isoBox.y0 - 10} ${isoBox.x1 - isoBox.x0 + 20} ${isoBox.y1 - isoBox.y0 + 20}"><style>path{fill:none;stroke:#16181b;stroke-linecap:round;stroke-linejoin:round}.h{stroke-width:.7;stroke-dasharray:4 3;opacity:.5}.v{stroke-width:1.4}</style>${pathFor(iso.hidden, mapIso).map((d) => `<path class="h" d="${d}"/>`).join('')}${pathFor(iso.visible, mapIso).map((d) => `<path class="v" d="${d}"/>`).join('')}</svg>`;

  return { hero, isoOnly };
}
