// A small WebGL2 viewer for kernel meshes: orthographic camera, clay
// shading by surface kind, thick feature edges, and optional dashed hidden
// edges, like a drawing. Renders on demand only.

const FACE_VS = `#version 300 es
in vec3 aPos; in vec3 aNrm; in float aKind;
uniform mat4 uMVP; uniform mat3 uViewRot;
out vec3 vN; out float vKind;
void main() { vN = uViewRot * aNrm; vKind = aKind; gl_Position = uMVP * vec4(aPos, 1.0); }`;

const FACE_FS = `#version 300 es
precision mediump float;
in vec3 vN; in float vKind; uniform float uHighlight; out vec4 o;
void main() {
  vec3 n = normalize(gl_FrontFacing ? vN : -vN);
  vec3 plane = vec3(0.86, 0.835, 0.78);
  vec3 cyl = vec3(0.47, 0.70, 0.76);
  vec3 other = vec3(0.86, 0.72, 0.50);
  vec3 base = vKind < 0.5 ? plane : (vKind < 1.5 ? cyl : other);
  if (uHighlight >= 0.0) {
    bool on = abs(vKind - uHighlight) < 0.5;
    base = on ? mix(base, vec3(0.894, 0.341, 0.180), 0.55) : mix(base, vec3(0.93, 0.92, 0.89), 0.55);
  }
  vec3 key = normalize(vec3(-0.45, 0.65, 0.62));
  float d = max(dot(n, key), 0.0);
  float banded = floor(d * 4.0 + 0.5) / 4.0;
  float diff = mix(d, banded, 0.35);
  float sky = 0.5 + 0.5 * n.y;
  float rim = pow(1.0 - max(n.z, 0.0), 3.0) * 0.12;
  vec3 c = base * (0.42 + 0.2 * sky + 0.5 * diff) + rim;
  o = vec4(c, 1.0);
}`;

const EDGE_VS = `#version 300 es
in vec3 aA; in vec3 aB; in vec2 aDist; in vec2 aCorner;
uniform mat4 uMVP; uniform vec2 uViewport; uniform float uWidth; uniform float uBias;
out float vDist;
void main() {
  vec4 a = uMVP * vec4(aA, 1.0); vec4 b = uMVP * vec4(aB, 1.0);
  vec2 sa = a.xy * uViewport * 0.5; vec2 sb = b.xy * uViewport * 0.5;
  vec2 dir = sb - sa; float len = length(dir);
  dir = len > 1e-6 ? dir / len : vec2(1.0, 0.0);
  vec2 nrm = vec2(-dir.y, dir.x);
  vec4 p = mix(a, b, aCorner.x);
  vec2 off = nrm * aCorner.y * uWidth * 0.5 + dir * (aCorner.x * 2.0 - 1.0) * uWidth * 0.5;
  p.xy += off * 2.0 / uViewport;
  p.z -= uBias;
  vDist = mix(aDist.x, aDist.y, aCorner.x);
  gl_Position = p;
}`;

const EDGE_FS = `#version 300 es
precision mediump float;
in float vDist; uniform vec4 uColor; uniform float uDash; uniform float uPxPerUnit; out vec4 o;
void main() {
  if (uDash > 0.0 && mod(vDist * uPxPerUnit, uDash) > uDash * 0.55) discard;
  o = uColor;
}`;

const VIEWS = {
  iso: { yaw: -Math.PI / 4 - 0.18, pitch: 0.58 },
  top: { yaw: -Math.PI / 2, pitch: Math.PI / 2 - 1e-4 },
  front: { yaw: -Math.PI / 2, pitch: 0 },
  right: { yaw: 0, pitch: 0 },
};

function compile(gl, vs, fs) {
  const prog = gl.createProgram();
  for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
    const sh = gl.createShader(type);
    gl.shaderSource(sh, src);
    gl.compileShader(sh);
    if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh) ?? 'shader');
    gl.attachShader(prog, sh);
  }
  gl.linkProgram(prog);
  if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(prog) ?? 'link');
  return prog;
}

function lookAt(eye, target, up) {
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const norm = (v) => {
    const l = Math.hypot(v[0], v[1], v[2]) || 1;
    return [v[0] / l, v[1] / l, v[2] / l];
  };
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const z = norm(sub(eye, target));
  const x = norm(cross(up, z));
  const y = cross(z, x);
  // Column-major.
  return [x[0], y[0], z[0], 0, x[1], y[1], z[1], 0, x[2], y[2], z[2], 0, -dot(x, eye), -dot(y, eye), -dot(z, eye), 1];
}

function mul(a, b) {
  const o = new Array(16).fill(0);
  for (let c = 0; c < 4; c++) for (let r = 0; r < 4; r++) for (let k = 0; k < 4; k++) o[c * 4 + r] += a[k * 4 + r] * b[c * 4 + k];
  return o;
}

function ortho(halfW, halfH, near, far) {
  return [1 / halfW, 0, 0, 0, 0, 1 / halfH, 0, 0, 0, 0, -2 / (far - near), 0, 0, 0, -(far + near) / (far - near), 1];
}

export function createViewer(canvas, { onChange } = {}) {
  const gl = canvas.getContext('webgl2', { antialias: true, premultipliedAlpha: true, alpha: true });
  if (!gl) return null;
  let faceProg, edgeProg;
  try {
    faceProg = compile(gl, FACE_VS, FACE_FS);
    edgeProg = compile(gl, EDGE_VS, EDGE_FS);
  } catch {
    return null;
  }

  const state = { yaw: VIEWS.iso.yaw, pitch: VIEWS.iso.pitch, zoom: 1, xray: true, highlight: -1, view: 'iso' };
  let mesh = null;
  let center = [0, 0, 0];
  let radius = 1;
  let frontFace = gl.CCW;
  let frame = 0;

  const faceVao = gl.createVertexArray();
  const edgeVao = gl.createVertexArray();
  const faceBufs = [gl.createBuffer(), gl.createBuffer(), gl.createBuffer()];
  const edgeBuf = gl.createBuffer();
  const edgeIdx = gl.createBuffer();
  let faceCount = 0;
  let edgeIndexCount = 0;

  function attrib(prog, name, buf, size, stride = 0, offset = 0) {
    const loc = gl.getAttribLocation(prog, name);
    if (loc < 0) return;
    gl.bindBuffer(gl.ARRAY_BUFFER, buf);
    gl.enableVertexAttribArray(loc);
    gl.vertexAttribPointer(loc, size, gl.FLOAT, false, stride, offset);
  }

  function upload(m) {
    gl.bindVertexArray(faceVao);
    gl.bindBuffer(gl.ARRAY_BUFFER, faceBufs[0]);
    gl.bufferData(gl.ARRAY_BUFFER, m.positions, gl.STATIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER, faceBufs[1]);
    gl.bufferData(gl.ARRAY_BUFFER, m.normals, gl.STATIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER, faceBufs[2]);
    gl.bufferData(gl.ARRAY_BUFFER, Float32Array.from(m.kinds), gl.STATIC_DRAW);
    attrib(faceProg, 'aPos', faceBufs[0], 3);
    attrib(faceProg, 'aNrm', faceBufs[1], 3);
    attrib(faceProg, 'aKind', faceBufs[2], 1);
    faceCount = m.positions.length / 3;

    // Each segment becomes a screen-space quad: 4 vertices x (A, B, dist, corner).
    const segs = m.edges.length / 8;
    const data = new Float32Array(segs * 4 * 10);
    const index = new Uint32Array(segs * 6);
    const corners = [[0, -1], [0, 1], [1, -1], [1, 1]];
    for (let s = 0; s < segs; s++) {
      const e = m.edges.subarray(s * 8, s * 8 + 8);
      for (let c = 0; c < 4; c++) {
        data.set([e[0], e[1], e[2], e[3], e[4], e[5], e[6], e[7], corners[c][0], corners[c][1]], (s * 4 + c) * 10);
      }
      index.set([s * 4, s * 4 + 1, s * 4 + 2, s * 4 + 2, s * 4 + 1, s * 4 + 3], s * 6);
    }
    gl.bindVertexArray(edgeVao);
    gl.bindBuffer(gl.ARRAY_BUFFER, edgeBuf);
    gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW);
    attrib(edgeProg, 'aA', edgeBuf, 3, 40, 0);
    attrib(edgeProg, 'aB', edgeBuf, 3, 40, 12);
    attrib(edgeProg, 'aDist', edgeBuf, 2, 40, 24);
    attrib(edgeProg, 'aCorner', edgeBuf, 2, 40, 32);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, edgeIdx);
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, index, gl.STATIC_DRAW);
    edgeIndexCount = index.length;
    gl.bindVertexArray(null);
  }

  function fit(m) {
    const p = m.positions;
    const lo = [Infinity, Infinity, Infinity];
    const hi = [-Infinity, -Infinity, -Infinity];
    let vol = 0;
    for (let i = 0; i < p.length; i += 3) {
      for (let k = 0; k < 3; k++) {
        lo[k] = Math.min(lo[k], p[i + k]);
        hi[k] = Math.max(hi[k], p[i + k]);
      }
    }
    for (let i = 0; i < p.length; i += 9) {
      // Signed volume tells us the winding the kernel used.
      vol +=
        p[i] * (p[i + 4] * p[i + 8] - p[i + 5] * p[i + 7]) -
        p[i + 1] * (p[i + 3] * p[i + 8] - p[i + 5] * p[i + 6]) +
        p[i + 2] * (p[i + 3] * p[i + 7] - p[i + 4] * p[i + 6]);
    }
    frontFace = vol >= 0 ? gl.CCW : gl.CW;
    center = lo.map((v, k) => (v + hi[k]) / 2);
    radius = Math.max(1e-6, Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) / 2);
  }

  function matrices() {
    const w = canvas.width;
    const h = canvas.height;
    const aspect = w / Math.max(1, h);
    const halfH = (radius * 1.08) / state.zoom / Math.min(1, aspect);
    const halfW = halfH * aspect;
    const cp = Math.cos(state.pitch);
    const dir = [cp * Math.cos(state.yaw), cp * Math.sin(state.yaw), Math.sin(state.pitch)];
    const eye = center.map((c, k) => c + dir[k] * radius * 4);
    const view = lookAt(eye, center, [0, 0, 1]);
    const proj = ortho(halfW, halfH, radius * 0.5, radius * 8);
    const rot = [view[0], view[1], view[2], view[4], view[5], view[6], view[8], view[9], view[10]];
    return { mvp: mul(proj, view), rot, pxPerUnit: h / (2 * halfH) };
  }

  function draw() {
    frame = 0;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = Math.max(1, Math.round(canvas.clientWidth * dpr));
    const h = Math.max(1, Math.round(canvas.clientHeight * dpr));
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
    gl.viewport(0, 0, w, h);
    gl.clearColor(0, 0, 0, 0);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    if (!mesh) return;
    const { mvp, rot, pxPerUnit } = matrices();

    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LEQUAL);
    gl.depthMask(true);
    gl.disable(gl.BLEND);
    gl.enable(gl.CULL_FACE);
    gl.frontFace(frontFace);
    gl.enable(gl.POLYGON_OFFSET_FILL);
    gl.polygonOffset(1, 1);
    gl.useProgram(faceProg);
    gl.uniformMatrix4fv(gl.getUniformLocation(faceProg, 'uMVP'), false, mvp);
    gl.uniformMatrix3fv(gl.getUniformLocation(faceProg, 'uViewRot'), false, rot);
    gl.uniform1f(gl.getUniformLocation(faceProg, 'uHighlight'), state.highlight);
    gl.bindVertexArray(faceVao);
    gl.drawArrays(gl.TRIANGLES, 0, faceCount);
    gl.disable(gl.POLYGON_OFFSET_FILL);
    gl.disable(gl.CULL_FACE);

    gl.useProgram(edgeProg);
    gl.bindVertexArray(edgeVao);
    const u = (n) => gl.getUniformLocation(edgeProg, n);
    gl.uniformMatrix4fv(u('uMVP'), false, mvp);
    gl.uniform2f(u('uViewport'), w, h);
    gl.uniform1f(u('uPxPerUnit'), pxPerUnit);
    gl.uniform1f(u('uBias'), 2e-4);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    gl.depthMask(false);
    if (state.xray) {
      gl.depthFunc(gl.GREATER);
      gl.uniform1f(u('uWidth'), 1.1 * dpr);
      gl.uniform1f(u('uDash'), 7 * dpr);
      gl.uniform4f(u('uColor'), 0.09 * 0.55, 0.094 * 0.55, 0.106 * 0.55, 0.55);
      gl.drawElements(gl.TRIANGLES, edgeIndexCount, gl.UNSIGNED_INT, 0);
    }
    gl.depthFunc(gl.LEQUAL);
    gl.uniform1f(u('uWidth'), 1.7 * dpr);
    gl.uniform1f(u('uDash'), 0);
    gl.uniform4f(u('uColor'), 0.086, 0.094, 0.106, 1);
    gl.drawElements(gl.TRIANGLES, edgeIndexCount, gl.UNSIGNED_INT, 0);
    gl.depthMask(true);
    gl.bindVertexArray(null);
  }

  const request = () => {
    if (!frame) frame = requestAnimationFrame(draw);
  };
  const changed = () => {
    request();
    onChange?.({ ...state });
  };

  // Interaction: drag to orbit, pinch or focused wheel to zoom, keys.
  const pointers = new Map();
  let pinch = 0;
  canvas.addEventListener('pointerdown', (e) => {
    canvas.setPointerCapture(e.pointerId);
    pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
    canvas.focus({ preventScroll: true });
  });
  canvas.addEventListener('pointermove', (e) => {
    const prev = pointers.get(e.pointerId);
    if (!prev) return;
    pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
    if (pointers.size === 1) {
      state.yaw -= (e.clientX - prev.x) * 0.008;
      state.pitch = Math.max(-1.55, Math.min(1.5707, state.pitch + (e.clientY - prev.y) * 0.008));
      state.view = 'custom';
      changed();
    } else if (pointers.size === 2) {
      const [a, b] = [...pointers.values()];
      const d = Math.hypot(a.x - b.x, a.y - b.y);
      if (pinch) setZoom(state.zoom * (d / pinch));
      pinch = d;
    }
  });
  const release = (e) => {
    pointers.delete(e.pointerId);
    if (pointers.size < 2) pinch = 0;
  };
  canvas.addEventListener('pointerup', release);
  canvas.addEventListener('pointercancel', release);
  canvas.addEventListener(
    'wheel',
    (e) => {
      if (document.activeElement !== canvas && !e.ctrlKey && !e.metaKey) return;
      e.preventDefault();
      setZoom(state.zoom * Math.exp(-e.deltaY * 0.0015));
    },
    { passive: false },
  );
  canvas.addEventListener('keydown', (e) => {
    const step = e.shiftKey ? 0.3 : 0.12;
    const keys = {
      ArrowLeft: () => (state.yaw += step),
      ArrowRight: () => (state.yaw -= step),
      ArrowUp: () => (state.pitch = Math.min(1.5707, state.pitch + step)),
      ArrowDown: () => (state.pitch = Math.max(-1.55, state.pitch - step)),
      '+': () => setZoom(state.zoom * 1.15),
      '=': () => setZoom(state.zoom * 1.15),
      '-': () => setZoom(state.zoom / 1.15),
      '0': () => setView('iso'),
      Home: () => setView('iso'),
      '1': () => setView('iso'),
      '2': () => setView('top'),
      '3': () => setView('front'),
      '4': () => setView('right'),
      h: () => setXray(!state.xray),
    };
    const run = keys[e.key];
    if (!run) return;
    e.preventDefault();
    if (e.key.startsWith('Arrow')) state.view = 'custom';
    run();
    changed();
  });

  function setZoom(z) {
    state.zoom = Math.max(0.4, Math.min(8, z));
    changed();
  }
  function setView(name) {
    const v = VIEWS[name];
    if (!v) return;
    Object.assign(state, v, { view: name, zoom: 1 });
    if (mesh) fit(mesh);
    changed();
  }
  function setXray(on) {
    state.xray = Boolean(on);
    changed();
  }
  function setHighlight(code) {
    state.highlight = code ?? -1;
    request();
  }

  const ro = new ResizeObserver(request);
  ro.observe(canvas);
  canvas.addEventListener('webglcontextlost', (e) => e.preventDefault());

  return {
    setMesh(m, { refit = false } = {}) {
      const first = !mesh;
      mesh = m;
      upload(m);
      const prevRadius = radius;
      fit(m);
      // Keep the scale while parameters change, so a wider plate reads as
      // wider; only grow when the part would leave the frame.
      if (!first && !refit) radius = Math.max(radius, prevRadius);
      request();
    },
    setView,
    setXray,
    setHighlight,
    setZoom,
    get state() {
      return { ...state };
    },
  };
}
