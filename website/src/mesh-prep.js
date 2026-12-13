// Turn a kernel solid into display buffers for the viewer: de-indexed
// triangles with a surface kind per vertex, normals smoothed only within a
// face, and feature edges as line segments with distance along each edge.

export const KIND_CODES = { plane: 0, cylinder: 1 };
const kindCode = (kind) => KIND_CODES[kind] ?? 2;

export function displayMesh(kernel, solid, deflection = 0.05) {
  const faces = [...kernel.getSolidFaces(solid)];
  const kinds = faces.map((f) => kernel.getSurfaceType(f));
  const grouped = kernel.tessellateSolidGroupedBinary(solid, deflection);
  const pos = grouped.positions;
  const idx = grouped.indices;
  const offsets = grouped.faceOffsets;
  grouped.free();

  const triCount = idx.length / 3;
  const positions = new Float32Array(triCount * 9);
  const normals = new Float32Array(triCount * 9);
  const kindOut = new Uint8Array(triCount * 3);

  for (let f = 0; f < faces.length; f++) {
    const start = offsets[f];
    const end = offsets[f + 1];
    const code = kindCode(kinds[f]);
    // Smooth normals within this face only (shared vertex ids are reused
    // across faces, so a per-face accumulator keeps creases sharp).
    const acc = new Map();
    for (let i = start; i < end; i += 3) {
      const n = triNormal(pos, idx[i], idx[i + 1], idx[i + 2]);
      for (let j = 0; j < 3; j++) {
        const v = idx[i + j];
        const a = acc.get(v) ?? [0, 0, 0];
        a[0] += n[0];
        a[1] += n[1];
        a[2] += n[2];
        acc.set(v, a);
      }
    }
    for (let i = start; i < end; i++) {
      const v = idx[i];
      positions.set([pos[3 * v], pos[3 * v + 1], pos[3 * v + 2]], 3 * i);
      const a = acc.get(v);
      const len = Math.hypot(a[0], a[1], a[2]) || 1;
      normals.set([a[0] / len, a[1] / len, a[2] / len], 3 * i);
      kindOut[i] = code;
    }
  }

  const lines = kernel.meshEdges(solid, deflection);
  const lp = lines.positions;
  const lo = lines.offsets;
  lines.free();
  const segs = [];
  for (let e = 0; e < lo.length; e++) {
    const a = lo[e];
    const b = e + 1 < lo.length ? lo[e + 1] : lp.length;
    let dist = 0;
    for (let i = a; i + 3 < b; i += 3) {
      const len = Math.hypot(lp[i + 3] - lp[i], lp[i + 4] - lp[i + 1], lp[i + 5] - lp[i + 2]);
      segs.push(lp[i], lp[i + 1], lp[i + 2], lp[i + 3], lp[i + 4], lp[i + 5], dist, dist + len);
      dist += len;
    }
  }

  return {
    positions,
    normals,
    kinds: kindOut,
    edges: new Float32Array(segs),
    triangles: triCount,
    faceCount: faces.length,
  };
}

function triNormal(p, a, b, c) {
  const ux = p[3 * b] - p[3 * a];
  const uy = p[3 * b + 1] - p[3 * a + 1];
  const uz = p[3 * b + 2] - p[3 * a + 2];
  const vx = p[3 * c] - p[3 * a];
  const vy = p[3 * c + 1] - p[3 * a + 1];
  const vz = p[3 * c + 2] - p[3 * a + 2];
  // Area-weighted: no normalisation, so large triangles dominate.
  return [uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx];
}

/** Compact, JSON-safe form for the build-time fallback mesh. */
export function packMesh(mesh) {
  const q = (arr, d) => Array.from(arr, (v) => Number(v.toFixed(d)));
  return {
    positions: q(mesh.positions, 3),
    normals: q(mesh.normals, 3),
    kinds: Array.from(mesh.kinds),
    edges: q(mesh.edges, 3),
    triangles: mesh.triangles,
    faceCount: mesh.faceCount,
  };
}

export function unpackMesh(json) {
  return {
    positions: Float32Array.from(json.positions),
    normals: Float32Array.from(json.normals),
    kinds: Uint8Array.from(json.kinds),
    edges: Float32Array.from(json.edges),
    triangles: json.triangles,
    faceCount: json.faceCount,
  };
}
