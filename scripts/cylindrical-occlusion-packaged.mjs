import assert from 'node:assert/strict';

const DEFLECTION = 0.02;

function transform(kernel, solid, matrix) {
  const [result] = JSON.parse(kernel.executeBatchV2(JSON.stringify([
    { op: 'transform', args: { solid, matrix } },
  ])));
  assert.ok(Object.hasOwn(result, 'ok'), JSON.stringify(result));
  return solid;
}

function cylinder(kernel, radius, height, x, y, z) {
  return transform(kernel, kernel.makeCylinder(radius, height), [
    1, 0, 0, x, 0, 1, 0, y, 0, 0, 1, z, 0, 0, 0, 1,
  ]);
}

function project(kernel, method, solid, dy, dz, hidden = true) {
  return JSON.parse(kernel[method](solid, 0, 0, 0, 0, dy, dz, 1, 0, 0, hidden, DEFLECTION));
}

function assertPipeIntersections(kernel) {
  const pipe = transform(kernel, kernel.makeCylinder(10, 40), [
    0, 0, 1, -20, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 1,
  ]);
  for (const [op, z] of [['fuse', 8], ['cut', -15]]) {
    const solid = kernel[op](pipe, cylinder(kernel, 3, 30, 0, 0, z));
    const out = project(kernel, 'projectEdges', solid, 1, -1);
    function onVisibleIntersection(x, projectedY) {
      if (Math.abs(x) > 3) return false;
      const absY = Math.sqrt(9 - x * x);
      const height = Math.sqrt(100 - absY * absY);
      // Recover the two possible y values on the upper cylinder intersection.
      // The view ray runs out of the pipe, and also out of the boss for a fuse.
      return [-absY, absY].some((y) => (op === 'cut' || y < -0.1)
        && Math.abs(projectedY - (y + height) / Math.SQRT2) < 1e-4);
    }
    let visible = 0;
    for (const [lines, hidden] of [[out.visible, false], [out.hidden, true]]) {
      for (const line of lines) {
        for (let i = 0; i + 3 < line.length; i += 2) {
          if (onVisibleIntersection(line[i], line[i + 1])
              && onVisibleIntersection(line[i + 2], line[i + 3])) {
            assert.equal(hidden, false, `${op}, hidden intersection at (${line[i]}, ${line[i + 1]})`);
            visible++;
          }
        }
      }
    }
    assert.ok(visible > 20, `${op}, checked ${visible} visible segments`);
  }
}

function assertBossCapTransitions(kernel) {
  const plate = kernel.makeBox(200, 200, 2);
  const solid = kernel.fuse(plate, cylinder(kernel, 40, 25, 100, 100, 1));
  const expectedHalfWidth = Math.sqrt(1200);
  for (const sign of [1, -1]) {
    const rearY = (0.3 * (sign === 1 ? 200 : 0) + sign * 2) / Math.hypot(1, 0.3);
    const out = project(kernel, 'projectEdges', solid, sign, -0.3);
    const runs = out.hidden.filter((line) =>
      line.every((v, i) => i % 2 === 0 || Math.abs(v - rearY) < 1e-8));
    assert.equal(runs.length, 1);
    assert.ok(Math.abs(Math.min(runs[0][0], runs[0][2]) - (100 - expectedHalfWidth)) <= DEFLECTION);
    assert.ok(Math.abs(Math.max(runs[0][0], runs[0][2]) - (100 + expectedHalfWidth)) <= DEFLECTION);
  }
}

function translatedTiltPose() {
  const cz = Math.cos(0.7);
  const sz = Math.sin(0.7);
  const cx = Math.cos(0.4);
  const sx = Math.sin(0.4);
  return {
    origin: [3000, -1000, 700],
    rows: [[cz, -sz * cx, sz * sx], [sz, cz * cx, -cz * sx], [0, sx, cx]],
  };
}

function assertTiltedCapVisibility(kernel) {
  function unit([x, y, z]) {
    const length = Math.hypot(x, y, z);
    return [x / length, y / length, z / length];
  }
  const cy = Math.cos(1.1);
  const sy = Math.sin(1.1);
  const poses = [
    { origin: [0, 0, 0], rows: [[1, 0, 0], [0, 1, 0], [0, 0, 1]] },
    translatedTiltPose(),
    { origin: [-2e5, 1e5, 3e4], rows: [[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]] },
  ];
  for (const slope of [0.5, 0.2]) {
    for (const { origin, rows } of poses) {
      const cylinder = kernel.makeCylinder(10, 40);
      const [, solid] = kernel.split(cylinder, 0, 0, 20, 0, -slope, 1);
      assert.ok(Math.abs(kernel.volume(solid, DEFLECTION) - 2000 * Math.PI) < 1e-5);
      const rims = Array.from(kernel.getSolidEdges(solid))
        .filter((edge) => kernel.getEdgeCurveType(edge) === 'ELLIPSE');
      assert.equal(rims.length, 2);
      const samples = rims.map((edge) => kernel.sampleEdge(edge, DEFLECTION));
      const rotate = ([x, y, z]) => rows.map(([a, b, c]) => a * x + b * y + c * z);
      transform(kernel, solid, [...rows.flatMap((row, i) => [...row, origin[i]]), 0, 0, 0, 1]);
      for (const d of [[0.01, 0, -1], [0.02, 0.01, -1], [0.05, 0.02, -1],
        [0, 0.1, -1], [0.02, -0.01, 1]]) {
        const [nx, ny, nz] = unit(d);
        const [xx, xy, xz] = unit([1 - nx * nx, -nx * ny, -nx * nz]);
        const yx = xy * nz - xz * ny;
        const yy = xz * nx - xx * nz;
        const yz = xx * ny - xy * nx;
        const out = JSON.parse(kernel.projectEdges(
          solid, ...origin, ...rotate(d), ...rotate([1, 0, 0]), true, DEFLECTION,
        ));
        let visible = 0;
        let hidden = 0;
        for (const rim of samples) {
          const xyPoints = [];
          for (let i = 0; i < rim.length; i += 3) {
            const [x, y, z] = rim.slice(i, i + 3);
            assert.ok(Math.abs(Math.hypot(x, y) - 10) < 1e-7);
            assert.ok(Math.abs(z - 20 - slope * y) < 1e-7);
            xyPoints.push(xx * x + xy * y + xz * z, yx * x + yy * y + yz * z);
          }
          for (let i = 0; i + 3 < xyPoints.length; i += 2) {
            const j = i * 1.5;
            // The midpoint of the circular chord has the same radial
            // direction as the on-curve probe.
            const intoWall = (rim[j] + rim[j + 3]) * d[0] + (rim[j + 1] + rim[j + 4]) * d[1];
            const intoCap = d[2] - slope * d[1];
            if (intoCap > 0 && Math.abs(intoWall) < 1e-5) continue;
            const expectedHidden = intoCap > 0 && intoWall > 0;
            const segment = xyPoints.slice(i, i + 4);
            const containsSegment = (line) => {
              for (let k = 0; k + 3 < line.length; k += 2) {
                if (segment.every((value, q) => Math.abs(value - line[k + q]) < 1e-8)) return true;
              }
              return false;
            };
            const label = `slope ${slope}, origin ${origin}, view ${d}, rim segment ${i / 2}`;
            assert.equal(out.hidden.some(containsSegment), expectedHidden, label);
            assert.equal(out.visible.some(containsSegment), !expectedHidden, label);
            if (expectedHidden) hidden++;
            else visible++;
          }
        }
        assert.ok(visible > 20);
        assert.equal(hidden > 20, d[2] > 0);
      }
    }
  }
}

function assertCapClassification(kernel) {
  const s = Math.sin(0.4);
  const c = Math.cos(0.4);
  const blank = kernel.fuse(kernel.makeBox(40, 40, 10), cylinder(kernel, 20, 10, 40, 20, 0));
  const drill = transform(kernel, kernel.makeCylinder(3, 40), [
    1, 0, 0, 20, 0, c, -s, 20, 0, s, c, -10, 0, 0, 0, 1,
  ]);
  const plate = kernel.cut(blank, drill);
  kernel.unifyFaces(plate);
  assert.ok(Array.from(kernel.getSolidEdges(plate))
    .filter((edge) => kernel.getEdgeCurveType(edge) === 'ELLIPSE').length >= 2);
  const { origin, rows } = translatedTiltPose();
  const placed = ([x, y, z]) => rows.map(([a, b, c], i) => origin[i] + a * x + b * y + c * z);
  for (const move of [false, true]) {
    if (move) transform(kernel, plate, [...rows.flatMap((row, i) => [...row, origin[i]]), 0, 0, 0, 1]);
    for (let i = 0; i < 64; i++) {
      const angle = 2 * Math.PI * i / 64;
      for (const r of [2.9995, 3.0005]) {
        for (const z of [-0.004, 0.004, 9.996, 10.004]) {
          const p = [20 + r * Math.cos(angle), 20 + (r * Math.sin(angle) - (z + 10) * s) / c, z];
          const expected = r > 3 && z > 0 && z < 10 ? 'inside' : 'outside';
          assert.equal(kernel.classifyPoint(plate, ...(move ? placed(p) : p), 1e-7), expected);
        }
      }
    }
  }

  for (const slope of [0.5, 0.2]) {
    const [, solid] = kernel.split(kernel.makeCylinder(10, 40), 0, 0, 20, 0, -slope, 1);
    transform(kernel, solid, [1, 0, 0, 1e8, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]);
    for (let i = 0; i < 64; i++) {
      const angle = 2 * Math.PI * i / 64;
      for (const r of [9.9995, 10.0005]) {
        const x = 1e8 + r * Math.cos(angle);
        const y = r * Math.sin(angle);
        for (const dz of [-0.004, 0.004]) {
          const expected = r < 10 && dz < 0 ? 'inside' : 'outside';
          assert.equal(kernel.classifyPoint(solid, x, y, 20 + slope * y + dz, 1e-7), expected);
        }
      }
    }
  }
}

export function runCylindricalOcclusionPackaged({ RemusKernel }) {
  const kernel = new RemusKernel();
  const plate = kernel.makeBox(40, 40, 10);
  const hole = kernel.cut(plate, cylinder(kernel, 2, 30, 20, 20, -10));
  const isRim = (line) => line.length > 4
    && line[0] === line.at(-2) && line[1] === line.at(-1);
  for (const sign of [1, -1]) {
    const axial = project(kernel, 'projectEdges', hole, 0, sign);
    assert.equal(axial.visible.filter(isRim).length, 2);
    assert.equal(axial.hidden.filter(isRim).length, 0);

    const viewY = (y, z, dy) => sign * (y + dy * z) / Math.hypot(1, dy);
    const nearZ = sign === 1 ? 10 : 0;
    const farZ = 10 - nearZ;
    const edges = project(kernel, 'projectEdges', hole, sign, -sign);
    for (const [lines, z] of [[edges.visible, nearZ], [edges.hidden, farZ]]) {
      const rims = lines.filter(isRim);
      assert.equal(rims.length, 1, `view sign ${sign}, rim at z=${z}`);
      for (let i = 0; i < rims[0].length; i += 2) {
        assert.ok(Math.hypot(rims[0][i] - 20, rims[0][i + 1] - viewY(20, z, 1)) <= 2 + 1e-8);
      }
    }
    const visibleOnly = project(kernel, 'projectEdges', hole, sign, -sign, false);
    assert.deepEqual(visibleOnly.visible, edges.visible);
    assert.deepEqual(visibleOnly.hidden, []);

    const shallow = project(kernel, 'projectEdges', hole, sign * 0.2, -sign);
    const farY = viewY(20, farZ, 0.2);
    const unprojectY = (y) => (y - farY) * sign * Math.hypot(1, 0.2);
    const isFarRim = (x, y) => Math.abs(Math.hypot(x - 20, unprojectY(y)) - 2) < 1e-8;
    for (const [lines, hidden] of [[shallow.visible, false], [shallow.hidden, true]]) {
      let count = 0;
      for (const line of lines.filter((line) => line.length > 4)) {
        for (let i = 0; i + 3 < line.length; i += 2) {
          const [ax, ay, bx, by] = line.slice(i, i + 4);
          if (!isFarRim(ax, ay) || !isFarRim(bx, by)) continue;
          const x = ax + bx - 40;
          const y = unprojectY(ay) + unprojectY(by);
          const scale = 2 / Math.hypot(x, y);
          assert.equal(hidden, Math.hypot(x * scale, y * scale - sign * 2) > 2);
          count++;
        }
      }
      assert.ok(count > 0, `view sign ${sign}, hidden=${hidden}`);
    }

    const boreRulings = project(kernel, 'projectSilhouettes', hole, sign, -sign);
    assert.deepEqual(boreRulings.visible, []);
    assert.equal(boreRulings.hidden.length, 2);
    const args = {
      solid: hole, originX: 0, originY: 0, originZ: 0,
      dirX: 0, dirY: sign, dirZ: -sign, xAxisX: 1, xAxisY: 0, xAxisZ: 0,
      hiddenLines: true, deflection: DEFLECTION,
    };
    const [batchEdges, batchRulings] = JSON.parse(kernel.executeBatchV2(JSON.stringify([
      { op: 'projectEdges', args }, { op: 'projectSilhouettes', args },
    ])));
    assert.deepEqual(batchEdges.ok, edges);
    assert.deepEqual(batchRulings.ok, boreRulings);

    const planar = project(kernel, 'projectSilhouettes', plate, sign, -sign);
    assert.deepEqual(planar.visible, []);
    assert.deepEqual(planar.hidden, []);
  }

  const base = kernel.makeBox(40, 40, 2);
  const front = cylinder(kernel, 3, 9, 20, 10, 1);
  const rear = cylinder(kernel, 3, 9, 21, 30, 1);
  const bosses = kernel.fuse(kernel.fuse(base, front), rear);
  for (const [sign, hiddenX] of [[1, 18], [-1, 23]]) {
    const out = project(kernel, 'projectSilhouettes', bosses, sign, 0);
    assert.equal(out.visible.length, 3);
    assert.equal(out.hidden.length, 1);
    const line = out.hidden[0];
    for (let i = 0; i < line.length; i += 2) assert.ok(Math.abs(line[i] - hiddenX) < 1e-8);
    assert.ok(Math.abs(Math.abs(line[1] - line.at(-1)) - 8) < 1e-6);
  }

  const boss = kernel.fuse(base, cylinder(kernel, 3, 29, 10, 20, 1));
  for (const sign of [1, -1]) {
    const rearY = (sign === 1 ? 42 : -2) / Math.SQRT2;
    const spans = (lines) => lines
      .filter((line) => line.every((v, i) => i % 2 === 0 || Math.abs(v - rearY) < 1e-8))
      .map((line) => [line[0], line.at(-2)].sort((a, b) => a - b))
      .sort((a, b) => a[0] - b[0]);
    const planar = project(kernel, 'projectEdges', base, sign, -1);
    assert.deepEqual(spans(planar.visible), [[0, 40]]);
    const occluded = project(kernel, 'projectEdges', boss, sign, -1);
    for (const [lines, expected] of [
      [occluded.visible, [[0, 7], [13, 40]]], [occluded.hidden, [[7, 13]]],
    ]) {
      const actual = spans(lines);
      assert.equal(actual.length, expected.length);
      assert.ok(actual.every((span, i) => span.every((x, j) => Math.abs(x - expected[i][j]) < DEFLECTION)));
    }
  }

  assertPipeIntersections(kernel);
  assertBossCapTransitions(kernel);
  assertTiltedCapVisibility(kernel);
  assertCapClassification(kernel);
}
