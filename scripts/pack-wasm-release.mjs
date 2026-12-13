// Pack the public pair without changing the Git packages consumed by OpenZCAD.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { copyFileSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const specs = [
  ['wasm', '@esaueng/remus'],
  ['wasm-io', '@esaueng/remus-io'],
];

export function releaseManifest(pkg, directory, tag) {
  const name = specs.find(([dir]) => dir === directory)?.[1];
  assert.ok(name, 'unknown package');
  assert.equal(pkg.name, 'remus-' + directory);
  assert.match(tag, /^v20\d\d\.[1-9]\d*\.(0|[1-9]\d*)$/);
  assert.equal('v' + pkg.version, tag, 'tag must match both built packages');
  const stem = pkg.name.replaceAll('-', '_');
  const files = [stem + '.js', stem + '_bg.js', stem + '_bg.wasm', stem + '.d.ts',
    stem + '_node.cjs', 'LICENSE-APACHE', 'NOTICE'];
  assert.deepEqual([...pkg.files].sort(), [...files].sort(), 'unexpected package contents');
  files.push('THIRD-PARTY-NOTICES.txt');
  return { ...pkg, name, files, repository: { type: 'git', url: 'git+https://github.com/esaueng/remus.git' } };
}

function pack(tag) {
  const out = resolve('target/registry');
  mkdirSync(out, { recursive: true });
  const tarballs = {};
  for (const [dir, name] of specs) {
    const source = resolve('crates', dir, 'pkg');
    const pkg = releaseManifest(JSON.parse(readFileSync(join(source, 'package.json'))), dir, tag);
    const stage = mkdtempSync(join(out, 'stage-'));
    try {
      for (const file of pkg.files) {
        if (file === 'THIRD-PARTY-NOTICES.txt') {
          writeFileSync(join(stage, file), execFileSync('python3', ['scripts/wasm_notices.py', 'remus-' + dir]));
        } else {
          copyFileSync(join(source, file), join(stage, file));
        }
      }
      writeFileSync(join(stage, 'package.json'), JSON.stringify(pkg, null, 2) + '\n');
      const [result] = JSON.parse(execFileSync('npm', [
        'pack', '--ignore-scripts', '--json', '--pack-destination', out,
      ], { cwd: stage }));
      assert.equal(result.name, name);
      assert.equal(result.version, pkg.version);
      assert.deepEqual(result.files.map(f => f.path).sort(), [...pkg.files, 'package.json'].sort());
      tarballs[name] = join(out, result.filename);
    } finally {
      rmSync(stage, { recursive: true, force: true });
    }
  }
  execFileSync(process.execPath, ['scripts/test-wasm-tarball-consumer.mjs'], {
    stdio: 'inherit',
    env: { ...process.env, REMUS_RELEASE_TARBALLS: JSON.stringify(tarballs), REMUS_PACKAGE_SUITE_PART: '' },
  });
  for (const file of Object.values(tarballs)) {
    execFileSync('npm', ['publish', file, '--dry-run', '--ignore-scripts', '--access', 'public'],
      { stdio: 'inherit' });
  }
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) pack(process.argv[2]);
