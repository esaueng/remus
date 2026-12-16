import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import { releaseManifest } from './pack-wasm-release.mjs';
import { nextVersion } from './version-wasm-packages.mjs';

// Repository policy runs before the bot can refresh the committed pair.
// Exercise the new build contract without allowing the old packages to ship.
function builtManifest(dir) {
  const pkg = JSON.parse(readFileSync(new URL('../crates/' + dir + '/pkg/package.json', import.meta.url)));
  if (pkg.version === '2026.3.2' && !pkg.files.includes('THIRD-PARTY-NOTICES.txt')) {
    assert.throws(() => releaseManifest(pkg, dir, 'v' + pkg.version), /unexpected package contents/);
    pkg.files.push('THIRD-PARTY-NOTICES.txt');
  }
  return pkg;
}

test('a coordinated patch above the Git refresh survives a changed build and a rehearsal', () => {
  const candidate = '2026.2.2';
  for (const dir of ['wasm', 'wasm-io']) {
    const pkg = builtManifest(dir);
    // Reusing the Git patch for a changed binary would advance past the requested tag.
    const reused = nextVersion('2026.2.1', '2026.2.1', true);
    assert.throws(() => releaseManifest({ ...pkg, version: reused }, dir, 'v2026.2.1'), /tag must match/);
    for (const previous of ['2026.2.0', '2026.2.1']) {
      const refreshed = nextVersion(previous, candidate, true);
      assert.equal(refreshed, candidate);
      const rebuilt = nextVersion(refreshed, candidate, false);
      const manifest = releaseManifest({ ...pkg, version: rebuilt }, dir, 'v' + candidate);
      assert.equal(manifest.version, candidate);
    }
  }
});

for (const [dir, scoped] of [['wasm', '@esaueng/remus'], ['wasm-io', '@esaueng/remus-io']]) {
  const source = builtManifest(dir);
  const tag = 'v' + source.version;
  test(scoped + ' preserves Git package identity and Node/browser entry points', () => {
    const before = structuredClone(source);
    const manifest = releaseManifest(source, dir, tag);
    assert.equal(manifest.name, scoped);
    assert.deepEqual(manifest.exports, before.exports);
    assert.deepEqual(manifest.files.sort(), [...before.files].sort());
    assert.deepEqual(source, before);
  });
  test(scoped + ' rejects mismatched names, tags, incomplete and extra contents', () => {
    assert.throws(() => releaseManifest({ ...source, name: scoped }, dir, tag));
    assert.throws(() => releaseManifest(source, dir, 'v2026.0.0'));
    assert.throws(() => releaseManifest(source, dir, tag + '0'));
    for (const files of [source.files.filter(f => f !== 'NOTICE'), source.files.filter(f => f !== 'THIRD-PARTY-NOTICES.txt'), [...source.files, 'extra']]) {
      assert.throws(() => releaseManifest({ ...source, files }, dir, tag));
    }
  });
}
