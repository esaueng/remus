import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import { releaseManifest } from './pack-wasm-release.mjs';

for (const [dir, scoped] of [['wasm', '@esaueng/remus'], ['wasm-io', '@esaueng/remus-io']]) {
  const source = JSON.parse(readFileSync(new URL('../crates/' + dir + '/pkg/package.json', import.meta.url)));
  const tag = 'v' + source.version;
  test(scoped + ' preserves Git package identity and Node/browser entry points', () => {
    const before = structuredClone(source);
    const manifest = releaseManifest(source, dir, tag);
    assert.equal(manifest.name, scoped);
    assert.deepEqual(manifest.exports, before.exports);
    assert.deepEqual(manifest.files.sort(), [...before.files, 'THIRD-PARTY-NOTICES.txt'].sort());
    assert.deepEqual(source, before);
  });
  test(scoped + ' rejects mismatched names, tags, incomplete and extra contents', () => {
    assert.throws(() => releaseManifest({ ...source, name: scoped }, dir, tag));
    assert.throws(() => releaseManifest(source, dir, 'v2026.0.0'));
    assert.throws(() => releaseManifest(source, dir, tag + '0'));
    for (const files of [source.files.filter(f => f !== 'NOTICE'), [...source.files, 'extra']]) {
      assert.throws(() => releaseManifest({ ...source, files }, dir, tag));
    }
  });
}
