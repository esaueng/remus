import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import test from "node:test";
import worker from "./edge.mjs";

test("the public landing page redirects to HTTPS on the apex", async () => {
  for (const origin of [
    "http://remuskernel.com",
    "http://www.remuskernel.com",
    "https://www.remuskernel.com",
  ]) {
    const response = await worker.fetch(new Request(origin + "/?from=zcad"), {});
    assert.equal(response.status, 308);
    assert.equal(response.headers.get("location"), "https://remuskernel.com/?from=zcad");
  }
});

test("HTML keeps its status and cache policy and opts out of proxy changes", async () => {
  // Browser navigations to missing paths must reach the Worker before the
  // static asset binding serves the nearest 404 page.
  const config = JSON.parse(readFileSync(new URL("./wrangler.jsonc", import.meta.url), "utf8"));
  assert.equal(config.assets.not_found_handling, "404-page");
  assert.equal(config.assets.run_worker_first, true);
  for (const [path, status] of [["/", 200], ["/missing-page", 404]]) {
    const headers = { "Content-Type": "text/html; charset=utf-8", "Cache-Control": "public, max-age=0" };
    const assets = { fetch: () => new Response("page", { status, headers }) };
    const request = new Request("https://remuskernel.com" + path, { headers: { "Sec-Fetch-Mode": "navigate" } });
    const result = await worker.fetch(request, { ASSETS: assets });
    assert.equal(result.status, status);
    assert.equal(result.headers.get("cache-control"), "public, max-age=0, no-transform");
    assert.equal(await result.text(), "page");
  }
});

test("the canonical site and local development forward the original request", async () => {
  for (const origin of ["https://remuskernel.com", "http://localhost:8787"]) {
    const request = new Request(origin + "/");
    const asset = new Response(null, { headers: { "Content-Type": "application/wasm" } });
    const assets = { fetch(incoming) {
      assert.equal(incoming, request);
      return asset;
    } };
    assert.equal(await worker.fetch(request, { ASSETS: assets }), asset);
    assert.equal(asset.headers.get("cache-control"), null);
  }
});
