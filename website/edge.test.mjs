import assert from "node:assert/strict";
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

test("the canonical site and local development forward the original request", async () => {
  for (const origin of ["https://remuskernel.com", "http://localhost:8787"]) {
    const request = new Request(origin + "/");
    const assets = { fetch: (incoming) => incoming };
    assert.equal(await worker.fetch(request, { ASSETS: assets }), request);
  }
});
