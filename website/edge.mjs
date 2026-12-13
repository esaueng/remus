export default {
  async fetch(request, env) {
    const url = new URL(request.url);
    if (url.hostname === "www.remuskernel.com" ||
        (url.hostname === "remuskernel.com" && url.protocol === "http:")) {
      url.protocol = "https:";
      url.host = "remuskernel.com";
      return Response.redirect(url, 308);
    }

    const asset = await env.ASSETS.fetch(request);
    if (!asset.headers.get("Content-Type")?.startsWith("text/html")) return asset;

    // Prevent the proxy from inserting an analytics beacon into HTML.
    // Leave large binary assets eligible for transport compression.
    const page = new Response(asset.body, asset);
    page.headers.append("Cache-Control", "no-transform");
    return page;
  },
};
