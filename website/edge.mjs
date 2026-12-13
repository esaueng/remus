export default {
  fetch(request, env) {
    const url = new URL(request.url);
    if (url.hostname === "www.remuskernel.com" ||
        (url.hostname === "remuskernel.com" && url.protocol === "http:")) {
      url.protocol = "https:";
      url.host = "remuskernel.com";
      return Response.redirect(url, 308);
    }

    return env.ASSETS.fetch(request);
  },
};
