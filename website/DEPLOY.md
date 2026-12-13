# Deploy remuskernel.com

The site has its own Cloudflare Worker in the Esau account. Only the build
output in `website/dist` is served. The Worker sends visitors who open the
site on HTTP or www to `https://remuskernel.com/`. Every request invokes the
Worker so HTML responses, including custom 404 pages, opt out of proxy
changes. The Worker passes through other assets unchanged.

From a clean checkout of the reviewed commit, run the following in `website/`
with Node.js 22 or newer, npm, and Wrangler 4.

```sh
npm ci
npm run build
npm run check
node --test edge.test.mjs
wrangler deploy --dry-run
```

Check the file list in `dist/` before deploying. When signed into multiple
Cloudflare accounts, select Esau using the account ID from `wrangler whoami`
in the local `CLOUDFLARE_ACCOUNT_ID` environment variable. Confirm the two
custom domains in `wrangler.jsonc` are available or already assigned to
`remuskernel-site`. Never replace a different service.

For an authorized production deployment, run `wrangler deploy` in the same
directory. Verify that the apex serves the new page, that
`https://www.remuskernel.com/?from=zcad` redirects to the apex with its
query intact, and that the interactive example works in a fresh browser.
For a rollback, select the previous verified version from
`wrangler deployments list` and run `wrangler rollback <version-id>`.

Site deployment is independent of Cargo and npm releases.
