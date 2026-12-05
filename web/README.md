# fusion-annotation web UI

A React + TypeScript SPA (Vite) for looking up a gene fusion in a browser,
backed by the REST API in [`../api`](../api). See the root
[README](../README.md#web-ui--rest-api) for how this fits together with the
MCP server.

## Local development

Start the API first (from the repo root):

```bash
pip install -e ".[api]"
python api/app.py          # serves on :8080
```

Then, in this directory:

```bash
npm install
npm run dev                # http://localhost:5173, proxies /api to :8080
```

`vite.config.ts` proxies `/api` and `/health` to `localhost:8080` in dev, so
`VITE_API_BASE_URL` can stay unset locally.

## Configuration

The UI calls the API on its own origin, so there is nothing to configure: the
API container serves it, and in dev Vite proxies `/api` to a local API.
`VITE_API_BASE_URL` (see `.env.example`) is only for pointing a build at a
differently hosted API; Vite inlines it at **build** time, and that API must
allow the UI's origin via CORS.

## Build & deploy

```bash
npm run build               # outputs to dist/
```

The UI has no hosting of its own. [`api/Dockerfile`](../api/Dockerfile) builds
it in a Node stage and copies `dist/` into the API image, where
[`api/app.py`](../api/app.py) serves it at the site root
(`https://fusion-annotation.genomenexus.org/`). It ships with the API on every
published release through
[`deploy-on-release.yml`](../.github/workflows/deploy-on-release.yml), so the UI
and API versions always match. To serve a local build, run
`npm run build` and then `python api/app.py`; the API picks up `web/dist`
automatically (override with `FUSION_ANNOTATION_WEB_DIST`).

## Permalinks

The current lookup's inputs are always synced to the URL's query string
(`five_gene`, `three_gene`, `five_exon`, ... — see `src/lib/types.ts`), so
the address bar is a stateless, shareable permalink: opening it re-runs the
annotation against the live API rather than fetching a stored result.
