# Build the web UI. Its API calls are same-origin, so no API URL is baked in. The
# output is plain static files, so this stage always runs on the build machine's own
# architecture instead of being emulated for each target platform.
FROM --platform=$BUILDPLATFORM node:20-slim AS web

WORKDIR /web
COPY web/package.json web/package-lock.json ./
RUN npm ci
COPY web ./
ARG VITE_APP_VERSION=dev
ARG VITE_COMMIT_SHA=
ENV VITE_APP_VERSION=$VITE_APP_VERSION VITE_COMMIT_SHA=$VITE_COMMIT_SHA
RUN npm run build

FROM python:3.12-slim

WORKDIR /app

# Install the package (core + api extras) first for layer caching.
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN pip install --no-cache-dir ".[api]"

COPY api ./api
# api/app.py imports the MCP server, which serves this skill as a prompt/resource
# (single source: .claude/skills/).
COPY server ./server
COPY .claude/skills ./.claude/skills
COPY --from=web /web/dist ./web/dist

ENV PORT=8080
EXPOSE 8080

# uvicorn reads $PORT via api/app.py's __main__ block.
CMD ["python", "api/app.py"]
