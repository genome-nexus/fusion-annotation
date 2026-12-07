"""Public REST API for fusion-annotation.

A thin FastAPI wrapper around the same annotation engine used by the MCP
server (``server/app.py``): ``fusion_annotation.core.annotate_fusion``, backed
by ``GenomeNexusDataProvider`` by default (set
``FUSION_ANNOTATION_PROVIDER=rest`` to fall back to the Ensembl-backed
``RestDataProvider``, same convention as the MCP server).

This is the backend for the ``web/`` React UI, but is also usable directly —
``GET /api/annotate`` accepts the fusion inputs as query params (so the full
request URL doubles as a shareable, stateless permalink: reopening it just
re-runs the annotation, nothing is persisted server-side) and
``POST /api/annotate`` accepts the same fields as a JSON body for
programmatic callers. Interactive OpenAPI docs are served at ``/api/docs``.

The same process also serves the built web UI at ``/`` and the MCP server
(``server/app.py``) at ``/mcp``, so one container covers all three.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import asynccontextmanager
import importlib.util
import os
from pathlib import Path
import sys
import threading
from typing import Optional

import requests
from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles
from fastapi.responses import PlainTextResponse
from limits import parse as parse_rate_limit
from limits.storage import MemoryStorage
from limits.strategies import MovingWindowRateLimiter
from pydantic import BaseModel, Field, field_validator
from starlette.routing import Route
from slowapi import Limiter, _rate_limit_exceeded_handler
from slowapi.errors import RateLimitExceeded
from slowapi.util import get_remote_address

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from fusion_annotation.core import annotate_fusion  # noqa: E402
from fusion_annotation.gene_curation import (  # noqa: E402
    DEFAULT_CURATION_MODEL,
    GeneCurationUnavailable,
    curate_fusion_genes,
)
from fusion_annotation.provider_factory import make_provider  # noqa: E402


# Per-IP rate limit, e.g. "30/minute" — protects the public deployment from
# abuse without requiring API keys/accounts. Override in production via env var.
RATE_LIMIT = os.environ.get("FUSION_ANNOTATION_RATE_LIMIT", "30/minute")

# Per-IP limit on /mcp, separate from RATE_LIMIT because one annotation is several
# JSON-RPC requests (initialize, tools/list, tools/call) and hosted connectors such
# as Claude.ai reach us from a few shared egress IPs. It keeps an anonymous flood of
# slow tool calls from starving the REST API and web UI that share this process.
MCP_RATE_LIMIT = os.environ.get("FUSION_ANNOTATION_MCP_RATE_LIMIT", "120/minute")

# Comma-separated list of allowed CORS origins. The bundled web UI is served from
# this same origin and needs none; this is for other browser callers. Defaults to
# "*" (open) since this is a public, unauthenticated API.
_cors_origins_env = os.environ.get("FUSION_ANNOTATION_CORS_ORIGINS", "*").strip()
CORS_ORIGINS = [o.strip() for o in _cors_origins_env.split(",") if o.strip()] or ["*"]

limiter = Limiter(key_func=get_remote_address)


def load_mcp_server(path: Path):
    """Import the MCP server module (server/app.py) and return it.

    ``server/`` is not a package and its module is also named ``app``, so it is
    loaded by path under a unique name. It builds its ``FastMCP`` instance (and
    reads ``FUSION_ANNOTATION_ALLOWED_HOSTS``) at import time.
    """
    spec = importlib.util.spec_from_file_location("fusion_annotation_mcp_server", path)
    module = importlib.util.module_from_spec(spec)
    # Registered before exec: FastMCP resolves the tool signatures' postponed
    # annotations through sys.modules.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


mcp_server = load_mcp_server(Path(__file__).resolve().parent.parent / "server" / "app.py")


@asynccontextmanager
async def lifespan(_app: FastAPI):
    # FastAPI does not run a mounted sub-app's lifespan, and the MCP session
    # manager's task group only exists inside run(); without this every /mcp
    # request fails with a 500. run() may be entered once per FastMCP instance.
    async with mcp_server.mcp.session_manager.run():
        yield


app = FastAPI(
    lifespan=lifespan,
    title="fusion-annotation API",
    description=(
        "Annotate a gene fusion at the protein level: reconstructs the chimeric "
        "protein from two partner genes and their exon breakpoints, reports "
        "reading frame / junction residue / retained-or-lost protein domains, "
        "emits an HGVS.p-like junction string, and attaches curated fusion "
        "knowledge (therapies, evidence, disease context) from CIViC. "
        "This is a research/informatics tool, not a diagnostic device."
    ),
    version="0.1.0",
    docs_url="/api/docs",
    openapi_url="/api/openapi.json",
)
app.state.limiter = limiter
app.add_exception_handler(RateLimitExceeded, _rate_limit_exceeded_handler)
app.add_middleware(
    CORSMiddleware,
    allow_origins=CORS_ORIGINS,
    allow_methods=["GET", "POST"],
    allow_headers=["*"],
)


class AnnotateRequest(BaseModel):
    """Same inputs as the MCP `annotate_gene_fusion` tool (server/app.py)."""

    five_gene: str = Field(..., description="5' partner gene symbol, e.g. EML4")
    three_gene: str = Field(..., description="3' partner gene symbol, e.g. ALK")
    five_exon: Optional[int] = Field(
        None, description="Last exon (1-based) contributed by the 5' partner. Give this or five_genomic.")
    three_exon: Optional[int] = Field(
        None, description="First exon (1-based) contributed by the 3' partner. Give this or three_genomic.")
    five_genomic: Optional[str] = Field(
        None, description="Genomic breakpoint on the 5' partner (int, 'chr6:117324415', or HGVS 'g.117324415'). "
                           "Pins the isoform; preferred over five_exon when both are given.")
    three_genomic: Optional[str] = Field(
        None, description="Genomic breakpoint on the 3' partner. Pins the isoform; preferred over three_exon "
                           "when both are given.")
    five_transcript: Optional[str] = Field(
        None, description="Optional Ensembl transcript id for the 5' partner (defaults to canonical).")
    three_transcript: Optional[str] = Field(
        None, description="Optional Ensembl transcript id for the 3' partner.")
    genome_build: str = Field(
        "GRCh38", description="Genome assembly the coordinates/transcripts come from. GRCh38 (default) or GRCh37.")
    species: str = Field(
        "homo_sapiens", description="Species identifier. Non-human species always use RestDataProvider.")
    tumor_type: Optional[str] = Field(
        None,
        description="Optional tumor/cancer type (e.g. 'lung adenocarcinoma') used to bias literature "
                    "curation toward the disease context under review.",
    )

    @field_validator("five_exon", "three_exon", mode="before")
    @classmethod
    def _blank_exon_to_none(cls, value):
        if isinstance(value, str) and not value.strip():
            return None
        return value


class AnnotateResponse(BaseModel):
    interface: dict
    knowledge: dict
    resolved: dict
    warnings: list[str]


class BatchAnnotateRequest(BaseModel):
    fusions: list[AnnotateRequest] = Field(
        ...,
        min_length=1,
        description="Fusion annotations to run in one request.",
    )
    force_gene_curation: bool = Field(
        False,
        description="When true, run per-gene literature curation even if exact fusion literature is sufficient.",
    )


class BatchAnnotateItemResult(BaseModel):
    input: AnnotateRequest
    result: Optional[AnnotateResponse] = None
    error: Optional[str] = None


class BatchAnnotateResponse(BaseModel):
    results: list[BatchAnnotateItemResult]


class GeneCurationResponse(BaseModel):
    fusions: list[dict] = Field(default_factory=list)
    genes: list[dict]


def _batch_worker_count(item_count: int) -> int:
    if item_count <= 1:
        return 1
    configured = os.environ.get("FUSION_ANNOTATION_BATCH_WORKERS")
    if configured:
        return max(1, int(configured))
    return min(8, item_count)


def _annotate_with_provider(provider, params: AnnotateRequest) -> dict:
    return annotate_fusion(
        provider, params.five_gene, params.three_gene,
        five_exon=params.five_exon, three_exon=params.three_exon,
        five_tx=params.five_transcript, three_tx=params.three_transcript,
        five_genomic=params.five_genomic, three_genomic=params.three_genomic)


def _annotate_batch_items(fusions: list[AnnotateRequest]) -> list[BatchAnnotateItemResult]:
    """Annotate batch rows concurrently while keeping provider state thread-local."""
    thread_state = threading.local()

    def provider_for(item: AnnotateRequest):
        providers = getattr(thread_state, "providers", None)
        if providers is None:
            providers = {}
            thread_state.providers = providers
        provider_key = (item.species, item.genome_build)
        if provider_key not in providers:
            providers[provider_key] = make_provider(
                species=item.species,
                assembly=item.genome_build,
            )
        return providers[provider_key]

    def annotate_one(index: int, item: AnnotateRequest) -> tuple[int, BatchAnnotateItemResult]:
        try:
            result = _annotate_with_provider(provider_for(item), item)
            return index, BatchAnnotateItemResult(input=item, result=result)
        except (ValueError, KeyError) as exc:
            return index, BatchAnnotateItemResult(input=item, error=str(exc))
        except requests.exceptions.RequestException as exc:
            return index, BatchAnnotateItemResult(
                input=item,
                error=f"upstream annotation source error: {exc}",
            )

    results: list[BatchAnnotateItemResult | None] = [None] * len(fusions)
    max_workers = _batch_worker_count(len(fusions))
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = [
            executor.submit(annotate_one, index, item)
            for index, item in enumerate(fusions)
        ]
        for future in as_completed(futures):
            index, result = future.result()
            results[index] = result

    return [
        result
        for result in results
        if result is not None
    ]


def _batch_result_to_curation_context(item: BatchAnnotateItemResult) -> dict:
    context = {"input": item.input}
    if item.result is not None:
        if hasattr(item.result, "model_dump"):
            context["result"] = item.result.model_dump()
        else:
            context["result"] = item.result.dict()
    if item.error is not None:
        context["error"] = item.error
    return context


def _run_annotation(params: AnnotateRequest) -> dict:
    """Shared handler for GET/POST /api/annotate — builds a provider and calls
    the core engine, translating engine-level errors into HTTP responses."""
    try:
        provider = make_provider(species=params.species, assembly=params.genome_build)
        return _annotate_with_provider(provider, params)
    except (ValueError, KeyError) as exc:
        # Bad/unresolvable input: unknown gene, non-coding exon, breakpoint
        # that doesn't map into the CDS, etc.
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except requests.exceptions.RequestException as exc:
        # Upstream annotation source (Genome Nexus/Ensembl/InterPro/CIViC)
        # unreachable or erroring — not the caller's fault.
        raise HTTPException(status_code=502, detail=f"upstream annotation source error: {exc}") from exc


@app.get("/health")
async def health() -> PlainTextResponse:
    return PlainTextResponse("ok")


@app.get("/api/annotate", response_model=AnnotateResponse)
@limiter.limit(RATE_LIMIT)
def annotate_get(
    request: Request,  # noqa: ARG001 - required by slowapi's Limiter
    five_gene: str = Query(..., description="5' partner gene symbol, e.g. EML4"),
    three_gene: str = Query(..., description="3' partner gene symbol, e.g. ALK"),
    five_exon: Optional[int] = Query(None),
    three_exon: Optional[int] = Query(None),
    five_genomic: Optional[str] = Query(None),
    three_genomic: Optional[str] = Query(None),
    five_transcript: Optional[str] = Query(None),
    three_transcript: Optional[str] = Query(None),
    genome_build: str = Query("GRCh38"),
    species: str = Query("homo_sapiens"),
    tumor_type: Optional[str] = Query(None, description="Optional tumor type, e.g. 'lung adenocarcinoma'"),
) -> dict:
    """Annotate a gene fusion. Inputs as query params, so this URL is a
    shareable permalink — reopening it re-runs the annotation (nothing is
    stored server-side).

    Plain ``def``, not ``async def``: annotate_fusion/make_provider do
    blocking network I/O via `requests`, so a sync endpoint lets FastAPI run
    it in its worker thread pool instead of blocking the event loop.
    """
    params = AnnotateRequest(
        five_gene=five_gene, three_gene=three_gene,
        five_exon=five_exon, three_exon=three_exon,
        five_genomic=five_genomic, three_genomic=three_genomic,
        five_transcript=five_transcript, three_transcript=three_transcript,
        genome_build=genome_build, species=species, tumor_type=tumor_type)
    return _run_annotation(params)


@app.post("/api/annotate", response_model=AnnotateResponse)
@limiter.limit(RATE_LIMIT)
def annotate_post(request: Request, params: AnnotateRequest) -> dict:  # noqa: ARG001
    """Annotate a gene fusion. Same fields as GET /api/annotate, as a JSON body.

    Plain ``def`` for the same reason as annotate_get above.
    """
    return _run_annotation(params)


@app.post("/api/annotate/batch", response_model=BatchAnnotateResponse)
@limiter.limit(RATE_LIMIT)
def annotate_batch(request: Request, params: BatchAnnotateRequest) -> BatchAnnotateResponse:  # noqa: ARG001
    """Annotate multiple fusions in one request.

    The batch path reuses one provider instance per request so repeated Genome
    Nexus/CIViC setup work is not repeated for every row handled by the same
    worker. Individual bad inputs are returned as per-item errors instead of
    failing the whole batch.
    """
    return BatchAnnotateResponse(results=_annotate_batch_items(params.fusions))


@app.get("/api/gene-curation/status")
def gene_curation_status() -> dict:
    return {
        "enabled": bool(os.environ.get("ANTHROPIC_API_KEY")),
        "model": os.environ.get("FUSION_GENE_CURATION_MODEL", DEFAULT_CURATION_MODEL),
    }


@app.post("/api/gene-curation", response_model=GeneCurationResponse)
@limiter.limit(RATE_LIMIT)
def gene_curation(request: Request, params: BatchAnnotateRequest) -> dict:  # noqa: ARG001
    """Run server-side literature curation with Genome Nexus fusion context."""
    try:
        annotation_results = [
            _batch_result_to_curation_context(item)
            for item in _annotate_batch_items(params.fusions)
        ]
        return curate_fusion_genes(
            params.fusions,
            annotation_results=annotation_results,
            force_gene_curation=params.force_gene_curation,
        )
    except GeneCurationUnavailable as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc


class RateLimited:
    """ASGI wrapper applying a per-client-IP limit; slowapi only covers decorated routes."""

    def __init__(self, app, rate: str):
        self.app = app
        self.item = parse_rate_limit(rate)
        self.strategy = MovingWindowRateLimiter(MemoryStorage())

    async def __call__(self, scope, receive, send):
        client = scope.get("client")
        key = client[0] if client else "unknown"
        if scope["type"] == "http" and not self.strategy.hit(self.item, key):
            response = PlainTextResponse(
                "Rate limit exceeded", status_code=429, headers={"Retry-After": "60"})
            await response(scope, receive, send)
            return
        await self.app(scope, receive, send)


def mount_mcp(target: FastAPI, server, rate: str = MCP_RATE_LIMIT) -> None:
    """Serve the MCP streamable-HTTP endpoint at ``/mcp``, rate limited per IP.

    The routes are added to ``target`` directly instead of ``target.mount()``:
    the MCP app already routes ``/mcp`` itself, so a mount at ``/mcp`` would
    serve ``/mcp/mcp`` and redirect ``/mcp``. Its Host-header (DNS-rebinding)
    check lives in the transport, so it still covers only this endpoint. Must
    run before ``mount_web`` so the web catch-all does not shadow it. The path is
    also registered with a trailing slash: that catch-all would otherwise answer
    ``/mcp/`` itself (405) instead of redirecting it.
    """
    for route in server.mcp.streamable_http_app().routes:
        limited = RateLimited(route.endpoint, rate)
        target.router.routes.append(Route(route.path, endpoint=limited))
        target.router.routes.append(Route(route.path.rstrip("/") + "/", endpoint=limited))


# Built web UI (web/dist). The container image copies it to the same relative
# path; override the location with FUSION_ANNOTATION_WEB_DIST.
WEB_DIST = Path(
    os.environ.get(
        "FUSION_ANNOTATION_WEB_DIST",
        Path(__file__).resolve().parent.parent / "web" / "dist",
    )
)


def mount_web(target: FastAPI, dist: Path) -> bool:
    """Serve the built web UI from ``dist`` at ``/`` when it exists.

    Mounted after every API route, so ``/api/*`` and ``/health`` match first.
    Returns False (and mounts nothing) when there is no build, as in local
    development and in the API tests.
    """
    if not (dist / "index.html").is_file():
        return False
    target.mount("/", StaticFiles(directory=dist, html=True), name="web")
    return True


mount_mcp(app, mcp_server)
mount_web(app, WEB_DIST)


if __name__ == "__main__":
    import uvicorn
    port = int(os.environ.get("PORT", "8080"))
    # proxy_headers + forwarded_allow_ips make uvicorn trust X-Forwarded-For
    # from its (only) ingress. Required for get_remote_address-based rate
    # limiting to actually key on the real client IP rather than the ingress
    # proxy's address -- without this every caller behind the proxy would share
    # one rate-limit bucket. "*" trusts X-Forwarded-For from any peer, so it is
    # only safe if the container is reachable solely through that proxy; the
    # deployment does not enforce that here, so a caller that reaches the pod
    # directly can spoof its address. Override via FUSION_ANNOTATION_TRUSTED_PROXIES
    # (comma-separated) to trust only specific proxies.
    forwarded_allow_ips = os.environ.get("FUSION_ANNOTATION_TRUSTED_PROXIES", "*")
    uvicorn.run(app, host="0.0.0.0", port=port,
                proxy_headers=True, forwarded_allow_ips=forwarded_allow_ips)
