"""Public MCP server for fusion-annotation.

Exposes the `annotate_gene_fusion` tool, plus the `fusion-oncogenicity-scoring`
skill as an MCP prompt and resource, over the streamable-HTTP MCP
transport, backed by ``GenomeNexusDataProvider`` by default (Genome Nexus +
UCSC + CIViC — no Ensembl REST, no Claude Science dependency, ~1–2 s
per annotation). Set ``FUSION_ANNOTATION_PROVIDER=rest`` to fall back to the
legacy Ensembl-backed ``RestDataProvider``.

In production this module is not run on its own: api/app.py imports it and
serves its ``mcp`` at ``/mcp`` next to the REST API and web UI, so the same
container can be added as a remote connector in Claude.ai / Claude Desktop.
``python server/app.py`` still runs it standalone, for local use.
"""
from __future__ import annotations

import base64
import logging
import os
import sys
from urllib.parse import urlparse

import anyio
from starlette.responses import PlainTextResponse

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from mcp.server.fastmcp import FastMCP  # noqa: E402
from mcp.server.transport_security import TransportSecuritySettings  # noqa: E402
from mcp.types import CallToolResult, ImageContent, TextContent  # noqa: E402
from fusion_annotation.core import annotate_fusion  # noqa: E402
from fusion_annotation.provider_factory import make_provider as _make_provider  # noqa: E402

log = logging.getLogger(__name__)


SKILL_NAME = "fusion-oncogenicity-scoring"
SKILL_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), os.pardir,
    ".claude", "skills", SKILL_NAME, "SKILL.md")


def load_skill_body(path: str = SKILL_PATH) -> str | None:
    """Return the skill's instructions with the YAML frontmatter stripped.

    The skill lives in the repo at .claude/skills/ (single source of truth for
    Claude Code users); the MCP server serves the same text to remote clients.
    Returns None if the file is missing so the server still starts without it.
    """
    try:
        with open(path, encoding="utf-8") as f:
            text = f.read()
    except OSError:
        log.warning("skill file not found at %s; oncogenicity prompt/resource not registered", path)
        return None
    if text.startswith("---"):
        parts = text.split("---", 2)
        if len(parts) == 3:
            text = parts[2]
    return text.strip()


def normalize_allowed_host(entry: str) -> str:
    """Extract a bare ``host[:port]`` from an allowlist entry.

    Defensive against a full URL (scheme and/or path) being pasted in by
    mistake -- e.g. "https://example.org/mcp" instead of "example.org" --
    which would otherwise never string-match the bare Host header Starlette
    sees on incoming requests and would silently reject 100% of legitimate
    traffic with a 421 (this exact misconfiguration took the deployed server
    down: FUSION_ANNOTATION_ALLOWED_HOSTS was set to the full MCP endpoint
    URL instead of just its hostname).
    """
    s = entry.strip()
    if "//" not in s:
        s = "//" + s   # force urlparse to treat a bare "host[:port]" as a netloc, not a path
    return urlparse(s).netloc or entry.strip()


# Host header allowlist for the MCP transport's DNS-rebinding protection.
# Set FUSION_ANNOTATION_ALLOWED_HOSTS to a comma-separated list of bare
# hostnames (e.g. fusion-annotation.genomenexus.org, NOT a full URL) in
# production. When unset the check is off and the defaults only cover local
# testing. Behind api/app.py this guards /mcp only; the REST API and web UI
# are not Host-checked.
_allowed_hosts_env = os.environ.get("FUSION_ANNOTATION_ALLOWED_HOSTS", "").strip()
ALLOWED_HOSTS = (
    [normalize_allowed_host(h) for h in _allowed_hosts_env.split(",") if h.strip()]
    if _allowed_hosts_env else ["localhost", "127.0.0.1", "testserver"]
)

# Hard ceiling on a single annotation's wall-clock time. Without this, a
# degraded upstream (Genome Nexus / UCSC / CIViC) causes
# _request_with_retry's worst case (~130s per call, several calls per
# annotation) to stack to many minutes: the request outlives any proxy
# timeout in front of the server and ties up a worker the whole way, with no
# result. This is the only bound on a request's duration that the app itself
# enforces, so keep it below the shortest timeout of any proxy in front.
# Failing fast here bounds the cost per call and gives the caller an actual
# error instead of a dead connection.
TOOL_TIMEOUT_SECONDS = float(os.environ.get("FUSION_ANNOTATION_TOOL_TIMEOUT", "60"))

# abandon_on_cancel=True (below) frees the *request* on timeout, but the
# worker thread itself keeps running -- still occupying a slot in anyio's
# shared thread pool -- until its own retries finish (up to ~130s). anyio's
# default pool only has 40 slots; a burst of degraded-upstream timeouts could
# fill it with abandoned-but-still-running threads and starve fresh
# annotations of a slot to even start their own timeout window. Size the pool
# comfortably above the expected concurrent load (80 slots; nothing else caps
# concurrency per instance) so legitimate traffic is not queued behind zombies.
THREAD_POOL_CAPACITY = int(os.environ.get("FUSION_ANNOTATION_THREAD_POOL_CAPACITY", "80"))
_thread_pool_resized = False


async def _ensure_thread_pool_capacity() -> None:
    global _thread_pool_resized
    if _thread_pool_resized:
        return
    anyio.to_thread.current_default_thread_limiter().total_tokens = THREAD_POOL_CAPACITY
    _thread_pool_resized = True


mcp = FastMCP(
    "fusion-annotation",
    instructions=(
        "Annotate a gene fusion at the protein level: reconstructs the chimeric "
        "protein from two partner genes and their exon breakpoints, reports "
        "reading frame / junction residue / retained-or-lost protein domains, "
        "emits an HGVS.p-like junction string, and attaches curated fusion "
        "knowledge (therapies, evidence, disease context) from CIViC. "
        "The `score_fusion_oncogenicity` prompt (also readable as the "
        "`skill://fusion-oncogenicity-scoring` resource) gives the VICC GFO "
        "point-based criteria for scoring a fusion's oncogenicity from this "
        "tool's output. "
        "This is a research/informatics tool, not a diagnostic device."
    ),
    stateless_http=True,
    json_response=True,
    transport_security=TransportSecuritySettings(
        enable_dns_rebinding_protection=bool(_allowed_hosts_env),
        allowed_hosts=ALLOWED_HOSTS,
        allowed_origins=["*"],
    ),
)


@mcp.tool()
async def annotate_gene_fusion(
    five_gene: str,
    three_gene: str,
    five_exon: int | None = None,
    three_exon: int | None = None,
    five_genomic: int | str | None = None,
    three_genomic: int | str | None = None,
    five_transcript: str | None = None,
    three_transcript: str | None = None,
    genome_build: str = "GRCh38",
    species: str = "homo_sapiens",
    include_diagram: bool = True,
) -> CallToolResult:
    """Annotate a gene fusion at the protein level.

    Given a 5' and 3' partner gene and the fused breakpoints, reconstruct the
    chimeric protein (frame, junction, hybrid codon, retained/lost domains),
    emit an HGVS.p-like junction string, and attach curated clinical knowledge
    (therapies, evidence, disease context) for the categorical gene-pair fusion.

    Each partner's breakpoint may be given either as an exon number or as a
    genomic position. A genomic position pins the transcript isoform and removes
    exon-numbering ambiguity between overlapping isoforms; when both are supplied
    for a partner the genomic position wins. The transcript actually used and how
    each breakpoint was interpreted are echoed back under ``resolved``, and a
    ``warnings`` list flags a known oncogenic pair that comes back out-of-frame.

    Args:
        five_gene: 5' partner gene symbol, e.g. "EML4".
        three_gene: 3' partner gene symbol, e.g. "ALK".
        five_exon: last exon (1-based) contributed by the 5' partner.
        three_exon: first exon (1-based) contributed by the 3' partner.
        five_genomic: genomic breakpoint on the 5' partner — an int position, a
            "chr6:117324415" form, or an HGVS "g.117324415" term. Interpreted
            against `genome_build`.
        three_genomic: genomic breakpoint on the 3' partner (same forms).
        five_transcript: optional Ensembl transcript id for the 5' partner
            (defaults to its canonical transcript; echoed back under ``resolved``).
        three_transcript: optional Ensembl transcript id for the 3' partner.
        genome_build: human genome assembly the coordinates/transcripts come from
            — "GRCh38" (default) or "GRCh37" (aliases hg38/hg19). Genomic
            breakpoints MUST match this build; it is echoed back under
            ``resolved.genome_build``.
        species: species identifier (default "homo_sapiens"). Currently only
            human is supported by the default ``GenomeNexusDataProvider``; the
            fallback ``RestDataProvider`` (``FUSION_ANNOTATION_PROVIDER=rest``)
            forwards this to Ensembl REST.
        include_diagram: if True (default), attach a rendered PNG diagram of
            the 5' partner, 3' partner, and fusion protein domain tracks
            (same rendering as docs/fusion_domain_map.png and the web UI's
            domain diagram) alongside the JSON annotation. Set False to skip
            rendering and get a text/structured-only response (faster, no
            matplotlib import).
    """
    await _ensure_thread_pool_capacity()
    try:
        with anyio.fail_after(TOOL_TIMEOUT_SECONDS):
            # abandon_on_cancel=True: on timeout, return to the caller immediately
            # rather than blocking until the worker thread finishes (its default
            # behavior) -- the whole point is to not ride out a stuck upstream call.
            return await anyio.to_thread.run_sync(
                _annotate_gene_fusion_sync,
                five_gene, three_gene, five_exon, three_exon,
                five_genomic, three_genomic, five_transcript, three_transcript,
                genome_build, species, include_diagram,
                abandon_on_cancel=True,
            )
    except TimeoutError:
        log.warning("annotate_gene_fusion timed out after %ss for %s::%s",
                     TOOL_TIMEOUT_SECONDS, five_gene, three_gene)
        return CallToolResult(
            content=[TextContent(
                type="text",
                text=(
                    f"Annotation timed out after {TOOL_TIMEOUT_SECONDS:.0f}s. An "
                    "upstream service (Genome Nexus, UCSC, or CIViC) is likely slow "
                    "or unavailable right now — please try again shortly."
                ),
            )],
            isError=True,
        )


_SKILL_BODY = load_skill_body()

if _SKILL_BODY is not None:

    @mcp.resource(f"skill://{SKILL_NAME}", mime_type="text/markdown")
    def fusion_oncogenicity_scoring_skill() -> str:
        """VICC GFO point-based fusion oncogenicity scoring instructions (draft)."""
        return _SKILL_BODY

    @mcp.prompt()
    def score_fusion_oncogenicity(
        five_gene: str,
        three_gene: str,
        neoplasm: str,
        five_exon: int | None = None,
        three_exon: int | None = None,
    ) -> str:
        """Score a gene fusion's oncogenicity with the VICC GFO criteria (draft).

        Args:
            five_gene: 5' partner gene symbol, e.g. "EML4".
            three_gene: 3' partner gene symbol, e.g. "ALK".
            neoplasm: the tumor type the fusion was found in, e.g. "lung adenocarcinoma".
            five_exon: last exon contributed by the 5' partner, if known.
            three_exon: first exon contributed by the 3' partner, if known.
        """
        breakpoint_note = (
            f" Breakpoints: 5' exon {five_exon}, 3' exon {three_exon}."
            if five_exon is not None and three_exon is not None else ""
        )
        return (
            f"Score the oncogenicity of {five_gene}::{three_gene} in {neoplasm}."
            f"{breakpoint_note} Call the annotate_gene_fusion tool first, then "
            "follow these instructions.\n\n" + _SKILL_BODY
        )


def _annotate_gene_fusion_sync(
    five_gene: str,
    three_gene: str,
    five_exon: int | None,
    three_exon: int | None,
    five_genomic: int | str | None,
    three_genomic: int | str | None,
    five_transcript: str | None,
    three_transcript: str | None,
    genome_build: str,
    species: str,
    include_diagram: bool,
) -> CallToolResult:
    provider = _make_provider(species=species, assembly=genome_build)
    result = annotate_fusion(
        provider, five_gene, three_gene,
        five_exon=five_exon, three_exon=three_exon,
        five_tx=five_transcript, three_tx=three_transcript,
        five_genomic=five_genomic, three_genomic=three_genomic)

    web_link = _build_web_link(
        five_gene, three_gene, five_exon, three_exon, 
        five_genomic, three_genomic, five_transcript, three_transcript, 
        genome_build)

    content: list[TextContent | ImageContent] = [
        TextContent(
            type="text", 
            text=f"View in web UI: {web_link}\n\n{_json_dumps(result)}"
        )
    ]
    if include_diagram:
        try:
            from fusion_annotation.domain_diagram import render_domain_diagram_png
            png_bytes = render_domain_diagram_png(result)
            content.append(ImageContent(
                type="image",
                data=base64.b64encode(png_bytes).decode("ascii"),
                mimeType="image/png",
            ))
        except Exception:
            # Diagram rendering is best-effort — never fail the whole tool
            # call (e.g. missing matplotlib, or an unusual domain layout)
            # just because the image couldn't be produced.
            log.warning("domain diagram rendering failed for %s::%s", five_gene, three_gene,
                        exc_info=True)

    return CallToolResult(content=content, structuredContent=result)


def _json_dumps(result: dict) -> str:
    import json
    return json.dumps(result, indent=2)


def _build_web_link(five_gene: str, three_gene: str,
                   five_exon: int | None, three_exon: int | None,
                   five_genomic: int | str | None, three_genomic: int | str | None,
                   five_transcript: str | None, three_transcript: str | None,
                   genome_build: str) -> str:
    """Generate a shareable link to the production web UI with these parameters."""
    from urllib.parse import urlencode
    params = {
        "five_gene": five_gene,
        "three_gene": three_gene,
        "genome_build": genome_build,
    }
    if five_exon is not None:
        params["five_exon"] = str(five_exon)
    if three_exon is not None:
        params["three_exon"] = str(three_exon)
    if five_genomic is not None:
        params["five_genomic"] = str(five_genomic)
    if three_genomic is not None:
        params["three_genomic"] = str(three_genomic)
    if five_transcript is not None:
        params["five_transcript"] = five_transcript
    if three_transcript is not None:
        params["three_transcript"] = three_transcript
    
    query_string = urlencode(params)
    base_url = os.environ.get("FUSION_ANNOTATION_WEB_URL", 
                              "https://fusion-annotation.genomenexus.org/")
    return f"{base_url}?{query_string}"


async def health(request) -> PlainTextResponse:
    return PlainTextResponse("ok")


class HealthzMiddleware:
    """Intercept /health before FastMCP's middleware stack sees it.

    FastMCP's DNS-rebinding protection and session manager run as ASGI
    middleware around the inner app; appending /health to the inner router
    means it gets caught by that middleware first and never reaches the route.
    Wrapping at the ASGI level ensures /health is handled unconditionally.

    Note: /health is used rather than /healthz because some hosting platforms
    reserve /healthz and answer it before it reaches the container.
    """

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope.get("type") == "http" and scope.get("path", "").rstrip("/") == "/health":
            await PlainTextResponse("ok")(scope, receive, send)
        else:
            await self.app(scope, receive, send)


def build_app():
    return HealthzMiddleware(mcp.streamable_http_app())


app = build_app()

if __name__ == "__main__":
    import uvicorn
    port = int(os.environ.get("PORT", "8080"))
    uvicorn.run(app, host="0.0.0.0", port=port)
