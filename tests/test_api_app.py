"""Tests for the public REST API (api/app.py) — offline, no network.

Uses StaticProvider seeded from the EML4::ALK fixture (same one
tests/test_eml4_alk.py validates against Ensembl primary data), monkeypatched
in place of make_provider() so these tests never hit a real annotation
source.
"""
import importlib.util
import json
import os
import sys
from time import monotonic
from time import sleep

import pytest

# api/app.py pulls in the api extra (fastapi, slowapi, requests), which isn't
# installed for the zero-dep core test matrix — skip cleanly there, same
# convention as tests/test_server_app.py for the MCP server.
pytest.importorskip("fastapi")
pytest.importorskip("slowapi")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), os.pardir, "src"))

from fastapi.testclient import TestClient  # noqa: E402

from fusion_annotation import Transcript, build_exon_cds_map  # noqa: E402
from fusion_annotation.providers import StaticProvider  # noqa: E402

# Loaded via importlib (not sys.path + `import app`) under a unique module
# name: server/app.py is also a top-level module literally named `app`, and
# tests/test_server_app.py imports it the same way — a plain `import app`
# here would collide with it in sys.modules depending on collection order.
_API_APP_PATH = os.path.join(os.path.dirname(__file__), os.pardir, "api", "app.py")
_spec = importlib.util.spec_from_file_location("fusion_annotation_api_app", _API_APP_PATH)
api_app = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = api_app
_spec.loader.exec_module(api_app)

FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures", "eml4_alk_fixture.json")


@pytest.fixture(scope="module")
def static_provider():
    fx = json.load(open(FIXTURE))
    txs = {}
    for key, t in fx["transcripts"].items():
        exon_cds = build_exon_cds_map(t["strand"], t["exons"], t["cds_g_start"], t["cds_g_end"])
        txs[key] = Transcript(
            gene_symbol=t["gene_symbol"], gene_id=t["gene_id"],
            transcript_id=t["transcript_id"], strand=t["strand"],
            cds=t["cds"], protein=t["protein"], uniprot=t["uniprot"], exon_cds=exon_cds)
    return StaticProvider(txs, domains={k: v for k, v in fx["domains"].items()},
                          knowledge=fx["knowledge"])


@pytest.fixture()
def client(static_provider, monkeypatch):
    monkeypatch.setattr(api_app, "make_provider", lambda species, assembly: static_provider)
    return TestClient(api_app.app)


def test_health(client):
    r = client.get("/health")
    assert r.status_code == 200
    assert r.text == "ok"


def test_annotate_get_eml4_alk(client):
    r = client.get("/api/annotate", params={
        "five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20})
    assert r.status_code == 200
    body = r.json()
    assert body["interface"]["in_frame"] is True
    assert body["interface"]["categorical_key"] == "EML4::ALK"
    assert "hgvsp_like" in body["interface"]
    assert body["knowledge"]["oncogenic"] == "Oncogenic"
    assert body["resolved"]["five"]["gene"] == "EML4"


def test_annotate_post_matches_get(client):
    r = client.post("/api/annotate", json={
        "five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20})
    assert r.status_code == 200
    assert r.json()["interface"]["categorical_key"] == "EML4::ALK"


def test_annotate_batch_returns_per_fusion_results(client):
    r = client.post("/api/annotate/batch", json={
        "fusions": [
            {"five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20},
            {"five_gene": "EML4", "three_gene": "ALK"},
            {"five_gene": "NOPE_NOT_A_GENE", "three_gene": "ALK", "five_exon": 13, "three_exon": 20},
        ]
    })

    assert r.status_code == 200
    body = r.json()
    assert len(body["results"]) == 3
    assert body["results"][0]["result"]["interface"]["categorical_key"] == "EML4::ALK"
    assert body["results"][0]["error"] is None
    gene_pair = body["results"][1]
    assert gene_pair["error"] is None
    assert gene_pair["result"]["interface"]["frame_status"] == "unknown"
    assert gene_pair["result"]["interface"]["five_last_aa"] is None
    assert gene_pair["result"]["resolved"]["five"]["breakpoint"]["type"] == "unknown"
    assert "gene-pair-only annotation" in gene_pair["result"]["warnings"][0]
    assert body["results"][2]["result"] is None
    assert "NOPE_NOT_A_GENE" in body["results"][2]["error"]

def test_annotate_batch_reuses_provider_by_species_and_build(monkeypatch):
    calls = []

    def fake_make_provider(species, assembly):
        calls.append((species, assembly))
        return {"species": species, "assembly": assembly}

    def fake_annotate_with_provider(provider, params):
        return {
            "interface": {
                "categorical_key": f"{params.five_gene}::{params.three_gene}",
                "provider_key": f"{provider['species']}:{provider['assembly']}",
            },
            "knowledge": {},
            "resolved": {},
            "warnings": [],
        }

    monkeypatch.setattr(api_app, "make_provider", fake_make_provider)
    monkeypatch.setattr(api_app, "_annotate_with_provider", fake_annotate_with_provider)

    test_client = TestClient(api_app.app)
    r = test_client.post("/api/annotate/batch", json={
        "fusions": [
            {
                "five_gene": "EML4",
                "three_gene": "ALK",
                "five_exon": 13,
                "three_exon": 20,
                "species": "homo_sapiens",
                "genome_build": "GRCh38",
            },
            {
                "five_gene": "PAX8",
                "three_gene": "PPARG",
                "five_exon": 8,
                "three_exon": 2,
                "species": "mus_musculus",
                "genome_build": "GRCm39",
            },
            {
                "five_gene": "CD74",
                "three_gene": "ROS1",
                "five_exon": 6,
                "three_exon": 34,
                "species": "homo_sapiens",
                "genome_build": "GRCh38",
            },
        ]
    })

    assert r.status_code == 200
    body = r.json()
    assert [
        item["result"]["interface"]["provider_key"]
        for item in body["results"]
    ] == [
        "homo_sapiens:GRCh38",
        "mus_musculus:GRCm39",
        "homo_sapiens:GRCh38",
    ]
    assert set(calls) == {
        ("homo_sapiens", "GRCh38"),
        ("mus_musculus", "GRCm39"),
    }


def test_annotate_batch_runs_rows_in_parallel(monkeypatch):
    monkeypatch.setenv("FUSION_ANNOTATION_BATCH_WORKERS", "3")
    monkeypatch.setattr(api_app, "make_provider", lambda species, assembly: object())

    def slow_annotate_with_provider(provider, params):
        sleep(0.12)
        return {
            "interface": {"categorical_key": f"{params.five_gene}::{params.three_gene}"},
            "knowledge": {},
            "resolved": {},
            "warnings": [],
        }

    monkeypatch.setattr(api_app, "_annotate_with_provider", slow_annotate_with_provider)

    test_client = TestClient(api_app.app)
    started = monotonic()
    r = test_client.post("/api/annotate/batch", json={
        "fusions": [
            {"five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20},
            {"five_gene": "BCR", "three_gene": "ABL1", "five_exon": 13, "three_exon": 2},
            {"five_gene": "CD74", "three_gene": "ROS1", "five_exon": 6, "three_exon": 34},
        ]
    })
    elapsed = monotonic() - started

    assert r.status_code == 200
    assert [item["result"]["interface"]["categorical_key"] for item in r.json()["results"]] == [
        "EML4::ALK",
        "BCR::ABL1",
        "CD74::ROS1",
    ]
    assert elapsed < 0.3


def test_gene_curation_status_reports_disabled_without_key(client, monkeypatch):
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)

    r = client.get("/api/gene-curation/status")

    assert r.status_code == 200
    assert r.json()["enabled"] is False


def test_gene_curation_uses_server_side_service(client, monkeypatch):
    seen = {}

    def fake_curate_fusion_genes(fusions, annotation_results=None, force_gene_curation=False):
        seen["fusions"] = fusions
        seen["annotation_results"] = annotation_results
        seen["force_gene_curation"] = force_gene_curation
        return {
            "fusions": [],
            "genes": [
                {
                    "gene": "ALK",
                    "cancer_associated": True,
                    "rationale": "ALK fusions are oncogenic.",
                    "supporting_pmids": ["1"],
                    "retrieved_pmids": ["1", "2"],
                    "insufficient_evidence": False,
                }
            ]
        }

    monkeypatch.setattr(api_app, "curate_fusion_genes", fake_curate_fusion_genes)

    r = client.post("/api/gene-curation", json={
        "fusions": [
            {"five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20}
        ]
    })

    assert r.status_code == 200
    assert seen["fusions"][0].five_gene == "EML4"
    assert seen["annotation_results"][0]["result"]["interface"]["categorical_key"] == "EML4::ALK"
    assert seen["force_gene_curation"] is False
    assert r.json()["genes"][0]["gene"] == "ALK"


def test_gene_curation_accepts_gene_pair_only_rows(client, monkeypatch):
    seen = {}

    def fake_curate_fusion_genes(fusions, annotation_results=None, force_gene_curation=False):
        seen["fusions"] = fusions
        seen["annotation_results"] = annotation_results
        seen["force_gene_curation"] = force_gene_curation
        return {
            "fusions": [],
            "genes": [
                {
                    "gene": "ROS1",
                    "cancer_associated": None,
                    "rationale": "Gene-pair-level curation only.",
                    "supporting_pmids": [],
                    "retrieved_pmids": [],
                    "fusion_contexts": [],
                    "insufficient_evidence": True,
                }
            ]
        }

    monkeypatch.setattr(api_app, "curate_fusion_genes", fake_curate_fusion_genes)

    r = client.post("/api/gene-curation", json={
        "fusions": [
            {"five_gene": "EML4", "three_gene": "ALK", "five_exon": "", "three_exon": ""}
        ]
    })

    assert r.status_code == 200
    assert seen["fusions"][0].five_gene == "EML4"
    assert seen["fusions"][0].five_exon is None
    assert seen["fusions"][0].three_exon is None
    assert seen["force_gene_curation"] is False
    assert seen["annotation_results"][0]["result"]["interface"]["frame_status"] == "unknown"
    assert seen["annotation_results"][0].get("error") is None
    assert r.json()["genes"][0]["gene"] == "ROS1"


def test_gene_curation_ui_uses_reviewer_facing_badges():
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
    app_tsx = open(os.path.join(root, "web", "src", "App.tsx")).read()
    result_view_tsx = open(os.path.join(root, "web", "src", "components", "ResultView.tsx")).read()
    styles = open(os.path.join(root, "web", "src", "App.css")).read()

    assert "Batch annotation" in app_tsx
    assert "batch-review-layout" in app_tsx
    assert "Fusion and gene information" in result_view_tsx
    assert "Functional cancer evidence" in result_view_tsx
    assert "Review priority" in result_view_tsx
    assert "without changing backend schema or tier logic" in result_view_tsx
    assert "breakpoint context unavailable" in result_view_tsx
    assert "fusion_specificity" in app_tsx
    assert "curation_source" in app_tsx
    assert "fusion-curation-context" in result_view_tsx
    assert "Export curation CSV" in result_view_tsx
    assert "Fusion in literature" in result_view_tsx
    assert "OncoKB gene type" in result_view_tsx
    assert "Rationale Supporting PMIDs" in result_view_tsx
    assert "Get fusion info" in result_view_tsx
    assert "Get gene details" in result_view_tsx
    assert "fusion_gene_curation.csv" in app_tsx
    assert ".workflow-tabs" in styles
    assert ".batch-review-layout" in styles
    assert ".gene-info-section" in styles
    assert ".curation-badges" in styles
    assert ".fusion-curation-contexts" in styles


def test_annotate_missing_required_field(client):
    r = client.get("/api/annotate", params={"five_gene": "EML4"})
    assert r.status_code == 422  # FastAPI request validation, not our handler


def test_annotate_unknown_gene_is_400(client):
    r = client.get("/api/annotate", params={
        "five_gene": "NOPE_NOT_A_GENE", "three_gene": "ALK", "five_exon": 13, "three_exon": 20})
    assert r.status_code == 400
    assert "NOPE_NOT_A_GENE" in r.json()["detail"]


def test_annotate_no_breakpoint_given_is_gene_pair_only(client):
    r = client.get("/api/annotate", params={"five_gene": "EML4", "three_gene": "ALK"})
    assert r.status_code == 200
    body = r.json()
    assert body["interface"]["categorical_key"] == "EML4::ALK"
    assert body["interface"]["frame_status"] == "unknown"
    assert body["interface"]["domains"][0]["status"] == "UNKNOWN"
    assert body["knowledge"]["oncogenic"] == "Oncogenic"


def test_cors_headers_present(client):
    r = client.get("/api/annotate", params={
        "five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20},
        headers={"Origin": "https://example.org"})
    assert r.headers.get("access-control-allow-origin") == "*"


def test_rate_limit_returns_429(static_provider, monkeypatch):
    # RATE_LIMIT is read from the env at module import time, so load a fresh
    # module instance (distinct sys.modules key) with a tiny limit to exercise
    # the 429 path without waiting a minute or issuing 30+ requests.
    monkeypatch.setenv("FUSION_ANNOTATION_RATE_LIMIT", "2/minute")
    spec = importlib.util.spec_from_file_location("fusion_annotation_api_app_ratelimited", _API_APP_PATH)
    limited_app = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = limited_app
    spec.loader.exec_module(limited_app)
    monkeypatch.setattr(limited_app, "make_provider", lambda species, assembly: static_provider)

    limited_client = TestClient(limited_app.app)
    params = {"five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20}
    assert limited_client.get("/api/annotate", params=params).status_code == 200
    assert limited_client.get("/api/annotate", params=params).status_code == 200
    r = limited_client.get("/api/annotate", params=params)
    assert r.status_code == 429


def _load_app_with_web_dist(monkeypatch, name, dist):
    monkeypatch.setenv("FUSION_ANNOTATION_WEB_DIST", str(dist))
    spec = importlib.util.spec_from_file_location(name, _API_APP_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_web_ui_served_at_root_without_shadowing_api(static_provider, monkeypatch, tmp_path):
    (tmp_path / "assets").mkdir()
    (tmp_path / "index.html").write_text("<html>fusion ui</html>")
    (tmp_path / "assets" / "app.js").write_text("console.log(1)")
    web_app = _load_app_with_web_dist(monkeypatch, "fusion_annotation_api_app_web", tmp_path)
    monkeypatch.setattr(web_app, "make_provider", lambda species, assembly: static_provider)
    c = TestClient(web_app.app)

    assert "fusion ui" in c.get("/").text
    # Permalinks are query strings on "/", which must still serve the page.
    assert "fusion ui" in c.get("/", params={"five_gene": "EML4"}).text
    assert c.get("/assets/app.js").text == "console.log(1)"
    assert c.get("/missing.js").status_code == 404
    # API routes registered before the mount keep winning.
    assert c.get("/health").text == "ok"
    assert c.get("/api/docs").status_code == 200
    params = {"five_gene": "EML4", "three_gene": "ALK", "five_exon": 13, "three_exon": 20}
    assert c.get("/api/annotate", params=params).status_code == 200


def test_web_ui_not_mounted_without_a_build(monkeypatch, tmp_path):
    web_app = _load_app_with_web_dist(monkeypatch, "fusion_annotation_api_app_noweb", tmp_path)
    c = TestClient(web_app.app)
    assert c.get("/").status_code == 404
    assert c.get("/health").status_code == 200


MCP_HOST = "fusion-annotation.genomenexus.org"
MCP_HEADERS = {"accept": "application/json, text/event-stream", "content-type": "application/json"}


def _rpc(method, params=None, id=1):
    return {"jsonrpc": "2.0", "id": id, "method": method, "params": params or {}}


@pytest.fixture()
def mcp_app(static_provider, monkeypatch, tmp_path):
    """A fresh API module: each FastMCP session manager can only run() once."""
    (tmp_path / "index.html").write_text("<html>fusion ui</html>")
    monkeypatch.setenv("FUSION_ANNOTATION_ALLOWED_HOSTS", MCP_HOST)
    loaded = _load_app_with_web_dist(monkeypatch, "fusion_annotation_api_app_mcp", tmp_path)
    monkeypatch.setattr(loaded.mcp_server, "_make_provider", lambda species, assembly: static_provider)
    return loaded


def test_mcp_served_at_mcp_on_the_public_host(mcp_app):
    # `with` runs the app lifespan, which starts the MCP session manager.
    with TestClient(mcp_app.app, base_url=f"https://{MCP_HOST}") as c:
        init = _rpc("initialize", {
            "protocolVersion": "2025-03-26", "capabilities": {},
            "clientInfo": {"name": "test", "version": "0"}})
        r = c.post("/mcp", json=init, headers=MCP_HEADERS)
        assert r.status_code == 200
        assert r.json()["result"]["serverInfo"]["name"] == "fusion-annotation"

        tools = c.post("/mcp", json=_rpc("tools/list", id=2), headers=MCP_HEADERS).json()
        assert [t["name"] for t in tools["result"]["tools"]] == ["annotate_gene_fusion"]

        call = c.post("/mcp", json=_rpc("tools/call", {
            "name": "annotate_gene_fusion",
            "arguments": {"five_gene": "EML4", "three_gene": "ALK",
                          "five_exon": 13, "three_exon": 20, "include_diagram": False},
        }, id=3), headers=MCP_HEADERS)
        assert call.status_code == 200
        assert not call.json()["result"].get("isError")

        # The REST routes and the web UI keep working alongside it.
        assert c.get("/health").text == "ok"
        assert "fusion ui" in c.get("/").text


def test_mcp_rejects_an_unlisted_host(mcp_app):
    with TestClient(mcp_app.app, base_url="https://evil.example.com") as c:
        r = c.post("/mcp", json=_rpc("tools/list"), headers=MCP_HEADERS)
        assert r.status_code == 421
        # The Host check covers /mcp only.
        assert c.get("/health").status_code == 200


def test_mcp_needs_the_lifespan_to_run(mcp_app):
    # Without the lifespan (plain TestClient, no `with`) the session manager
    # has no task group; this is the failure the lifespan chaining prevents.
    c = TestClient(mcp_app.app, base_url=f"https://{MCP_HOST}", raise_server_exceptions=False)
    assert c.post("/mcp", json=_rpc("tools/list"), headers=MCP_HEADERS).status_code == 500


def test_mcp_trailing_slash_reaches_the_mcp_handler(mcp_app):
    # The web UI's catch-all mount would otherwise answer /mcp/ with a 405.
    with TestClient(mcp_app.app, base_url=f"https://{MCP_HOST}", follow_redirects=False) as c:
        r = c.post("/mcp/", json=_rpc("tools/list"), headers=MCP_HEADERS)
        assert r.status_code == 200
        assert [t["name"] for t in r.json()["result"]["tools"]] == ["annotate_gene_fusion"]


def test_mcp_is_rate_limited_per_ip(monkeypatch, tmp_path):
    monkeypatch.setenv("FUSION_ANNOTATION_MCP_RATE_LIMIT", "2/minute")
    monkeypatch.setenv("FUSION_ANNOTATION_ALLOWED_HOSTS", MCP_HOST)
    limited = _load_app_with_web_dist(monkeypatch, "fusion_annotation_api_app_mcp_limited", tmp_path)
    with TestClient(limited.app, base_url=f"https://{MCP_HOST}") as c:
        codes = [c.post("/mcp", json=_rpc("tools/list"), headers=MCP_HEADERS).status_code
                 for _ in range(3)]
        assert codes == [200, 200, 429]
        # The slash form shares the budget, and the rest of the app is unaffected.
        assert c.post("/mcp/", json=_rpc("tools/list"), headers=MCP_HEADERS).status_code == 429
        assert c.get("/health").status_code == 200
