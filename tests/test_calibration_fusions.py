"""Offline regression tests for the two VICC GFO calibration fusions used by the
fusion-oncogenicity-scoring skill: MED14::HOXA9 and ZNF708::RB1.

Transcripts and domains were recorded once from the live Genome Nexus / UCSC /
InterPro providers into tests/fixtures/calibration_fusions_fixture.json, so these
tests run offline. They pin what the annotation tool reports, which feeds
criteria 4 and 5 of the skill; they do not score the fusions.

Breakpoint sources and caveats
------------------------------
MED14::HOXA9: MED14 exon 23 joined to HOXA9 exon 1, in-frame, as reported in
Wang et al., Front Oncol 2021 (doi:10.3389/fonc.2021.690218), an adult T/myeloid
MPAL case. The paper names no transcript or coordinates. The VICC GFO talk slides
score the same fusion (9, likely oncogenic) from three reports (PMIDs 34367969 and
30209392 in MPAL, 37400763 in T-ALL) and draw the breakpoint as MED14 exon 24 to
HOXA9 exon 1, in-frame, for the B-ALL case under study. On the Ensembl canonical
transcripts, taking exon numbers literally (E23;A1) gives a *frameshift*, and so
does E24;A1. The in-frame junction that keeps the HOXA9 homeodomain is E23;A2, so
E23;A1 and E23;A2 are pinned here and the exon-numbering discrepancy is documented
rather than hidden. Neither numbering reproduces the paper's 1153 aa product
(E23;A2 gives 1123 aa), and the E24 case is not pinned because the HOXA9
transcript behind the slides' "exon 1 (164 aa)" is unknown.

ZNF708::RB1: GRCh37 genomic breakpoints chr19:21512012 (ZNF708, RefSeq
NM_001297560.1 exon 1) and chr13:49027129 (RB1, RefSeq NM_000321.2 exon 18),
supplied by the project maintainer. The tool resolves them on the Ensembl canonical
transcripts ENST00000356929 and ENST00000267163 rather than the RefSeq isoforms.
ZNF708 contributes only its start codon.
"""
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), os.pardir, "src"))

from fusion_annotation import Transcript, annotate_fusion  # noqa: E402
from fusion_annotation.providers import StaticProvider  # noqa: E402

FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures", "calibration_fusions_fixture.json")

with open(FIXTURE, encoding="utf-8") as _f:
    _FX = json.load(_f)


def _provider(build: str) -> StaticProvider:
    data = _FX[build]
    txs = {}
    for sym, t in data.items():
        if sym == "domains":
            continue
        tx = Transcript(
            gene_symbol=t["gene_symbol"], gene_id=t["gene_id"],
            transcript_id=t["transcript_id"], strand=t["strand"],
            cds=t["cds"], protein=t["protein"], uniprot=t["uniprot"],
            exon_cds=[tuple(e) for e in t["exon_cds"]],
            exon_genomic=[tuple(e) for e in t["exon_genomic"]],
            cds_g_start=t["cds_g_start"], cds_g_end=t["cds_g_end"],
            is_canonical=t["is_canonical"], chrom=t["chrom"])
        txs[sym] = tx
        txs[t["transcript_id"]] = tx
    provider = StaticProvider(txs, domains=data["domains"])
    provider.assembly = "GRCh37" if build == "grch37" else "GRCh38"  # echoed under resolved.genome_build
    return provider


def _status(result: dict, name: str) -> set:
    """Statuses of the domain(s) with exactly this name."""
    return {d["status"] for d in result["interface"]["domains"] if d["name"] == name}


# ---------------------------------------------------------------------------
# MED14::HOXA9 (GRCh38)
# ---------------------------------------------------------------------------

def test_med14_hoxa9_literal_exons_e23_a1_is_frameshift():
    r = annotate_fusion(_provider("grch38"), "MED14", "HOXA9", five_exon=23, three_exon=1)
    i = r["interface"]
    assert i["breakpoint_label"] == "E23;A1"
    assert i["in_frame"] is False
    assert i["frame_status"] == "frameshift-truncating"
    assert i["five_last_aa"] == 1044 and i["three_first_aa"] == 1
    assert i["fusion_length"] == 1067


def test_med14_hoxa9_e23_a2_is_in_frame_and_keeps_homeodomain():
    r = annotate_fusion(_provider("grch38"), "MED14", "HOXA9", five_exon=23, three_exon=2)
    i = r["interface"]
    assert i["breakpoint_label"] == "E23;A2"
    assert i["in_frame"] is True
    assert i["frame_status"] == "in-frame"
    assert i["internal_stops"] == 0
    assert i["five_last_aa"] == 1044 and i["three_first_aa"] == 195
    assert i["fusion_length"] == 1123
    assert i["hgvsp_like"].startswith("MED14:p.Met1_Pro1044::HOXA9:p.Asn195_Glu272")
    assert _status(r, "Homeodomain") == {"RETAINED"}
    assert "LOST" in _status(r, "Hox9, N-terminal activation domain")  # exon 1 holds the activation domain
    assert r["warnings"] == []


def test_med14_hoxa9_transcripts_and_strands():
    r = annotate_fusion(_provider("grch38"), "MED14", "HOXA9", five_exon=23, three_exon=2)
    res = r["resolved"]
    assert res["genome_build"] == "GRCh38"
    assert res["five"]["transcript"] == "ENST00000324817" and res["five"]["structure"]["chrom"] == "chrX"
    assert res["three"]["transcript"] == "ENST00000343483" and res["three"]["structure"]["chrom"] == "chr7"
    # Different chromosomes: not adjacent, so not a read-through (skill criterion 7).
    assert res["five"]["structure"]["chrom"] != res["three"]["structure"]["chrom"]


# ---------------------------------------------------------------------------
# ZNF708::RB1 (GRCh37, genomic breakpoints)
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def znf708_rb1():
    return annotate_fusion(
        _provider("grch37"), "ZNF708", "RB1",
        five_genomic="chr19:21512012", three_genomic="chr13:49027129")


def test_znf708_rb1_in_frame_with_only_start_codon_from_znf708(znf708_rb1):
    i = znf708_rb1["interface"]
    assert i["in_frame"] is True
    assert i["frame_status"] == "in-frame"
    assert i["internal_stops"] == 0
    assert i["five_last_aa"] == 1 and i["three_first_aa"] == 566
    assert i["fusion_length"] == 364
    assert i["hgvsp_like"].startswith("ZNF708:p.Met1_Met1::RB1:p.Asp566_Lys928")
    assert znf708_rb1["warnings"] == []


def test_znf708_rb1_breakpoints_resolve_to_expected_exons(znf708_rb1):
    res = znf708_rb1["resolved"]
    assert res["genome_build"] == "GRCh37"
    assert res["five"]["transcript"] == "ENST00000356929"
    assert res["five"]["breakpoint"]["context"]["exon_rank"] == 1
    assert res["three"]["transcript"] == "ENST00000267163"
    assert res["three"]["breakpoint"]["context"]["exon_rank"] == 18
    assert res["five"]["structure"]["chrom"] == "chr19"
    assert res["three"]["structure"]["chrom"] == "chr13"


def test_znf708_rb1_rb1_domains_lost_and_retained(znf708_rb1):
    by_acc = {d["accession"]: d["status"] for d in znf708_rb1["interface"]["domains"]}
    assert by_acc["IPR024599"] == "LOST"        # RB1 N-terminal domain
    assert by_acc["IPR015030"] == "RETAINED"    # RB1 C-terminal domain
    assert by_acc["IPR002719"] == "RETAINED"    # pocket B box
    assert by_acc["IPR002720"] == "DISRUPTED"   # pocket A box, cut by the breakpoint
