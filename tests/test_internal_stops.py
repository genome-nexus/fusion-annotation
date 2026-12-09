"""Regression tests for premature stop codon counting (interface.internal_stops)
and its interaction with fusion_protein_seq, frame_status, and sanity warnings.

All tests use small synthetic sequences and StaticProvider (no network).
"""
from __future__ import annotations

from fusion_annotation import Transcript, annotate_effect, annotate_fusion
from fusion_annotation.providers import StaticProvider


def _tx(symbol: str, cds: str, exon_cds: list[tuple[int, int]] | None = None) -> Transcript:
    """Build a minimal synthetic Transcript with protein matching its CDS."""
    from fusion_annotation.core import translate

    prot = translate(cds).split("*")[0]
    return Transcript(
        gene_symbol=symbol,
        gene_id=f"ENSG_{symbol}",
        transcript_id=f"ENST_{symbol}",
        strand=1,
        cds=cds,
        protein=prot,
        exon_cds=exon_cds or [(1, len(cds))],
    )


def test_in_frame_no_premature_stops():
    """In-frame fusion with only the 3' partner's natural terminal stop -> internal_stops == 0."""
    # 5' kept: ATG GCT AAA (M A K)
    # 3' kept: GGC TTT TAA (G F *)
    # fusion CDS: ATG GCT AAA GGC TTT TAA -> M A K G F *
    five = _tx("FIVE", "ATGGCTAAAGGGTAG")
    three = _tx("THREE", "ATGCCCGGCTTTTAA")

    fp = annotate_effect(five, three, five_cds_end=9, three_cds_start=7)

    assert fp.in_frame is True
    assert fp.internal_stops == 0
    assert fp.frame_status == "in-frame"
    assert fp.fusion_protein_seq == "MAKGF"
    assert fp.fusion_length == 5


def test_in_frame_full_three_cds_natural_terminal_stop_excluded():
    """3' CDS ending in its natural terminal stop, fully retained and in frame -> 0 internal stops."""
    # 5' kept: ATG GCT (M A)
    # 3' kept (full CDS, from pos 1): ATG GGC TTT TAA (M G F *)
    # fusion CDS: ATG GCT ATG GGC TTT TAA -> M A M G F *
    five = _tx("FIVE", "ATGGCTAAATAA")
    three = _tx("THREE", "ATGGGCTTTTAA")

    fp = annotate_effect(five, three, five_cds_end=6, three_cds_start=1)

    assert fp.in_frame is True
    assert fp.internal_stops == 0
    assert fp.frame_status == "in-frame"
    assert fp.fusion_protein_seq == "MAMGF"
    assert fp.fusion_length == 5


def test_in_frame_final_hybrid_stop_with_stopless_three_cds():
    """Final '*' formed by a hybrid junction codon with a stop-less 3' CDS must be counted."""
    # Repro: 5' kept (4 nt): ATG T
    # 3' CDS (stop-less, 6 nt): ATG AAA, kept from pos 5 (2 nt): AA
    # fusion CDS (6 nt, in-frame length): ATG TAA -> M *
    five = _tx("FIVE", "ATGTTTGGCTAA")
    three = _tx("THREE", "ATGAAA")

    fp = annotate_effect(five, three, five_cds_end=4, three_cds_start=5)

    assert fp.in_frame is True
    assert fp.hybrid_codon is True
    assert fp.junction_residue is None
    assert fp.internal_stops == 1
    assert fp.frame_status != "in-frame"
    assert fp.frame_status == "out-of-frame"
    assert fp.fusion_protein_seq == "M"
    assert fp.fusion_length == 1


def test_in_frame_final_hybrid_stop_straddling_three_natural_stop_is_counted():
    """A hybrid junction codon built from only the last 2 nt of the 3' stop is not intact and is counted."""
    # 5' kept (4 nt): ATG T
    # 3' CDS (9 nt, ends in natural TAA): ATG GGC TAA, kept from pos 8 (2 nt): AA
    # fusion CDS (6 nt): ATG TAA -> M * (stop straddles junction, not wholly in 3' suffix)
    five = _tx("FIVE", "ATGTTTGGCTAA")
    three = _tx("THREE", "ATGGGCTAA")

    fp = annotate_effect(five, three, five_cds_end=4, three_cds_start=8)

    assert fp.in_frame is True
    assert fp.hybrid_codon is True
    assert fp.internal_stops == 1
    assert fp.frame_status == "out-of-frame"
    assert fp.fusion_protein_seq == "M"
    assert fp.fusion_length == 1


def test_in_frame_shifted_final_stop_in_incomplete_three_cds_is_counted():
    """A final '*' wholly in the 3' suffix but out of the 3' partner's own frame must be counted."""
    # 5' kept (4 nt): ATG T
    # 3' CDS (8 nt, CDS-incomplete, not a multiple of 3): ATG GCT AA
    # 3' kept from pos 4 (5 nt): GCT AA
    # fusion CDS (9 nt, in-frame length): ATG TGC TAA -> M C *
    # TAA sits at 3' CDS indices [5:8], which is out of 3's own frame (5 % 3 == 2).
    five = _tx("FIVE", "ATGTTTGGCTAA")
    three = _tx("THREE", "ATGGCTAA")

    fp = annotate_effect(five, three, five_cds_end=4, three_cds_start=4)

    assert fp.in_frame is True
    assert fp.internal_stops == 1
    assert fp.frame_status == "out-of-frame"
    assert fp.fusion_protein_seq == "MC"
    assert fp.fusion_length == 2


def test_in_frame_premature_stop_at_hybrid_junction():
    """In-frame fusion whose hybrid junction codon is a stop codon -> internal_stops == 1."""
    # 5' kept (4 nt): ATG T
    # 3' kept (11 nt, from pos 2 of 12-nt CDS): AA GCT GGC TAA
    # fusion CDS (15 nt, in-frame): ATG TAA GCT GGC TAA -> M * A G *
    five = _tx("FIVE", "ATGTTTGGCTAA")
    three = _tx("THREE", "GAAGCTGGCTAA")

    fp = annotate_effect(five, three, five_cds_end=4, three_cds_start=2)

    assert fp.in_frame is True
    assert fp.hybrid_codon is True
    assert fp.junction_residue is None
    assert fp.internal_stops == 1
    assert fp.fusion_protein_seq == "M"
    assert fp.fusion_length == 1
    assert fp.frame_status == "out-of-frame"


def test_in_frame_multiple_premature_stops():
    """Multiple premature stops before the 3' terminal stop are all counted,
    while fusion_protein_seq and fusion_length truncate at the first stop.
    """
    # 5' kept (12 nt): ATG GCT TAA AAA (M A * K)
    # 3' kept (12 nt): GGC TGA TTT TAA (G * F *)
    # fusion CDS (24 nt): M A * K G * F * -> 2 premature stops, 1 natural terminal stop
    five = _tx("FIVE", "ATGGCTTAAAAATAA")
    three = _tx("THREE", "ATGGGCTGATTTTAA")

    fp = annotate_effect(five, three, five_cds_end=12, three_cds_start=4)

    assert fp.in_frame is True
    assert fp.internal_stops == 2
    assert fp.fusion_protein_seq == "MA"
    assert fp.fusion_length == 2
    assert fp.frame_status == "out-of-frame"


def test_out_of_frame_frameshift_with_premature_stops():
    """Out-of-frame fusion hitting premature stop(s) in the shifted 3' frame."""
    # 5' kept (7 nt): ATG GCT T
    # 3' kept (12 nt, from pos 4 of 15-nt CDS): AA GGT TGA CCC C
    # fusion_cds (19 nt, 19 % 3 == 1): ATG GCT TAA GGT TGA CCC C
    # Translated (first 18 nt): ATG(M) GCT(A) TAA(*) GGT(G) TGA(*) CCC(P) (trailing C dropped)
    five = _tx("FIVE", "ATGGCTTGGTAA")
    three = _tx("THREE", "ATGAAGGTTGACCCC")

    fp = annotate_effect(five, three, five_cds_end=7, three_cds_start=4)

    assert fp.in_frame is False
    assert fp.frame_status == "frameshift-truncating"
    assert fp.internal_stops == 2
    assert fp.fusion_protein_seq == "MA"
    assert fp.fusion_length == 2


def test_out_of_frame_stop_at_last_translated_codon_is_counted():
    """In an out-of-frame fusion, a stop at the final translated codon is NOT
    the 3' partner's natural terminal stop (1-2 nt remain untranslated) and must be counted.
    """
    # 5' kept (4 nt): ATG G
    # 3' kept (9 nt): CT AAA TAG C -> wait, 3' CDS length 12: ATG CTA AAT AGC -> from pos 4 (9 nt): CTA AAT AGC
    # fusion_cds (13 nt, 13 % 3 == 1): ATG GCT AAA TAG C -> translated (12 nt): M A K *
    five = _tx("FIVE", "ATGGGCTAA")
    three = _tx("THREE", "ATGCTAAATAGC")

    fp = annotate_effect(five, three, five_cds_end=4, three_cds_start=4)

    assert fp.in_frame is False
    assert fp.frame_status == "frameshift-truncating"
    assert fp.internal_stops == 1
    assert fp.fusion_protein_seq == "MAK"
    assert fp.fusion_length == 3


def test_out_of_frame_without_premature_stop():
    """Short out-of-frame fusion that encounters no stop codon in the shifted frame."""
    # 5' kept (4 nt): ATG G
    # 3' kept (6 nt): CT AAA -> fusion_cds (10 nt, 10 % 3 == 1): ATG GCT AAA G -> M A K
    five = _tx("FIVE", "ATGGGCTAA")
    three = _tx("THREE", "ATGCTAAAG")

    fp = annotate_effect(five, three, five_cds_end=4, three_cds_start=4)

    assert fp.in_frame is False
    assert fp.frame_status == "frameshift-truncating"
    assert fp.internal_stops == 0
    assert fp.fusion_protein_seq == "MAK"
    assert fp.fusion_length == 3


def test_known_oncogenic_pair_warns_on_premature_in_frame_stop():
    """annotate_fusion flags a known oncogenic pair when an in-frame-length
    construct has internal_stops > 0 (frame_status == 'out-of-frame').
    """
    # 5' exon 1 ends at CDS pos 4 (ATG T), 3' exon 1 starts at CDS pos 2 (AA GCT GGC TAA)
    # -> fusion CDS ATG TAA GCT GGC TAA (in-frame length, 1 premature stop at hybrid codon)
    eml4 = _tx("EML4", "ATGTTTGGCTAA", exon_cds=[(1, 4), (5, 12)])
    alk = _tx("ALK", "GAAGCTGGCTAA", exon_cds=[(1, 1), (2, 12)])
    provider = StaticProvider({"EML4": eml4, "ALK": alk})

    res = annotate_fusion(provider, "EML4", "ALK", five_exon=1, three_exon=2)

    assert res["interface"]["in_frame"] is True
    assert res["interface"]["internal_stops"] == 1
    assert res["interface"]["frame_status"] == "out-of-frame"
    assert res["interface"]["fusion_protein_seq"] == "M"
    assert res["interface"]["fusion_length"] == 1
    assert any("out-of-frame" in w for w in res["warnings"])
