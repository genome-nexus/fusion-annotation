---
name: fusion-oncogenicity-scoring
description: Score a gene fusion's oncogenicity with the VICC Gene Fusion Oncogenicity (GFO) point-based criteria and classify it (oncogenic to benign) with cited evidence.
---

# Gene fusion oncogenicity scoring (VICC GFO draft)

These criteria come from a VICC GFO workgroup talk. They are a draft, not a published standard, so say so in the output. They build on the ClinGen/CGC/VICC somatic oncogenicity SOP (Horak et al., Genet Med 2022, PMID 35101336).

Before scoring, get the fusion (5'::3'), the neoplasm, each partner's transcript, exon and breakpoint, and the reading frame. If the neoplasm is not given, ask for it: criterion 6 depends on it.

## Using this repo's annotation output

If the `annotate_gene_fusion` tool is available (see the README), call it first with the gene pair and exon or genomic breakpoints. It fills in the structural criteria:

- **Criterion 4 (consequence):** read `interface.domains`. Each domain has a `status` of `RETAINED`, `LOST`, `DISRUPTED` or `UNKNOWN`. Ask whether the retained 3' domains (for example a kinase domain) and the retained 5' domains (for example a dimerization or DNA-binding domain) fit the known mechanism of each partner. `LOST` and `DISRUPTED` domains count against "consistent" for a partner whose function depends on them. The domain list comes from InterPro/Pfam annotations and may or may not name a partner's oligomerization or coiled-coil region: live data for EML4 lists the trimerisation domain (IPR064525, residues 6-64) as retained, but the offline fixture does not. When the mechanism rests on literature rather than a listed domain, cite that literature and say the tool output did not show it.
- **Criterion 5 (reading frame):** use `interface.in_frame` and `interface.frame_status`. `in_frame: true` is "Yes". Out of frame, or `internal_stops > 0` before the 3' domains of interest, is "No". If the call could not resolve the frame, use "Unknown". Report any entries in `warnings`.
- **Criterion 3 (junction exons):** `interface.breakpoint_label` (for example `E13;A20`) is the junction to look up in the literature.
- **Criteria 1, 2 and 6:** `knowledge` holds curated gene-pair evidence (`oncogenic`, `diseases`, `sources`, `evidence`). Use it as a lead, and still cite a PMID or database for each answer. `oncogenic` can be empty (live CIViC data returns `null` for EML4::ALK), so never read a missing label as "not oncogenic": fall back to `evidence`, `sources` and the literature. `diseases` is a list of conditions, not a count of neoplasm types: several distinct tumor types in it support "seen in multiple neoplasm types" for criterion 6, but one or two entries do not, and a disease absent from the list is not evidence that the fusion is absent from that neoplasm. For a deeper literature check, the server-side gene curation endpoint (`POST /api/gene-curation`) summarizes PubMed evidence for the exact fusion and for each gene.
- **Criteria 2 and 7 (orientation, read-through):** the tool does not report strand or distance. Take each partner's strand and genomic coordinates from the transcript data (`resolved` for the transcript ids, then the transcript's strand and exon coordinates). Read-through needs the genes to be adjacent and transcribed in the same direction. Partners on different strands or far apart, as in EML4 (+ strand, about 42.2 Mb) and ALK (- strand, about 29.2 Mb), score No (+0).
- **Criterion 8:** not covered by the tool. Judge partner similarity from the literature.

Without the tool, ask the user for the fields above, or find them from the literature, and mark any criterion you could not establish as Unknown.

## Scenario

- **Scenario 1:** one or both partners have been described in gene fusions before. Score with the table below.
- **Scenario 2:** neither partner has been described. Assess these points: whether either gene has documented oncogene or tumor-suppressor function, whether the frame fits that function, whether the genes are adjacent (read-through), and whether oncogenic SNVs or indels are documented in either gene. **The talk gave no point values for Scenario 2, so report the findings without a total or a class.**

## Scenario 1 criteria

| # | Criterion | Points |
|---|---|---|
| 1 | Gene(s) previously described in fusion(s) | A and B together in multiple publications +2. A and B together in a case report or database only +1. A or B in multiple publications +1. A or B in a case report or database only +0 |
| 2 | Partner(s) in the previously described orientation (5'/3') | Both +2. One +1. Neither -2 |
| 3 | Junction exon(s) described before | Both +2. One +1. Neither +0 |
| 4 | Predicted consequence (gain or loss of function; consider domains and regulatory elements) consistent with the partner(s) | Both +2. One +1. Unknown +0. Neither -2 |
| 5 | Reading frame matches at least one partner | Yes +1. Unknown +0. No -1 |
| 6 | Fusion or a partner described in this neoplasm | Restricted to this entity +2. Seen in multiple neoplasm types +1. Unknown or No +0 |
| 7 | Genes adjacent and transcribed in the same direction (read-through) | Yes -4. No +0 |
| 8 | Novel partner functionally similar to known partners | Yes +1. Unknown, NA or No +0 |

Cite the evidence for every answer: a PMID, or a database such as cBioPortal, Mitelman, FusionGDB, COSMIC or ProteinPaint. When the evidence is missing, use the Unknown value. Do not invent PMIDs.

## Classes

Oncogenic >= 10. Likely oncogenic 6 to 9. VUS 0 to 5. Likely benign -1 to -6. Benign <= -7.

**These cut-offs were read off a slide graphic. Check them against the SOP (PMID 35101336) before you report a class, and say whether you did.**

## Output

Give a table with one row per criterion: answer, points and evidence. Then give the total and the class, and one or two sentences on the main gaps. State that the criteria are a VICC GFO draft and that this is a research aid, not a clinical classification.

## Judgment calls the draft leaves open

- **Criterion 4 for scaffold partners.** A 5' partner that only contributes an oligomerization domain (EML4, TPM3, ETV6 and similar) may or may not count as "consistent". Pick one reading, say which, and note the effect on the total (scoring it +1 instead of +2 drops EML4::ALK from 10 to 9).
- **Criterion 6 for recurrent fusions.** A fusion seen across tumor types gets only +1, so well-known pan-cancer fusions can score lower than fusions restricted to one entity. Apply the table as written and mention it when it matters to the class.

## Calibration examples

- **MED14::HOXA9** (B-ALL): +2, +2, +2, +1 (frame), +0 (read-through), +1 (consequence), +1 (neoplasm), +0 (novel partner) = **9, likely oncogenic**
- **ZNF708::RB1** (pediatric choroid plexus carcinoma): +1, +1, +1, +0 (read-through), +1 (consequence), +1 (frame), +1 (neoplasm), +0 (novel partner) = **6, likely oncogenic**
- **EML4::ALK variant 1 (E13;A20)** (lung adenocarcinoma): +2 (PMIDs 17625570, 18083107), +2, +2, +2 (coiled-coil oligomerization plus constitutively active ALK kinase), +1, +1 (multiple neoplasm types, PMID 37773318, taken from the issue and not independently checked), +0, +0 = **10, oncogenic**
