# *jaGalFasc40* Annotation Summary

## Contents

- [Run Details](#run-details)
- [Gene Universe](#gene-universe)
- [Confidence Tiers](#confidence-tiers)
- [Annotation Status](#annotation-status)
- [Protein Groups](#protein-groups)
- [CellChat Roles](#cellchat-roles)
- [Tool Versions Used](#tool-versions-used)
- [Gene Lists](#gene-lists)
- [Gene Model Note](#gene-model-note)

---

## Run Details

| Field | Value |
|-------|-------|
| Genome version | jaGalFasc40 + ASG BRAKER3 |
| Species | *Galaxea fascicularis* (second gene set; the first is [`Gfas`](../Gfas/README.md)) |
| Assembly | jaGalFasc40, [GCA_948470475.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_948470475.1/), Aquatic Symbiosis Genomics (ASG) project |
| Proteome source | [ASG BRAKER3 gene set](https://github.com/Aquatic-Symbiosis-Genomics-Project/coral-genomes-annotation/tree/29ad2c51568dcd5ddc2005e08e83b50dd392f3f6/results/jaGalFasc40_Galaxea_fascicularis), commit `29ad2c5` |
| Proteome file | `jaGalFasc40_host_longest.faa` |
| GFF3 file | `jaGalFasc40_host_rep.gff3` |
| Pipeline run date | 2026-12-24 |
| Merge script | `08_merge_annotate.py` |
| Master table | `jaGalFasc40_master_annotation.tsv` (26,457 genes x 53 columns) |

See [`docs/column_descriptions.md`](../../docs/column_descriptions.md) for full column schema and [`docs/classification_system.md`](../../docs/classification_system.md) for classification logic and protein group definitions.

---

## Gene Universe

| Metric | Value |
|--------|-------|
| Total genes | 26,457 |
| Scaffolds | 84 |
| Genes with eggNOG annotation | 16,510 (62.4%) |
| Genes with OrthoFinder ortholog | 10,678 (40.4%) |
| Genes with InterProScan annotation | 17,363 (65.6%) |
| Genes with RBH SwissProt hit | 7,873 (29.8%) |
| Genes with Tier 3 HMM domain hit | 5,060 (19.1%) |
| Genes with Tier 4 BLAST hit | 66 (0.2%) |
| Genes with >=1 TM helix (DeepTMHMM) | 4,678 (17.7%) |
| Genes with signal peptide SP (SignalP) | 3,510 (13.3%) |
| Genes with best human gene name | 13,171 (49.8%) |
| Genes with GO terms (any source) | 15,438 (58.4%) |
| Genes with KEGG pathway names | 5,843 (22.1%) |
| Median protein length | 326 aa |

---

## Confidence Tiers

Evidence strength from orthology and homology sources. See [`docs/classification_system.md`](../../docs/classification_system.md) for tier definitions.

| Tier | n genes | % |
|------|---------|---|
| Gold | 7,227 | 27.3% |
| Silver | 3,978 | 15.0% |
| Bronze | 2,574 | 9.7% |
| Informative | 29 | 0.1% |
| Unclassified | 12,649 | 47.8% |

---

## Annotation Status

Functional characterisation in public databases, following Stephens et al. 2026 (*Genome Biol Evol* evag072).

| Status | n genes | % | Definition |
|--------|---------|---|------------|
| Light | 15,835 | 59.9% | Named human ortholog or informative eggNOG description |
| Partial | 3,206 | 12.1% | Named Pfam domain; no ortholog or functional description |
| Dark | 7,416 | 28.0% | No ortholog, no description, no named domain |

---

## Protein Groups

24 functional groups assigned based on orthology, domain, and HMM evidence. For group definitions and assignment criteria see [`docs/classification_system.md`](../../docs/classification_system.md).

| Protein group | n genes |
|---------------|---------|
| Unclassified | 21,028 |
| GPCR | 848 |
| Transcription_Factor | 527 |
| Kinase | 425 |
| Signalling | 400 |
| ECM_Adhesion | 367 |
| Innate_Immunity_Signalling | 362 |
| Calcification_Universal | 317 |
| Innate_Immunity_PRR | 298 |
| Ion_Channel | 286 |
| Symbiosis | 249 |
| Innate_Immunity_Effector | 244 |
| Lectin_Receptor | 181 |
| Innate_Immunity_Antiviral | 177 |
| Neuron_Neuropeptide | 165 |
| AMP_Venom | 143 |
| HSP_Chaperone | 141 |
| Stem_Cell_GMP | 76 |
| Stem_Cell_Proliferation | 66 |
| Calcification_IonTransport | 49 |
| Tier4_SCRiP | 37 |
| Calcification_Signalling | 36 |
| Tier4_Neuropep | 14 |
| Tier4_SOMP | 12 |
| Stem_Cell_HSC | 9 |

Dual-role genes with a secondary group assignment (`protein_group_secondary`): **50 genes**

---

## CellChat Roles

Predicted intercellular communication roles based on signal peptide and transmembrane topology.

| Role | n genes | % |
|------|---------|---|
| Neither | 18,656 | 70.5% |
| Receptor_candidate | 2,587 | 9.8% |
| Receptor | 2,835 | 10.7% |
| Ligand | 2,379 | 9.0% |

Total putative signalling genes (Ligand + Receptor + Receptor_candidate): **7,801 (29.5%)**

---

## Tool Versions Used

| Tool | Version | Notes |
|------|---------|-------|
| eggNOG-mapper | v2 | eggNOG 5.0 database |
| OrthoFinder | v3.1.0 | MSA mode, 4 species: jaGalFasc40, human, mouse, *N. vectensis* |
| InterProScan | 5.78-109.0 | 17 member databases |
| DIAMOND | v2.2.1 | RBH vs SwissProt (Jan 2026) |
| SignalP | 6.0 | slow-sequential mode |
| DeepTMHMM | 1.0 | 2,000-sequence chunks |
| HMMER | 3.4 | 179 Tier 3 profiles |
| BioPython | v1.87 | pI and MW computation |
| 08_merge_annotate.py | | Integrates all 7 annotation layers; assigns confidence tiers, protein groups, CellChat roles, pI/MW, KEGG pathway names |

---

## Gene Lists

Pre-computed gene lists are in the `gene_lists/` directory:

- `Light_genes.txt` (15,835 genes)
- `Partial_genes.txt` (3,206 genes)
- `Dark_genes.txt` (7,416 genes)
- `CellChat_Ligand.txt` (2,379 genes)
- `CellChat_Receptor.txt` (2,835 genes)
- `CellChat_Receptor_candidate.txt` (2,587 genes)
- `by_protein_group/` (one file per functional group; 24 files total)

An R helper script (`jaGalFasc40_load_gene_lists.R`) is also provided for loading gene lists directly into Seurat or other R workflows.

---

## Gene Model Note

This is the second *G. fascicularis* annotation in this repository. `Gfas` uses the reefgenomics gene models (`gfas1.m1.*` IDs); `jaGalFasc40` uses the BRAKER3 gene models on the chromosome-level jaGalFasc40 assembly (`Gfas-g*` IDs). The two ID systems are not interchangeable.

The proteome holds the longest protein per gene. Mitochondrial and symbiont genes are not included.

| | jaGalFasc40 | Gfas (reefgenomics) |
|---|---|---|
| Genes | 26,457 | 22,418 |
| Light | 15,835 (59.9%) | 16,060 (71.6%) |
| Partial | 3,206 (12.1%) | 2,230 (9.9%) |
| Dark | 7,416 (28.0%) | 4,128 (18.4%) |
| Single-exon genes | 8,509 (32.2%) | 2,744 (12.2%) |
| Dark among single-exon genes | 45.8% | 19.2% |
| Dark among multi-exon genes | 19.6% | 18.3% |

The Dark fraction of multi-exon genes is similar in the two gene sets; most of the difference is in single-exon models. Some of these may be fragments, transposable-element ORFs or spurious predictions, which has not been tested. Interpret Dark-gene counts with that in mind.
