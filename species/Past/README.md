# *Past* Annotation Summary

## Contents

- [Run Details](#run-details)
- [Gene Universe](#gene-universe)
- [Confidence Tiers](#confidence-tiers)
- [Annotation Status](#annotation-status)
- [Protein Groups](#protein-groups)
- [CellChat Roles](#cellchat-roles)
- [Tool Versions Used](#tool-versions-used)
- [Gene Lists](#gene-lists)

---

## Run Details

| Field | Value |
|-------|-------|
| Genome version | Past_v2 |
| Proteome source | https://osf.io/user/dhx49 |
| Proteome file | `Porites_astreoides_v2_proteins_gffread_longest.fa` |
| GFF3 file | `Porites_astreoides_v2.gff3` |
| Pipeline run date | 2026-12-11 |
| Merge script | `08_merge_annotate.py` |
| Master table | `Past_master_annotation.tsv` (50,713 genes x 53 columns) |

See [`docs/column_descriptions.md`](../../docs/column_descriptions.md) for full column schema and [`docs/classification_system.md`](../../docs/classification_system.md) for classification logic and protein group definitions.

---

## Gene Universe

| Metric | Value |
|--------|-------|
| Total genes | 50,713 |
| Scaffolds | 1,702 |
| Genes with eggNOG annotation | 23,662 (46.7%) |
| Genes with OrthoFinder ortholog | 15,833 (31.2%) |
| Genes with InterProScan annotation | 23,151 (45.7%) |
| Genes with RBH SwissProt hit | 6,738 (13.3%) |
| Genes with Tier 3 HMM domain hit | 6,534 (12.9%) |
| Genes with Tier 4 BLAST hit | 62 (0.1%) |
| Genes with >=1 TM helix (DeepTMHMM) | 5,275 (10.4%) |
| Genes with signal peptide SP (SignalP) | 2,202 (4.3%) |
| Genes with best human gene name | 22,110 (43.6%) |
| Genes with GO terms (any source) | 22,828 (45.0%) |
| Genes with KEGG pathway names | 9,604 (18.9%) |
| Median protein length | 189 aa |

---

## Confidence Tiers

Evidence strength from orthology and homology sources. See [`docs/classification_system.md`](../../docs/classification_system.md) for tier definitions.

| Tier | n genes | % |
|------|---------|---|
| Gold | 6,092 | 12.0% |
| Silver | 10,218 | 20.1% |
| Bronze | 3,855 | 7.6% |
| Informative | 35 | 0.1% |
| Unclassified | 30,513 | 60.2% |

---

## Annotation Status

Functional characterisation in public databases, following Stephens et al. 2026 (*Genome Biol Evol* evag072).

| Status | n genes | % | Definition |
|--------|---------|---|------------|
| Light | 26,150 | 51.6% | Named human ortholog or informative eggNOG description |
| Partial | 4,393 | 8.7% | Named Pfam domain; no ortholog or functional description |
| Dark | 20,170 | 39.8% | No ortholog, no description, no named domain |

---

## Protein Groups

24 functional groups assigned based on orthology, domain, and HMM evidence. For group definitions and assignment criteria see [`docs/classification_system.md`](../../docs/classification_system.md).

| Protein group | n genes |
|---------------|---------|
| Unclassified | 43,469 |
| GPCR | 849 |
| ECM_Adhesion | 694 |
| Kinase | 600 |
| Signalling | 570 |
| Calcification_Universal | 537 |
| Innate_Immunity_PRR | 537 |
| Transcription_Factor | 525 |
| Innate_Immunity_Signalling | 460 |
| Lectin_Receptor | 398 |
| Innate_Immunity_Effector | 360 |
| Ion_Channel | 305 |
| Innate_Immunity_Antiviral | 248 |
| Symbiosis | 247 |
| Neuron_Neuropeptide | 186 |
| HSP_Chaperone | 180 |
| AMP_Venom | 176 |
| Stem_Cell_GMP | 102 |
| Calcification_IonTransport | 84 |
| Stem_Cell_Proliferation | 73 |
| Calcification_Signalling | 50 |
| Tier4_SCRiP | 37 |
| Tier4_SOMP | 13 |
| Tier4_Neuropep | 10 |
| Stem_Cell_HSC | 3 |

Dual-role genes with a secondary group assignment (`protein_group_secondary`): **73 genes**

---

## CellChat Roles

Predicted intercellular communication roles based on signal peptide and transmembrane topology.

| Role | n genes | % |
|------|---------|---|
| Neither | 42,084 | 83.0% |
| Receptor_candidate | 3,850 | 7.6% |
| Receptor | 2,867 | 5.7% |
| Ligand | 1,912 | 3.8% |

Total putative signalling genes (Ligand + Receptor + Receptor_candidate): **8,629 (17.0%)**

---

## Tool Versions Used

| Tool | Version | Notes |
|------|---------|-------|
| eggNOG-mapper | v2 | eggNOG 5.0 database |
| OrthoFinder | v3.1.0 | MSA mode, 4 species: Past, human, mouse, *N. vectensis* |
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

- `Light_genes.txt` (26,150 genes)
- `Partial_genes.txt` (4,393 genes)
- `Dark_genes.txt` (20,170 genes)
- `CellChat_Ligand.txt` (1,912 genes)
- `CellChat_Receptor.txt` (2,867 genes)
- `CellChat_Receptor_candidate.txt` (3,850 genes)
- `by_protein_group/` (one file per functional group; 24 files total)

An R helper script (`Past_load_gene_lists.R`) is also provided for loading gene lists directly into Seurat or other R workflows.

---

## Gene Model Note

The *P. astreoides* v2 gene set (funannotate) has more short, single-exon models than the other species in this repository (compared before jaGalFasc40 was added), which raises its Dark fraction (39.8%, against 13–28% for the other ten species).

| Gene models | n genes | Dark | Median protein length |
|-------------|---------|------|-----------------------|
| Single-exon | 15,619 (30.8%) | 60.9% | 125 aa |
| Multi-exon | 35,094 (69.2%) | 30.4% | 233 aa |

For comparison, single-exon models make up 0–20% of genes in the other species. Among *O. faveolata* single-exon models, 44.3% are Dark. Short proteins alone do not explain the difference: among proteins ≥100 aa, 38.0% of Past genes are Dark, against 13–24% for the others. Some of these single-exon models may be fragments, transposable-element ORFs or spurious predictions. A BUSCO completeness/fragmentation check of the proteome would help tell these apart from lineage-specific genes. Interpret Dark-gene counts for this species with that in mind.
