# coral-func-annotation-pipeline

A pipeline for functional annotation of coral proteomes. Each gene model is annotated with orthology assignments, domain architecture, signal peptide predictions, transmembrane topology, and functional classification. Outputs a single master annotation table per species for use in comparative genomics, single-cell RNA-seq, and cell communication analyses.

Annotation status tiers (Light/Partial/Dark) follow the framework of [Stephens et al. 2026](#references).

---

## Contents

- [Species](#species)
- [Pipeline Overview](#pipeline-overview)
- [Output](#output)
- [Repository Structure](#repository-structure)
- [Quick Start](#quick-start)
- [Classification Summary](#classification-summary)
- [Tool Versions](#tool-versions)
- [Parameters](#parameters)
- [Abbreviations](#abbreviations)
- [References](#references)
- [Citation](#citation)
- [License](#license)

---

## Species

### Genome Sources

Proteome sequences are not hosted in this repository. Download from the sources below before running the pipeline. Proteomes marked with * must be downloaded manually and transferred to the cluster (direct wget is not available from the source).

| Species | Abbrev | Source | Proteome file |
|---------|--------|--------|---------------|
| *Galaxea fascicularis* | Gfas | [gfas.reefgenomics.org](http://gfas.reefgenomics.org/) | `gfas_1.0.proteins.fasta` |
| *Galaxea fascicularis* (chromosome-level assembly) | jaGalFasc40 | [NCBI GCA_948470475.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_948470475.1/) assembly; [ASG BRAKER3 gene set](https://github.com/Aquatic-Symbiosis-Genomics-Project/coral-genomes-annotation/tree/29ad2c51568dcd5ddc2005e08e83b50dd392f3f6/results/jaGalFasc40_Galaxea_fascicularis) | `jaGalFasc40_host_longest.faa` |
| *Pocillopora damicornis* | Pdam | [pdam.reefgenomics.org](http://pdam.reefgenomics.org/) | `pdam_proteins.fasta` |
| *Acropora millepora* | Amil | [sebepedroslab/oculina-coral-sc-atlas](https://github.com/sebepedroslab/oculina-coral-sc-atlas/blob/master/data/reference/Amil_long.pep.fasta) * | `Amil_long.pep.mod.fasta` |
| *Stylophora pistillata* | Spis | [sebepedroslab/oculina-coral-sc-atlas](https://github.com/sebepedroslab/oculina-coral-sc-atlas/blob/master/data/reference/Spis_long.pep.fasta) * | `Spis_long.pep.mod.fasta` |
| *Oculina patagonica* | Opat | [sebepedroslab/oculina-coral-sc-atlas](https://github.com/sebepedroslab/oculina-coral-sc-atlas/blob/master/data/reference/Ocupat_long.pep.fasta) * | `Ocupat_long.pep.fasta` |
| *Acropora cervicornis* | Acer | [NCBI GCA_032359415.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_032359415.1/) | — |
| *Orbicella faveolata* | Ofav | University of Miami long-read assembly (internal; Ofav_gen_17) | `Orbicella_faveolata_gen_17.proteins.fa` |
| *Xenia* spp. | Xspp | [NCBI GCF_021976095.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_021976095.1/) (RefSeq mirror of Hu et al. 2020 Carnegie assembly, XeniaSp_v1) | — |
| *Acropora muricata* | Amur | [NCBI GCF_036669905.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_036669905.1/) | — |
| *Porites astreoides* | Past | Genome v2, funannotate gene models ([OSF](https://osf.io/user/dhx49)) | `Porites_astreoides_v2_proteins_gffread_longest.fa` |
| *Nematostella vectensis* | Nvec | [SimrBase](https://simrbase.stowers.org/nematostella) | `NV2g.20240221.protein.fa` |

> For NCBI genomes, download the predicted protein FASTA (`*_protein.faa`) using the NCBI Datasets CLI: `datasets download genome accession <GCA_ID> --include protein`. Proteomes from GitHub (Amil, Spis, Opat) must be downloaded via the GitHub interface or `git clone` and transferred to the cluster manually.
>
> The *Porites astreoides* (Past) proteome was translated from the v2 funannotate GFF3 with gffread v0.12.7, keeping the longest isoform per gene (50,713 proteins; FASTA IDs `FUN_xxxxxx-T#` match the GFF3 mRNA IDs, so no gene-to-protein table is needed).
>
> *G. fascicularis* has two annotations. `Gfas` uses the reefgenomics gene models; `jaGalFasc40` uses the Aquatic Symbiosis Genomics (ASG) BRAKER3 gene models, keeping the longest protein per gene (26,457 proteins; gene IDs `Gfas-g*`). The two ID systems are not interchangeable.
>
> *Nematostella vectensis* (Nvec) serves as a cnidarian outgroup in OrthoFinder and is also fully annotated as a target species.

### Annotation Results

> *P. astreoides* has a higher Dark fraction than the other species, mostly from short single-exon gene models (31% of its genes, 61% of them Dark). See [`species/Past/README.md`](species/Past/README.md#gene-model-note).
>
> The jaGalFasc40 gene set of *G. fascicularis* also has many single-exon models (32% of its genes, 46% of them Dark). See [`species/jaGalFasc40/README.md`](species/jaGalFasc40/README.md#gene-model-note).

| Species | Abbrev | n genes | Gold | Silver | Bronze | Informative | Unclassified | Light | Partial | Dark | Run date |
|---------|--------|---------|------|--------|--------|-------------|--------------|-------|---------|------|----------|
| *Galaxea fascicularis* | Gfas | 22,418 | 31.2% | 23.0% | 10.7% | 0.1% | 35.0% | 71.6% | 9.9% | 18.4% | 2026-06-05 |
| *Galaxea fascicularis* (chromosome-level assembly) | jaGalFasc40 | 26,457 | 27.3% | 15.0% | 9.7% | 0.1% | 47.8% | 59.9% | 12.1% | 28.0% | 2026-12-24 |
| *Pocillopora damicornis* | Pdam | 26,077 | 27.1% | 21.6% | 10.1% | 0.1% | 41.2% | 64.3% | 9.3% | 26.4% | 2026-06-16 |
| *Acropora millepora* | Amil | 28,183 | 23.1% | 19.1% | 7.9% | 0.1% | 49.8% | 64.2% | 11.8% | 24.0% | 2026-07-13 |
| *Stylophora pistillata* | Spis | 29,419 | 25.2% | 18.9% | 14.6% | 0.2% | 41.1% | 68.2% | 15.5% | 16.3% | 2026-07-09 |
| *Oculina patagonica* | Opat | 39,482 | 18.4% | 23.3% | 13.8% | 0.2% | 44.3% | 64.4% | 12.8% | 22.7% | 2026-07-14 |
| *Acropora cervicornis* | Acer | 28,059 | 24.4% | 18.5% | 8.3% | 0.0% | 48.7% | 62.0% | 10.0% | 28.0% | 2026-06-18 |
| *Orbicella faveolata* | Ofav | 32,172 | 22.9% | 18.8% | 13.4% | 0.1% | 44.8% | 62.1% | 12.9% | 25.0% | 2026-06-24 |
| *Xenia* spp. | Xspp | 26,116 | 25.4% | 29.0% | 11.1% | 0.3% | 34.2% | 73.8% | 12.1% | 14.1% | 2026-07-20 |
| *Acropora muricata* | Amur | 42,312 | 17.3% | 23.4% | 19.6% | 0.2% | 39.5% | 69.0% | 17.9% | 13.0% | 2026-07-20 |
| *Porites astreoides* | Past | 50,713 | 12.0% | 20.1% | 7.6% | 0.1% | 60.2% | 51.6% | 8.7% | 39.8% | 2026-12-11 |
| *Nematostella vectensis* | Nvec | 32,495 | 21.5% | 24.6% | 12.0% | 0.1% | 41.7% | 65.7% | 11.1% | 23.2% | 2026-07-06 |

---

## Pipeline Overview

Eight jobs are submitted per species via LSF/BSUB. BSUB job scripts are generated at runtime by `submit_pipeline.sh` and written to the species run directory. All 11 project species, plus the second *G. fascicularis* gene set (jaGalFasc40), are pre-configured in `run_config.sh`; new species can be run by passing paths directly as flags without editing any config file.

| Job | Tool | Purpose | Queue | Wall time |
|-----|------|---------|-------|-----------|
| 01 | eggNOG-mapper v2 | Orthology, GO, KEGG, COG | bigmem | 12 hr |
| 02 | OrthoFinder v3.1.0 | Phylogenetic orthologs (human, mouse, *N. vectensis*) | bigmem | 120 hr |
| 03 | InterProScan 5.78-109.0 | Domain annotation (17 databases; 56 GB memory request) | bigmem | 48 hr |
| 04 | DIAMOND v2.2.1 | Reciprocal best hits vs SwissProt | bigmem | 8 hr |
| 05 | SignalP 6.0 | Signal peptide prediction | bigmem | 96 hr |
| 05b | DeepTMHMM 1.0 | Transmembrane topology (2,000-seq chunks) | bigmem | 16 hr/chunk |
| 06 | HMMER 3.4 | Tier 3 custom HMM profiles (179 profiles) | bigmem | 6 hr |
| 07 | DIAMOND v2.2.1 | Tier 4 curated coral BLAST (17 sequences) | bigmem | 1 hr |
| 08 | 08_merge_annotate.py | Merge all layers → master annotation table | bigmem | 2 hr |

All jobs use the `bigmem` queue because the `general` and `interactive` queues are closed on Pegasus2. SignalP's wall time was raised to 96 hr for large proteomes (Past, 50,713 proteins).

See [`pipeline/README.md`](pipeline/README.md) for full submission instructions, configuration, and HPC notes.

---

## Output

Each species produces a **master annotation table** (53 columns per gene, including protein sequences; see [`docs/column_descriptions.md`](docs/column_descriptions.md) for the full schema) and a set of gene lists. The `protein_sequence` column (column 40) contains the full amino acid sequence for each gene model.

See [`docs/classification_system.md`](docs/classification_system.md) for full classification logic.

---

## Repository Structure

```
coral-func-annotation-pipeline/
│
├── README.md                            # This file
├── LICENSE
│
├── pipeline/
│   ├── README.md                        # Submission instructions, HPC notes, job config
│   ├── 00_setup_annotation_env.sh       # One-time environment and database setup
│   ├── 00b_rebuild_conda_envs.sh        # Rebuild only the conda envs (databases untouched)
│   ├── check_envs.sh                    # Read-only PASS/FAIL health check of envs, tools, databases
│   ├── submit_pipeline.sh               # Master job submission script (generates BSUB scripts)
│   ├── run_config.sh                    # Species paths and pipeline variables
│   └── 08_merge_annotate.py             # Merge and classification script (~1,700 lines)
│
├── databases/
│   └── README.md                        # Database names, versions, download sources
│
├── species/
│   ├── Gfas/                            # Complete
│   │   ├── Gfas_annotation_summary.md       # Results summary (tiers, groups, CellChat)
│   │   ├── Gfas_master_annotation.tsv        # 53-column table (includes protein_sequence)
│   │   │                                     # See docs/column_descriptions.md for schema
│   │   ├── intermediate/
│   │   │   ├── eggnog_results.tsv
│   │   │   ├── interproscan_results.tsv
│   │   │   ├── rbh_swissprot.tsv
│   │   │   ├── signalp_summary.tsv
│   │   │   ├── tier3_hmm_hits.tsv
│   │   │   ├── tier4_blast_hits.tsv
│   │   │   ├── deeptmhmm_merged.gff3
│   │   │   └── orthofinder/
│   │   │       ├── Orthogroups.tsv
│   │   │       ├── Statistics_Overall.tsv
│   │   │       └── Orthologues/
│   │   └── gene_lists/
│   │       ├── Light_genes.txt
│   │       ├── Partial_genes.txt
│   │       ├── Dark_genes.txt
│   │       ├── CellChat_Ligand.txt
│   │       ├── CellChat_Receptor.txt
│   │       ├── CellChat_Receptor_candidate.txt
│   │       └── by_protein_group/        # One .txt file per functional group
│   ├── jaGalFasc40/                     # G. fascicularis, chromosome-level assembly; same structure
│   ├── Pdam/                            # Same structure as Gfas
│   ├── Amil/                            # Same structure as Gfas
│   ├── Spis/                            # Same structure as Gfas
│   ├── Opat/                            # Same structure as Gfas
│   ├── Acer/                            # Same structure as Gfas
│   ├── Ofav/                            # Same structure as Gfas
│   ├── Xspp/                            # Same structure as Gfas
│   ├── Amur/                            # Same structure as Gfas
│   ├── Past/                            # Same structure as Gfas
│   └── Nvec/                            # Same structure as Gfas
│
├── docs/
│   ├── column_descriptions.md           # Full 53-column schema with types, examples, citations
│   └── classification_system.md         # Tier logic, protein groups, CellChat roles, citations
│
└── examples/
    ├── load_annotation.R                # Quick Seurat/tidyverse join example
    └── load_annotation.py               # Quick pandas example
```

---

## Quick Start

```bash
# 1. Clone the repository
git clone https://github.com/kevinhwong1/coral-func-annotation-pipeline.git
cd coral-func-annotation-pipeline

# 2. One-time environment and database setup
# See pipeline/README.md for prerequisites (SignalP license, DeepTMHMM academic license)
bash pipeline/00_setup_annotation_env.sh

# 3. Submit pipeline (LSF/BSUB)
# Pre-configured species (Gfas, jaGalFasc40, Pdam, Acer, Ofav, Amur, Amil, Spis, Opat, Xspp, Past, Nvec):
bash pipeline/submit_pipeline.sh <SPECIES>
# e.g. bash pipeline/submit_pipeline.sh Acer

# New species not in run_config.sh — pass paths directly:
bash pipeline/submit_pipeline.sh <SPECIES> \
    --proteome /path/to/proteome.fasta \
    --gff3     /path/to/annotation.gff3 \
    --genome_version  "MySpecies_v1.0" \
    --proteome_source "https://source.url/" \
    --staging_dir     "/nethome/user/github_upload"
```

See [`pipeline/README.md`](pipeline/README.md) for detailed instructions including database setup, DeepTMHMM chunking, known issues, and HPC queue configuration.

---

## Classification Summary

Genes are classified along four independent axes. Full logic is in [`docs/classification_system.md`](docs/classification_system.md).

**Confidence tier**: evidence strength from orthology and homology sources.
`Gold` > `Silver` > `Bronze` > `Informative` > `Unclassified`

**Annotation status**: functional characterisation in public databases, following Stephens et al. 2026.
`Light` (named ortholog or description) | `Partial` (domain only) | `Dark` (no evidence)

**Protein group**: 24 functional groups for use in Seurat and CellChat analyses.

**CellChat role**: `Ligand`, `Receptor`, `Receptor_candidate`, or `Neither`.

---

## Tool Versions

| Tool | Version | Publication |
|------|---------|-------------|
| eggNOG-mapper | v2 | [Cantalapiedra et al. 2021](https://doi.org/10.1093/molbev/msab293) |
| OrthoFinder | v3.1.0 | [Emms & Kelly 2019](https://doi.org/10.1186/s13059-019-1832-y) |
| InterProScan | 5.78-109.0 | [Jones et al. 2014](https://doi.org/10.1093/bioinformatics/btu031) |
| DIAMOND | v2.2.1 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| SignalP | 6.0 | [Teufel et al. 2022](https://doi.org/10.1038/s41587-021-01156-3) |
| DeepTMHMM | 1.0 | [Hallgren et al. 2022](https://doi.org/10.1101/2022.04.08.487609) |
| HMMER | 3.4 | [Eddy 2011](https://doi.org/10.1371/journal.pcbi.1002195) |
| BioPython | v1.87 | [Cock et al. 2009](https://doi.org/10.1093/bioinformatics/btp163) |

---

## Parameters

Parameters for each annotation step. Tools were run with default parameters unless otherwise noted.

| Step | Tool | Parameters |
|------|------|------------|
| eggNOG orthology | eggNOG-mapper v2 | Default sensitivity (`--sensmode default`); eggNOG 5.0 database |
| Ortholog inference | OrthoFinder v3.1.0 | MSA mode (`-M msa`); 4 species: coral, human, mouse, *N. vectensis* |
| Domain annotation | InterProScan 5.78-109.0 | Per-database cutoffs as distributed (Pfam uses GA bit-score thresholds; PANTHER e-value ≤ 1e-3; other databases use database-specific defaults). No user-level e-value filter applied. |
| RBH vs SwissProt | BLAST+ blastp | e-value ≤ 1e-5; `-max_target_seqs 1` (applied in both directions independently) |
| Signal peptide | SignalP 6.0 | `--mode slow-sequential`; `--organism eukarya`; classification threshold set by model output (no user-adjustable cutoff) |
| TM topology | DeepTMHMM 1.0 | Default model parameters; proteomes split into 2,000-sequence chunks; CPU inference |
| Tier 3 HMM | HMMER 3.4 hmmsearch | `-E 1e-3 --domE 1e-3`; 179 custom coral/metazoan HMM profiles |
| Tier 4 BLAST | BLAST+ blastp | e-value ≤ 1e-5; `-max_target_seqs 5`; 17 curated coral reference sequences |
| pI and MW | BioPython v1.87 ProteinAnalysis | Lehninger pKa scale (default) |
| KEGG pathway names | KEGG REST API | Batch retrieval; 10 KOs per call; 0.2s interval between calls |

### Classification thresholds

| Classification | Threshold / rule |
|---------------|-----------------|
| Gold tier | OrthoFinder ortholog **AND** RBH SwissProt hit (both required) |
| Silver tier | OrthoFinder ortholog **OR** RBH SwissProt hit |
| Bronze tier | Tier 3 HMM hit **OR** informative eggNOG keyword **OR** IPS Pfam hit |
| CellChat Ligand | SignalP class = SP **AND** tmhmm_n_tmrs = 0 |
| CellChat Receptor | In receptor group **OR** (SP + tmhmm_n_tmrs ≥ 1) |
| CellChat Receptor_candidate | tmhmm_n_tmrs ≥ 1, not in known receptor group |

See [`docs/classification_system.md`](docs/classification_system.md) for full classification logic and protein group definitions.


---

## Abbreviations

| Abbreviation | Definition |
|--------------|-----------|
| AMP | Antimicrobial peptide |
| BLAST | Basic Local Alignment Search Tool |
| BSUB | Batch submission command for the LSF scheduler |
| COG | Clusters of Orthologous Groups |
| DBD | DNA-binding domain |
| ECM | Extracellular matrix |
| ESM | Evolutionary Scale Modeling (protein language model used by DeepTMHMM) |
| GFF3 | General Feature Format version 3 |
| GMP | Granulocyte-mast cell precursor |
| GO | Gene Ontology |
| GPCR | G protein-coupled receptor |
| HMM | Hidden Markov Model |
| HPC | High-performance computing cluster |
| HSC | Haematopoietic stem cell |
| HSP | Heat shock protein |
| IPS | InterProScan |
| JID | Job identifier assigned by the LSF scheduler |
| KEGG | Kyoto Encyclopedia of Genes and Genomes |
| KO | KEGG Orthology identifier |
| LSF | Load Sharing Facility (HPC job scheduler) |
| MACPF | Membrane attack complex/perforin domain |
| MSA | Multiple sequence alignment |
| MW | Molecular weight (reported in kDa) |
| NLR | NOD-like receptor |
| OAS | Oligoadenylate synthase |
| OG | Orthogroup (as defined by OrthoFinder) |
| OOM | Out of memory |
| pI | Isoelectric point |
| PRR | Pattern recognition receptor |
| RBH | Reciprocal Best Hit |
| SCRiP | Short Cysteine-Rich Protein (coral-specific venom/defence protein family) |
| SOMP | Skeletal Organic Matrix Protein (coral calcification-associated) |
| SP | Signal peptide (as classified by SignalP 6.0) |
| SRCR | Scavenger receptor cysteine-rich domain |
| STING | Stimulator of Interferon Genes |
| TF | Transcription factor |
| TGF | Transforming growth factor |
| TLR | Toll-like receptor |
| TM | Transmembrane |
| TRAF | TNF receptor-associated factor |
| TRIM | Tripartite motif protein |
| TSV | Tab-separated values |


---

## References

- Stephens TJ, et al. Widespread dark gene evolution in stony corals. *Genome Biol Evol.* 2026;18(4):evag072. https://doi.org/10.1093/gbe/evag072
- Levy S, et al. A single-cell atlas of the coral *Stylophora pistillata*. *Cell.* 2021;184(10):2454–2468. https://doi.org/10.1016/j.cell.2021.04.005
- Helgoe J, et al. Cnidarian innate immunity. *Biol Rev.* 2024. https://doi.org/10.1111/brv.13077
- Lian et al. Coral symbiosis gene regulation. *Sci Adv.* 2025.
- Quigley et al. Coral calcification mechanisms. *Sci Adv.* 2025.

---

## Citation

If you use this pipeline or the annotation data, please cite:

> Wong K. (2026). coral-func-annotation-pipeline. GitHub. https://github.com/kevinhwong1/coral-func-annotation-pipeline

and the framework paper:

> Stephens TJ, et al. Widespread dark gene evolution in stony corals. *Genome Biol Evol.* 2026;18(4):evag072. https://doi.org/10.1093/gbe/evag072

and the individual tool publications listed in the Tool Versions table above.

---

## License

Pipeline scripts: GPL-3.0
Annotation data: CC-BY 4.0
See `LICENSE` for details.
