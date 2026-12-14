# Gnotobiotics Project Data Analysis

Analysis code for the multi-omic study of diet-induced obesity and lifestyle intervention in mice, accompanying the manuscript:

> **Multi-omic dissection of reversible and persistent molecular alterations in diet-induced obesity**

> Jordi Rofes, Joan Miro-Blanch, … Oscar Yanes. bioRxiv (https://doi.org/10.64898/2026.09.08.749914)

This repository contains the R Markdown scripts used to process each omics layer, integrate them with **MOFA2** (Multi-Omics Factor Analysis), and reproduce the figures and supplementary tables of the paper.

---

## Table of contents

1. [Overview](#overview)
2. [Experimental design](#experimental-design)
3. [Repository structure](#repository-structure)
4. [Requirements](#requirements)
5. [Getting started](#getting-started)
6. [Analysis pipeline](#analysis-pipeline)
7. [Omics layers and software](#omics-layers-and-software)
8. [Inputs](#inputs)
9. [Outputs](#outputs)
10. [Key scripts](#key-scripts)
11. [Data availability](#data-availability)
12. [Citation](#citation)

---

## Overview

The project characterizes the molecular response of mice to a high-fat diet (HFD) and to a subsequent lifestyle intervention combining diet modification, caloric restriction and exercise. It also compares germ-free (GF) and conventionally raised (CV) mice to identify hepatic functions that depend on the gut microbiota.

Seven omics layers from liver and gut are integrated:

- RNA sequencing (transcriptomics)
- whole-genome bisulfite sequencing (DNA methylation)
- histone-modification proteomics (LC–MS)
- untargeted metabolomics (LC–MS)
- targeted metabolomics (LC–MS/MS)
- metallomics (ICP–MS)
- shotgun metagenomics (taxonomic and functional profiles)

The central result is a two-axis decomposition: **Factor 1** captures alterations that are reversed by the intervention, while **Factor 2** captures alterations that persist, largely associated with microbial functional impairment and cobalt depletion.

## Experimental design

| Model | Description | Groups |
|---|---|---|
| **LiMa** (Lifestyle Matters) | 16 weeks of chow or high-fat diet, followed by a 10-week lifestyle intervention in a subset of HFD mice | `CNT`, `HFD`, `INT` |
| **HFDex** (low responders) | HFD-exposed mice that did not develop the full metabolic phenotype; used as an intermediate state | `HFE` |
| **GFCV** (germ-free validation) | Germ-free vs conventionally raised mice | `GFM`, `GFF`, `CVM`, `CVF` |

Group coding in sample names:

- **LiMa:** the 5th character of the sample name encodes the group: `C` → CNT, `H` → HFD, `I` → INT, `E` → HFE.
- **GFCV:** the 1st character is `C`/`G` (conventional/germ-free), the 2nd is `M`/`F` (sex), and the 4th is the sequencing batch.

Pairwise contrasts are named with a hyphen, e.g. `HFD-CNT`, `INT-CNT`, `INT-HFD` (LiMa) and `GFM-CVM` (GFCV). Statistics stored in `rowData` follow the patterns `<contrast>.adj.p.value` and `<contrast>.log2FC`.

## Repository structure

```
gnotobiomics_project_data_analysis/
├── Manuscript_RofesJ_et_al_MSB.docx   # manuscript
├── README.md / README.txt              # documentation
├── CITATIONS.md                       # software citations
├── libs.txt                           # library() calls used across the scripts
├── inputs/                            # input data, one folder per omic
├── outputs/                           # generated results, one folder per omic
└── scripts/                           # all analysis code
```

`inputs/` and `outputs/` are not tracked by git. `outputs/` is fully reproducible from `inputs/` and the scripts, and may already contain generated results in an existing checkout.

## Requirements

- **R 4.3** (the version the scripts were tested with)
- **RStudio** or any R Markdown-capable editor (recommended for knitting `.Rmd` reports)
- **Bioconductor** packages, installed through `BiocManager`
- **devtools** for the GitHub-only packages `RHermes` and `qHermes`

The full package list is declared in `scripts/Master_Script.Rmd`, and the per-script `library()` calls are collected in `libs.txt`. Highlights include:

- Integration and omics: `MOFA2`, `MultiAssayExperiment`, `SummarizedExperiment`, `TreeSummarizedExperiment`, `mia`, `mixOmics`
- Sequencing: `DESeq2`, `edgeR`, `limma`, `methrix`, `bsseq`, `dmrseq`, `DSS`, `ChIPseeker`, `clusterProfiler`
- Metabolomics: `xcms`, `MSnbase`, `MetaboAnalystR`, `pmp`, `RHermes`, `qHermes`
- Visualization: `ggplot2`, `patchwork`, `cowplot`, `circlize`, `networkD3`, `pheatmap`, `ggVennDiagram`

## Getting started

1. **Clone the repository**

   ```bash
   git clone <repository-url>
   cd gnotobiomics_project_data_analysis
   ```

2. **Download the input data**

   Inputs are archived on Zenodo (`https://doi.org/10.5281/zenodo.22807653`). Download them and place them in the `inputs/` folder, keeping the per-omic subfolder names (`RNA_Sequencing/`, `WGB_DNA_Methylation/`, …).

3. **Install the R packages**

   Open `scripts/Master_Script.Rmd` and run the first chunks, or install the packages manually. The script installs packages from CRAN, falls back to Bioconductor, and installs the GitHub-only packages with:

   ```r
   devtools::install_github("RogerGinBer/RHermes@devel")
   devtools::install_github("RogerGinBer/qHermes")
   ```

4. **Run the pipeline**

   Knit `scripts/Master_Script.Rmd`. It creates the output directories, renders each per-omic script if its results are missing, then runs the multi-omics processing and integration reports.

   Because all scripts use paths relative to their own location (e.g. `../../inputs/...`), make sure the working directory is the subfolder containing the script being knitted (RStudio does this automatically when knitting an `.Rmd`).

## Analysis pipeline

```
inputs/<Omic>/                              raw or provider-processed data
        │
        ▼  scripts/<Omic>/<Omic>_script.Rmd
outputs/<Omic>/<Omic>_exp_lima.rds           processed per-omic experiment objects
outputs/<Omic>/<Omic>_exp_gfcv.rds
        │
        ▼  Multi_Omics_Processing.Rmd
outputs/Multi_Omics_Analysis/
    Multi_Omics_Analysis_exp_lima.rds       merged MultiAssayExperiment
    Multi_Omics_Analysis_exp_gfcv.rds
    Multi_Omics_Analysis_MA_exp_lima.rds    after imputation / VST / ComBat / scaling
    Multi_Omics_Analysis_MA_exp_gfcv.rds
        │
        ▼  MOFA_Models.Rmd  (rendered per configuration)
outputs/Multi_Omics_Analysis/MOFA_Results/<results_name>/
    model.hdf5, weight_list.rds, factor_data.rds, …
        │
        ▼  Multi_Omics_Analysis.Rmd / Multi_Omics_Analysis_GFCV.Rmd
outputs/Paper_Figures/, outputs/Paper_Figures_GFCV/,
enrichment tables, correlations, supplementary files
```

Normalization and preprocessing of each layer are implemented as composable functions in `scripts/Utility_Functions/utilities.R` (`impute_knn_assay`, `count_vst_deseq2`, `ComBat_norm`, `scale_assay`, …) and applied per omic in `Multi_Omics_Processing.Rmd`.

## Omics layers and software

| Omic | Platform / main tools | Script folder |
|---|---|---|
| RNA sequencing | Illumina HiSeq 2500; STAR, HTSeq, DESeq2 | `RNA_Sequencing/` |
| DNA methylation (WGBS) | Illumina NovaSeq 6000; nf-core/methylseq, Bismark, methrix, dmrseq, DSS, ChIPseeker | `WGB_DNA_Methylation/` |
| Histone modifications | LC–MS (Q Exactive HF, PRM); Skyline | `Histone_Modifications_Proteomics/` |
| Untargeted metabolomics | Agilent 6550 Q-TOF; XCMS, RHermes/qHermes, mummichog | `Untargeted_Metabolomics/` |
| Targeted metabolomics | Agilent 6490 QqQ; MassHunter | `Targeted_Metabolomics/` |
| Metallomics | Agilent 8800 ICP–MS | `Metallomics/` |
| Shotgun metagenomics | Illumina HiSeq 2500; MAPseq/SILVA, MEGAHIT, Prokka, COG, Bowtie2, mia/vegan/DESeq2 | `Shotgun_Metagenomics/` |

## Inputs

Input data are organized by omic under `inputs/`:

| Folder | Representative contents |
|---|---|
| `Histone_Modifications_Proteomics/` | Relative-abundance PTM tables (LiMa and GFCV) |
| `Metallomics/` | `metallomics_raw.xlsx` |
| `Mice_Data/` | Animal and metabolic phenotype spreadsheets |
| `RNA_Sequencing/` | Merged metadata and raw counts, GTF, annotation and TF interaction tables |
| `Shotgun_Metagenomics/` | Taxonomic and functional profiles plus annotation databases |
| `Targeted_Metabolomics/` | `liver/`, `cecum/`, `colon/`, `serum/` |
| `Untargeted_Metabolomics/` | `Hilic_Positive/`, `Hilic_Negative/`, `RP_Positive/`, compound database, metadata |
| `WGB_DNA_Methylation/` | `lima_coverage/`, `gfcv_coverage/`, metadata |

## Outputs

Each omic gets a folder under `outputs/`, and the integration results go to `outputs/Multi_Omics_Analysis/`:

| Folder | Contents |
|---|---|
| `outputs/<Omic>/` | Processed experiment objects, DMR/statistical results, QC plots |
| `outputs/Multi_Omics_Analysis/` | Merged `MultiAssayExperiment` objects, MOFA models, enrichment and correlation results, supplementary tables |
| `outputs/Multi_Omics_Analysis_GFCV/` | Germ-free vs conventional integration results |
| `outputs/Paper_Figures/` | Main and extended-view figures |
| `outputs/Paper_Figures_GFCV/` | Germ-free validation figures |

Some folders in `outputs/` (for example `X16S_Metagenomics/`) may come from analyses that do not have a dedicated script in this checkout.

## Key scripts

| Script | Purpose |
|---|---|
| `scripts/Master_Script.Rmd` | Entry point: installs packages and renders the pipeline |
| `scripts/Utility_Functions/utilities.R` | Shared PCA/heatmap/enrichment/normalization helpers |
| `scripts/<Omic>/<Omic>_script.Rmd` | Per-omic processing and differential analysis |
| `scripts/Multi_Omics_Analysis/Multi_Omics_Processing.Rmd` | Merges layers into `MultiAssayExperiment` objects and normalizes them |
| `scripts/Multi_Omics_Analysis/MOFA_Models.Rmd` | Parameterized MOFA2 model training and report |
| `scripts/Multi_Omics_Analysis/Multi_Omics_Analysis.Rmd` | LiMa integration, MOFA interpretation, enrichment, correlations, figures |
| `scripts/Multi_Omics_Analysis/Multi_Omics_Analysis_GFCV.Rmd` | Germ-free vs conventional integration |
| `scripts/WGB_DNA_Methylation/WGB_DNA_Methylation_script.Rmd` | Driver for the methylation sub-pipeline |

## Data availability

- **Analysis code:** this repository
- **Input data and Supplementary Files 1–5:** Zenodo, `https://doi.org/10.5281/zenodo.22807653`
- **RNA-seq and shotgun metagenomics:** NCBI SRA, `PRJNA1533675` and `PRJNA1534182`
- **WGBS:** European Nucleotide Archive, `PRJEB61650`
- **Histone proteomics:** ProteomeXchange via PRIDE, `PXD084769`

## Citation

If you use this code or data, please cite the manuscript:

> Rofes J. et al. *Multi-omic dissection of reversible and persistent molecular alterations in diet-induced obesity.*

Software citations for all packages used are listed in `CITATIONS.md`.
