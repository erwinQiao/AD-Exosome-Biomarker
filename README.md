# AD Exosome Biomarker

Identification and validation of exosome-derived biomarkers for atopic dermatitis.

## Overview

This repository contains the analysis code for identifying diagnostic biomarkers for atopic dermatitis (AD) using integrated transcriptomic data (bulk microarray + single-cell RNA-seq).

## Datasets

**Discovery (bulk microarray, all Affymetrix HG-U133 Plus 2.0 / GPL570):**

| GEO accession | Design | Samples retained |
|---|---|---|
| GSE182740 | AD / psoriasis / normal skin biopsies | AD + normal only |
| GSE120721 | Laser-capture microdissected AD skin | whole-tissue biopsies only |
| GSE32924 | AD lesional / non-lesional / normal skin | all |
| GSE27887 | NB-UVB phototherapy (paired pre/post) | pre-treatment only |

**Validation (bulk):** GSE5667 (Affymetrix HG-U133A / GPL96) — 5 normal, 6 non-lesional, 6 lesional AD skin biopsies.

**Single-cell:** PRJNA614539 (SRA, 17 skin biopsies; cellranger output expected as `SRR*/outs/filtered_feature_bc_matrix/`).

## Data Files

```
data/
├── immunelist.xlsx       # Immune cell gene signatures for ssGSEA analysis
└── overlap_genes.xlsx    # Exosome-related gene list (Vesiclepedia-derived)
```

GEO files are downloaded to `data/GEO/`; intermediate checkpoints are saved as `.qs` files (`data/countdata.qs`, `AL_train.qs`, ...).

## Analysis Pipeline

```
scripts/
├── 01_GEO_download_data.R          # Data download and preprocessing
├── 02_PCA_DEG_gene_data.R          # QC, batch correction (ComBat), DEG analysis (limma)
├── 03_volcano_heatmap_Veen_plot.R  # Volcano plots, heatmaps, Venn diagram
├── 04_go_kegg_plot.R               # GO and KEGG enrichment analysis
├── 05_ML_Veen_ROC_data.R           # Feature selection (LASSO, RF, SVM-RFE),
│                                    #   Venn intersection, ROC validation (GSE5667)
├── 06_Immune_infiltration.R        # Immune infiltration (ssGSEA) + biomarker correlation
├── 07_singlecell_pipline.R         # scRNA-seq processing (Seurat + DoubletFinder + Harmony),
│                                    #   cell type annotation
├── 08_miloR.R                      # Differential abundance analysis (miloR)
├── 09_feature_gene.R               # Feature gene validation (single cell)
├── 10_pseudobulking.R              # Pseudo-bulk DESeq2 per cell type + volcano plots
└── 11_scTenifoldKnk.R              # Virtual gene knockout (single-cell network perturbation)
```

## Sample Groups

- **AL**: Acute lesional skin
- **ANL**: Non-acute lesional skin
- **Normal**: Healthy control skin

## Final Biomarker Panels

- **AL panel**: KIF14, SVIP, ADAM19, CYP2J2, EZH2 (GSE5667 validation uses the 4-gene subset; SVIP has no probe on GPL96)
- **ANL panel**: B3GAT3, NT5C

## Requirements

```r
# Install from CRAN
install.packages(c("tidyverse", "ggplot2", "ggpubr", "ggprism", "ggrepel", "ggtext",
                   "randomForest", "glmnet", "caret", "pROC", "FactoMineR", "factoextra",
                   "Seurat", "harmony", "VennDiagram", "pheatmap", "patchwork", "gridExtra",
                   "Hmisc", "qs", "rio", "openxlsx2", "e1071", "kernlab", "scTenifoldKnk"))

# Install from Bioconductor
BiocManager::install(c("GEOquery", "limma", "sva", "clusterProfiler", "org.Hs.eg.db",
                       "ComplexHeatmap", "GSVA", "miloR", "scater", "scran",
                       "SingleCellExperiment", "BiocParallel", "scop"))

# Install from GitHub
remotes::install_github("chris-mcginnis-ucsf/DoubletFinder")
```

## Usage

Run scripts sequentially in a single R session (scripts share in-memory objects;
several scripts also write `.qs` checkpoints that can be reloaded instead):

```r
source("scripts/01_GEO_download_data.R")
source("scripts/02_PCA_DEG_gene_data.R")
# ... through 11
```

Notes:
- Scripts 01–02 expect the working directory to be the project root.
- Script 07 (single-cell) expects cellranger output under `SRR*/outs/filtered_feature_bc_matrix/` and is memory-intensive.
- Random seed: 2026. Parallel sections use `makeCluster(60)` — adjust to your machine.

## License

MIT License

## Correspondence

Wu Qiao
