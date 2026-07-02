# AD Exosome Biomarker

Identification and validation of exosome-derived biomarkers for atopic dermatitis.

## Overview

This repository contains the analysis code for identifying diagnostic biomarkers for atopic dermatitis (AD) using integrated transcriptomic data.

## Datasets

- **Bulk RNA-seq**: GSE182740, GSE120721, GSE32924, GSE27887 (GEO)
- **scRNA-seq**: PRJNA614539 (SRA)

## Data Files

```
data/
├── immunelist.xlsx       # Immune cell gene signatures for ssGSEA analysis
└── overlap_genes.xlsx    # Exosome-related genes database
```

## Analysis Pipeline

```
scripts/
├── 01_GEO_download_data.R          # Data download and preprocessing
├── 02_PCA_DEG_gene_data.R          # QC, batch correction, DEG analysis
├── 03_volcano_heatmap_Veen_plot.R  # Volcano plots, heatmaps, Venn diagrams
├── 04_go_kegg_plot.R               # GO and KEGG enrichment analysis
├── 05_ML_Veen_ROC_data.R           # Feature selection (LASSO, RF, SVM-RFE) & ROC
├── 06_Immune_infiltration.R        # Immune cell infiltration (ssGSEA)
├── 07_singlecell_pipline.R         # scRNA-seq analysis (Seurat)
├── 08_miloR.R                      # Spatial differential analysis (miloR)
└── 09_feature_gene.R               # Feature gene validation
```

## Sample Groups

- **AL**: Acute lesional skin
- **ANL**: Non-acute lesional skin  
- **Normal**: Healthy control skin

## Requirements

```r
# Install from CRAN
install.packages(c("tidyverse", "ggplot2", "randomForest", "glmnet", "caret", "Seurat", "pROC"))

# Install from Bioconductor
BiocManager::install(c("GEOquery", "limma", "sva", "clusterProfiler", "org.Hs.eg.db", "ComplexHeatmap", "GSVA", "miloR"))
```

## Usage

Run scripts sequentially:

```r
source("scripts/01_GEO_download_data.R")
source("scripts/02_PCA_DEG_gene_data.R")
```

## License

MIT License

## Correspondence

Wu Qiao
