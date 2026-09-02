# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

R bioinformatics pipeline identifying exosome-derived diagnostic biomarkers for atopic dermatitis (AD) by integrating bulk RNA-seq (GEO) and scRNA-seq (PRJNA614539) data. Final biomarkers: AL group — KIF14, SVIP, ADAM19, CYP2J2, EZH2; ANL group — B3GAT3, UPK1A, NT5C.

## Running the Pipeline

Scripts must be sourced **sequentially in a single R session**, from the project root:

```r
source("scripts/01_GEO_download_data.R")
source("scripts/02_PCA_DEG_gene_data.R")
# ... through 09
```

There is no build/test system. Each script depends on in-memory objects created by earlier scripts (e.g. `countdata`, `coldata`, `count_combat`, `DEG_AL_Normal`, `AL_train`). GEO files download to the working root (`destdir = "."`); scRNA-seq scripts expect `SRR*/outs/filtered_feature_bc_matrix/` (cellranger output) in the working directory.

Package setup (CRAN + Bioconductor) is listed in README.md. Scripts use `set.seed(2026)` and hard-coded 60-core parallel clusters (`makeCluster(60)`).

## Pipeline Architecture

**Bulk (scripts 01–06):**
1. `01` — Downloads 4 GEO datasets (GSE182740, GSE120721, GSE32924, GSE27887), maps probes to gene symbols (max expression per symbol), builds `coldata` (sample metadata with batch labels) and `countdata`. Hard-coded sample exclusions (7 GSM accessions) for QC reasons.
2. `02` — PCA before/after ComBat batch correction (`count_combat`), limma DEG analysis (AL vs Normal: |logFC| > 1; ANL vs Normal: |logFC| > 0.7; adj.P < 0.05), intersects DEGs with exosome gene list from `data/overlap_genes.xlsx` → `AL_genecard`, `ANL_genecard`, `common_genecard`.
3. `03` — Volcano plots, DEG heatmaps (ComplexHeatmap), Venn diagram (DEGs ∩ exosome genes).
4. `04` — GO/KEGG enrichment (clusterProfiler). **Overwrites** `AL_genecard`/`ANL_genecard` from character vectors to data.frames with SYMBOL + ENTREZID columns — script 05's `AL_genecard[[symbol_col]]` depends on this transformation.
5. `05` — Three-algorithm feature selection (LASSO + RF + SVM-RFE via caret), Venn intersection of results, ROC curves (pROC). Saves training matrices as `AL_train.qs` / `ANL_train.qs` (qs package). RF output goes to `RF_results/`.
6. `06` — Immune infiltration via ssGSEA (GSVA) using `data/immunelist.xlsx`; Wilcoxon group comparisons; correlation heatmap of biomarkers × immune cells.

**Single-cell (scripts 07–09):**
7. `07` — Seurat pipeline: QC (nFeature 100–5000, percent.mt < 25), DoubletFinder per sample, Harmony integration, manual cluster annotation to `CellType` / `SubCellType` (32 clusters → ~12 cell types, marker genes documented inline). One sample (SRR11396166) and one cluster (32) removed.
8. `08` — miloR differential abundance testing (AL vs Normal) on neighbourhoods; beeswarm plots per cell type.
9. `09` — Biomarker validation: violin plots by group and cell type; pseudo-bulk DESeq2 (`AggregateExpression` → `FindMarkers`) per cell type.

## Sample Groups

- **AL** — acute lesional skin, **ANL** — non-acute lesional skin, **Normal** — healthy control
- Each GEO dataset = one batch (`batch1`–`batch4`); every comparison is made pairwise against Normal with the third group filtered out (`cut_type`).

## Gotchas

- Script `02` reads `"overlap_genes.xlsx"` from the working root (not `data/`) — copy or symlink it there before running, unlike script `06` which uses `./data/immunelist.xlsx`.
- Script `03` references `GeneCard_gene$Gene` in the Venn diagram, which is not created in any committed script — it must be defined interactively (it is the exosome gene list; `exosome_gene` from script `02` serves the same role).
- Plot export is commented out (`#pdf(...)` / `#dev.off()`) — plots render to the interactive device by default; uncomment to save.
- Comments in script `05` are partly in Chinese (e.g. "正在准备" = "preparing", "训练数据" = "training data").
- DEG thresholds are intentionally asymmetric between AL (1) and ANL (0.7) — preserve this when editing.
