# AD Exosome Biomarker

Identification and validation of exosome-derived diagnostic biomarkers for atopic dermatitis (AD), integrating bulk microarray and single-cell RNA-seq data.

## Datasets

- **Discovery**: GSE182740, GSE120721, GSE32924, GSE27887 (Affymetrix GPL570)
- **Validation**: GSE5667 (GPL96)
- **Single-cell**: PRJNA614539 (cellranger output under `SRR*/outs/`)

Groups: **AL** (acute lesional), **ANL** (non-acute lesional), **Normal**.

## Pipeline

| Script | Analysis |
|---|---|
| `01` | GEO download & preprocessing |
| `02` | QC, batch correction (ComBat), DEGs (limma) |
| `03`–`04` | Volcano / heatmap / Venn, GO & KEGG enrichment |
| `05` | Feature selection (LASSO, RF, SVM-RFE) + ROC validation |
| `06` | Immune infiltration (ssGSEA) |
| `07`–`09` | scRNA-seq (Seurat + Harmony), miloR, feature gene validation |
| `10`–`11` | Pseudo-bulk DESeq2, scTenifoldKnk |

Run sequentially in one R session from the project root. Checkpoints saved as `.qs` files in `data/`.

## Results

- **AL panel**: KIF14, SVIP, ADAM19, CYP2J2, EZH2
- **ANL panel**: B3GAT3, NT5C

## Dependencies

R packages: tidyverse, Seurat, harmony, limma, sva, clusterProfiler, GSVA, miloR, glmnet, randomForest, e1071, scTenifoldKnk, and others (see script headers).

## License

MIT
