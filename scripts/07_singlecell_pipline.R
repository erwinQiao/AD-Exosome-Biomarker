#=============================================================================
# 07 - Single-cell RNA-seq processing and cell type annotation (Seurat)
#=============================================================================
# Purpose:
#   Process the scRNA-seq dataset PRJNA614539 (17 skin biopsies: AL, ANL,
#   Normal): QC, doublet detection (DoubletFinder), batch integration
#   (Harmony), clustering, and manual cluster annotation to major cell
#   types (CellType) and subtypes (SubCellType).
#
# Inputs:
#   - Cellranger output directories in the working directory:
#     SRR*/outs/filtered_feature_bc_matrix/ (one folder per sample,
#     alphabetical SRR order)
#
# Outputs (in-memory objects passed to scripts 08-09):
#   - scemerge_sub : Singlet-only integrated Seurat object with metadata
#     columns: samples, groups, doublet_info, harmony_clusters_1.2,
#     SubCellType, CellType
#
# Notes:
#   - DoubletFinder must be installed from GitHub:
#     remotes::install_github("chris-mcginnis-ucsf/DoubletFinder")
#   - Sample SRR11396166 and cluster 32 are removed as pre-specified QC
#     exclusions (see comments below)
#=============================================================================

library(Seurat)
library(DoubletFinder)   # paramSweep / doubletFinder
library(harmony)         # RunHarmony
library(doParallel)      # registerDoParallel
library(tidyverse)       # %>% / group_by / top_n for marker processing

#-------------------------------------------------------------
#   01 Load per-sample matrices and QC
#-------------------------------------------------------------

# One cellranger folder per sample; list.files returns alphabetical SRR
# order - the hard-coded group vector below MUST match this order
samples <- list.files(path = "./",pattern = "^SRR*")
paths <- file.path(samples, "outs","filtered_feature_bc_matrix")
names(paths) <- samples
print(paths)

# Create one Seurat object per sample with gene/cell filters
# (>= 5 cells per gene, >= 500 genes per cell)
scelist<-lapply(samples,function(sample){
  print(sample)
  sce=CreateSeuratObject(counts = Read10X(data.dir = paths[[sample]]),
                         min.cells=5,
                         min.features=500,
                         project = sample)
  return(sce)
})

names(scelist) <- samples

# QC metrics: mitochondrial and ribosomal transcript fractions
## MT
for (i in 1:length(scelist)){
  scelist[[i]][['percent.mt']] <- PercentageFeatureSet(
    scelist[[i]], pattern = "^MT-"
  )
}

## RP
for (i in 1:length(scelist)){
  scelist[[i]][['percent.ribo']] <- PercentageFeatureSet(
    scelist[[i]], pattern = "^RPS|^RPL"
  )
}

## QC filters: 100 < nFeature_RNA < 5000, percent.mt < 25, nCount_RNA < 50000
for (i in 1:length(scelist)){
  scelist[[i]] <- subset(scelist[[i]],
                         subset = nFeature_RNA >100 & percent.mt < 25 & nFeature_RNA <5000 & nCount_RNA <50000)

}

#-------------------------------------------------------------
#   02 Merge, annotate sample groups, first-pass pipeline
#-------------------------------------------------------------

scemerge<-merge(x=scelist[[1]],y=scelist[-1],
                     project="PRJNA614539")
scemerge <-JoinLayers(scemerge)

## Vlnplot
VlnPlot(scemerge,
        features = c("nFeature_RNA","nCount_RNA",
                     "percent.mt"),ncol = 3,
        pt.size = 0)

## Sample-level group labels, aligned with the alphabetical SRR order
## (AL = acute lesional, ANL = non-acute lesional, Normal = healthy)
sample_meta <- data.frame(sample_name = names(scelist),
                          group = c("AL","AL","ANL","Normal","AL","Normal",
                                    "AL","Normal","Normal","Normal","ANL",
                                    "Normal","Normal","ANL","ANL","ANL","Normal"))

# Guard: the hard-coded group vector must match the detected samples
stopifnot(identical(length(samples), nrow(sample_meta)))

type <- sample_meta$group
names(type) <-sample_meta$sample_name
scemerge$samples <- scemerge$orig.ident
samples<- scemerge$orig.ident

add_group <- type[as.character(samples)]
names(add_group) <- colnames(scemerge)

scemerge <- AddMetaData(
  object = scemerge,
  metadata = add_group,
  col.name = "groups"
)

# QC exclusion: drop sample SRR11396166 (pre-specified sample-level QC)
scemerge <- subset(scemerge, idents = "SRR11396166",invert = TRUE)

## Standard pre-integration pipeline: normalise, HVGs, scale, PCA,
## cluster (res 0.8), UMAP - used to inspect batch structure
scemerge <- NormalizeData(scemerge)%>%
  FindVariableFeatures(selection.method = 'vst', nfeatures = 2000)%>%
  ScaleData()%>%
  RunPCA()%>%
  FindNeighbors(dims = 1:30, reduction = "pca")%>%
  FindClusters(resolution = 0.8,
               cluster.name = "unintegrated_clusters")%>%
  RunUMAP(dims = 1:30,
          reduction = "pca",reduction.name = "umap.unitegrated")
DimPlot(scemerge, reduction = "umap.unitegrated", group.by = c("samples","groups"))

#-------------------------------------------------------------
#   03 Doublet detection (DoubletFinder, per sample)
#-------------------------------------------------------------
# Expected doublet rate ~5% (0.05 x cells); pK picked by maximum BCMVN.

## multicore (backend for downstream parallel steps)
core <- makeCluster(60)
registerDoParallel(core)

Find_doublet <- function(data){
  sweep.res.list <- paramSweep(data, PCs = 1:10, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  bcmvn <- na.omit(bcmvn)
  nExp_poi <- round(0.05*ncol(data))
  max_bc <- max(bcmvn$MeanBC, na.rm = TRUE)
  p <- as.numeric(as.vector(bcmvn[bcmvn$MeanBC==max_bc,]$pK))
  data <- doubletFinder(data, PCs = 1:10, pN = 0.25, pK = p, nExp = nExp_poi, reuse.pANN = NULL, sct = FALSE)
  colnames(data@meta.data)[ncol(data@meta.data)] = "doublet_info"
  return(data)}

# Run per sample, then drop the temporary pANN_ columns
sce.list <- SplitObject(scemerge,split.by = "samples")
sce.list_doublet <-list()

for (i in 1:length(sce.list)){
  sce.list_doublet[[i]] <- Find_doublet(sce.list[[i]])
  pann_cols <- grep("pANN_", colnames(sce.list_doublet[[i]]@meta.data))
  sce.list_doublet[[i]]@meta.data <- sce.list_doublet[[i]]@meta.data[,-pann_cols]
  }

# Re-merge and rerun the standard pipeline before integration
sce.list_merge<-merge(x=sce.list_doublet[[1]],y=sce.list_doublet[-1],
                     project="PRJNA614539")
scemerge2 <-JoinLayers(sce.list_merge)

## pipline
scemerge2 <- NormalizeData(scemerge2)%>%
  FindVariableFeatures(selection.method = 'vst', nfeatures = 2000)%>%
  ScaleData()%>%
  RunPCA()%>%
  FindNeighbors(dims = 1:30, reduction = "pca")%>%
  FindClusters(resolution = 0.8,
               cluster.name = "unintegrated_clusters")%>%
  RunUMAP(dims = 1:30,
          reduction = "pca",reduction.name = "umap.unitegrated")

# Harmony integration on sample identity
scemerge2 <- RunHarmony(scemerge2,
                       group.by.vars = "samples")
DimPlot(scemerge2, group.by = c("samples","groups","doublet_info"),
        reduction = "harmony")

# Cluster and embed on the Harmony-corrected space (res 1.2)
scemerge2 <- FindNeighbors(scemerge2,
                          dims = 1:30,
                          reduction = "harmony",
                          verbose = TRUE)

scemerge2 <- FindClusters(scemerge2, resolution = 1.2,
                         verbose = FALSE,cluster.name = "harmony_clusters_1.2")
## UMAP
scemerge2 <- RunUMAP(scemerge2, reduction = "harmony",dims = 1:30,dim.embed = 2,
                    reduction.name = "harmony_umap")

## Keep singlets only for all downstream analyses
scemerge_sub <- subset(scemerge2, doublet_info == "Singlet")

stopCluster(core)

#-------------------------------------------------------------
#   04 Cluster markers and manual cell type annotation
#-------------------------------------------------------------

library(Seurat)

# Positive markers per cluster (Wilcoxon; min.pct 0.2, logFC 0.2)
scMarker <-FindAllMarkers(scemerge_sub, only.pos = TRUE,
                          min.pct = 0.2, logfc.threshold = 0.2)

scmarker_top <- scMarker %>%
  group_by(cluster) %>%
  top_n(n=5, wt = avg_log2FC)%>%
  data.frame()

# QC exclusion: drop cluster 32 (low-quality/unidentifiable cluster),
# keeping clusters 0-31
scemerge_sub <- subset(scemerge_sub, idents = 32, invert=TRUE)
cluster_sub_ids <- c(0,1,2,3,4,5,6,7,8,9,
                 10,11,12,13,14,15,16,17,18,19,
                 20,21,22,23,24,25,26,27,28,29,30,31)

# Subtype labels per cluster (canonical markers in comments)
cell_sub_types <- c(
  "fibroblasts.1",                                 #0 ABCA6
  "venous/venular VECs",                           #1 SELP;CCL23;ACKR1
  "capillary VECs",                                #2 GPIHBP1
  "fibroblasts.2",                                 #3 FBN1
  "T cells",                                       #4 CD3D
  "T cells",                                       #5 CD3D
  "basal keratinocytes",                           #6 KRT5;KRT14
  "mural cells.1",                                 #7 CNN1
  "macrophages",                                   #8 CD68
  "suprabasal keratinocytes",                      #9 S100A7;S100A8
  "mural cells.2",                                 #10 RERGL
  "lymphatic endothelial cells",                   #11 PDPN;LYVE1
  "fibroblasts.3",                                 #12 MFAP5;COL11A1
  "fibroblasts.4",                                 #13 COL6A5;Col18A1;CCL19
  "basal keratinocytes",                           #14 KRT5;KRT14
  "arterial/arteriolar VECs",                      #15 SEMA3G
  "proliferating keratinocytes",                   #16 TOP2A;UBE2C
  "macrophages",                                   #17 CD68
  "ORS-keratinocytes",                             #18 KRT17
  "venous/venular VECs",                           #19 SELP;CCL23;ACKR1
  "sweat gland duct cells",                        #20 DEFB1;TFCP2L1
  "melanocytes",                                   #21 MLANA;PMEL
  "T cells",                                       #22 CD3D
  "sweat gland cells",                             #23 MUCL1;SCGB1D2
  "dendritic cell.1",                              #24 CD1C
  "arterial/arteriolar VECs",                      #25 SEMA3G
  "IRS/sebaceous-like keratinocytes",              #26 FASN;KRT79
  "mural cells.2",                                 #27 RERGL
  "neuronal cells",                                #28 NRXN1;SOX10
  "dendritic cell.2",                              #29
  "perineurial fibroblasts",                       #30 TNNC1
  "T cells"                                        #31 CD3D
)

## cell sub anno
scemerge_sub$SubCellType <- plyr::mapvalues(
  scemerge_sub$harmony_clusters_1.2,
  from = cluster_sub_ids,
  to = cell_sub_types)

## Major cell type labels (collapsing subtypes)

cluster_ids <- c(0,1,2,3,4,5,6,7,8,9,
                 10,11,12,13,14,15,16,17,18,19,
                 20,21,22,23,24,25,26,27,28,29,30,31)
cell_types <- c(
  "fibroblasts",                                #0 ABCA6
  "vascular endothelial cells",                 #1 CCL23;ACKR1
  "vascular endothelial cells",                 #2 GPIHBP1
  "fibroblasts",                                #3 FBN1
  "T cells",                                    #4 CD3D
  "T cells",                                    #5 CD3D
  "keratinocytes",                              #6 KRT5;KRT14
  "mural cells",                                #7 CNN1
  "macrophages",                                #8 CD68;RNASE1
  "keratinocytes",                              #9 S100A7;S100A8
  "mural cells",                                #10 RERGL
  "lymphatic endothelial cells",                #11 PDPN;LYVE1
  "fibroblasts",                                #12 MFAP5;COL11A1
  "fibroblasts",                                #13 COL6A5;Col18A1;CCL19
  "keratinocytes",                              #14 KRT5;KRT14
  "vascular endothelial cells",                 #15 SEMA3G
  "keratinocytes",                              #16 TOP2A
  "macrophages",                                #17 CD68;RNASE1
  "keratinocytes",                              #18 KRT17
  "vascular endothelial cells",                 #19 SELP;CCL23
  "sweat gland duct cells",                     #20 DEFB1;TFCP2L1
  "melanocytes",                                #21 MLANA;PMEL
  "T cells",                                    #22 CD3D
  "sweat gland cells",                          #23 MUCL1;SCGB1D2
  "dendritic cell",                             #24 CD1C
  "vascular endothelial cells",                 #25 SEMA3G
  "keratinocytes",                              #26
  "mural cells",                                #27
  "neuronal cells",                             #28 NRXN1;SOX10
  "dendritic cell",                             #29
  "fibroblasts",                                #30
  "T cells"                                     #31
)

scemerge_sub$CellType <- plyr::mapvalues(
  scemerge_sub$harmony_clusters_1.2,
  from = cluster_ids,
  to = cell_types)

#-------------------------------------------------------------
#   05 Annotation figures
#-------------------------------------------------------------

library(scop)
library(ggplot2)

CellDimPlot(
  srt = scemerge_sub,
  group.by = c("CellType"),
  reduction = "harmony_umap",
  theme_use = "theme_blank",
  xlab = "UMAP1",
  ylab = "UMAP2",
  label = T,
  label.size = 2.5
)

# subcelltype
#pdf(file = "subcelltype.pdf", width = 11.5, height = 6)
CellDimPlot(
  srt = scemerge_sub,
  group.by = c("SubCellType"),
  reduction = "harmony_umap",
  theme_use = "theme_blank",
  xlab = "UMAP1",
  ylab = "UMAP2",
  label = T,
  label.size = 2.5
)
#dev.off()

# Canonical marker heatmap (dot + reticle) across major cell types
ht <- GroupHeatmap(
  srt = scemerge_sub,
  features = c(
  "DCN","COL1A1",# fibroblasts
  "VWF",# VECs
  "CD3D",# T cells
  "KRT5","KRT15",# KC
  "MUSTN1","RGS5",#mural cell
  "CD68",# macrophages
  "LYVE1",# lymphatic EC
  "DEFB1","TFCP2L1",# sgdc
  "MLANA","PMEL",# melanocytes
  "MUCL1","SCGB1D2",# sgc
  "CD1C","CD1A", # dc
  "NRXN1" # nc
  ),
  group.by = c("CellType"),
  heatmap_palette = "YlOrRd",
  show_row_names = FALSE, row_names_side = "left",
  add_dot = TRUE, add_reticle = TRUE
)
#pdf(file = "cell_annotate_heatmap.pdf",width = 8,height = 6)
print(ht$plot)
#dev.off()

#-------------------------------------------------------------
#   06 Cell type proportions per group
#-------------------------------------------------------------
library(scop)
library(Seurat)

CellStatPlot(srt = scemerge_sub,
             stat.by = "CellType", group.by = "groups", label = TRUE)

# Optional checkpoint: save the annotated object for scripts 08-09
# qsave(scemerge_sub, file = "./data/scemerge_sub.qs")
