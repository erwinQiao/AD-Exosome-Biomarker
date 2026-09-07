#=============================================================================
# 08 - Differential abundance testing on cell neighbourhoods (miloR)
#=============================================================================
# Purpose:
#   Test for differential abundance (DA) of cell states between AL and
#   Normal skin on the single-cell graph: build a KNN graph, sample
#   neighbourhoods, count cells per sample, and fit a per-neighbourhood
#   GLM (~ groups) with miloR. Visualise DA neighbourhoods on the UMAP
#   and as beeswarm plots per cell type / subtype.
#
# Inputs (in-memory objects from script 07):
#   - scemerge_sub : singlet-only annotated Seurat object with metadata
#     columns samples / groups / CellType / SubCellType and reductions
#     pca, harmony, harmony_umap. Alternative after a fresh session:
#     qread("./data/scemerge_sub.qs") - the matching qsave() sits
#     commented-out at the end of script 07.
#
# Outputs:
#   - da_results : neighbourhood-level DA table
#                  (logFC, PValue, SpatialFDR per neighbourhood)
#   - da_results_celltype : DA table annotated with the majority CellType
#                  per neighbourhood
#   - scemerge_AL_milo : Milo object with graph, nhoods, distances
#   - Figures rendered to the active device (DA UMAP, beeswarms)
#
# Notes:
#   - Only the AL-vs-Normal contrast is implemented: ANL cells are
#     dropped when subsetting; there is no ANL section in this script.
#   - buildGraph(d = 50) uses miloR's default reduced.dim = "PCA", i.e.
#     the PRE-Harmony PCA from script 07 (as.SingleCellExperiment
#     upper-cases reduction names: PCA, HARMONY, HARMONY_UMAP). The
#     clustering/annotation in script 07 used the Harmony space, so the
#     graph and the annotation come from different embeddings; pass
#     reduced.dim = "HARMONY" explicitly to build on integrated space.
#   - `data_design` is OVERWRITTEN below by the Milo object returned
#     from calcNhoodDistance(), so testNhoods() receives the Milo object
#     as design.df instead of the sample-level design table. miloR
#     versions that validate design.df will error there - see the
#     inline NOTE at calcNhoodDistance.
#   - plotNhoodGraphDA highlights neighbourhoods with SpatialFDR < 0.1
#     (alpha = 0.1).
#   - The SubCellType-level DA analysis was removed from this script;
#     only the CellType-level beeswarm remains.
#=============================================================================

library(SeuratWrappers)   # as.SingleCellExperiment
library(miloR)
library(SingleCellExperiment)
library(scater)           # plotReducedDim / plotUMAP
library(scran)
library(dplyr)
library(Seurat)
library(ggbeeswarm)
library(scales)           # oob = squish
library(forcats)
library(patchwork)
library(doParallel)

# Reload checkpoint after a fresh session (see header note)
#scemerge_sub <- qread(file = "./data/scemerge_sub.qs")

#-------------------------------------------------------------
#   01 Subset to the AL-vs-Normal contrast
#-------------------------------------------------------------
# miloR tests one contrast at a time: keep AL + Normal cells, drop ANL
Idents(scemerge_sub) <-"groups"
scemerge_AL <- subset(scemerge_sub, ident = c("AL","Normal"))

# groups and samples
scemerge_AL$groups <- factor(scemerge_AL$groups, levels = c("AL","Normal"))
scemerge_AL$orig.ident <- as.character(scemerge_AL$orig.ident)

#-------------------------------------------------------------
#   02 Seurat -> Milo: graph, neighbourhoods, cell counts
#-------------------------------------------------------------
# as.SingleCellExperiment upper-cases reduction names (pca -> PCA,
# harmony -> HARMONY, harmony_umap -> HARMONY_UMAP; used in plots below)
scemerge_AL <- as.SingleCellExperiment(scemerge_AL)
scemerge_AL_milo <- miloR::Milo(scemerge_AL)

# KNN-Graph: k = 30 neighbours in a 50-dimensional space.
# NOTE: default reduced.dim = "PCA" is the pre-Harmony embedding
# (see header note)
scemerge_AL_milo <- miloR::buildGraph(scemerge_AL_milo, k=30,d=50)

# Sample neighbourhoods covering ~20% of the cells; refined = TRUE
# shrinks overlapping neighbourhoods towards single cells
scemerge_AL_milo <- makeNhoods(scemerge_AL_milo,
                               prop = 0.2,
                               k = 30,
                               d = 50,
                               refined = TRUE)

# count cell
scemerge_AL_milo <- countCells(scemerge_AL_milo,
                               meta.data = data.frame(colData(scemerge_AL_milo)),
                               samples = "orig.ident")

# QC: neighbourhood size histogram (median nhood size should be > ~50)
plotNhoodSizeHist(scemerge_AL_milo)

#-------------------------------------------------------------
#   03 Differential abundance testing
#-------------------------------------------------------------
# Sample-level design table: one row per sample, rownames = sample IDs
data_design <- data.frame(colData(scemerge_AL_milo))[,c("orig.ident","groups")]
data_design$orig.ident <- as.factor(data_design$orig.ident)
data_design <- distinct(data_design)
rownames(data_design) <- data_design$orig.ident

# cell distiance
# NOTE: calcNhoodDistance() returns the Milo object, OVERWRITING the
# design table built above - testNhoods() below is therefore called
# with design.df = <Milo object>. If your miloR version validates
# design.df and errors, restore data_design (four lines above) or
# assign the return value to scemerge_AL_milo instead.
data_design<- calcNhoodDistance(scemerge_AL_milo, d = 50)

# compare group
# Per-neighbourhood GLM (~ groups); SpatialFDR corrects across nhoods
da_results<- testNhoods(scemerge_AL_milo,
                        design = ~ groups,
                        design.df = data_design )


scemerge_AL_milo <- buildNhoodGraph(scemerge_AL_milo)

#-------------------------------------------------------------
#   04 DA diagnostics and overview plots
#-------------------------------------------------------------
# ggplot
## P-value histogram
ggplot(da_results,aes(PValue))+ geom_histogram(bins = 50)

# volcano plot
ggplot(da_results, aes(logFC, -log10(SpatialFDR)))+
  geom_point()+
  geom_hline(yintercept = 1)

# reduction plot
plotReducedDim(scemerge_AL_milo, dimred = "HARMONY_UMAP",colour_by = "CellType",
               text_size = 3, point_size = 0.1)

## Core plot
# Nhood graph on UMAP; coloured where SpatialFDR < 0.1 (alpha)
plotNhoodGraphDA(scemerge_AL_milo,da_results, alpha = 0.1,layout = "HARMONY_UMAP")+
  scale_fill_gradient2(low = "#DA3E3E",
                       mid = "lightgrey",
                       high = "#4A90E2",
                       name = "log2FC",
                       limits = c(-5,5),
                       oob = squish)

## Core plot2
# Label each neighbourhood with its majority cell type; a numeric value
# instead of a label marks a mixed nhood (majority share < 0.7)
da_results_celltype <- annotateNhoods(scemerge_AL_milo,da_results,
                               coldata_col = "CellType")
#-------------------------------------------------------------
#   05 Beeswarm plot with fixed cell type ordering
#-------------------------------------------------------------
# Plot order (bottom-to-top), mirroring script 07's CellType labels
cell_types2 <- c(
  "keratinocytes",
  "sweat gland cells",
  "sweat gland duct cells",
  "melanocytes",
  "neuronal cells",
  "dendritic cell",
  "macrophages",
  "T cells",
  "fibroblasts",
  "vascular endothelial cells",
  "lymphatic endothelial cells",
  "mural cells"
)

### celltype
# CellType beeswarm (major types, manually ordered)
da_results_celltype$CellType <- factor(da_results_celltype$CellType,
                                       levels = rev(cell_types2))

ggplot(da_results_celltype, aes(y = CellType, x= logFC))+
  geom_vline(xintercept = 0,linetype = "dashed",color = "#000000",linewidth = 0.8)+
  geom_vline(xintercept = c(-5,5),linetype = "solid", color = "gray80")+
  geom_beeswarm(size = 0.1, color = "#DA3E3E", cex = 0.26)+
  scale_x_continuous(breaks = c(-5, 0, 5))+
  labs(x = "logFC", y  = NULL)+
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10, color = "black", face = "plain"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.background = element_blank(),
    axis.line = element_blank()
  )
