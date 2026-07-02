library(SeuratWrappers)
library(miloR)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(Seurat)
library(ggbeeswarm)
library(scales)
library(forcats)
library(patchwork)
library(doParallel)

#scemerge_sub <- qread(file = "./data/scemerge_sub.qs")

# select group
Idents(scemerge_sub) <-"groups"
scemerge_AL <- subset(scemerge_sub, ident = c("AL","Normal"))

# groups and samples
scemerge_AL$groups <- factor(scemerge_AL$groups, levels = c("AL","Normal"))
scemerge_AL$orig.ident <- as.character(scemerge_AL$orig.ident)

# change singlecellexperiment
scemerge_AL <- as.SingleCellExperiment(scemerge_AL)
scemerge_AL_milo <- miloR::Milo(scemerge_AL)

# KNN-Graph
scemerge_AL_milo <- miloR::buildGraph(scemerge_AL_milo, k=30,d=50)
scemerge_AL_milo <- makeNhoods(scemerge_AL_milo,
                               prop = 0.2,
                               k = 30,
                               d = 50,
                               refined = TRUE)
# count cell
scemerge_AL_milo <- countCells(scemerge_AL_milo,
                               meta.data = data.frame(colData(scemerge_AL_milo)),
                               samples = "orig.ident")
plotNhoodSizeHist(scemerge_AL_milo)

# make matrix
data_design <- data.frame(colData(scemerge_AL_milo))[,c("orig.ident","groups")]
data_design$orig.ident <- as.factor(data_design$orig.ident)
data_design <- distinct(data_design)
rownames(data_design) <- data_design$orig.ident

# cell distiance
data_design<- calcNhoodDistance(scemerge_AL_milo, d = 50)

# compare group
da_results<- testNhoods(scemerge_AL_milo,
                        design = ~ groups,
                        design.df = data_design )


scemerge_AL_milo <- buildNhoodGraph(scemerge_AL_milo)

# ggplot
## bor plot
ggplot(da_results,aes(PValue))+ geom_histogram(bins = 50)

# volcano plot
ggplot(da_results, aes(logFC, -log10(SpatialFDR)))+
  geom_point()+
  geom_hline(yintercept = 1)

# reduction plot
plotReducedDim(scemerge_AL_milo, dimred = "HARMONY_UMAP",colour_by = "CellType",
               text_size = 3, point_size = 0.1)

plotUMAP(scemerge_AL_milo, colour_by = "SubCellType",dimred = "HARMONY_UMAP")

## Core plot
plotNhoodGraphDA(scemerge_AL_milo,da_results, alpha = 0.1,layout = "HARMONY_UMAP")+
  scale_fill_gradient2(low = "#DA3E3E",
                       mid = "lightgrey",
                       high = "#4A90E2",
                       name = "log2FC",
                       limits = c(-5,5),
                       oob = squish)

## Core plot2
da_results_celltype <- annotateNhoods(scemerge_AL_milo,da_results, 
                               coldata_col = "CellType")
da_results_SubCellType <- annotateNhoods(scemerge_AL_milo,da_results, 
                               coldata_col = "SubCellType")

plotDAbeeswarm(da_results_SubCellType,group.by = "SubCellType")+
  scale_color_gradient2(low = "#070091",
                        mid = "lightgrey",
                        high = "#910000",
                        name = "log2FC",
                        limits = c(-6,6),
                        oob = squish)+
  labs(x = "", y = "Log2 Fold Change")+
  theme_bw(base_size = 10)+
  theme(axis.title = element_text(colour = "black"))

cell_types1 <- c(
  # Keratinocytes / epithelial
  "basal keratinocytes",
  "suprbasal keratinocytes",
  "proliferating keratinocytes",
  "ORS-keratinocytes",
  "IRS/sebaceous-like keratinocytes",
  
  # Sweat gland
  "sweat gland duct cells",
  "sweat gland cells",
  
  # Pigment / neural
  "melanocytes",
  "neuronal cells",
  
  # Immune
  "dendritic cell.1",
  "dendritic cell.2",
  "macrophages",
  "T cells",
  
  # Fibroblasts
  "fibroblasts.1",
  "fibroblasts.2",
  "fibroblasts.3",
  "fibroblasts.4",
  "perineurial fibroblasts",
  
  # Vascular / mural
  "arterial/arteriolar VECs",
  "capillary VECs",
  "venous/venular VECs",
  "lymphatic endothelial cells",
  "mural cells.1",
  "mural cells.2"
)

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

### subcelltype
da_results_SubCellType$SubCellType <- factor(da_results_SubCellType$SubCellType, 
                                 levels = rev(cell_types1))

ggplot(da_results_SubCellType, aes(y = SubCellType, x= logFC))+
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