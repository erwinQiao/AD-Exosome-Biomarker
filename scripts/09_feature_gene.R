#=============================================================================
# 09 - Biomarker validation in single-cell data + pseudo-bulk DE per cell type
#=============================================================================
# Purpose:
#   Validate the final diagnostic biomarker panels from script 05 in the
#   single-cell dataset: (1) group-level violin/box plots per biomarker
#   (AL vs Normal, ANL vs Normal), (2) per-cell-type expression of the AL
#   panel genes, and (3) pseudo-bulk differential expression per major
#   cell type (AggregateExpression -> FindMarkers with DESeq2).
#
# Inputs (in-memory objects from script 07):
#   - scemerge_sub : singlet-only annotated Seurat object with metadata
#     columns samples / groups / CellType / SubCellType. Alternative
#     after a fresh session: qread("./data/scemerge_sub.qs") - the
#     matching qsave() sits commented-out at the end of script 07.
#
# Outputs:
#   - AL_features : final AL biomarker panel (KIF14, SVIP, ADAM19,
#     CYP2J2, EZH2) - CONSUMED BY SCRIPT 10, keep the name
#   - pseudo_scemerge_sub : pseudo-bulk Seurat object (one pseudo-sample
#     per groups x samples x CellType combination, raw counts summed)
#   - AL_vs_Normal_DEGs / ANL_vs_Normal_DEGs : named lists of DE tables
#     (one per cell type). NOTE: script 10 re-runs this analysis itself
#     and does NOT read these lists - only AL_features crosses over.
#   - Figures rendered to the active device (pdf export commented out)
#
# Notes:
#   - BUG (left as-is to preserve recorded results): the gsub pattern
#     "_(AL|Normal)$" in run_DESeq2_markers does not match "_ANL", so
#     the ANL DE tables keep the "_ANL" suffix in the celltype column
#     (e.g. "fibroblasts_ANL"). Script 10's copy of the function uses
#     the fixed pattern "_(AL|Normal|ANL)$".
#   - ANL_features is never defined in any committed script; script 10
#     filters on it and errors unless it is defined interactively first
#     (ANL_features <- c("B3GAT3", "NT5C")).
#   - Only the 8 major cell types in `celltypes` below are tested
#     (melanocytes, neuronal cells, sweat gland cells and sweat gland
#     duct cells are skipped).
#   - Pseudo-bulk thresholds are intentionally asymmetric: AL uses
#     |log2FC| > 0.5, ANL uses 0.25 (p_val < 0.05 both).
#=============================================================================

library(patchwork)

#-------------------------------------------------------------
#   01 Group-level biomarker violins (AL / ANL vs Normal)
#-------------------------------------------------------------
# Final diagnostic panels (from script 05):
#   AL : KIF14, SVIP, ADAM19, CYP2J2, EZH2
#   ANL: B3GAT3, NT5C
# Three group colours cover all groups present in scemerge_sub, even
# though each comparison tests only one AD group vs Normal.
#pdf(file = "AL_feature_violin.pdf",width = 7,height = 5.5)
FeatureStatPlot(
  srt = scemerge_sub, group.by = "groups",
  stat.by = c("KIF14", "SVIP", "ADAM19", "CYP2J2", "EZH2"), add_box = TRUE,
  comparisons = list(
    c("AL", "Normal")
  )
) &
  scale_fill_manual(values = c("#DA3E3E","#E88E7E","#4A90E2"))&
  scale_color_manual(values = c("#DA3E3E","#E88E7E","#4A90E2"))&
  guides(fill = "none", color = "none")


#pdf(file = "ANL_feature_violin.pdf",width = 7,height = 5.5)
FeatureStatPlot(
  srt = scemerge_sub, group.by = "groups",
  stat.by = c("B3GAT3", "NT5C"), add_box = TRUE,
  comparisons = list(
    c("ANL", "Normal")
  )
)&
  scale_fill_manual(values = c("#DA3E3E","#E88E7E","#4A90E2"))&
  scale_color_manual(values = c("#DA3E3E","#E88E7E","#4A90E2"))&
  guides(fill = "none", color = "none")

#-------------------------------------------------------------
#   02 Per-cell-type expression of the AL panel
#-------------------------------------------------------------
# Final AL panel - shared with script 10 (filters its volcano highlights)
AL_features <- c("KIF14", "SVIP", "ADAM19", "CYP2J2", "EZH2")

# One violin per biomarker across the 12 major CellTypes
#pdf(file = "AL_feature_plot.pdf",width = 10,height = 4.5)
for (i in 1:length(AL_features)){
  p <- FeatureStatPlot(
    srt = scemerge_sub, group.by = "CellType",
    stat.by = AL_features[[i]], add_box = FALSE,
    xlab = NULL)
  print(p)
}

#-------------------------------------------------------------
#   03 Pseudo-bulk DESeq2 per cell type (AL / ANL vs Normal)
#-------------------------------------------------------------
# change date
# Aggregate raw counts per groups x samples x CellType: each combination
# becomes one pseudo-sample (the replicate unit for the DE test)
pseudo_scemerge_sub <- AggregateExpression(scemerge_sub, assays = "RNA",
                                   return.seurat = T,
                                   group.by = c("groups", "samples", "CellType"))

# add group name
# Identity per pseudo-sample: "<CellType>_<group>" (e.g. "fibroblasts_AL")
pseudo_scemerge_sub$celltype.group <- paste(pseudo_scemerge_sub$CellType,
                                           pseudo_scemerge_sub$groups, sep = "_")

Idents(pseudo_scemerge_sub) <- "celltype.group"

# DE function
# Pseudo-bulk DE: DESeq2 on the aggregated counts of two identities.
# NOTE: the gsub pattern below misses "_ANL" (see header note).
run_DESeq2_markers <- function(
    obj,ident1,ident2,logFC_cutoff = 0.5,p_cutoff = 0.05,test = "DESeq2") {
  FindMarkers(
    object = obj,
    ident.1 = ident1,
    ident.2 = ident2,
    test.use = test) %>%
    rownames_to_column("gene") %>%
    mutate(
      direction = case_when(
        avg_log2FC >  logFC_cutoff & p_val < p_cutoff ~ "up",
        avg_log2FC < -logFC_cutoff & p_val < p_cutoff ~ "down",
        TRUE ~ "None"
      )
    ) %>%
    mutate(
      celltype = gsub("_(AL|Normal)$", "", ident1),
      comparison = paste0(ident1, "_vs_", ident2)
    )
}

# Major cell types tested (8 of the 12; see header note)
celltypes <- c(
  "fibroblasts",
  "keratinocytes",
  "vascular endothelial cells",
  "dendritic cell",
  "mural cells",
  "lymphatic endothelial cells",
  "macrophages",
  "T cells"
)

## AL
# Per cell type: <type>_AL vs <type>_Normal, |log2FC| > 0.5
AL_vs_Normal_DEGs <- map(
  celltypes,
  ~ run_DESeq2_markers(
    obj    = pseudo_scemerge_sub,
    ident1 = paste0(.x, "_AL"),
    ident2 = paste0(.x, "_Normal")
  )
)
names(AL_vs_Normal_DEGs) <- celltypes

## ANL
# Per cell type: <type>_ANL vs <type>_Normal, |log2FC| > 0.25
ANL_vs_Normal_DEGs <- map(
  celltypes,
  ~ run_DESeq2_markers(
    obj    = pseudo_scemerge_sub,
    ident1 = paste0(.x, "_ANL"),
    ident2 = paste0(.x, "_Normal"),
    logFC_cutoff = 0.25
  )
)
names(ANL_vs_Normal_DEGs) <- celltypes
