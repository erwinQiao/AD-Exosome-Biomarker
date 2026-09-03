library(patchwork)
# Final diagnostic panels (from script 05):
#   AL : KIF14, SVIP, ADAM19, CYP2J2, EZH2
#   ANL: B3GAT3, NT5C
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

# feature cell stat

AL_features <- c("KIF14", "SVIP", "ADAM19", "CYP2J2", "EZH2")

#pdf(file = "AL_feature_plot.pdf",width = 10,height = 4.5)
for (i in 1:length(AL_features)){
  p <- FeatureStatPlot(
    srt = scemerge_sub, group.by = "CellType",
    stat.by = AL_features[[i]], add_box = FALSE,
    xlab = NULL)
  print(p)
}

# change date
pseudo_scemerge_sub <- AggregateExpression(scemerge_sub, assays = "RNA", 
                                   return.seurat = T, 
                                   group.by = c("groups", "samples", "CellType"))

# add group name
pseudo_scemerge_sub$celltype.group <- paste(pseudo_scemerge_sub$CellType, 
                                           pseudo_scemerge_sub$groups, sep = "_")

Idents(pseudo_scemerge_sub) <- "celltype.group"

# DE function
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