#=============================================================================
# 10 - Per-cell-type pseudo-bulk volcanoes highlighting the biomarker panels
#=============================================================================
# Purpose:
#   Re-run the pseudo-bulk DESeq2 analysis (same as script 09 - this
#   script does NOT consume 09's DE lists, it rebuilds them) and plot
#   faceted per-cell-type volcanoes with the final biomarker panels
#   highlighted: AL (KIF14, SVIP, ADAM19, CYP2J2, EZH2) and ANL (B3GAT3,
#   NT5C).
#
# Inputs (in-memory objects):
#   - scemerge_sub : annotated singlet Seurat object (script 07)
#   - AL_features  : AL biomarker panel, defined in script 09
#   - ANL_features : ANL biomarker panel - NOT defined by any committed
#     script; define interactively first:
#     ANL_features <- c("B3GAT3", "NT5C")
#
# Outputs:
#   - AL_vs_Normal_DEGs / ANL_vs_Normal_DEGs : per-cell-type DE tables
#     (rebuilt here; OVERWRITE script 09's objects of the same name)
#   - p3 / p5 per section : faceted volcano (p3) and labelled volcano
#     (p5), rendered to the active device (pdf export commented out)
#
# Notes:
#   - No library() calls: relies on packages attached earlier in the
#     session (Seurat -> ggplot2; tidyverse -> dplyr, purrr::map,
#     tibble; ggrepel for geom_text_repel).
#   - Variable reuse: dt / sig / p / p2 / p3 / p5 / mycol are OVERWRITTEN
#     by the ANL section - view or export the AL plots before sourcing it.
#   - Volcano y-axis is -log10(p_val) (nominal p); the p5 label nudge
#     uses p_val_adj with a hard-coded y offset of 150.
#   - ANL vlines are drawn at +/-0.5 although the ANL DE threshold is
#     0.25 (visual guide only - the direction column used 0.25).
#=============================================================================

#-------------------------------------------------------------
#   01 Pseudo-bulk aggregation and per-cell-type DE (AL / ANL vs Normal)
#-------------------------------------------------------------
# change date
pseudo_scemerge_sub <- AggregateExpression(scemerge_sub, assays = "RNA",
                                   return.seurat = T, 
                                   group.by = c("groups", "samples", "CellType"))

# add group name
# Identity per pseudo-sample: "<CellType>_<group>" (e.g. "fibroblasts_AL")
pseudo_scemerge_sub$celltype.group <- paste(pseudo_scemerge_sub$CellType, 
                                           pseudo_scemerge_sub$groups, sep = "_")

Idents(pseudo_scemerge_sub) <- "celltype.group"

# DE function
# Pseudo-bulk DE (DESeq2) between two identities. Unlike script 09's
# copy, the gsub pattern below also strips the "_ANL" suffix correctly.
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
      celltype = gsub("_(AL|Normal|ANL)$", "", ident1),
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

#-------------------------------------------------------------
#   02 AL panel volcano: all DE genes grey, panel genes coloured
#-------------------------------------------------------------
# AL
# Stack the 8 per-cell-type DE tables into one long table
fb_AL <- AL_vs_Normal_DEGs[["fibroblasts"]]
KC_AL <- AL_vs_Normal_DEGs[["keratinocytes"]]
vec_AL <- AL_vs_Normal_DEGs[["vascular endothelial cells"]]
sc_AL <- AL_vs_Normal_DEGs[["dendritic cell"]]
mu_AL <- AL_vs_Normal_DEGs[["mural cells"]]
lec_AL <- AL_vs_Normal_DEGs[["lymphatic endothelial cells"]]
mc_AL <- AL_vs_Normal_DEGs[["macrophages"]]
T_AL <- AL_vs_Normal_DEGs[["T cells"]]

dt <- rbind(fb_AL,KC_AL,vec_AL,sc_AL,mu_AL,lec_AL,mc_AL,T_AL)

dt$celltype <- factor(dt$celltype, levels = unique(dt$celltype))

sig <- dt %>%
  filter(gene %in% AL_features)   # AL panel from script 09

p <- ggplot()+
  geom_point(data = dt, aes(x = avg_log2FC, y = -log10(p_val)),
             size = 0.8, color = "grey")+
  coord_flip()

p1 <- p + facet_grid(.~celltype)

p2 <- p1 +
  geom_point(data = sig,
             aes(x = avg_log2FC, y = -log10(p_val),
                 color = celltype))

mycol<- c('#c0322f', '#26aee7', '#96ca39', '#51aa44', '#f7bcd0', 
           '#f1bd58', '#68c2b2',"#3565ab")

# Styling
p3<- p2 +
  geom_vline(xintercept = c(-0.5, 0.5),
             size= 0.5, color = "grey50", lty = 'dashed')+ # threshold lines
  scale_color_manual(values = mycol)+ # colour scale
  theme_bw()+
  theme(
    legend.position = 'none', # remove legend
    panel.grid = element_blank(), # remove background grid
    axis.text = element_text(size = 10), # axis label size
    axis.text.x = element_text(angle = 45, vjust = 0.8), # rotate x-axis labels
    strip.text.x = element_text(size = 10, face = 'bold') # bold facet titles
  )
p3

p5<- p3 +
  geom_text_repel(
    data= sig,
    aes(x = avg_log2FC, y = -log10(p_val),
        label= gene, color = celltype),
    fontface= 'italic',
    seed= 233,
    size= 3,
    min.segment.length = 0, # always draw guide segments; set to Inf to hide them
    force= 12, # repulsion force between overlapping labels
    force_pull= 2, # attraction between label and data point
    box.padding = 0.1, # label padding, unit = lines by default
    max.overlaps = Inf, # Inf keeps all labels visible regardless of overlap
    segment.linetype = 3, # segment type: 1 solid, 2-6 dashed variants
    segment.alpha = 0.5, # segment transparency
    nudge_y= 150 - (-log10(sig$p_val_adj)), # label y starting position
    direction= "y", # adjust label positions along y; use "x" to align horizontally
    hjust= 0.5 # 0 = right-aligned, 1 = left-aligned, 0.5 = centred
  )
p5

#-------------------------------------------------------------
#   03 ANL panel volcano (reuses dt / sig / p3 / p5 - see header note)
#-------------------------------------------------------------
# ANL


fb_ANL <- ANL_vs_Normal_DEGs[["fibroblasts"]]
KC_ANL <- ANL_vs_Normal_DEGs[["keratinocytes"]]
vec_ANL <- ANL_vs_Normal_DEGs[["vascular endothelial cells"]]
sc_ANL <- ANL_vs_Normal_DEGs[["dendritic cell"]]
mu_ANL <- ANL_vs_Normal_DEGs[["mural cells"]]
lec_ANL <- ANL_vs_Normal_DEGs[["lymphatic endothelial cells"]]
mc_ANL <- ANL_vs_Normal_DEGs[["macrophages"]]
T_ANL <- ANL_vs_Normal_DEGs[["T cells"]]

dt <- rbind(fb_ANL,KC_ANL,vec_ANL,sc_ANL,mu_ANL,lec_ANL,mc_ANL,T_ANL)

dt$celltype <- factor(dt$celltype, levels = unique(dt$celltype))

sig <- dt %>%
  filter(gene %in% ANL_features)  # ANL panel - must be defined first (see header)

p <- ggplot()+
  geom_point(data = dt, aes(x = avg_log2FC, y = -log10(p_val)),
             size = 0.8, color = "grey")+
  coord_flip()

p1 <- p + facet_grid(.~celltype)

p2 <- p1 +
  geom_point(data = sig,
             aes(x = avg_log2FC, y = -log10(p_val),
                 color = celltype))

mycol<- c('#c0322f', '#26aee7', '#96ca39', '#51aa44', '#f7bcd0', 
           '#f1bd58', '#68c2b2',"#3565ab")

# Styling
p3<- p2 +
  geom_vline(xintercept = c(-0.5, 0.5),
             size= 0.5, color = "grey50", lty = 'dashed')+ # threshold lines
  scale_color_manual(values = mycol)+ # colour scale
  theme_bw()+
  theme(
    legend.position = 'none', # remove legend
    panel.grid = element_blank(), # remove background grid
    axis.text = element_text(size = 10), # axis label size
    axis.text.x = element_text(angle = 45, vjust = 0.8), # rotate x-axis labels
    strip.text.x = element_text(size = 10, face = 'bold') # bold facet titles
  )
p3

p5<- p3 +
  geom_text_repel(
    data= sig,
    aes(x = avg_log2FC, y = -log10(p_val),
        label= gene, color = celltype),
    fontface= 'italic',
    seed= 233,
    size= 3,
    min.segment.length = 0, # always draw guide segments; set to Inf to hide them
    force= 12, # repulsion force between overlapping labels
    force_pull= 2, # attraction between label and data point
    box.padding = 0.1, # label padding, unit = lines by default
    max.overlaps = Inf, # Inf keeps all labels visible regardless of overlap
    segment.linetype = 3, # segment type: 1 solid, 2-6 dashed variants
    segment.alpha = 0.5, # segment transparency
    nudge_y= 150 - (-log10(sig$p_val_adj)), # label y starting position
    direction= "y", # adjust label positions along y; use "x" to align horizontally
    hjust= 0.5 # 0 = right-aligned, 1 = left-aligned, 0.5 = centred
  )
p5